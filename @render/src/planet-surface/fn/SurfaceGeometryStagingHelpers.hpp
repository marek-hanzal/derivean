#pragma once

#include "planet-surface/schema/SurfaceGeometryGpuBuffer.hpp"
#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <glm/vec4.hpp>
#include <span>
#include <vector>

namespace derivean::render::world {

// Cap arena words below 2 GiB (0x07FFFFFF * 16 B = 0x7FFFFFF0 B) so 32-bit DXIL byte offsets and std::bit_ceil stay
// strictly within uint32_t while fitting cleanly inside the 29-bit safe-float payload mask.
inline constexpr std::uint32_t maximumAddressableSurfaceArenaWords = 0x07FFFFFFU;
inline constexpr std::uint32_t surfaceArenaWaterIndirectionBit = 0x80000000U;

[[nodiscard]] inline bool isRegularIndexedHeightfieldChunk(const CachedSurfaceChunkGeometry& entry) noexcept {
    return !entry.omitOpaqueRoofPass && entry.roofKind == SurfaceChunkRoofKind::Heightfield &&
           !entry.heightfieldRoofWords.empty() &&
           ((static_cast<unsigned>(entry.heightfieldRoofWords[0U].w) >> 4U) == 0U);
}

[[nodiscard]] inline float encodeSurfaceArenaWordOffset(std::uint32_t wordOffset) noexcept {
    // Bit 29 = 1 with bits 30..31 = 0 places the biased IEEE-754 exponent in [64, 127], ensuring a strictly normal
    // positive float immune to subnormal flush-to-zero or NaN canonicalization on Metal and DXIL.
    return std::bit_cast<float>(0x20000000U | (wordOffset & maximumAddressableSurfaceArenaWords));
}

[[nodiscard]] inline bool ensureSurfaceStorageBufferCapacity(SDL_GPUDevice* device, SurfaceGeometryGpuBuffer& buffer,
                                                             std::uint32_t requiredBytes, bool doubleGrowthHeadroom) {
    if (buffer.storageBuffer != nullptr && buffer.capacityBytes >= requiredBytes) {
        return true;
    }
    const std::uint32_t paddedMinimum = std::max<std::uint32_t>(requiredBytes, 65'536U);
    const std::uint32_t targetBytes =
        (doubleGrowthHeadroom && paddedMinimum < (1U << 30U)) ? (paddedMinimum * 2U) : paddedMinimum;
    const std::uint32_t capacity = std::bit_ceil(targetBytes);
    const SDL_GPUBufferCreateInfo storageInformation{SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ, capacity, 0U};
    auto* storage = SDL_CreateGPUBuffer(device, &storageInformation);
    if (storage == nullptr) {
        return false;
    }
    if (buffer.storageBuffer != nullptr) {
        SDL_ReleaseGPUBuffer(device, buffer.storageBuffer);
    }
    buffer.storageBuffer = storage;
    buffer.capacityBytes = capacity;
    return true;
}

[[nodiscard]] inline bool ensureSurfaceTransferBufferCapacity(SDL_GPUDevice* device, SurfaceGeometryGpuBuffer& buffer,
                                                              std::uint32_t requiredBytes) {
    if (buffer.transferBuffer != nullptr && buffer.transferCapacityBytes >= requiredBytes) {
        return true;
    }
    const std::uint32_t capacity = std::bit_ceil(std::max<std::uint32_t>(requiredBytes, 65'536U));
    const SDL_GPUTransferBufferCreateInfo transferInformation{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, capacity, 0U};
    auto* transfer = SDL_CreateGPUTransferBuffer(device, &transferInformation);
    if (transfer == nullptr) {
        return false;
    }
    if (buffer.transferBuffer != nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, buffer.transferBuffer);
    }
    buffer.transferBuffer = transfer;
    buffer.transferCapacityBytes = capacity;
    return true;
}

template <typename IncludeChunk, typename ReadWords>
inline void copyFilteredSurfaceChunkWordVectors(glm::vec4*& writeCursor,
                                                std::span<const CachedSurfaceChunkGeometry* const> chunks,
                                                std::uint32_t expectedCount, const IncludeChunk& includeChunk,
                                                const ReadWords& readWords) noexcept {
    if (expectedCount == 0U) {
        return;
    }
    for (const CachedSurfaceChunkGeometry* entry : chunks) {
        if (includeChunk(*entry)) {
            const std::vector<glm::vec4>& words = readWords(*entry);
            std::memcpy(writeCursor, words.data(), words.size() * sizeof(glm::vec4));
            writeCursor += words.size();
        }
    }
}

template <typename ReadWords>
inline void copySurfaceChunkWordVectors(glm::vec4*& writeCursor,
                                        std::span<const CachedSurfaceChunkGeometry* const> chunks,
                                        std::uint32_t expectedCount, const ReadWords& readWords) noexcept {
    if (expectedCount == 0U) {
        return;
    }
    for (const CachedSurfaceChunkGeometry* entry : chunks) {
        const std::vector<glm::vec4>& words = readWords(*entry);
        if (!words.empty()) {
            std::memcpy(writeCursor, words.data(), words.size() * sizeof(glm::vec4));
            writeCursor += words.size();
        }
    }
}

inline void copyUniformRoofChunksByKind(glm::vec4*& writeCursor,
                                        std::span<const CachedSurfaceChunkGeometry* const> chunks,
                                        SurfaceChunkRoofKind roofKind, std::uint32_t expectedCount) noexcept {
    if (expectedCount == 0U) {
        return;
    }
    for (const CachedSurfaceChunkGeometry* entry : chunks) {
        if (!entry->omitOpaqueRoofPass && entry->roofKind == roofKind) {
            writeCursor[0] = entry->uniformRoofWords[0];
            writeCursor[1] = entry->uniformRoofWords[1];
            writeCursor += surfaceChunkDrawWords;
        }
    }
}

struct SurfaceGeometryWordTotals {
    std::uint32_t gapWordCount = 0U;
    std::uint32_t wallWordCount = 0U;
    std::uint32_t waterSurfaceWordCount = 0U;
    std::uint32_t waterVoxelRoofWordCount = 0U;
    std::uint32_t waterWallWordCount = 0U;
};

[[nodiscard]] inline SurfaceGeometryWordTotals tallySurfaceGeometryChunkRecords(
    std::span<const CachedSurfaceChunkGeometry* const> chunks, SurfaceGeometryDrawCounts& countsOut) noexcept {
    SurfaceGeometryWordTotals totals{};
    for (const CachedSurfaceChunkGeometry* entry : chunks) {
        if (!entry->omitOpaqueRoofPass) {
            switch (entry->roofKind) {
            case SurfaceChunkRoofKind::Uniform:
                ++countsOut.uniformChunkCount;
                break;
            case SurfaceChunkRoofKind::Transition:
                ++countsOut.transitionChunkCount;
                break;
            case SurfaceChunkRoofKind::Mixed:
                ++countsOut.mixedChunkCount;
                break;
            case SurfaceChunkRoofKind::Heightfield:
                if (isRegularIndexedHeightfieldChunk(*entry)) {
                    ++countsOut.regularHeightfieldChunkCount;
                } else {
                    ++countsOut.transitionHeightfieldChunkCount;
                }
                break;
            }
        }
        totals.gapWordCount += static_cast<std::uint32_t>(entry->gapWords.size());
        totals.wallWordCount += static_cast<std::uint32_t>(entry->wallWords.size());
        if (!entry->waterSurfaceWords.empty()) {
            totals.waterSurfaceWordCount += static_cast<std::uint32_t>(entry->waterSurfaceWords.size());
            if (entry->waterSurfaceHasDryShorelineVertex) {
                ++countsOut.shorelineWaterSurfaceChunkCount;
            } else {
                ++countsOut.interiorWaterSurfaceChunkCount;
            }
        }
        totals.waterVoxelRoofWordCount += static_cast<std::uint32_t>(entry->waterVoxelRoofWords.size());
        totals.waterWallWordCount += static_cast<std::uint32_t>(entry->waterWallWords.size());
    }
    countsOut.heightfieldChunkCount =
        countsOut.regularHeightfieldChunkCount + countsOut.transitionHeightfieldChunkCount;
    countsOut.gapCount = totals.gapWordCount / static_cast<std::uint32_t>(surfaceGapDrawWords);
    countsOut.wallCount = totals.wallWordCount / static_cast<std::uint32_t>(surfaceWallDrawWords);
    countsOut.waterSurfaceChunkCount =
        countsOut.interiorWaterSurfaceChunkCount + countsOut.shorelineWaterSurfaceChunkCount;
    countsOut.waterVoxelRoofChunkCount =
        totals.waterVoxelRoofWordCount / static_cast<std::uint32_t>(waterVoxelRoofChunkDrawWords);
    countsOut.waterWallCount = totals.waterWallWordCount / static_cast<std::uint32_t>(waterWallDrawWords);
    return totals;
}

inline void copyTransientUniformAndGapRecords(glm::vec4*& writeCursor,
                                              std::span<const CachedSurfaceChunkGeometry* const> chunks,
                                              const SurfaceGeometryDrawCounts& counts) noexcept {
    copyUniformRoofChunksByKind(writeCursor, chunks, SurfaceChunkRoofKind::Uniform, counts.uniformChunkCount);
    copyUniformRoofChunksByKind(writeCursor, chunks, SurfaceChunkRoofKind::Transition, counts.transitionChunkCount);
    copySurfaceChunkWordVectors(writeCursor, chunks, counts.gapCount,
                                [](const CachedSurfaceChunkGeometry& entry) -> const auto& {
                                    return entry.gapWords;
                                });
}

} // namespace derivean::render::world
