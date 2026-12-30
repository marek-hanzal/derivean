#pragma once

#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "terrain-tile-manager/constant/TerrainTileManagerConstants.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <vector>

namespace derivean::render::terrainTileManager::detail {

struct CdlodStitchedIndexRange {
    std::uint32_t firstIndex = 0U;
    std::uint32_t indexCount = 0U;
};

struct CdlodStaticIndexState {
    SDL_GPUBuffer* indexBuffer = nullptr;
    std::array<CdlodStitchedIndexRange, cdlodCoarseEdgeVariantCount> variantRanges{};
    bool initialized = false;
    bool pendingInitialization = false;
};

struct StaticCdlodStitchedIndexTable {
    std::vector<std::uint16_t> paddedIndices;
    std::array<CdlodStitchedIndexRange, cdlodCoarseEdgeVariantCount> variantRanges{};
};

[[nodiscard]] constexpr std::size_t cdlodGridSlotIndex(std::uint32_t eastIndex, std::uint32_t southIndex) noexcept {
    return static_cast<std::size_t>(southIndex) * static_cast<std::size_t>(cdlodTileGridPointsPerSide) +
           static_cast<std::size_t>(eastIndex);
}

inline void appendMacroCellStitchedFan(std::uint32_t macroEast, std::uint32_t macroSouth, std::uint8_t coarseEdgesMask,
                                       std::vector<std::uint16_t>& indicesOut) {
    const auto emit = [&](std::uint32_t a, std::uint32_t b, std::uint32_t c) {
        indicesOut.push_back(static_cast<std::uint16_t>(a));
        indicesOut.push_back(static_cast<std::uint16_t>(b));
        indicesOut.push_back(static_cast<std::uint16_t>(c));
    };
    const std::uint32_t eastZero = macroEast * 2U;
    const std::uint32_t southZero = macroSouth * 2U;
    const auto center = static_cast<std::uint32_t>(cdlodGridSlotIndex(eastZero + 1U, southZero + 1U));
    const std::array<std::uint32_t, 4U> corners{
        static_cast<std::uint32_t>(cdlodGridSlotIndex(eastZero, southZero)),
        static_cast<std::uint32_t>(cdlodGridSlotIndex(eastZero + 2U, southZero)),
        static_cast<std::uint32_t>(cdlodGridSlotIndex(eastZero + 2U, southZero + 2U)),
        static_cast<std::uint32_t>(cdlodGridSlotIndex(eastZero, southZero + 2U)),
    };
    const std::array<std::uint32_t, 4U> edgeMidpoints{
        static_cast<std::uint32_t>(cdlodGridSlotIndex(eastZero + 1U, southZero)),
        static_cast<std::uint32_t>(cdlodGridSlotIndex(eastZero + 2U, southZero + 1U)),
        static_cast<std::uint32_t>(cdlodGridSlotIndex(eastZero + 1U, southZero + 2U)),
        static_cast<std::uint32_t>(cdlodGridSlotIndex(eastZero, southZero + 1U)),
    };
    const std::array<bool, 4U> mergeCoarseSide{
        macroSouth == 0U && (coarseEdgesMask & engine::surfaceExplorer::northCoarseEdge) != 0U,
        macroEast + 1U == cdlodTileMacroCellsPerSide &&
            (coarseEdgesMask & engine::surfaceExplorer::eastCoarseEdge) != 0U,
        macroSouth + 1U == cdlodTileMacroCellsPerSide &&
            (coarseEdgesMask & engine::surfaceExplorer::southCoarseEdge) != 0U,
        macroEast == 0U && (coarseEdgesMask & engine::surfaceExplorer::westCoarseEdge) != 0U,
    };
    for (std::size_t sideIndex = 0U; sideIndex < 4U; ++sideIndex) {
        const std::uint32_t startCorner = corners[sideIndex];
        const std::uint32_t endCorner = corners[(sideIndex + 1U) & 3U];
        if (mergeCoarseSide[sideIndex]) {
            emit(startCorner, center, endCorner);
        } else {
            emit(startCorner, center, edgeMidpoints[sideIndex]);
            emit(edgeMidpoints[sideIndex], center, endCorner);
        }
    }
}

// Emits crack-free 32x32 2x2 macro-cell fan triangulation for a 64x64 (65x65 vertex) CDLOD tile with zero T-junctions
// and zero vertical skirts across all 16 coarseEdgesMask variants (North/South/East/West 2:1 stitching).
inline void appendStitchedCdlodVariantIndices(std::uint8_t coarseEdgesMask, std::vector<std::uint16_t>& indicesOut) {
    for (std::uint32_t macroSouth = 0U; macroSouth < cdlodTileMacroCellsPerSide; ++macroSouth) {
        for (std::uint32_t macroEast = 0U; macroEast < cdlodTileMacroCellsPerSide; ++macroEast) {
            appendMacroCellStitchedFan(macroEast, macroSouth, coarseEdgesMask, indicesOut);
        }
    }
}

[[nodiscard]] inline StaticCdlodStitchedIndexTable buildStaticCdlodStitchedIndexTable() {
    StaticCdlodStitchedIndexTable table{};
    table.paddedIndices.reserve(static_cast<std::size_t>(cdlodCoarseEdgeVariantCount) *
                                static_cast<std::size_t>(cdlodTileMaximumIndexCount));
    for (std::uint32_t variantMask = 0U; variantMask < cdlodCoarseEdgeVariantCount; ++variantMask) {
        const auto firstIndex = static_cast<std::uint32_t>(table.paddedIndices.size());
        appendStitchedCdlodVariantIndices(static_cast<std::uint8_t>(variantMask), table.paddedIndices);
        const auto indexCount = static_cast<std::uint32_t>(table.paddedIndices.size()) - firstIndex;
        table.variantRanges[variantMask] = CdlodStitchedIndexRange{firstIndex, indexCount};
        if ((table.paddedIndices.size() & 1U) != 0U) {
            table.paddedIndices.push_back(0U);
        }
    }
    return table;
}

inline void releaseStaticCdlodStitchedIndexBuffer(SDL_GPUDevice* device, CdlodStaticIndexState& indexState) noexcept {
    if (device != nullptr && indexState.indexBuffer != nullptr) {
        SDL_ReleaseGPUBuffer(device, indexState.indexBuffer);
    }
    indexState = {};
}

[[nodiscard]] inline bool ensureStaticCdlodStitchedIndexBufferInitialized(SDL_GPUDevice* device,
                                                                          SDL_GPUCommandBuffer* commandBuffer,
                                                                          CdlodStaticIndexState& indexState) {
    if (indexState.initialized && indexState.indexBuffer != nullptr) {
        return true;
    }
    if (device == nullptr || commandBuffer == nullptr) {
        return false;
    }
    const StaticCdlodStitchedIndexTable table = buildStaticCdlodStitchedIndexTable();
    const auto totalBytes = static_cast<std::uint32_t>(table.paddedIndices.size() * sizeof(std::uint16_t));
    if (indexState.indexBuffer == nullptr) {
        const SDL_GPUBufferCreateInfo bufferInfo{
            .usage = SDL_GPU_BUFFERUSAGE_INDEX | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, .size = totalBytes};
        indexState.indexBuffer = SDL_CreateGPUBuffer(device, &bufferInfo);
        if (indexState.indexBuffer == nullptr) {
            return false;
        }
    }
    const SDL_GPUTransferBufferCreateInfo transferInfo{.usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, .size = totalBytes};
    SDL_GPUTransferBuffer* transferBuffer = SDL_CreateGPUTransferBuffer(device, &transferInfo);
    if (transferBuffer == nullptr) {
        return false;
    }
    void* mapped = SDL_MapGPUTransferBuffer(device, transferBuffer, false);
    if (mapped == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
        return false;
    }
    std::memcpy(mapped, table.paddedIndices.data(), totalBytes);
    SDL_UnmapGPUTransferBuffer(device, transferBuffer);

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
        return false;
    }
    const SDL_GPUTransferBufferLocation sourceLocation{.transfer_buffer = transferBuffer, .offset = 0U};
    const SDL_GPUBufferRegion destinationRegion{.buffer = indexState.indexBuffer, .offset = 0U, .size = totalBytes};
    SDL_UploadToGPUBuffer(copyPass, &sourceLocation, &destinationRegion, true);
    SDL_EndGPUCopyPass(copyPass);
    SDL_ReleaseGPUTransferBuffer(device, transferBuffer);

    indexState.variantRanges = table.variantRanges;
    indexState.pendingInitialization = true;
    return true;
}

} // namespace derivean::render::terrainTileManager::detail
