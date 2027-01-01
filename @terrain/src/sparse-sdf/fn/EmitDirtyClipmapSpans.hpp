#pragma once

#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "sparse-sdf/fn/PackColumnContextFluidChannels.hpp"
#include "sparse-sdf/schema/ClipmapDirtyChartRectangle.hpp"
#include "sparse-sdf/schema/ColumnContextClipmapState.hpp"
#include "sparse-sdf/schema/DirtyClipmapBufferSpan.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <glm/geometric.hpp>
#include <span>
#include <vector>

namespace derivean::terrain::sparseSdf::detail {

[[nodiscard]] inline ClipmapDirtyChartRectangle computeLocalFlowDirtyChartRectangle(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief& relief,
    double planetRadiusMeters) noexcept {
    if (!relief.localFlow || !engine::surfaceExplorer::hasValidLocalSurfaceFlowSnapshot(*relief.localFlow) ||
        relief.localFlow->ambientOnly) {
        return {};
    }
    const auto& localFlow = *relief.localFlow;
    const double upwardDot = glm::dot(localFlow.centerDirectionUnit, explorer.up);
    if (upwardDot <= 0.05) {
        return {};
    }
    const double safeRadius = std::max(planetRadiusMeters, 1.0);
    const double centerEastMeters = (glm::dot(localFlow.centerDirectionUnit, explorer.east) * safeRadius) / upwardDot;
    const double centerSouthMeters = (glm::dot(localFlow.centerDirectionUnit, explorer.south) * safeRadius) / upwardDot;
    const double paddedHalfSpan =
        std::max(localFlow.halfExtentMeters, 0.0) + 2.0 * std::max(localFlow.cellSpacingMeters, 1.0);
    return ClipmapDirtyChartRectangle{
        .minimumChartX = centerEastMeters - paddedHalfSpan,
        .maximumChartX = centerEastMeters + paddedHalfSpan,
        .minimumChartZ = centerSouthMeters - paddedHalfSpan,
        .maximumChartZ = centerSouthMeters + paddedHalfSpan,
        .valid = true,
    };
}

[[nodiscard]] inline bool isCellInsideDirtyRectangles(
    std::int32_t worldX, std::int32_t worldZ, float cellSpacingMeters,
    const std::array<ClipmapDirtyChartRectangle, 2U>& dirtyRectangles) noexcept {
    const double coordinateX = static_cast<double>(worldX) * static_cast<double>(cellSpacingMeters);
    const double coordinateZ = static_cast<double>(worldZ) * static_cast<double>(cellSpacingMeters);
    const double cellMargin = 0.5 * static_cast<double>(cellSpacingMeters);
    for (const auto& rectangle : dirtyRectangles) {
        if (rectangle.valid && coordinateX >= rectangle.minimumChartX - cellMargin &&
            coordinateX <= rectangle.maximumChartX + cellMargin &&
            coordinateZ >= rectangle.minimumChartZ - cellMargin &&
            coordinateZ <= rectangle.maximumChartZ + cellMargin) {
            return true;
        }
    }
    return false;
}

inline void emitDirtyRowSubSpans(std::uint32_t ringBaseCellOffset, std::uint32_t side,
                                 std::span<const std::array<std::uint64_t, 2U>> rowColumnMasks,
                                 std::vector<DirtyClipmapBufferSpan>& dirtySpansOut) {
    constexpr std::uint64_t fullMaskWord = ~0ULL;
    std::uint32_t fullRowRunStart = side;
    const auto flushFullRows = [&](std::uint32_t endRow) {
        if (fullRowRunStart < side) {
            dirtySpansOut.push_back(DirtyClipmapBufferSpan{
                .firstCellIndex = ringBaseCellOffset + fullRowRunStart * side,
                .cellCount = (endRow - fullRowRunStart) * side,
            });
            fullRowRunStart = side;
        }
    };

    for (std::uint32_t row = 0U; row < side; ++row) {
        const std::uint64_t lowWord = rowColumnMasks[row][0U];
        const std::uint64_t highWord = rowColumnMasks[row][1U];
        if (lowWord == fullMaskWord && highWord == fullMaskWord) {
            if (fullRowRunStart == side) {
                fullRowRunStart = row;
            }
            continue;
        }
        flushFullRows(row);
        if ((lowWord | highWord) == 0ULL) {
            continue;
        }
        const std::uint32_t rowBaseCell = ringBaseCellOffset + row * side;
        std::uint32_t column = 0U;
        while (column < side) {
            const std::uint64_t activeWord = (column < 64U) ? (lowWord >> column) : (highWord >> (column - 64U));
            if (activeWord == 0ULL) {
                column = (column < 64U) ? 64U : side;
                continue;
            }
            const auto skipZeros = static_cast<std::uint32_t>(std::countr_zero(activeWord));
            column += skipZeros;
            if (column >= side) {
                break;
            }
            const std::uint32_t spanStart = column;
            while (column < side) {
                const std::uint64_t runWord = (column < 64U) ? (lowWord >> column) : (highWord >> (column - 64U));
                if (runWord == 0ULL) {
                    break;
                }
                const auto onesCount = static_cast<std::uint32_t>(std::countr_one(runWord));
                if (onesCount == 0U) {
                    break;
                }
                const std::uint32_t remainingInWord = (column < 64U) ? (64U - column) : (side - column);
                column += std::min(onesCount, remainingInWord);
            }
            dirtySpansOut.push_back(DirtyClipmapBufferSpan{
                .firstCellIndex = rowBaseCell + spanStart,
                .cellCount = column - spanStart,
            });
        }
    }
    flushFullRows(side);
}

inline void refreshRingFluidAndEmissionCounts(ColumnContextClipmapState& clipmapState,
                                              std::uint32_t ringIndex) noexcept {
    const ToroidalClipmapRingState& ring = clipmapState.rings[ringIndex];
    const std::uint32_t ringEnd = ring.bufferBaseCellOffset + ring.gridSide * ring.gridSide;
    std::uint32_t translucentCount = 0U;
    std::uint32_t opaqueCount = 0U;
    std::uint32_t emissionCount = 0U;
    std::uint32_t ringMatterMask = 0U;
    for (std::uint32_t slot = ring.bufferBaseCellOffset; slot < ringEnd; ++slot) {
        const std::uint32_t metadata = clipmapState.cpuCells[slot].packedMetadata;
        const std::uint32_t fallbackClass = unpackColumnFallbackMatterClass(metadata);
        if (fallbackClass < 32U) {
            ringMatterMask |= (1U << fallbackClass);
        }
        const std::uint32_t flags = (metadata >> 24U) & sparseSdfColumnFlagsBitMask;
        if ((flags & sparseSdfColumnFlagHasActiveFluidSurface) != 0U) {
            if ((flags & sparseSdfColumnFlagIsOpaqueFluid) != 0U) {
                ++opaqueCount;
            } else {
                ++translucentCount;
            }
        }
        if (clipmapState.cpuCells[slot].clipmapSkinTemperatureKelvin >= clipmapThermalEmissionThresholdKelvin) {
            ++emissionCount;
        }
    }
    clipmapState.ringTranslucentFluidCellCounts[ringIndex] = translucentCount;
    clipmapState.ringOpaqueFluidCellCounts[ringIndex] = opaqueCount;
    clipmapState.ringHighEmissionCellCounts[ringIndex] = emissionCount;
    clipmapState.ringMatterClassMasks[ringIndex] = ringMatterMask;
    std::uint32_t combinedMatterMask = 0U;
    for (const std::uint32_t mask : clipmapState.ringMatterClassMasks) {
        combinedMatterMask |= mask;
    }
    const std::uint32_t recordEnd =
        std::min<std::uint32_t>(static_cast<std::uint32_t>(clipmapState.gpuStratigraphyRecords.size()),
                                clipmapState.stratigraphyEpochWriteCursor);
    const std::uint32_t recordStart = clipmapState.activeTableEpoch == 0U ? 0U : sparseSdfStratigraphyRecordsPerEpoch;
    for (std::uint32_t recordIndex = recordStart; recordIndex < recordEnd; ++recordIndex) {
        const GpuColumnStratigraphyRecord& record = clipmapState.gpuStratigraphyRecords[recordIndex];
        const std::uint32_t horizonCount = std::min(record.header.x, sparseSdfMaximumHorizons);
        for (std::uint32_t horizonIndex = 0U; horizonIndex < horizonCount; ++horizonIndex) {
            const std::uint32_t matterClass = (record.horizons[horizonIndex].packedMetadata >> 16U) & 0xFFU;
            if (matterClass < 32U) {
                combinedMatterMask |= (1U << matterClass);
            }
        }
    }
    clipmapState.activeMatterClassMask = combinedMatterMask;
}

} // namespace derivean::terrain::sparseSdf::detail
