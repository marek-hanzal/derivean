#pragma once

#include "regional-surface-walls/fn/MergeRegionalSurfaceWalls.hpp"
#include "regional-surface-walls/schema/SurfaceChunkContinuousGrid.hpp"
#include "surface-chunk-cache/fn/BuildTranslucentWaterChunkOverlay.hpp"
#include "surface-chunk-cache/fn/MergeVoxelWaterWalls.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkBorderLine.hpp"
#include "surface-chunk-cache/schema/TranslucentWaterChunkGrid.hpp"
#include "surface-chunk-cache/schema/VoxelWaterCellState.hpp"
#include "surface-chunk-cache/schema/VoxelWaterChunkSamples.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/vec2.hpp>

namespace derivean::render::world {

template <typename VisitNeighbor>
inline void forEachOwnedSameSizeBorderCell(const std::array<SurfaceChunkBorderLine, 4U>& opaqueBorderLines,
                                           const VisitNeighbor& visitNeighbor) noexcept {
    constexpr int cellsPerSide = static_cast<int>(engine::surfaceExplorer::cellsPerSurfaceChunkSide);
    for (std::size_t sideIndex = 0U; sideIndex < surfaceBorderSideDescriptors.size(); ++sideIndex) {
        if (!opaqueBorderLines[sideIndex].owned || opaqueBorderLines[sideIndex].coarseNeighbor) {
            continue;
        }
        const auto& descriptor = surfaceBorderSideDescriptors[sideIndex];
        for (int offset = 0; offset < cellsPerSide; ++offset) {
            const glm::dvec2 center = glm::dvec2(descriptor.startVertex + offset * descriptor.tangentDirection) +
                                      0.5 * glm::dvec2(descriptor.tangentDirection + descriptor.outwardDirection);
            visitNeighbor(sideIndex, static_cast<std::size_t>(offset), static_cast<int>(std::floor(center.x)),
                          static_cast<int>(std::floor(center.y)));
        }
    }
}

// Populates open-water cell wave elevations and Koepke breaking foam on dynamic finest-LOD chunks directly from
// the already-evaluated 19x19 corner water grid (eliminating redundant per-cell dispersive wave evaluations while
// preserving bitwise chunk-border parity).
inline void hydrateVoxelWaterSamplesFromCornerGrid(VoxelWaterChunkSamples& waterSamplesInOut,
                                                   const std::array<SurfaceChunkBorderLine, 4U>& opaqueBorderLines,
                                                   const TranslucentWaterChunkGrid& waterGrid) noexcept {
    constexpr int cellsPerSide = static_cast<int>(engine::surfaceExplorer::cellsPerSurfaceChunkSide);
    const auto hydrateCell = [&](int cellColumn, int cellRow, TranslucentWaterSample& sampleInOut) noexcept {
        if (!sampleInOut.hasWater || sampleInOut.effectiveSeaIceBlend >= floatingSeaIceOpaquePassThreshold) {
            return;
        }
        double elevationSum = 0.0;
        double foamSum = 0.0;
        double exposureSum = 0.0;
        int wetCornerCount = 0;
        int foamCornerCount = 0;
        for (int rowOffset = 0; rowOffset <= 1; ++rowOffset) {
            for (int columnOffset = 0; columnOffset <= 1; ++columnOffset) {
                const int gridColumn = cellColumn + columnOffset;
                const int gridRow = cellRow + rowOffset;
                const std::size_t paddedIndex = SurfaceChunkContinuousGrid::paddedCornerIndex(gridColumn, gridRow);
                if (waterGrid.cornerHasWater[paddedIndex] == 0U) {
                    continue;
                }
                elevationSum += static_cast<double>(waterGrid.waterSurfaceElevationsMeters[paddedIndex]);
                ++wetCornerCount;
                if (gridColumn >= 0 && gridColumn <= cellsPerSide && gridRow >= 0 && gridRow <= cellsPerSide) {
                    const std::size_t vertexIndex = static_cast<std::size_t>(gridRow) * heightfieldVerticesPerSide +
                                                    static_cast<std::size_t>(gridColumn);
                    foamSum += static_cast<double>(waterGrid.breakingFoamFractions[vertexIndex]);
                    if (waterGrid.hasCustomWaveExposure) {
                        exposureSum += static_cast<double>(waterGrid.waveExposureFractions[vertexIndex]);
                    }
                    ++foamCornerCount;
                }
            }
        }
        if (wetCornerCount > 0) {
            sampleInOut.liquidWaterElevationMeters = elevationSum / static_cast<double>(wetCornerCount);
            sampleInOut.waterDepthMeters =
                std::max(0.0, sampleInOut.liquidWaterElevationMeters - sampleInOut.solidBedElevationMeters);
        }
        if (foamCornerCount > 0) {
            sampleInOut.breakingFoamFraction = static_cast<float>(foamSum / static_cast<double>(foamCornerCount));
            if (waterGrid.hasCustomWaveExposure) {
                sampleInOut.waveExposureFraction =
                    static_cast<float>(exposureSum / static_cast<double>(foamCornerCount));
            }
        }
    };
    for (int rowIndex = 0; rowIndex < cellsPerSide; ++rowIndex) {
        for (int columnIndex = 0; columnIndex < cellsPerSide; ++columnIndex) {
            const std::size_t cellIndex =
                static_cast<std::size_t>(rowIndex) * engine::surfaceExplorer::cellsPerSurfaceChunkSide +
                static_cast<std::size_t>(columnIndex);
            hydrateCell(columnIndex, rowIndex, waterSamplesInOut.interiorCells[cellIndex]);
        }
    }
    forEachOwnedSameSizeBorderCell(opaqueBorderLines, [&](std::size_t sideIndex, std::size_t offsetIndex,
                                                          int neighborColumn, int neighborRow) noexcept {
        hydrateCell(neighborColumn, neighborRow, waterSamplesInOut.borderNeighbors[sideIndex][offsetIndex]);
    });
}

// Inspects the 4 interior grid corners of a finest-LOD cell for open liquid water (excluding floating sea ice) to
// enable morph-only 1-ring dry-shore continuity and enclosed-pool wave shelter propagation across the 4 m -> 8 m seam.
[[nodiscard]] inline bool findOpenWaterBorderCornerState(const TranslucentWaterChunkGrid& waterGrid, int columnIndex,
                                                         int rowIndex, float& averageWaterElevationOut,
                                                         float& minimumWaveExposureOut) noexcept {
    double elevationSum = 0.0;
    int openWaterCornerCount = 0;
    float minimumExposure = 1.0f;
    for (int rowOffset = 0; rowOffset <= 1; ++rowOffset) {
        for (int columnOffset = 0; columnOffset <= 1; ++columnOffset) {
            const int gridColumn = columnIndex + columnOffset;
            const int gridRow = rowIndex + rowOffset;
            const std::size_t paddedIndex = SurfaceChunkContinuousGrid::paddedCornerIndex(gridColumn, gridRow);
            if (waterGrid.cornerHasWater[paddedIndex] != 0U && waterGrid.cornerSeaIceClass[paddedIndex] != 2U) {
                elevationSum += static_cast<double>(waterGrid.waterSurfaceElevationsMeters[paddedIndex]);
                ++openWaterCornerCount;
                if (waterGrid.hasCustomWaveExposure) {
                    const std::size_t vertexIndex = static_cast<std::size_t>(gridRow) * heightfieldVerticesPerSide +
                                                    static_cast<std::size_t>(gridColumn);
                    minimumExposure = std::min(minimumExposure, waterGrid.waveExposureFractions[vertexIndex]);
                }
            }
        }
    }
    if (openWaterCornerCount == 0) {
        return false;
    }
    averageWaterElevationOut = static_cast<float>(elevationSum / static_cast<double>(openWaterCornerCount));
    minimumWaveExposureOut = minimumExposure;
    return true;
}

// Evaluates local 0.25 m / 0.125 m hemispherical solid-voxel contact occlusion and short-range rock-pool
// wave exposure for one active liquid water cell on the 18x18 padded finest-LOD grid.
inline void evaluateVoxelWaterCellShelter(const std::array<VoxelWaterCellState, voxelWaterPaddedCellCount>& grid,
                                          int columnIndex, int rowIndex, float& shorelineContactOcclusionOut,
                                          float& localWaveExposureOut) noexcept {
    constexpr int cellsPerSide = static_cast<int>(engine::surfaceExplorer::cellsPerSurfaceChunkSide);
    const std::int32_t waterTopLayer = grid[voxelWaterPaddedCellIndex(columnIndex, rowIndex)].waterTopLayer;
    float contactOcclusion = 0.0f;
    int blockingCardinalCount = 0;
    int blockingDiagonalCount = 0;
    bool blockedWest = false;
    bool blockedEast = false;
    bool blockedNorth = false;
    bool blockedSouth = false;

    for (int deltaRow = -1; deltaRow <= 1; ++deltaRow) {
        for (int deltaColumn = -1; deltaColumn <= 1; ++deltaColumn) {
            if (deltaRow == 0 && deltaColumn == 0) {
                continue;
            }
            const auto& neighbor = grid[voxelWaterPaddedCellIndex(columnIndex + deltaColumn, rowIndex + deltaRow)];
            if (!neighbor.isSolidObstacle) {
                continue;
            }
            const std::int32_t layerRise = neighbor.solidTopLayer - waterTopLayer;
            const bool isCardinal = (deltaRow == 0 || deltaColumn == 0);
            if (layerRise == 0) {
                contactOcclusion += isCardinal ? 0.05f : 0.02f;
            } else if (layerRise > 0) {
                const float riseFloat = static_cast<float>(layerRise);
                const float riseSquared = riseFloat * riseFloat;
                contactOcclusion += isCardinal ? (0.17f * riseSquared / (riseSquared + 0.25f))
                                               : (0.08f * riseSquared / (riseSquared + 0.72f));
            }
            if (layerRise >= 0) {
                if (isCardinal) {
                    ++blockingCardinalCount;
                    blockedWest = blockedWest || (deltaColumn < 0);
                    blockedEast = blockedEast || (deltaColumn > 0);
                    blockedNorth = blockedNorth || (deltaRow < 0);
                    blockedSouth = blockedSouth || (deltaRow > 0);
                } else {
                    ++blockingDiagonalCount;
                }
            }
        }
    }
    shorelineContactOcclusionOut = std::clamp(contactOcclusion, 0.0f, 0.78f);

    float exposure = 1.0f;
    if (blockingCardinalCount >= 3) {
        exposure = 0.0f;
    } else if (blockingCardinalCount == 2) {
        exposure = ((blockedWest && blockedEast) || (blockedNorth && blockedSouth)) ? 0.15f : 0.25f;
    } else if (blockingCardinalCount == 1) {
        exposure = std::clamp(0.62f - 0.06f * static_cast<float>(blockingDiagonalCount), 0.0f, 1.0f);
    } else {
        exposure = std::clamp(1.0f - 0.08f * static_cast<float>(blockingDiagonalCount), 0.0f, 1.0f);
    }

    constexpr std::array<glm::ivec2, 4U> cardinalDirections{{{-1, 0}, {1, 0}, {0, -1}, {0, 1}}};
    int shelteredDirections = 0;
    for (const glm::ivec2 direction : cardinalDirections) {
        for (int step = 1; step <= 3; ++step) {
            const int sampleColumn = columnIndex + step * direction.x;
            const int sampleRow = rowIndex + step * direction.y;
            if (sampleColumn < -1 || sampleColumn > cellsPerSide || sampleRow < -1 || sampleRow > cellsPerSide) {
                break;
            }
            const auto& sampleCell = grid[voxelWaterPaddedCellIndex(sampleColumn, sampleRow)];
            if (sampleCell.isSolidObstacle && sampleCell.solidTopLayer >= waterTopLayer) {
                ++shelteredDirections;
                break;
            }
        }
    }
    if (shelteredDirections >= 4) {
        exposure = 0.0f;
    } else if (shelteredDirections == 3) {
        exposure = std::min(exposure, 0.25f);
    }
    localWaveExposureOut = std::clamp(exposure, 0.0f, 1.0f);
}

} // namespace derivean::render::world
