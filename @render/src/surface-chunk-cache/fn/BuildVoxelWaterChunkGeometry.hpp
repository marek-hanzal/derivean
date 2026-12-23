#pragma once

#include "regional-surface-geometry/schema/SampledSurfaceCell.hpp"
#include "regional-surface-walls/schema/SurfaceChunkContinuousGrid.hpp"
#include "surface-chunk-cache/fn/BakeSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/fn/BuildTranslucentWaterChunkOverlay.hpp"
#include "surface-chunk-cache/fn/EvaluateVoxelWaterShelter.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkBorderLine.hpp"
#include "surface-chunk-cache/schema/TranslucentWaterChunkGrid.hpp"
#include "surface-chunk-cache/schema/TranslucentWaterSample.hpp"
#include "surface-chunk-cache/schema/VoxelWaterChunkSamples.hpp"

#include <array>
#include <bit>
#include <cstddef>
#include <glm/vec4.hpp>
#include <vector>

namespace derivean::render::world {

inline constexpr float morphOnlyShorelineWaterPresence = 2.0f / 15.0f;

[[nodiscard]] inline std::size_t resolveSurfaceBorderSideIndex(unsigned sideBit) noexcept {
    return static_cast<std::size_t>(std::countr_zero(sideBit)) & 3U;
}

inline void recordVoxelWaterInteriorCellSample(VoxelWaterChunkSamples& waterSamplesInOut,
                                               TranslucentWaterChunkGrid& waterGridInOut,
                                               bool& initializedWaterGridInOut, std::size_t cellIndex,
                                               std::size_t rowIndex, std::size_t columnIndex,
                                               const TranslucentWaterSample& waterSample) noexcept {
    waterSamplesInOut.interiorCells[cellIndex] = waterSample;
    if (waterSample.hasWater) {
        waterSamplesInOut.anyWaterSample = true;
        if (!initializedWaterGridInOut) {
            waterGridInOut = {};
            initializedWaterGridInOut = true;
        }
        recordTranslucentWaterInteriorCellPresence(waterGridInOut, rowIndex, columnIndex, waterSample);
    }
}

inline void recordVoxelWaterBorderCellSample(VoxelWaterChunkSamples& waterSamplesInOut, unsigned sideBit, int offset,
                                             int width, const TranslucentWaterSample& waterSample) noexcept {
    if (width == 1) {
        waterSamplesInOut.borderNeighbors[resolveSurfaceBorderSideIndex(sideBit)][static_cast<std::size_t>(offset)] =
            waterSample;
        waterSamplesInOut.anyWaterSample = waterSamplesInOut.anyWaterSample || waterSample.hasWater;
    }
}

// Emits a compact 220-word 3D water voxel roof record (0 walls) for a uniform flat open-ocean finest-LOD chunk,
// or clears both outputs when covered by floating sea ice or shallower than one vertical voxel layer.
void bakeUniformVoxelWaterChunkWords(std::vector<glm::vec4>& waterVoxelRoofWordsOut,
                                     std::vector<glm::vec4>& waterWallWordsOut, glm::vec4 chunk,
                                     const SampledSurfaceCell& opaqueSolidCell,
                                     const TranslucentWaterSample& waterSample);

// Emits a 220-word 3D translucent water voxel roof record and greedy-merged 4-word translucent vertical wave-step
// walls (including owned same-LOD chunk borders) with local voxel-wall shoreline contact occlusion and enclosed-pool
// wave shelter for a finest-LOD chunk (chunk.z == smallestSurfaceChunkMeters).
void bakeVoxelWaterChunkGeometry(std::vector<glm::vec4>& waterVoxelRoofWordsOut,
                                 std::vector<glm::vec4>& waterWallWordsOut, glm::vec4 chunk,
                                 const SampledChunkCells& opaqueSolidCells,
                                 const std::array<SurfaceChunkBorderLine, 4U>& opaqueBorderLines,
                                 const VoxelWaterChunkSamples& waterSamples,
                                 const SurfaceChunkContinuousGrid& opaqueSolidContinuousGrid,
                                 const TranslucentWaterChunkGrid& waterGrid, double planetRadiusMeters);

inline void finalizeFinestChunkWithVoxelWater(CachedSurfaceChunkGeometry& output, glm::vec4 chunk,
                                              const SampledChunkCells& opaqueSolidCells,
                                              const std::array<SurfaceChunkBorderLine, 4U>& opaqueBorderLines,
                                              SurfaceChunkContinuousGrid& opaqueContinuousGridInOut,
                                              TranslucentWaterChunkGrid& waterGridInOut, bool initializedWaterGrid,
                                              bool separateTranslucentWater, VoxelWaterChunkSamples& waterSamplesInOut,
                                              double planetRadiusMeters, bool hydrateFromCornerGrid = false) {
    if (initializedWaterGrid) {
        lowerSeaIceBoundaryMixedChunkCorners(opaqueContinuousGridInOut, waterGridInOut);
    }
    bakeSampledSurfaceChunk(output, chunk, opaqueSolidCells, opaqueBorderLines, planetRadiusMeters, {},
                            &opaqueContinuousGridInOut);
    if (separateTranslucentWater && (initializedWaterGrid || waterSamplesInOut.anyWaterSample)) {
        if (!initializedWaterGrid) {
            waterGridInOut = {};
        } else if (hydrateFromCornerGrid && waterSamplesInOut.anyWaterSample) {
            hydrateVoxelWaterSamplesFromCornerGrid(waterSamplesInOut, opaqueBorderLines, waterGridInOut);
        }
        bakeVoxelWaterChunkGeometry(output.waterVoxelRoofWords, output.waterWallWords, chunk, opaqueSolidCells,
                                    opaqueBorderLines, waterSamplesInOut, opaqueContinuousGridInOut, waterGridInOut,
                                    planetRadiusMeters);
    }
    updateEstimatedSurfaceChunkBytes(output);
}

} // namespace derivean::render::world
