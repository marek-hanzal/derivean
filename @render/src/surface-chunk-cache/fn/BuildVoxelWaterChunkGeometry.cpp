#include "surface-chunk-cache/fn/BuildVoxelWaterChunkGeometry.hpp"

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/PackWaterSurfaceAttributes.hpp"
#include "regional-surface-walls/fn/MergeRegionalSurfaceWalls.hpp"
#include "surface-chunk-cache/fn/BuildTranslucentWaterChunkOverlay.hpp"
#include "surface-chunk-cache/fn/EvaluateVoxelWaterShelter.hpp"
#include "surface-chunk-cache/fn/MergeVoxelWaterWalls.hpp"
#include "surface-chunk-cache/schema/VoxelWaterCellState.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::render::world {
namespace {

using namespace engine::surfaceExplorer;
constexpr int cellsPerSide = static_cast<int>(cellsPerSurfaceChunkSide);

[[nodiscard]] VoxelWaterCellState makeVoxelWaterCellState(std::int32_t solidTopLayer,
                                                          const TranslucentWaterSample& waterSample) noexcept {
    const bool coveredBySeaIce =
        waterSample.hasWater && waterSample.effectiveSeaIceBlend >= floatingSeaIceOpaquePassThreshold;
    const std::int32_t waterTopLayer =
        waterSample.hasWater ? makeSurfaceVoxelColumn(waterSample.liquidWaterElevationMeters).topLayer : solidTopLayer;
    const bool isLiquidWater = waterSample.hasWater && !coveredBySeaIce && (waterTopLayer > solidTopLayer);
    const float foamFraction = isLiquidWater ? waterSample.breakingFoamFraction : 0.0f;
    const float sweExposure = isLiquidWater ? std::clamp(waterSample.waveExposureFraction, 0.0f, 1.0f) : 0.0f;
    const float depthMeters = isLiquidWater ? static_cast<float>(std::max(0.0, waterSample.waterDepthMeters)) : 0.0f;
    return VoxelWaterCellState{
        .solidTopLayer = solidTopLayer,
        .waterTopLayer = waterTopLayer,
        .breakingFoamFraction = foamFraction,
        .sweWaveExposureFraction = sweExposure,
        .opticalDepthHintMeters = depthMeters,
        .packedAttributes = packWaterSurfaceAttributesToSafeFloat(foamFraction, isLiquidWater ? 1.0f : 0.0f, 0.0f,
                                                                  sweExposure, depthMeters),
        .isLiquidWater = isLiquidWater,
        .isSolidObstacle = !isLiquidWater,
    };
}

[[nodiscard]] VoxelWaterCellState synthesizeGhostPerimeterCellState(
    int cellColumn, int cellRow, const SurfaceChunkContinuousGrid& opaqueSolidContinuousGrid,
    const TranslucentWaterChunkGrid& waterGrid) noexcept {
    const auto readCorner = [&](int gridColumn, int gridRow, double& elevationOut, bool& solidOut) noexcept {
        const std::size_t paddedIndex = SurfaceChunkContinuousGrid::paddedCornerIndex(gridColumn, gridRow);
        elevationOut = static_cast<double>(opaqueSolidContinuousGrid.cornerElevationsMeters[paddedIndex]);
        solidOut = waterGrid.cornerHasWater[paddedIndex] == 0U || waterGrid.cornerSeaIceClass[paddedIndex] == 2U;
    };
    double elevationMeters = 0.0;
    bool isSolid = false;
    const bool outsideColumn = cellColumn < 0 || cellColumn >= cellsPerSide;
    const bool outsideRow = cellRow < 0 || cellRow >= cellsPerSide;
    if (outsideColumn && outsideRow) {
        readCorner(cellColumn < 0 ? -1 : cellsPerSide + 1, cellRow < 0 ? -1 : cellsPerSide + 1, elevationMeters,
                   isSolid);
    } else if (outsideColumn) {
        const int ghostColumn = cellColumn < 0 ? -1 : cellsPerSide + 1;
        double firstElevation = 0.0, secondElevation = 0.0;
        bool firstSolid = false, secondSolid = false;
        readCorner(ghostColumn, cellRow, firstElevation, firstSolid);
        readCorner(ghostColumn, cellRow + 1, secondElevation, secondSolid);
        elevationMeters = 0.5 * (firstElevation + secondElevation);
        isSolid = firstSolid || secondSolid;
    } else {
        const int ghostRow = cellRow < 0 ? -1 : cellsPerSide + 1;
        double firstElevation = 0.0, secondElevation = 0.0;
        bool firstSolid = false, secondSolid = false;
        readCorner(cellColumn, ghostRow, firstElevation, firstSolid);
        readCorner(cellColumn + 1, ghostRow, secondElevation, secondSolid);
        elevationMeters = 0.5 * (firstElevation + secondElevation);
        isSolid = firstSolid || secondSolid;
    }
    const std::int32_t solidTopLayer = makeSurfaceVoxelColumn(elevationMeters).topLayer;
    return VoxelWaterCellState{
        .solidTopLayer = solidTopLayer,
        .waterTopLayer = solidTopLayer,
        .isLiquidWater = false,
        .isSolidObstacle = isSolid,
    };
}

} // namespace

void bakeUniformVoxelWaterChunkWords(std::vector<glm::vec4>& waterVoxelRoofWordsOut,
                                     std::vector<glm::vec4>& waterWallWordsOut, glm::vec4 chunk,
                                     const SampledSurfaceCell& opaqueSolidCell,
                                     const TranslucentWaterSample& waterSample) {
    waterVoxelRoofWordsOut.clear();
    waterWallWordsOut.clear();
    const VoxelWaterCellState uniformState = makeVoxelWaterCellState(opaqueSolidCell.column.topLayer, waterSample);
    if (!uniformState.isLiquidWater) {
        return;
    }
    std::array<float, VoxelWaterChunkSamples::interiorCellCount> quantizedElevations{};
    std::array<float, VoxelWaterChunkSamples::interiorCellCount> packedAttributes{};
    std::array<float, TranslucentWaterChunkGrid::paddedCornerCount + 3U> continuousElevations{};
    quantizedElevations.fill(static_cast<float>(uniformState.waterTopLayer * surfaceVoxelHeightMeters));
    packedAttributes.fill(uniformState.packedAttributes);
    std::fill_n(continuousElevations.begin(), TranslucentWaterChunkGrid::paddedCornerCount,
                static_cast<float>(waterSample.liquidWaterElevationMeters));
    waterVoxelRoofWordsOut.reserve(waterVoxelRoofChunkDrawWords);
    waterVoxelRoofWordsOut.push_back(chunk);
    appendPackedWaterScalarWords(waterVoxelRoofWordsOut, quantizedElevations.data(), waterVoxelRoofCellWords);
    appendPackedWaterScalarWords(waterVoxelRoofWordsOut, packedAttributes.data(), waterVoxelRoofCellWords);
    appendPackedWaterScalarWords(waterVoxelRoofWordsOut, continuousElevations.data(), heightfieldPaddedElevationWords);
}

void bakeVoxelWaterChunkGeometry(std::vector<glm::vec4>& waterVoxelRoofWordsOut,
                                 std::vector<glm::vec4>& waterWallWordsOut, glm::vec4 chunk,
                                 const SampledChunkCells& opaqueSolidCells,
                                 const std::array<SurfaceChunkBorderLine, 4U>& opaqueBorderLines,
                                 const VoxelWaterChunkSamples& waterSamples,
                                 const SurfaceChunkContinuousGrid& opaqueSolidContinuousGrid,
                                 const TranslucentWaterChunkGrid& waterGrid, double planetRadiusMeters) {
    waterVoxelRoofWordsOut.clear();
    waterWallWordsOut.clear();

    std::array<VoxelWaterCellState, voxelWaterPaddedCellCount> grid{};
    std::array<bool, voxelWaterPaddedCellCount> cellPopulated{};
    bool anyInteriorLiquidWater = false;
    bool anyBorderLiquidWater = false;
    bool anySolidObstacle = false;
    double fallbackWaterElevationSum = 0.0;
    std::uint32_t fallbackWaterElevationCount = 0U;
    for (int rowIndex = 0; rowIndex < cellsPerSide; ++rowIndex) {
        for (int columnIndex = 0; columnIndex < cellsPerSide; ++columnIndex) {
            const std::size_t cellIndex =
                static_cast<std::size_t>(rowIndex) * cellsPerSurfaceChunkSide + static_cast<std::size_t>(columnIndex);
            const auto& waterSample = waterSamples.interiorCells[cellIndex];
            const VoxelWaterCellState state =
                makeVoxelWaterCellState(opaqueSolidCells[cellIndex].column.topLayer, waterSample);
            const std::size_t gridIndex = voxelWaterPaddedCellIndex(columnIndex, rowIndex);
            grid[gridIndex] = state;
            cellPopulated[gridIndex] = true;
            anySolidObstacle = anySolidObstacle || state.isSolidObstacle;
            if (state.isLiquidWater) {
                anyInteriorLiquidWater = true;
                fallbackWaterElevationSum += waterSample.liquidWaterElevationMeters;
                ++fallbackWaterElevationCount;
            }
        }
    }
    forEachOwnedSameSizeBorderCell(opaqueBorderLines, [&](std::size_t sideIndex, std::size_t offsetIndex,
                                                          int neighborColumn, int neighborRow) noexcept {
        const auto& waterSample = waterSamples.borderNeighbors[sideIndex][offsetIndex];
        const VoxelWaterCellState state = makeVoxelWaterCellState(
            opaqueBorderLines[sideIndex].neighborCells[offsetIndex].column.topLayer, waterSample);
        const std::size_t gridIndex = voxelWaterPaddedCellIndex(neighborColumn, neighborRow);
        grid[gridIndex] = state;
        cellPopulated[gridIndex] = true;
        anySolidObstacle = anySolidObstacle || state.isSolidObstacle;
        if (state.isLiquidWater) {
            anyBorderLiquidWater = true;
            fallbackWaterElevationSum += waterSample.liquidWaterElevationMeters;
            ++fallbackWaterElevationCount;
        }
    });
    if (!anyInteriorLiquidWater && !anyBorderLiquidWater) {
        return;
    }
    for (int rowIndex = -1; rowIndex <= cellsPerSide; ++rowIndex) {
        for (int columnIndex = -1; columnIndex <= cellsPerSide; ++columnIndex) {
            const std::size_t gridIndex = voxelWaterPaddedCellIndex(columnIndex, rowIndex);
            if (!cellPopulated[gridIndex]) {
                grid[gridIndex] =
                    synthesizeGhostPerimeterCellState(columnIndex, rowIndex, opaqueSolidContinuousGrid, waterGrid);
                anySolidObstacle = anySolidObstacle || grid[gridIndex].isSolidObstacle;
            }
        }
    }

    const float fallbackOverrideMeters =
        fallbackWaterElevationCount > 0U
            ? static_cast<float>(fallbackWaterElevationSum / static_cast<double>(fallbackWaterElevationCount))
            : 0.0f;
    std::array<float, TranslucentWaterChunkGrid::paddedCornerCount + 3U> continuousWaterElevations{};
    const float fallbackElevationMeters = resolveFinalizedTranslucentWaterElevations(
        waterGrid, continuousWaterElevations, fallbackOverrideMeters, fallbackWaterElevationCount > 0U);
    const float dryPackedAttribute = packWaterSurfaceAttributesToSafeFloat(0.0f, 0.0f, 0.0f, 1.0f, 0.0f);
    std::array<float, VoxelWaterChunkSamples::interiorCellCount> quantizedElevations{};
    std::array<float, VoxelWaterChunkSamples::interiorCellCount> packedCellAttributes{};
    for (int rowIndex = 0; rowIndex < cellsPerSide; ++rowIndex) {
        for (int columnIndex = 0; columnIndex < cellsPerSide; ++columnIndex) {
            const std::size_t cellIndex =
                static_cast<std::size_t>(rowIndex) * cellsPerSurfaceChunkSide + static_cast<std::size_t>(columnIndex);
            auto& state = grid[voxelWaterPaddedCellIndex(columnIndex, rowIndex)];
            if (state.isLiquidWater) {
                if (anySolidObstacle) {
                    float shorelineContactOcclusion = 0.0f;
                    float localWaveExposure = 1.0f;
                    evaluateVoxelWaterCellShelter(grid, columnIndex, rowIndex, shorelineContactOcclusion,
                                                  localWaveExposure);
                    const float combinedWaveExposure = std::min(localWaveExposure, state.sweWaveExposureFraction);
                    state.packedAttributes = packWaterSurfaceAttributesToSafeFloat(
                        state.breakingFoamFraction, 1.0f, shorelineContactOcclusion, combinedWaveExposure,
                        state.opticalDepthHintMeters);
                }
                quantizedElevations[cellIndex] = static_cast<float>(state.waterTopLayer * surfaceVoxelHeightMeters);
                packedCellAttributes[cellIndex] = state.packedAttributes;
            } else {
                quantizedElevations[cellIndex] = fallbackElevationMeters;
                packedCellAttributes[cellIndex] = dryPackedAttribute;
            }
        }
    }
    if (anyInteriorLiquidWater) {
        waterVoxelRoofWordsOut.reserve(waterVoxelRoofChunkDrawWords);
        waterVoxelRoofWordsOut.push_back(chunk);
        appendPackedWaterScalarWords(waterVoxelRoofWordsOut, quantizedElevations.data(), waterVoxelRoofCellWords);
        appendPackedWaterScalarWords(waterVoxelRoofWordsOut, packedCellAttributes.data(), waterVoxelRoofCellWords);
        appendPackedWaterScalarWords(waterVoxelRoofWordsOut, continuousWaterElevations.data(),
                                     heightfieldPaddedElevationWords);
    }

    SurfaceChunkContinuousGrid waterContinuousGrid{};
    waterContinuousGrid.cornerElevationsMeters = continuousWaterElevations;
    waterContinuousGrid.spacingMeters = chunk.z / static_cast<float>(cellsPerSide);
    appendGreedyVoxelWaterWalls(waterWallWordsOut, chunk, grid, opaqueBorderLines, waterContinuousGrid,
                                planetRadiusMeters, anyInteriorLiquidWater);
}

} // namespace derivean::render::world
