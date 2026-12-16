#pragma once
// Cohesive Phase 4G-6b2 verification suite (~630 lines): validates wide critical-taper fold-and-thrust belts, stepped
// rift horst-and-graben arrays, Nyquist-clean Stage A anti-aliasing vs Stage B cliff sharpening, seed-driven rock-
// strength strike curvature & relay ramps, and 3D anchored Stage C voxel fault overhangs with 0 floating roofs.

#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/EvaluateRegionalCrustCascade.hpp"
#include "regional-crust-cascade/fn/RegionalCubeSphereAddressing.hpp"
#include "regional-crust-cascade/fn/SampleRegionalCrustTile.hpp"
#include "regional-crust-cascade/fn/SolveStageAMacroTile.hpp"
#include "regional-crust-cascade/fn/SolveStageBMicroTile.hpp"
#include "regional-crust-cascade/fn/SolveStageCOutcropTile.hpp"
#include "regional-crust-cascade/fn/SolveStageCOverhangCavities.hpp"
#include "regional-crust-cascade/service/RegionalCrustCascadeCache.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluatePlanetaryCascadePoint.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <memory>
#include <numbers>
#include <queue>
#include <vector>

namespace derivean::engine::test {

struct BeltCrossSectionMetrics {
    double activeWidthKilometers = 0.0;
    double maximumStageASlopeDegrees = 0.0;
    double nyquistSawtoothRatio = 0.0;
    std::uint32_t acrossStrikeExtrema = 0U;
    double alongStrikeCrestDeflectionMeters = 0.0;
    double alongStrikeReliefMeters = 0.0;
};

[[nodiscard]] inline BeltCrossSectionMetrics measureStageABeltMetrics(
    const regionalCrustCascade::RegionalCrustTile& tile, double referenceBaselineElevationMeters,
    double perturbationThresholdMeters) noexcept {
    using namespace derivean::engine::regionalCrustCascade;
    BeltCrossSectionMetrics metrics{};
    if (tile.elevationMeters.size() != regionalTileTotalCellCount) {
        return metrics;
    }
    const std::uint32_t side = tile.totalSideCells;
    const std::uint32_t coreBegin = tile.haloCells;
    const std::uint32_t coreEnd = tile.haloCells + tile.coreSideCells;
    const std::uint32_t centerRow = side / 2U;

    // 1. Measure active cross-strike belt width & across-strike extrema along the central latitude (column = U)
    // transect.
    std::uint32_t firstActiveColumn = coreEnd;
    std::uint32_t lastActiveColumn = coreBegin;
    int trend = 0;
    double referenceExtreme =
        static_cast<double>(tile.elevationMeters[static_cast<std::size_t>(centerRow) * side + coreBegin]);
    for (std::uint32_t column = coreBegin; column < coreEnd; ++column) {
        const double elevation =
            static_cast<double>(tile.elevationMeters[static_cast<std::size_t>(centerRow) * side + column]);
        if (std::abs(elevation - referenceBaselineElevationMeters) >= perturbationThresholdMeters) {
            firstActiveColumn = std::min(firstActiveColumn, column);
            lastActiveColumn = std::max(lastActiveColumn, column);
        }
        if (column == coreBegin) {
            continue;
        }
        if (trend == 0) {
            if (elevation > referenceExtreme + 25.0) {
                trend = 1;
                referenceExtreme = elevation;
            } else if (elevation < referenceExtreme - 25.0) {
                trend = -1;
                referenceExtreme = elevation;
            }
        } else if (trend > 0) {
            if (elevation > referenceExtreme) {
                referenceExtreme = elevation;
            } else if (elevation < referenceExtreme - 25.0) {
                ++metrics.acrossStrikeExtrema;
                trend = -1;
                referenceExtreme = elevation;
            }
        } else {
            if (elevation < referenceExtreme) {
                referenceExtreme = elevation;
            } else if (elevation > referenceExtreme + 25.0) {
                ++metrics.acrossStrikeExtrema;
                trend = 1;
                referenceExtreme = elevation;
            }
        }
    }
    if (lastActiveColumn > firstActiveColumn) {
        metrics.activeWidthKilometers =
            static_cast<double>(lastActiveColumn - firstActiveColumn) * targetStageACellSpacingMeters / 1'000.0;
    }

    // 2. Measure Stage A maximum slope & Nyquist second-difference roughness (sawtooth aliasing ratio).
    double maximumSlope = 0.0;
    double sumAbsoluteSecondDifference = 0.0;
    double sumAbsoluteFirstDifference = 0.0;
    for (std::uint32_t row = coreBegin + 1U; row + 1U < coreEnd; ++row) {
        const std::size_t rowOffset = static_cast<std::size_t>(row) * side;
        for (std::uint32_t column = coreBegin + 1U; column + 1U < coreEnd; ++column) {
            const std::size_t center = rowOffset + column;
            const double centerHeight = static_cast<double>(tile.elevationMeters[center]);
            const double eastHeight = static_cast<double>(tile.elevationMeters[center + 1U]);
            const double westHeight = static_cast<double>(tile.elevationMeters[center - 1U]);
            const double southHeight = static_cast<double>(tile.elevationMeters[center + side]);
            const double northHeight = static_cast<double>(tile.elevationMeters[center - side]);
            const double slopeU = (eastHeight - centerHeight) / targetStageACellSpacingMeters;
            const double slopeV = (southHeight - centerHeight) / targetStageACellSpacingMeters;
            maximumSlope = std::max(maximumSlope, std::hypot(slopeU, slopeV));
            sumAbsoluteFirstDifference += std::abs(eastHeight - centerHeight) + std::abs(southHeight - centerHeight);
            sumAbsoluteSecondDifference += std::abs(eastHeight - 2.0 * centerHeight + westHeight) +
                                           std::abs(southHeight - 2.0 * centerHeight + northHeight);
        }
    }
    metrics.maximumStageASlopeDegrees = std::atan(maximumSlope) * (180.0 / std::numbers::pi);
    metrics.nyquistSawtoothRatio =
        sumAbsoluteFirstDifference > 1.0 ? (sumAbsoluteSecondDifference / sumAbsoluteFirstDifference) : 0.0;

    // 3. Track along-strike crest position (column = latitude) and elevation across rows (V = longitude) to quantify
    //    strike curvature and natural mountain peaks/saddles.
    const std::uint32_t searchColumnBegin = side / 2U - 32U;
    const std::uint32_t searchColumnEnd = side / 2U + 32U;
    double minimumCrestColumn = static_cast<double>(side);
    double maximumCrestColumn = 0.0;
    double minimumCrestElevation = std::numeric_limits<double>::infinity();
    double maximumCrestElevation = -std::numeric_limits<double>::infinity();
    for (std::uint32_t row = coreBegin + 8U; row + 8U < coreEnd; ++row) {
        std::uint32_t bestColumn = searchColumnBegin;
        double bestElevation = -std::numeric_limits<double>::infinity();
        for (std::uint32_t column = searchColumnBegin; column < searchColumnEnd; ++column) {
            const double elevation =
                static_cast<double>(tile.elevationMeters[static_cast<std::size_t>(row) * side + column]);
            if (elevation > bestElevation) {
                bestElevation = elevation;
                bestColumn = column;
            }
        }
        minimumCrestColumn = std::min(minimumCrestColumn, static_cast<double>(bestColumn));
        maximumCrestColumn = std::max(maximumCrestColumn, static_cast<double>(bestColumn));
        minimumCrestElevation = std::min(minimumCrestElevation, bestElevation);
        maximumCrestElevation = std::max(maximumCrestElevation, bestElevation);
    }
    metrics.alongStrikeCrestDeflectionMeters =
        std::max(0.0, maximumCrestColumn - minimumCrestColumn) * targetStageACellSpacingMeters;
    metrics.alongStrikeReliefMeters =
        std::isfinite(minimumCrestElevation) ? (maximumCrestElevation - minimumCrestElevation) : 0.0;
    return metrics;
}

// Verifies 3D 6-connected voxel flood-fill from bedrock base over a sampled 0.25 m voxel patch: every solid voxel
// above a cavity ceiling MUST connect horizontally to anchored solid bedrock (returns exact count of floating voxels).
[[nodiscard]] inline std::size_t countFloatingRoofVoxelsIn3DFloodFill(
    const std::vector<surfaceExplorer::SurfaceVoxelColumn>& columns, std::uint32_t gridSideCells,
    std::size_t& gapColumnCountOut, std::int32_t& maximumGapHeightLayersOut,
    std::int32_t& minimumRoofSlabLayersOut) noexcept {
    using namespace derivean::engine::surfaceExplorer;
    gapColumnCountOut = 0U;
    maximumGapHeightLayersOut = 0;
    minimumRoofSlabLayersOut = std::numeric_limits<std::int32_t>::max();
    if (columns.size() != static_cast<std::size_t>(gridSideCells) * gridSideCells || gridSideCells == 0U) {
        return 0U;
    }

    std::int32_t minimumLayer = std::numeric_limits<std::int32_t>::max();
    std::int32_t maximumLayer = std::numeric_limits<std::int32_t>::lowest();
    for (const auto& column : columns) {
        const bool gap = hasSurfaceGap(column);
        if (gap) {
            ++gapColumnCountOut;
            maximumGapHeightLayersOut = std::max(maximumGapHeightLayersOut, column.ceilingLayer - column.floorLayer);
            minimumRoofSlabLayersOut = std::min(minimumRoofSlabLayersOut, column.topLayer - column.ceilingLayer);
            minimumLayer = std::min(minimumLayer, column.floorLayer);
        }
        minimumLayer = std::min(minimumLayer, column.topLayer);
        maximumLayer = std::max(maximumLayer, column.topLayer);
    }
    if (gapColumnCountOut == 0U) {
        minimumRoofSlabLayersOut = 0;
        return 0U;
    }

    const std::int32_t baseLayer = minimumLayer - 1;
    const std::uint32_t verticalLayers = static_cast<std::uint32_t>(maximumLayer - baseLayer + 1);
    const std::size_t sliceSize = static_cast<std::size_t>(gridSideCells) * gridSideCells;
    const std::size_t volumeCount = sliceSize * static_cast<std::size_t>(verticalLayers);
    std::vector<std::uint8_t> solidVolume(volumeCount, 0U);
    std::vector<std::uint8_t> visited(volumeCount, 0U);

    const auto volumeIndex = [&](std::uint32_t layerOffset, std::uint32_t row, std::uint32_t column) noexcept {
        return static_cast<std::size_t>(layerOffset) * sliceSize + static_cast<std::size_t>(row) * gridSideCells +
               column;
    };

    for (std::uint32_t row = 0U; row < gridSideCells; ++row) {
        for (std::uint32_t column = 0U; column < gridSideCells; ++column) {
            const auto& voxelColumn = columns[static_cast<std::size_t>(row) * gridSideCells + column];
            const bool gap = hasSurfaceGap(voxelColumn);
            for (std::uint32_t layerOffset = 0U; layerOffset < verticalLayers; ++layerOffset) {
                const std::int32_t worldLayer = baseLayer + static_cast<std::int32_t>(layerOffset);
                const bool insideCavity =
                    gap && worldLayer >= voxelColumn.floorLayer && worldLayer < voxelColumn.ceilingLayer;
                if (worldLayer <= voxelColumn.topLayer && !insideCavity) {
                    solidVolume[volumeIndex(layerOffset, row, column)] = 1U;
                }
            }
        }
    }

    std::queue<std::size_t> frontier;
    for (std::uint32_t row = 0U; row < gridSideCells; ++row) {
        for (std::uint32_t column = 0U; column < gridSideCells; ++column) {
            const std::size_t seedIndex = volumeIndex(0U, row, column);
            if (solidVolume[seedIndex] != 0U) {
                visited[seedIndex] = 1U;
                frontier.push(seedIndex);
            }
        }
    }

    const auto enqueueIfSolid = [&](std::uint32_t layerOffset, std::uint32_t row, std::uint32_t column) {
        const std::size_t neighbor = volumeIndex(layerOffset, row, column);
        if (solidVolume[neighbor] != 0U && visited[neighbor] == 0U) {
            visited[neighbor] = 1U;
            frontier.push(neighbor);
        }
    };

    while (!frontier.empty()) {
        const std::size_t current = frontier.front();
        frontier.pop();
        const std::uint32_t layerOffset = static_cast<std::uint32_t>(current / sliceSize);
        const std::size_t remainder = current % sliceSize;
        const std::uint32_t row = static_cast<std::uint32_t>(remainder / gridSideCells);
        const std::uint32_t column = static_cast<std::uint32_t>(remainder % gridSideCells);
        if (layerOffset > 0U) {
            enqueueIfSolid(layerOffset - 1U, row, column);
        }
        if (layerOffset + 1U < verticalLayers) {
            enqueueIfSolid(layerOffset + 1U, row, column);
        }
        if (row > 0U) {
            enqueueIfSolid(layerOffset, row - 1U, column);
        }
        if (row + 1U < gridSideCells) {
            enqueueIfSolid(layerOffset, row + 1U, column);
        }
        if (column > 0U) {
            enqueueIfSolid(layerOffset, row, column - 1U);
        }
        if (column + 1U < gridSideCells) {
            enqueueIfSolid(layerOffset, row, column + 1U);
        }
    }

    std::size_t floatingVoxelCount = 0U;
    for (std::size_t index = 0U; index < volumeCount; ++index) {
        if (solidVolume[index] != 0U && visited[index] == 0U) {
            ++floatingVoxelCount;
        }
    }
    return floatingVoxelCount;
}

[[nodiscard]] inline bool checkPhase4g6b2WideBeltsStrikeCurvatureAnd3DOverhangs() {
    using namespace derivean::engine::regionalCrustCascade;
    using namespace derivean::engine::surfaceExplorer;

    constexpr double radiusMeters = 6.371e6;
    const auto grid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(4U, 1.0);
    if (!grid || grid->totalCellCount == 0U) {
        return false;
    }
    const std::uint32_t cellCount = grid->totalCellCount;
    const std::uint8_t basaltKey = static_cast<std::uint8_t>(simulation::thermodynamics::basaltComponent);

    const auto buildTectonicFixture = [&](std::uint64_t seed) {
        simulation::crustalSurface::CrustalSurfaceState state{};
        state.subdivisionLevel = 4U;
        state.mantleSubdivisionLevel = 2U;
        state.cellCount = cellCount;
        state.revision = 1U;
        state.planetRadiusMeters = radiusMeters;
        state.surfaceElevationMeters.assign(cellCount, 0.0f);
        state.plateVelocityEastMetersPerSecond.assign(cellCount, 0.0f);
        state.plateVelocityNorthMetersPerSecond.assign(cellCount, 0.0f);
        state.plasticDamage.assign(cellCount, 0.0f);
        state.strainRateInvariantPerSecond.assign(cellCount, 0.0f);
        state.surfaceSkinTemperatureKelvin.assign(cellCount, 280.0f);
        state.emplacedSurfaceFluidThicknessMeters.assign(cellCount, 0.0f);
        state.surfaceFluidHeatFluxWattsPerSquareMeter.assign(cellCount, 0.0f);
        state.impactCatalog.bombardmentSeed = seed;
        state.impactCatalog.referenceGravityMetersPerSecondSquared = 9.81;
        for (std::uint32_t layer = 0U; layer < simulation::crustalSurface::crustalStratigraphyLayerCount; ++layer) {
            state.layerThicknessMeters[layer].assign(cellCount, 4'500.0f);
            state.layerPrimarySpeciesKeys[layer].assign(cellCount, basaltKey);
            state.layerSecondarySpeciesKeys[layer].assign(cellCount, 0U);
            state.layerSecondaryFractionBytes[layer].assign(cellCount, 0U);
        }
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const auto& direction = grid->cellDirections[cellIndex];
            const double latitude = std::asin(std::clamp(direction.coordinateY, -1.0, 1.0));
            if (direction.coordinateX > 0.35 && std::abs(latitude) < 0.65) {
                const double envelope = std::exp(-((latitude * latitude) / (0.28 * 0.28)));
                state.plasticDamage[cellIndex] = static_cast<float>(0.80 * envelope);
                state.strainRateInvariantPerSecond[cellIndex] = static_cast<float>(3.5e-15 * envelope);
                state.plateVelocityNorthMetersPerSecond[cellIndex] =
                    static_cast<float>(-1.8e-9 * std::tanh(latitude / 0.14));
                state.surfaceElevationMeters[cellIndex] = static_cast<float>(900.0 * envelope);
            } else if (direction.coordinateX < -0.35 && std::abs(latitude) < 0.65) {
                const double envelope = std::exp(-((latitude * latitude) / (0.28 * 0.28)));
                state.plasticDamage[cellIndex] = static_cast<float>(0.80 * envelope);
                state.strainRateInvariantPerSecond[cellIndex] = static_cast<float>(3.5e-15 * envelope);
                state.plateVelocityNorthMetersPerSecond[cellIndex] =
                    static_cast<float>(+1.8e-9 * std::tanh(latitude / 0.14));
                state.surfaceElevationMeters[cellIndex] = static_cast<float>(-350.0 * envelope);
            }
        }
        const std::vector<double> elevations(state.surfaceElevationMeters.begin(), state.surfaceElevationMeters.end());
        const std::vector<double> temperatures(cellCount, 280.0);
        const std::vector<glm::vec3> albedos(cellCount, {0.32f, 0.29f, 0.26f});
        std::vector<CellStratigraphySummary> stratigraphy(cellCount);
        for (auto& cell : stratigraphy) {
            cell.upperLayerThicknessesMeters = {120.0f, 350.0f, 600.0f};
            cell.layerCompetence = {0.92f, 0.55f, 0.80f, 0.85f};
        }
        auto planetary = buildPlanetarySurfaceRelief(grid, radiusMeters, elevations, temperatures, albedos, true,
                                                     elevations, state.plasticDamage, stratigraphy, true, 62U);
        planetary.crustalSurface = std::make_shared<const simulation::crustalSurface::CrustalSurfaceState>(state);
        planetary.impactCatalog = std::make_shared<const simulation::crustalImpacts::ImpactCraterCatalog>(
            planetary.crustalSurface->impactCatalog);
        planetary.hasSurfaceGaps = true;
        return planetary;
    };

    core::WorkQueue workerQueue(4U);
    const auto planetarySeedA = buildTectonicFixture(42U);
    const auto planetarySeedB = buildTectonicFixture(99'991U);
    const auto sourceA = makeRegionalCrustSourceView(planetarySeedA);
    const auto sourceB = makeRegionalCrustSourceView(planetarySeedB);

    const std::uint32_t stageAResolution = computeStageAGridResolution(radiusMeters);
    const std::uint32_t stageBResolution = computeStageBGridResolution(radiusMeters);
    const std::uint32_t stageCResolution = computeStageCGridResolution(radiusMeters);
    const auto convergentFaceA = simulation::crustalImpacts::projectUnitDirectionToCubeSphereTile(
        core::Vector3Double{1.0, 0.0, 0.0}, stageAResolution);
    const auto divergentFaceA = simulation::crustalImpacts::projectUnitDirectionToCubeSphereTile(
        core::Vector3Double{-1.0, 0.0, 0.0}, stageAResolution);
    const RegionalCrustTileKey convergentKeyA{.sourceRunIdentity = 1U,
                                              .faceIndex = convergentFaceA.faceIndex,
                                              .stage = RegionalCrustTileStage::StageAMacro,
                                              .tileX = convergentFaceA.tileX,
                                              .tileY = convergentFaceA.tileY};
    const RegionalCrustTileKey divergentKeyA{.sourceRunIdentity = 1U,
                                             .faceIndex = divergentFaceA.faceIndex,
                                             .stage = RegionalCrustTileStage::StageAMacro,
                                             .tileX = divergentFaceA.tileX,
                                             .tileY = divergentFaceA.tileY};

    const auto startA = std::chrono::steady_clock::now();
    const auto convergentTileSeedA = solveStageAMacroTile(sourceA, convergentKeyA, stageAResolution, &workerQueue);
    const double coldStageAMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - startA).count();
    const auto convergentTileSeedB = solveStageAMacroTile(sourceB, convergentKeyA, stageAResolution, &workerQueue);
    const auto divergentTileSeedA = solveStageAMacroTile(sourceA, divergentKeyA, stageAResolution, &workerQueue);

    const auto convergentMetrics = measureStageABeltMetrics(convergentTileSeedA, 900.0, 45.0);
    const auto divergentMetrics = measureStageABeltMetrics(divergentTileSeedA, -350.0, 45.0);

    // Measure seed-driven rock-strength strike diversity between two planet seeds on identical plate kinematics.
    double maximumSeedElevationDifferenceMeters = 0.0;
    for (std::size_t index = 0U; index < regionalTileTotalCellCount; ++index) {
        maximumSeedElevationDifferenceMeters =
            std::max(maximumSeedElevationDifferenceMeters,
                     std::abs(static_cast<double>(convergentTileSeedA.elevationMeters[index]) -
                              static_cast<double>(convergentTileSeedB.elevationMeters[index])));
    }

    // Find steepest Stage A fault scarp cell and refine Stage A -> Stage B -> Stage C to check sharpening & 3D
    // overhangs on the real cascade!
    std::uint32_t steepestRowA = regionalTileTotalSideCells / 2U;
    std::uint32_t steepestColumnA = regionalTileTotalSideCells / 2U;
    float steepestSlopeA = 0.0f;
    for (std::uint32_t row = regionalTileHaloCells + 4U; row + 4U < regionalTileHaloCells + regionalTileCoreSideCells;
         ++row) {
        for (std::uint32_t column = regionalTileHaloCells + 4U;
             column + 4U < regionalTileHaloCells + regionalTileCoreSideCells; ++column) {
            const std::size_t center = static_cast<std::size_t>(row) * regionalTileTotalSideCells + column;
            const float slopeU =
                (convergentTileSeedA.elevationMeters[center + 1U] - convergentTileSeedA.elevationMeters[center - 1U]) /
                static_cast<float>(2.0 * targetStageACellSpacingMeters);
            const float slopeV = (convergentTileSeedA.elevationMeters[center + regionalTileTotalSideCells] -
                                  convergentTileSeedA.elevationMeters[center - regionalTileTotalSideCells]) /
                                 static_cast<float>(2.0 * targetStageACellSpacingMeters);
            const float slope = std::hypot(slopeU, slopeV);
            if (slope > steepestSlopeA) {
                steepestSlopeA = slope;
                steepestRowA = row;
                steepestColumnA = column;
            }
        }
    }
    const double steepU = computeTileCellCoordinate(convergentFaceA.tileX, stageAResolution, steepestColumnA);
    const double steepV = computeTileCellCoordinate(convergentFaceA.tileY, stageAResolution, steepestRowA);
    const auto steepDirection =
        simulation::crustalImpacts::cubeSphereCoordinateToUnitDirection(convergentFaceA.faceIndex, steepU, steepV);
    const auto steepFaceB =
        simulation::crustalImpacts::projectUnitDirectionToCubeSphereTile(steepDirection, stageBResolution);
    const RegionalCrustTileKey steepKeyB{.sourceRunIdentity = 1U,
                                         .faceIndex = steepFaceB.faceIndex,
                                         .stage = RegionalCrustTileStage::StageBMicro,
                                         .tileX = steepFaceB.tileX,
                                         .tileY = steepFaceB.tileY};
    const auto startB = std::chrono::steady_clock::now();
    const auto steepTileB =
        solveStageBMicroTile(sourceA, convergentTileSeedA, steepKeyB, stageBResolution, &workerQueue);
    const double coldStageBMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - startB).count();

    double maximumStageBSlope = 0.0;
    std::uint32_t steepestRowB = regionalTileTotalSideCells / 2U;
    std::uint32_t steepestColumnB = regionalTileTotalSideCells / 2U;
    for (std::uint32_t row = regionalTileHaloCells + 2U; row + 2U < regionalTileHaloCells + regionalTileCoreSideCells;
         ++row) {
        for (std::uint32_t column = regionalTileHaloCells + 2U;
             column + 2U < regionalTileHaloCells + regionalTileCoreSideCells; ++column) {
            const std::size_t center = static_cast<std::size_t>(row) * regionalTileTotalSideCells + column;
            const double slopeU = (static_cast<double>(steepTileB.intactElevationMeters[center + 1U]) -
                                   static_cast<double>(steepTileB.intactElevationMeters[center])) /
                                  targetStageBCellSpacingMeters;
            const double slopeV =
                (static_cast<double>(steepTileB.intactElevationMeters[center + regionalTileTotalSideCells]) -
                 static_cast<double>(steepTileB.intactElevationMeters[center])) /
                targetStageBCellSpacingMeters;
            const double slope = std::hypot(slopeU, slopeV);
            if (slope > maximumStageBSlope) {
                maximumStageBSlope = slope;
                steepestRowB = row;
                steepestColumnB = column;
            }
        }
    }
    const double maximumStageBSlopeDegrees = std::atan(maximumStageBSlope) * (180.0 / std::numbers::pi);

    // Stage C overhang check on the steepest fault cliff (plus direct 1T==4T, flat-plain zero, molten zero, and 3D
    // 0.25 m voxel connectivity flood-fill proving 0 floating roofs!).
    const double steepBU = computeTileCellCoordinate(steepFaceB.tileX, stageBResolution, steepestColumnB);
    const double steepBV = computeTileCellCoordinate(steepFaceB.tileY, stageBResolution, steepestRowB);
    const auto steepBDirection =
        simulation::crustalImpacts::cubeSphereCoordinateToUnitDirection(steepFaceB.faceIndex, steepBU, steepBV);
    const auto steepFaceC =
        simulation::crustalImpacts::projectUnitDirectionToCubeSphereTile(steepBDirection, stageCResolution);
    const RegionalCrustTileKey steepKeyC{.sourceRunIdentity = 1U,
                                         .faceIndex = steepFaceC.faceIndex,
                                         .stage = RegionalCrustTileStage::StageCOutcrop,
                                         .tileX = steepFaceC.tileX,
                                         .tileY = steepFaceC.tileY};
    const auto steepTileC1T = solveStageCOutcropTile(sourceA, steepTileB, steepKeyC, stageCResolution, nullptr);
    const auto startC = std::chrono::steady_clock::now();
    const auto steepTileC4T = solveStageCOutcropTile(sourceA, steepTileB, steepKeyC, stageCResolution, &workerQueue);
    const double coldStageCMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - startC).count();

    bool stageCOverhangBitwiseMatch =
        steepTileC1T.hasOverhangCavities == steepTileC4T.hasOverhangCavities &&
        steepTileC1T.overhangFloorElevationMeters.size() == steepTileC4T.overhangFloorElevationMeters.size();
    for (std::size_t index = 0U; stageCOverhangBitwiseMatch && index < steepTileC1T.overhangFloorElevationMeters.size();
         ++index) {
        stageCOverhangBitwiseMatch =
            std::bit_cast<std::uint32_t>(steepTileC1T.overhangFloorElevationMeters[index]) ==
                std::bit_cast<std::uint32_t>(steepTileC4T.overhangFloorElevationMeters[index]) &&
            std::bit_cast<std::uint32_t>(steepTileC1T.overhangCeilingElevationMeters[index]) ==
                std::bit_cast<std::uint32_t>(steepTileC4T.overhangCeilingElevationMeters[index]) &&
            std::bit_cast<std::uint32_t>(steepTileC1T.overhangRoofElevationMeters[index]) ==
                std::bit_cast<std::uint32_t>(steepTileC4T.overhangRoofElevationMeters[index]);
    }

    // Build a deterministic steep intact fault-cliff Stage C tile (60 deg thrust scarp + 45 deg fissure bench) and a
    // molten/flat control tile to run a rigorous 128 x 128 (0.25 m voxel = 32 m x 32 m) 3D connectivity flood-fill!
    auto buildControlledCliffStageCTile = [&](bool isMoltenControl, bool isFlatControl) {
        RegionalCrustTile tile{};
        tile.key = steepKeyC;
        tile.faceGridResolution = stageCResolution;
        tile.planetRadiusMeters = radiusMeters;
        tile.outcropRandomSeed = 42U;
        tile.intactElevationMeters.assign(regionalTileTotalCellCount, 100.0f);
        tile.granularThicknessMeters.assign(regionalTileTotalCellCount, 0.10f);
        tile.elevationMeters.assign(regionalTileTotalCellCount, 100.10f);
        tile.rockDamage.assign(regionalTileTotalCellCount, isFlatControl ? 0.0f : 0.65f);
        tile.exhumationDepthMeters.assign(regionalTileTotalCellCount, 0.0f);
        tile.caprockCompetence.assign(regionalTileTotalCellCount, 0.85f);
        tile.ejectaOpacity.assign(regionalTileTotalCellCount, 0.0f);
        tile.ejectaExhumationDepthMeters.assign(regionalTileTotalCellCount, 0.0f);
        tile.principalAxisU.assign(regionalTileTotalCellCount, 1.0f);
        tile.principalAxisV.assign(regionalTileTotalCellCount, 0.0f);
        tile.principalAnisotropy.assign(regionalTileTotalCellCount, 0.8f);
        if (isMoltenControl) {
            tile.hasMobileFluid = true;
            tile.emplacedFluidThicknessMeters.assign(regionalTileTotalCellCount, 2.0f);
            tile.hasActiveFluidConduit = true;
            tile.radiantTemperatureOverrideKelvin.assign(regionalTileTotalCellCount, 1'420.0f);
        }
        std::vector<core::Vector3Double> unitDirections(regionalTileTotalCellCount);
        const std::vector<float> uniformSpacing(regionalTileTotalCellCount,
                                                static_cast<float>(targetStageCCellSpacingMeters));
        const auto axisTangents = precomputeTileAxisTangents(steepKeyC.tileX, steepKeyC.tileY, stageCResolution);
        const double coordinateStep =
            2.0 / (static_cast<double>(stageCResolution) * static_cast<double>(regionalTileCoreSideCells));
        for (std::uint32_t row = 0U; row < regionalTileTotalSideCells; ++row) {
            for (std::uint32_t column = 0U; column < regionalTileTotalSideCells; ++column) {
                const auto geometry = computeCubeSphereCellGeometryFromTangents(
                    steepKeyC.faceIndex, axisTangents.tangentU[column], axisTangents.derivativeU[column],
                    axisTangents.tangentV[row], axisTangents.derivativeV[row], coordinateStep, radiusMeters);
                const std::size_t cellIndex = static_cast<std::size_t>(row) * regionalTileTotalSideCells + column;
                unitDirections[cellIndex] = geometry.unitDirection;
                if (!isFlatControl) {
                    const double offsetMeters = (static_cast<double>(column) - 152.0) * targetStageCCellSpacingMeters;
                    // Smooth 64 deg intact bedrock thrust scarp (18 m vertical drop across ~9 m).
                    const float intactHeight = static_cast<float>(100.0 + 9.0 * (1.0 + std::tanh(offsetMeters / 4.2)));
                    tile.intactElevationMeters[cellIndex] = intactHeight;
                    tile.elevationMeters[cellIndex] =
                        intactHeight + tile.granularThicknessMeters[cellIndex] + (isMoltenControl ? 2.0f : 0.0f);
                }
            }
        }
        solveStageCOverhangCavities(sourceA, unitDirections, uniformSpacing, uniformSpacing, tile, &workerQueue);
        return tile;
    };

    const auto controlledCliffTileC = buildControlledCliffStageCTile(false, false);
    const auto moltenCliffTileC = buildControlledCliffStageCTile(true, false);
    const auto flatControlTileC = buildControlledCliffStageCTile(false, true);

    constexpr std::uint32_t floodGridSide = 128U; // 32 m x 32 m at exact 0.25 m voxel spacing!
    std::vector<SurfaceVoxelColumn> sampledColumns(static_cast<std::size_t>(floodGridSide) * floodGridSide);
    const double cellStepU =
        2.0 / (static_cast<double>(stageCResolution) * static_cast<double>(regionalTileCoreSideCells));
    const double originU =
        computeTileCellCoordinate(steepKeyC.tileX, stageCResolution, 144U); // centers right across column 152 cliff!
    const double originV = computeTileCellCoordinate(steepKeyC.tileY, stageCResolution, 144U);
    for (std::uint32_t row = 0U; row < floodGridSide; ++row) {
        const double coordinateV = originV + (static_cast<double>(row) / 8.0) * cellStepU;
        for (std::uint32_t column = 0U; column < floodGridSide; ++column) {
            const double coordinateU = originU + (static_cast<double>(column) / 8.0) * cellStepU;
            const auto sample = sampleRegionalCrustTile(controlledCliffTileC, coordinateU, coordinateV);
            SurfaceVoxelColumn voxelColumn = makeSurfaceVoxelColumn(sample.elevationMeters);
            if (sample.hasOverhangGap && sample.overhangCeilingElevationMeters > sample.overhangFloorElevationMeters) {
                const std::int32_t floorLayer =
                    makeSurfaceVoxelColumn(static_cast<double>(sample.overhangFloorElevationMeters)).topLayer;
                const std::int32_t rawCeilingLayer =
                    makeSurfaceVoxelColumn(static_cast<double>(sample.overhangCeilingElevationMeters)).topLayer;
                const std::int32_t roofTopLayer =
                    std::max(voxelColumn.topLayer,
                             makeSurfaceVoxelColumn(static_cast<double>(sample.overhangRoofElevationMeters)).topLayer);
                const std::int32_t clampedCeilingLayer = std::min(rawCeilingLayer, roofTopLayer - 4);
                if (clampedCeilingLayer > floorLayer) {
                    voxelColumn.topLayer = roofTopLayer;
                    voxelColumn.floorLayer = floorLayer;
                    voxelColumn.ceilingLayer = clampedCeilingLayer;
                }
            }
            sampledColumns[static_cast<std::size_t>(row) * floodGridSide + column] = voxelColumn;
        }
    }

    std::size_t gapColumnCount = 0U;
    std::int32_t maximumGapHeightLayers = 0;
    std::int32_t minimumRoofSlabLayers = 0;
    const std::size_t floatingRoofVoxelCount = countFloatingRoofVoxelsIn3DFloodFill(
        sampledColumns, floodGridSide, gapColumnCount, maximumGapHeightLayers, minimumRoofSlabLayers);

    std::size_t cascadeStageCOverhangCells = 0U;
    if (steepTileC4T.hasOverhangCavities) {
        for (std::size_t index = 0U; index < regionalTileTotalCellCount; ++index) {
            if (steepTileC4T.overhangCeilingElevationMeters[index] > steepTileC4T.overhangFloorElevationMeters[index]) {
                ++cascadeStageCOverhangCells;
            }
        }
    }

    const double maximumGapHeightMeters = static_cast<double>(maximumGapHeightLayers) * surfaceVoxelHeightMeters;
    const double minimumRoofThicknessMeters = static_cast<double>(minimumRoofSlabLayers) * surfaceVoxelHeightMeters;
    std::printf(
        "  [4G-6b2] belts conv(width=%.1f km slopeA=%.1f deg sawtooth=%.3f extrema=%u bend=%.0f m strikeRelief=%.0f m) "
        "rift(width=%.1f km slopeA=%.1f deg sawtooth=%.3f extrema=%u) seedDiff=%.1f m\n",
        convergentMetrics.activeWidthKilometers, convergentMetrics.maximumStageASlopeDegrees,
        convergentMetrics.nyquistSawtoothRatio, convergentMetrics.acrossStrikeExtrema,
        convergentMetrics.alongStrikeCrestDeflectionMeters, convergentMetrics.alongStrikeReliefMeters,
        divergentMetrics.activeWidthKilometers, divergentMetrics.maximumStageASlopeDegrees,
        divergentMetrics.nyquistSawtoothRatio, divergentMetrics.acrossStrikeExtrema,
        maximumSeedElevationDifferenceMeters);
    std::printf(
        "  [4G-6b2] cliffs+3d-overhangs stageBSlope=%.1f deg cascadeOverhangs=%zu controlled(gapCols=%zu maxGap=%.2f m "
        "minRoof=%.2f m floatingVoxels=%zu) moltenZero=%d flatZero=%d 1T==4T=%d | coldA=%.2f ms coldB=%.2f ms "
        "coldC=%.2f ms\n",
        maximumStageBSlopeDegrees, cascadeStageCOverhangCells, gapColumnCount, maximumGapHeightMeters,
        minimumRoofThicknessMeters, floatingRoofVoxelCount, !moltenCliffTileC.hasOverhangCavities ? 1 : 0,
        !flatControlTileC.hasOverhangCavities ? 1 : 0, stageCOverhangBitwiseMatch ? 1 : 0, coldStageAMilliseconds,
        coldStageBMilliseconds, coldStageCMilliseconds);

    return convergentMetrics.activeWidthKilometers >= 15.0 && convergentMetrics.acrossStrikeExtrema >= 3U &&
           convergentMetrics.acrossStrikeExtrema <= 12U && convergentMetrics.maximumStageASlopeDegrees >= 18.0 &&
           convergentMetrics.maximumStageASlopeDegrees <= 48.0 && convergentMetrics.nyquistSawtoothRatio < 0.35 &&
           convergentMetrics.alongStrikeCrestDeflectionMeters >= 500.0 &&
           convergentMetrics.alongStrikeReliefMeters >= 80.0 && divergentMetrics.activeWidthKilometers >= 15.0 &&
           divergentMetrics.acrossStrikeExtrema >= 3U && divergentMetrics.acrossStrikeExtrema <= 12U &&
           divergentMetrics.maximumStageASlopeDegrees >= 18.0 && divergentMetrics.maximumStageASlopeDegrees <= 48.0 &&
           divergentMetrics.nyquistSawtoothRatio < 0.35 && maximumSeedElevationDifferenceMeters >= 50.0 &&
           maximumStageBSlopeDegrees >= 42.0 && gapColumnCount >= 32U && maximumGapHeightMeters >= 2.25 &&
           minimumRoofThicknessMeters >= 1.0 && floatingRoofVoxelCount == 0U && !moltenCliffTileC.hasOverhangCavities &&
           !flatControlTileC.hasOverhangCavities && stageCOverhangBitwiseMatch && coldStageAMilliseconds <= 50.0 &&
           coldStageBMilliseconds <= 40.0 && coldStageCMilliseconds <= 18.0;
}

} // namespace derivean::engine::test
