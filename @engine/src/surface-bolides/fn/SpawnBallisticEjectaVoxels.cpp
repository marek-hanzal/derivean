#include "surface-bolides/fn/BuildDynamicBolideVoxels.hpp"

#include "ballistic-voxels/fn/FitBallisticTalusTrajectory.hpp"
#include "surface-bolides/constant/SurfaceBolideConstants.hpp"
#include "surface-bolides/fn/DepositedBolideVoxelGrid.hpp"
#include "surface-bolides/fn/InternalBallisticEjectaSpawning.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <unordered_map>

namespace derivean::engine::surfaceBolides {

BallisticEjectaSpawnResult spawnBallisticEjectaVoxels(
    std::uint64_t planetSeed, const UpcomingBolideForecast& forecast, const ExactBolideTimestamp& launchTimestamp,
    const glm::dvec3& impactGroundWorldPositionMeters, double planetRadiusMeters,
    double surfaceGravityMetersPerSecondSquared, double ambientSurfaceTemperatureKelvin,
    const glm::vec3& targetMatteAlbedoRgb, const simulation::crustalImpacts::BolideSpeciesCatalog& speciesCatalog,
    const surfaceExplorer::SurfaceRelief& relief, std::vector<ActiveBallisticEjectaVoxel>& ejectaVoxelsInOut,
    const regionalCrustCascade::RegionalCascadeSamplingOptions* reliefSamplingOptions,
    std::vector<ActiveBallisticEjectaVoxel>* prunedEjectaOut) {
    const double safeRadiusMeters = std::max(planetRadiusMeters, 10'000.0);
    const double safeGravity = std::clamp(surfaceGravityMetersPerSecondSquared, 0.1, 100.0);
    const double rimRadiusMeters = std::max(static_cast<double>(forecast.predictedCrater.rimRadiusMeters), 4.0);
    const std::size_t desiredCount = std::clamp<std::size_t>(
        minimumBallisticEjectaSpawnCount +
            static_cast<std::size_t>(std::lround(ballisticEjectaCountPerProjectileDiameterMeter *
                                                 std::max(forecast.projectileDiameterMeters, 0.0))),
        minimumBallisticEjectaSpawnCount, maximumSingleImpactBallisticEjectaSpawnCount);
    const std::size_t prunedExistingCount =
        detail::pruneExcessActiveBallisticEjecta(ejectaVoxelsInOut, desiredCount, prunedEjectaOut);
    const std::size_t firstSpawnedIndex = ejectaVoxelsInOut.size();

    const core::Vector3Double normalCore = core::normalizeVector(forecast.impactDirectionUnit);
    const glm::dvec3 normalUnit{normalCore.coordinateX, normalCore.coordinateY, normalCore.coordinateZ};
    const auto chartAnchor = resolvePlanetFixedVoxelGridAnchor(normalUnit, safeRadiusMeters);
    const glm::quat gridWorldOrientation =
        computeVoxelGridWorldOrientation(chartAnchor.east, chartAnchor.up, chartAnchor.south);
    const glm::dvec3 gravityAcceleration = -safeGravity * chartAnchor.up;
    const double safeAmbientKelvin = std::max(ambientSurfaceTemperatureKelvin, 120.0);

    std::vector<detail::EjectaLaunchCandidate> candidates =
        detail::generateObliqueEjectaLaunchCandidates(detail::ObliqueEjectaCurtainInputs{
            .planetSeed = planetSeed,
            .desiredCount = desiredCount,
            .forecast = forecast,
            .impactGroundWorldPositionMeters = impactGroundWorldPositionMeters,
            .chartAnchor = chartAnchor,
            .safeRadiusMeters = safeRadiusMeters,
            .safeGravityMetersPerSecondSquared = safeGravity,
            .rimRadiusMeters = rimRadiusMeters,
            .safeAmbientKelvin = safeAmbientKelvin,
            .targetMatteAlbedoRgb = targetMatteAlbedoRgb,
            .speciesCatalog = speciesCatalog,
        });

    std::ranges::sort(
        candidates, [](const detail::EjectaLaunchCandidate& left, const detail::EjectaLaunchCandidate& right) noexcept {
            const double leftArrivalSeconds = left.launchDelaySeconds + left.approximateFlightSeconds;
            const double rightArrivalSeconds = right.launchDelaySeconds + right.approximateFlightSeconds;
            if (leftArrivalSeconds != rightArrivalSeconds) {
                return leftArrivalSeconds < rightArrivalSeconds;
            }
            return left.originalIndex < right.originalIndex;
        });

    std::unordered_map<std::uint64_t, detail::ScheduledDepositedCellHeight> scheduledCellHeights;
    scheduledCellHeights.reserve(candidates.size() * 6U);
    detail::accumulateExistingScheduledFootprints(ejectaVoxelsInOut, chartAnchor, scheduledCellHeights);

    std::uint32_t terrainHint = surfaceExplorer::invalidDelaunayTriangleHint;
    const auto readScheduledCellTopHeightMeters = [&](std::int32_t cellX, std::int32_t cellY) -> double {
        const std::uint64_t cellKey = packDepositedVoxelCoordinateKey(cellX, cellY);
        auto& entry = scheduledCellHeights[cellKey];
        if (!entry.hasBaseHeight) {
            const glm::dvec2 cellCenterMeters = computeDepositedVoxelFootprintCenterMeters(cellX, cellY, 1U);
            const glm::dvec3 cellDirection = computeChartPointUnitDirection(
                chartAnchor.east, chartAnchor.up, chartAnchor.south, cellCenterMeters, safeRadiusMeters);
            const auto sample = surfaceExplorer::sampleSurfaceReliefWithHint(relief, cellDirection, terrainHint,
                                                                             nullptr, reliefSamplingOptions);
            entry.baseHeightMeters = surfaceExplorer::surfaceVoxelColumnElevationMeters(sample.column);
            entry.hasBaseHeight = true;
        }
        return entry.baseHeightMeters + entry.addedHeightMeters;
    };

    const auto evaluateFootprintHeightBounds = [&](std::int32_t baseCellX, std::int32_t baseCellY, int spanCells,
                                                   double& minimumHeightOut, double& maximumHeightOut) {
        minimumHeightOut = 1.0e9;
        maximumHeightOut = -1.0e9;
        for (int offsetY = 0; offsetY < spanCells; ++offsetY) {
            for (int offsetX = 0; offsetX < spanCells; ++offsetX) {
                const double cellHeight = readScheduledCellTopHeightMeters(baseCellX + offsetX, baseCellY + offsetY);
                minimumHeightOut = std::min(minimumHeightOut, cellHeight);
                maximumHeightOut = std::max(maximumHeightOut, cellHeight);
            }
        }
    };

    const auto stepDownBoulderSpanForFootprintRelief = [&](std::int32_t baseCellX, std::int32_t baseCellY,
                                                           int& spanCellsInOut, float& voxelEdgeMetersInOut,
                                                           double& minimumHeightOut, double& maximumHeightOut) {
        evaluateFootprintHeightBounds(baseCellX, baseCellY, spanCellsInOut, minimumHeightOut, maximumHeightOut);
        while (spanCellsInOut > 1 &&
               (maximumHeightOut - minimumHeightOut) > 1.5 * static_cast<double>(voxelEdgeMetersInOut) + 1.0e-6) {
            --spanCellsInOut;
            voxelEdgeMetersInOut =
                static_cast<float>(static_cast<double>(spanCellsInOut) * depositedVoxelCellSizeMeters);
            evaluateFootprintHeightBounds(baseCellX, baseCellY, spanCellsInOut, minimumHeightOut, maximumHeightOut);
        }
    };

    ejectaVoxelsInOut.reserve(ejectaVoxelsInOut.size() + candidates.size());
    for (const auto& candidate : candidates) {
        std::int32_t baseCellX = candidate.initialBaseCellX;
        std::int32_t baseCellY = candidate.initialBaseCellY;
        float voxelEdgeMeters = candidate.voxelEdgeMeters;
        int spanCells = std::clamp<int>(
            static_cast<int>(std::lround(static_cast<double>(voxelEdgeMeters) * depositedVoxelCellsPerMeter)), 1, 4);

        double minimumFootprintHeight = 0.0;
        double maximumFootprintHeight = 0.0;
        stepDownBoulderSpanForFootprintRelief(baseCellX, baseCellY, spanCells, voxelEdgeMeters, minimumFootprintHeight,
                                              maximumFootprintHeight);

        const ballisticVoxels::GranularReposeTargetCell reposeTarget = ballisticVoxels::rollGranularReposeTargetCell(
            baseCellX, baseCellY,
            ballisticVoxels::GranularReposeRollConfiguration{
                .maximumSteps = maximumEjectaGranularReposeSteps,
                .spanCells = spanCells,
                .voxelEdgeMeters = voxelEdgeMeters,
                .reposeAllowanceMeters = localBolideVoxelMinimumEdgeMeters,
                .directionStartOffset = candidate.originalIndex,
                .rotateDirectionStartPerStep = true,
                .stepEpsilonMeters = 1.0e-6,
            },
            [&](std::int32_t queryCellX, std::int32_t queryCellY) -> double {
                double ignoredMinimumHeight = 0.0;
                double maximumHeight = 0.0;
                evaluateFootprintHeightBounds(queryCellX, queryCellY, spanCells, ignoredMinimumHeight, maximumHeight);
                return maximumHeight;
            });
        baseCellX = reposeTarget.baseCellX;
        baseCellY = reposeTarget.baseCellY;

        stepDownBoulderSpanForFootprintRelief(baseCellX, baseCellY, spanCells, voxelEdgeMeters, minimumFootprintHeight,
                                              maximumFootprintHeight);

        const double targetBaseElevationMeters = maximumFootprintHeight;
        const double targetTopElevationMeters = targetBaseElevationMeters + static_cast<double>(voxelEdgeMeters);
        const double cellAreaSquareMeters = depositedVoxelCellSizeMeters * depositedVoxelCellSizeMeters;
        double physicalVolumeCubicMeters = 0.0;
        std::array<float, 16U> targetCellDeltas{};
        for (int offsetY = 0; offsetY < spanCells; ++offsetY) {
            for (int offsetX = 0; offsetX < spanCells; ++offsetX) {
                const std::int32_t cellX = baseCellX + offsetX;
                const std::int32_t cellY = baseCellY + offsetY;
                const double existingTop = readScheduledCellTopHeightMeters(cellX, cellY);
                const double quantizedDelta =
                    std::max(localBolideVoxelMinimumEdgeMeters,
                             std::round((targetTopElevationMeters - existingTop) * depositedVoxelCellsPerMeter) *
                                 depositedVoxelCellSizeMeters);
                const float storedDeltaMeters = static_cast<float>(quantizedDelta);
                targetCellDeltas[static_cast<std::size_t>(offsetY) * static_cast<std::size_t>(spanCells) +
                                 static_cast<std::size_t>(offsetX)] = storedDeltaMeters;
                physicalVolumeCubicMeters += static_cast<double>(storedDeltaMeters) * cellAreaSquareMeters;
                scheduledCellHeights[packDepositedVoxelCoordinateKey(cellX, cellY)].addedHeightMeters += quantizedDelta;
            }
        }

        const glm::dvec2 targetChartCenter =
            computeDepositedVoxelFootprintCenterMeters(baseCellX, baseCellY, static_cast<std::uint8_t>(spanCells));
        const glm::dvec3 targetUnitDirection = computeChartPointUnitDirection(
            chartAnchor.east, chartAnchor.up, chartAnchor.south, targetChartCenter, safeRadiusMeters);
        const glm::dvec3 targetWorldPositionMeters =
            targetUnitDirection *
            (safeRadiusMeters + targetBaseElevationMeters + 0.5 * static_cast<double>(voxelEdgeMeters));

        const ballisticVoxels::BallisticTalusTrajectoryFit trajectory =
            ballisticVoxels::fitUpwardBallisticTalusTrajectory(
                candidate.launchWorldPositionMeters, targetWorldPositionMeters, chartAnchor.up, gravityAcceleration,
                safeGravity, candidate.rawVerticalSpeedMetersPerSecond, minimumBallisticEjectaFlightDurationSeconds,
                maximumBallisticEjectaFlightDurationSeconds);

        ejectaVoxelsInOut.push_back(
            ballisticVoxels::buildScheduledBallisticTalusVoxel(ballisticVoxels::ScheduledBallisticTalusVoxelInputs{
                .launchTimestamp = advanceBolideTimestamp(launchTimestamp, candidate.launchDelaySeconds),
                .sourceImpactTimestamp = forecast.impactTimestamp,
                .launchWorldPositionMeters = candidate.launchWorldPositionMeters,
                .targetWorldPositionMeters = targetWorldPositionMeters,
                .gravityAccelerationWorldMetersPerSecondSquared = gravityAcceleration,
                .trajectory = trajectory,
                .chartUpUnit = chartAnchor.up,
                .chartEastUnit = chartAnchor.east,
                .chartSouthUnit = chartAnchor.south,
                .voxelGridOrientation = gridWorldOrientation,
                .voxelEdgeMeters = voxelEdgeMeters,
                .densityKilogramsPerCubicMeter = candidate.material.densityKilogramsPerCubicMeter,
                .specificHeatJoulesPerKilogramKelvin = candidate.material.specificHeatJoulesPerKilogramKelvin,
                .radiativeEmissivity = candidate.material.radiativeEmissivity,
                .initialTemperatureKelvin = candidate.material.initialTemperatureKelvin,
                .ambientTemperatureKelvin = static_cast<float>(safeAmbientKelvin),
                .matteAlbedoRgb = candidate.material.matteAlbedoRgb,
                .launchDelaySeconds = candidate.launchDelaySeconds,
                .targetBaseCellX = baseCellX,
                .targetBaseCellY = baseCellY,
                .targetSpanCells = static_cast<std::uint8_t>(spanCells),
                .targetCellAddedHeightMeters = targetCellDeltas,
                .physicalVolumeCubicMeters = physicalVolumeCubicMeters,
                .materialSeed = candidate.materialSeed,
                .secondaryMatteAlbedoRgb = candidate.material.secondaryMatteAlbedoRgb,
                .secondaryInitialTemperatureKelvin = candidate.material.secondaryInitialTemperatureKelvin,
                .isMacroStreamEvent = forecast.isMacroStreamEvent,
            }));
    }
    return BallisticEjectaSpawnResult{
        .firstSpawnedIndex = firstSpawnedIndex,
        .spawnedCount = ejectaVoxelsInOut.size() - firstSpawnedIndex,
        .prunedExistingCount = prunedExistingCount,
    };
}

} // namespace derivean::engine::surfaceBolides
