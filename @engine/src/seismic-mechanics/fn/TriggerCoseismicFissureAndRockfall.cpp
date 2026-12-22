// Cohesive coseismic fissure and Newmark rockfall trigger evaluator (266 lines): derives near-field PGA/PGV thresholds,
// cohesive rock-slope Newmark yield, and permanent fissure/rockfall carves from local elastic & melt state.
#include "seismic-mechanics/fn/TriggerCoseismicFissureAndRockfall.hpp"

#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "seismic-mechanics/constant/SeismicMechanicsConstants.hpp"
#include "seismic-mechanics/fn/ScanNewmarkCliffScarp.hpp"
#include "surface-bolides/fn/DepositedBolideVoxelGrid.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/common.hpp>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <limits>
#include <map>
#include <numbers>
#include <unordered_map>

namespace derivean::engine::seismicMechanics {

CoseismicRockfallSpawnResult triggerCoseismicNewmarkRockfall(
    std::uint64_t eventIdentifier, std::uint64_t planetSeed,
    const surfaceBolides::ExactBolideTimestamp& triggerTimestamp, const glm::dvec3& searchCenterDirectionUnit,
    double peakGroundAccelerationMetersPerSecondSquared, double planetRadiusMeters,
    double surfaceGravityMetersPerSecondSquared, double atmosphericPressureScale,
    const LocalCrustalElasticProperties& elasticProperties, const surfaceExplorer::SurfaceRelief& relief,
    double searchRadiusMeters) {
    CoseismicRockfallSpawnResult result{};
    // Liquid magma/ocean substrates (zero shear modulus) cannot support brittle cliff scarps or rockfalls.
    if (!(elasticProperties.shearModulusPascals > 0.0)) {
        return result;
    }
    const double safeGravity = std::clamp(surfaceGravityMetersPerSecondSquared, 0.1, 100.0);
    const double safeRadius = std::max(planetRadiusMeters, 10'000.0);
    const double accelerationRatio = peakGroundAccelerationMetersPerSecondSquared / safeGravity;
    if (!(accelerationRatio > 0.02)) {
        return result;
    }

    const glm::dvec3 centerUnit = glm::normalize(searchCenterDirectionUnit);
    const auto chartAnchor = surfaceBolides::resolvePlanetFixedVoxelGridAnchor(centerUnit, safeRadius);
    const glm::quat gridOrientation =
        surfaceBolides::computeVoxelGridWorldOrientation(chartAnchor.east, chartAnchor.up, chartAnchor.south);
    glm::dvec2 searchCenterChart{0.0, 0.0};
    if (!surfaceBolides::projectDirectionToPatchChartMeters(chartAnchor.east, chartAnchor.up, chartAnchor.south,
                                                            centerUnit, safeRadius, searchCenterChart)) {
        return result;
    }

    const double weakenedFriction = std::clamp(
        elasticProperties.internalFrictionCoefficient * (1.0 - 0.15 * elasticProperties.plasticDamage), 0.25, 0.95);
    const double effectiveOutcropCohesionPascals = std::max(elasticProperties.cohesionPascals, 0.0) *
                                                   newmarkOutcropCliffCohesionScale *
                                                   (1.0 - 0.85 * std::clamp(elasticProperties.plasticDamage, 0.0, 1.0));
    const UnstableCliffScarpCandidate scarp = scanNearestUnstableNewmarkScarp(
        chartAnchor, searchCenterChart, searchRadiusMeters, accelerationRatio, weakenedFriction,
        effectiveOutcropCohesionPascals, elasticProperties.densityKilogramsPerCubicMeter, safeGravity, safeRadius,
        relief);
    if (!scarp.found) {
        return result;
    }

    std::uint32_t triangleHint = surfaceExplorer::invalidDelaunayTriangleHint;
    const auto sampleRelief = [&](glm::dvec2 chartMeters, glm::vec3& albedoOut,
                                  float& temperatureKelvinOut) noexcept -> double {
        const glm::dvec3 direction = surfaceBolides::computeChartPointUnitDirection(
            chartAnchor.east, chartAnchor.up, chartAnchor.south, chartMeters, safeRadius);
        const auto sample = surfaceExplorer::sampleSurfaceReliefWithHint(relief, direction, triangleHint);
        albedoOut = sample.matteAlbedoRgb;
        temperatureKelvinOut = sample.surfaceTemperatureKelvin;
        return surfaceExplorer::surfaceVoxelColumnElevationMeters(sample.column);
    };

    const glm::dvec2 alongLipUnit{-scarp.downslopeUnit.y, scarp.downslopeUnit.x};
    PersistentRockfallCarveEdit carve{
        .eventIdentifier = eventIdentifier,
        .planetRadiusMeters = safeRadius,
        .chartUpUnit = chartAnchor.up,
        .chartEastUnit = chartAnchor.east,
        .chartSouthUnit = chartAnchor.south,
        .minimumCellX = std::numeric_limits<std::int32_t>::max(),
        .maximumCellX = std::numeric_limits<std::int32_t>::lowest(),
        .minimumCellY = std::numeric_limits<std::int32_t>::max(),
        .maximumCellY = std::numeric_limits<std::int32_t>::lowest(),
    };

    std::map<std::uint64_t, double> carvedCellHeights;
    std::unordered_map<std::uint64_t, double> scheduledTalusAdded;
    std::uint64_t hashState =
        simulation::crustalImpacts::advanceDeterministicImpactHash(planetSeed ^ eventIdentifier ^ 0x40C6FA11ULL);
    const std::size_t boulderCount =
        std::clamp<std::size_t>(16U + static_cast<std::size_t>(scarp.excessAccelerationRatio * 20.0), 16U, 36U);
    const double cellAreaSquareMeters =
        surfaceBolides::depositedVoxelCellSizeMeters * surfaceBolides::depositedVoxelCellSizeMeters;
    const glm::dvec3 gravityVector = -safeGravity * chartAnchor.up;

    const auto readTargetCellHeight = [&](std::int32_t cellX, std::int32_t cellY) noexcept -> double {
        const glm::dvec2 centerMeters = surfaceBolides::computeDepositedVoxelFootprintCenterMeters(cellX, cellY, 1U);
        glm::vec3 unusedAlbedo{};
        float unusedTemperatureKelvin = 0.0f;
        const double baseHeight = sampleRelief(centerMeters, unusedAlbedo, unusedTemperatureKelvin);
        const std::uint64_t key = surfaceBolides::packDepositedVoxelCoordinateKey(cellX, cellY);
        const auto added = scheduledTalusAdded.find(key);
        const auto carved = carvedCellHeights.find(key);
        return baseHeight + (added != scheduledTalusAdded.end() ? added->second : 0.0) -
               (carved != carvedCellHeights.end() ? carved->second : 0.0);
    };

    constexpr std::array<glm::ivec2, 4U> orthogonalOffsets{{{1, 0}, {-1, 0}, {0, 1}, {0, -1}}};
    for (std::size_t boulderIndex = 0U; boulderIndex < boulderCount; ++boulderIndex) {
        hashState = simulation::crustalImpacts::advanceDeterministicImpactHash(hashState);
        const double alongOffsetMeters =
            (simulation::crustalImpacts::hashToUnitOpenClosedDouble(hashState) - 0.5) * 6.0;
        hashState = simulation::crustalImpacts::advanceDeterministicImpactHash(hashState);
        const double backOffsetMeters = -0.5 - 1.5 * simulation::crustalImpacts::hashToUnitOpenClosedDouble(hashState);
        const glm::dvec2 detachChart =
            scarp.lipChartMeters + alongLipUnit * alongOffsetMeters + scarp.downslopeUnit * backOffsetMeters;
        const std::int32_t detachCellX =
            static_cast<std::int32_t>(std::floor(detachChart.x * surfaceBolides::depositedVoxelCellsPerMeter));
        const std::int32_t detachCellY =
            static_cast<std::int32_t>(std::floor(detachChart.y * surfaceBolides::depositedVoxelCellsPerMeter));

        hashState = simulation::crustalImpacts::advanceDeterministicImpactHash(hashState);
        const bool largeBoulder = simulation::crustalImpacts::hashToUnitOpenClosedDouble(hashState) > 0.65;
        const std::uint8_t spanCells = largeBoulder ? 2U : 1U;
        const float voxelEdgeMeters = largeBoulder ? 0.50f : 0.25f;
        const double boulderVolume = static_cast<double>(voxelEdgeMeters) * static_cast<double>(voxelEdgeMeters) *
                                     static_cast<double>(voxelEdgeMeters);

        for (int offsetY = 0; offsetY < static_cast<int>(spanCells); ++offsetY) {
            for (int offsetX = 0; offsetX < static_cast<int>(spanCells); ++offsetX) {
                const std::int32_t cellX = detachCellX + offsetX;
                const std::int32_t cellY = detachCellY + offsetY;
                carvedCellHeights[surfaceBolides::packDepositedVoxelCoordinateKey(cellX, cellY)] +=
                    static_cast<double>(voxelEdgeMeters);
                carve.minimumCellX = std::min(carve.minimumCellX, cellX);
                carve.maximumCellX = std::max(carve.maximumCellX, cellX);
                carve.minimumCellY = std::min(carve.minimumCellY, cellY);
                carve.maximumCellY = std::max(carve.maximumCellY, cellY);
            }
        }
        result.totalCarvedVolumeCubicMeters += boulderVolume;

        hashState = simulation::crustalImpacts::advanceDeterministicImpactHash(hashState);
        const double runoutMeters = 4.5 + 10.5 * simulation::crustalImpacts::hashToUnitOpenClosedDouble(hashState);
        hashState = simulation::crustalImpacts::advanceDeterministicImpactHash(hashState);
        const double lateralSpread = (simulation::crustalImpacts::hashToUnitOpenClosedDouble(hashState) - 0.5) * 4.5;
        const glm::dvec2 landingGuess = scarp.lipChartMeters + scarp.downslopeUnit * runoutMeters +
                                        alongLipUnit * (alongOffsetMeters + lateralSpread);
        std::int32_t targetCellX =
            static_cast<std::int32_t>(std::floor(landingGuess.x * surfaceBolides::depositedVoxelCellsPerMeter));
        std::int32_t targetCellY =
            static_cast<std::int32_t>(std::floor(landingGuess.y * surfaceBolides::depositedVoxelCellsPerMeter));

        for (int reposeStep = 0; reposeStep < 6; ++reposeStep) {
            const double centerHeight = readTargetCellHeight(targetCellX, targetCellY);
            double lowestNeighbor = centerHeight;
            glm::ivec2 bestNeighbor{targetCellX, targetCellY};
            for (const glm::ivec2 offset : orthogonalOffsets) {
                const glm::ivec2 neighbor{targetCellX + offset.x * static_cast<int>(spanCells),
                                          targetCellY + offset.y * static_cast<int>(spanCells)};
                const double neighborHeight = readTargetCellHeight(neighbor.x, neighbor.y);
                if (neighborHeight < lowestNeighbor - 1.0e-6) {
                    lowestNeighbor = neighborHeight;
                    bestNeighbor = neighbor;
                }
            }
            if ((centerHeight + static_cast<double>(voxelEdgeMeters) - lowestNeighbor) >
                    0.72 * static_cast<double>(spanCells) * surfaceBolides::depositedVoxelCellSizeMeters &&
                bestNeighbor != glm::ivec2{targetCellX, targetCellY}) {
                targetCellX = bestNeighbor.x;
                targetCellY = bestNeighbor.y;
            } else {
                break;
            }
        }

        const glm::dvec2 targetCenter =
            surfaceBolides::computeDepositedVoxelFootprintCenterMeters(targetCellX, targetCellY, spanCells);
        const glm::dvec3 targetUnit = surfaceBolides::computeChartPointUnitDirection(
            chartAnchor.east, chartAnchor.up, chartAnchor.south, targetCenter, safeRadius);
        const bool landsOnMobileLiquid = isSurfaceDirectionMobileLiquid(relief, targetUnit, triangleHint);

        std::array<float, 16U> targetDeltas{};
        double footprintTopHeight = -1.0e9;
        for (int offsetY = 0; offsetY < static_cast<int>(spanCells); ++offsetY) {
            for (int offsetX = 0; offsetX < static_cast<int>(spanCells); ++offsetX) {
                const std::int32_t cellX = targetCellX + offsetX;
                const std::int32_t cellY = targetCellY + offsetY;
                footprintTopHeight = std::max(footprintTopHeight, readTargetCellHeight(cellX, cellY));
                targetDeltas[static_cast<std::size_t>(offsetY * static_cast<int>(spanCells) + offsetX)] =
                    voxelEdgeMeters;
                if (!landsOnMobileLiquid) {
                    scheduledTalusAdded[surfaceBolides::packDepositedVoxelCoordinateKey(cellX, cellY)] +=
                        static_cast<double>(voxelEdgeMeters);
                }
            }
        }
        result.totalDetachedBoulderVolumeCubicMeters +=
            static_cast<double>(spanCells * spanCells) * cellAreaSquareMeters * static_cast<double>(voxelEdgeMeters);

        const glm::dvec2 launchCenter =
            surfaceBolides::computeDepositedVoxelFootprintCenterMeters(detachCellX, detachCellY, spanCells);
        const glm::dvec3 launchUnit = surfaceBolides::computeChartPointUnitDirection(
            chartAnchor.east, chartAnchor.up, chartAnchor.south, launchCenter, safeRadius);
        glm::vec3 boulderAlbedo = scarp.matteAlbedoRgb;
        float boulderTemperatureKelvin = scarp.surfaceTemperatureKelvin;
        const double launchElevation = sampleRelief(launchCenter, boulderAlbedo, boulderTemperatureKelvin);
        const glm::dvec3 launchWorld =
            launchUnit * (safeRadius + launchElevation + 0.5 * static_cast<double>(voxelEdgeMeters));

        const glm::dvec3 targetWorld =
            targetUnit * (safeRadius + footprintTopHeight + 0.5 * static_cast<double>(voxelEdgeMeters));

        const glm::dvec3 displacement = targetWorld - launchWorld;
        const double verticalDrop = std::max(0.5, -glm::dot(displacement, chartAnchor.up));
        const double flightSeconds =
            std::clamp(std::sqrt((2.0 * verticalDrop) / safeGravity) + 0.35 + 0.04 * static_cast<double>(boulderIndex),
                       newmarkRockfallMinimumFlightDurationSeconds, newmarkRockfallMaximumFlightDurationSeconds);
        const glm::dvec3 exactLaunchVelocity = displacement / flightSeconds - 0.5 * gravityVector * flightSeconds;

        result.detachedBoulders.push_back(surfaceBolides::ActiveBallisticEjectaVoxel{
            .launchTimestamp = triggerTimestamp,
            .launchWorldPositionMeters = launchWorld,
            .launchVelocityWorldMetersPerSecond = exactLaunchVelocity,
            .gravityAccelerationWorldMetersPerSecondSquared = gravityVector,
            .targetWorldPositionMeters = targetWorld,
            .worldPositionMeters = launchWorld,
            .worldVelocityMetersPerSecond = exactLaunchVelocity,
            .chartUpUnit = chartAnchor.up,
            .chartEastUnit = chartAnchor.east,
            .chartSouthUnit = chartAnchor.south,
            .voxelGridOrientation = gridOrientation,
            .voxelEdgeMeters = voxelEdgeMeters,
            .densityKilogramsPerCubicMeter = static_cast<float>(elasticProperties.densityKilogramsPerCubicMeter),
            .specificHeatJoulesPerKilogramKelvin = 1100.0f,
            .radiativeEmissivity = 0.90f,
            .initialTemperatureKelvin = boulderTemperatureKelvin,
            .temperatureKelvin = boulderTemperatureKelvin,
            .ambientTemperatureKelvin = boulderTemperatureKelvin,
            .matteAlbedoRgb = glm::clamp(boulderAlbedo * 0.92f, glm::vec3{0.05f}, glm::vec3{0.35f}),
            .flightDurationSeconds = flightSeconds,
            .maximumLifetimeSeconds = flightSeconds,
            .targetBaseCellX = targetCellX,
            .targetBaseCellY = targetCellY,
            .targetSpanCells = spanCells,
            .targetCellAddedHeightMeters = targetDeltas,
            .physicalVolumeCubicMeters = boulderVolume,
            .materialSeed = static_cast<std::uint32_t>(hashState & 0xFFFFFFFFULL),
            .pendingLiquidAbsorption = landsOnMobileLiquid,
        });
    }

    finalizeRockfallCarveAndDustPlume(carve, result.dustPlume, carvedCellHeights, chartAnchor, scarp, eventIdentifier,
                                      safeRadius, safeGravity, atmosphericPressureScale,
                                      result.totalCarvedVolumeCubicMeters);
    result.carveEdit = std::move(carve);
    result.triggerCliffSlopeDegrees = scarp.slopeDegrees;
    result.triggered = true;
    return result;
}

} // namespace derivean::engine::seismicMechanics
