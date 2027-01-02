#include "column-aeolian/fn/EvolveColumnAeolian.hpp"

#include "column-aeolian/constant/ColumnAeolianConstants.hpp"
#include "column-aeolian/fn/ColumnAeolianTransportSteps.hpp"
#include "column-aeolian/fn/EvaluateAeolianCraterExposure.hpp"
#include "column-aeolian/fn/EvaluateAeolianSubaerialExposure.hpp"
#include "column-aeolian/fn/EvaluateAeolianTransportPhysics.hpp"
#include "column-hydrosphere/fn/SpatialSurfaceWaterBalance.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/ColumnMechanicalEnergy.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/RefreshActiveColumnBedrockElevation.hpp"
#include "scratch-memory/service/ThreadLocalScratchRegistry.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace derivean::simulation::columnAeolian {

std::expected<ColumnAeolianStepSummary, std::string> evolveColumnAeolian(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& interval, std::stop_token cancellation,
    core::WorkQueue* workQueue, const columnHydrosphere::HydrosphereErosionClimateContext* climateContext,
    std::vector<float>* cellStepAeolianCraterExposureOut,
    const planetColumns::BedrockElevationRefreshHook* bedrockRefreshHook) {
    ColumnAeolianStepSummary summary{};
    if (cellStepAeolianCraterExposureOut != nullptr) {
        cellStepAeolianCraterExposureOut->clear();
    }
    if (!columns.grid || columns.columnCount() == 0U) {
        return std::unexpected("Column aeolian evolution requires initialized PlanetColumns");
    }
    const double durationSeconds = interval.durationSeconds.toDouble();
    if (!std::isfinite(durationSeconds) || !(durationSeconds > 0.0)) {
        return std::unexpected("Column aeolian evolution requires a positive step duration");
    }
    if (cancellation.stop_requested()) {
        return std::unexpected("Column aeolian evolution cancelled");
    }
    if (!columns.parameters.enableAtmosphere || !(columns.atmosphere.surfacePressurePascals > 0.0)) {
        return summary;
    }

    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();
    const double meanSurfaceTemperature =
        planetColumns::computeSolidAngleWeightedMean(grid.cellSolidAnglesSteradians, columns.surfaceTemperatureKelvin,
                                                     referenceEarthSurfaceTemperatureKelvin, workQueue);
    const double midpointSeconds = interval.beginSeconds.toDouble() + 0.5 * durationSeconds;
    const PlanetaryAeolianRegime regime =
        evaluatePlanetaryAeolianRegime(columns, midpointSeconds, meanSurfaceTemperature);

    summary.surfaceAirDensityKilogramsPerCubicMeter = regime.surfaceAirDensityKilogramsPerCubicMeter;
    summary.optimalGrainDiameterMeters = regime.optimalGrainDiameterMeters;
    summary.saltationThresholdFrictionVelocityMetersPerSecond = regime.thresholdFrictionVelocityMetersPerSecond;
    summary.characteristicWindFrictionVelocityMetersPerSecond =
        regime.characteristicWindFrictionVelocityMetersPerSecond;
    summary.saltationMassFluxKilogramsPerMeterSecond = regime.saltationMassFluxKilogramsPerMeterSecond;
    summary.macroTopographicDiffusivitySquareMetersPerSecond = regime.macroTopographicDiffusivitySquareMetersPerSecond;
    summary.craterAbrasionDiffusivitySquareMetersPerSecond = regime.craterAbrasionDiffusivitySquareMetersPerSecond;
    if (!(regime.craterAbrasionDiffusivitySquareMetersPerSecond > 0.0) &&
        !(regime.macroTopographicDiffusivitySquareMetersPerSecond > 0.0)) {
        return summary;
    }

    const bool useAuthoritativeSpatialWater =
        columnHydrosphere::sumSpatialSurfaceWaterMassKilograms(columns, workQueue) > 0.0;
    double seaLevelElevationMeters = useAuthoritativeSpatialWater
                                         ? -std::numeric_limits<double>::infinity()
                                         : computeHydrostaticSeaLevelElevationMeters(columns, workQueue);
    const bool hasUnroutedCondensedSurfaceWater =
        !useAuthoritativeSpatialWater && std::isfinite(columns.atmosphere.condensedSurfaceWaterMassKilograms) &&
        columns.atmosphere.condensedSurfaceWaterMassKilograms > 0.0;
    const double localSubaerialMacroDiffusivity = regime.macroTopographicDiffusivitySquareMetersPerSecond;

    const std::size_t cellChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t edgeChunkSize = planetColumns::chooseDeterministicEdgeChunkSize(edgeCount);
    const std::size_t cellChunkCount = planetColumns::computeDeterministicChunkCount(cellCount, cellChunkSize);
    const std::size_t edgeChunkCount = planetColumns::computeDeterministicChunkCount(edgeCount, edgeChunkSize);

    thread_local scratchMemory::ManagedThreadLocalScratch<ColumnAeolianWorkspace> threadLocalWorkspaceScratch{};
    ColumnAeolianWorkspace& workspace = threadLocalWorkspaceScratch.get();
    scratchMemory::ScopedPooledWorkspace<ColumnAeolianWorkspace> pooledWorkspace(workspace, cellCount, edgeCount);
    detail::resizeColumnAeolianWorkspace(workspace, cellCount, edgeCount, cellChunkCount, edgeChunkCount);

    const auto compactGeometry = planetColumns::acquireCompactColumnGridGeometry(grid);
    const AeolianSurfacePropertiesSummary initialProperties = detail::refreshAeolianSurfacePropertiesAndAbrasionMetrics(
        columns, *compactGeometry, seaLevelElevationMeters, useAuthoritativeSpatialWater,
        localSubaerialMacroDiffusivity, true, cellChunkSize, workspace, workQueue);

    // Export un-diluted local subaerial crater abrasion diffusivity whenever any subaerial land exists, together with
    // per-column subaerial, cryosphere-free (sea ice + terrestrial snowpack/glaciers), and Raupach-Okin
    // vegetation-sheltered crater exposure factors consumed cycle-free by column-impacts.
    summary.craterAbrasionDiffusivitySquareMetersPerSecond = initialProperties.subaerialSolidAngleFraction > 0.0
                                                                 ? regime.craterAbrasionDiffusivitySquareMetersPerSecond
                                                                 : 0.0;
    summary.macroTopographicDiffusivitySquareMetersPerSecond =
        regime.macroTopographicDiffusivitySquareMetersPerSecond * initialProperties.subaerialSolidAngleFraction;
    if (cellStepAeolianCraterExposureOut != nullptr && summary.craterAbrasionDiffusivitySquareMetersPerSecond > 0.0) {
        detail::populateColumnAeolianCraterExposure(columns, workspace.cellSubaerialExposure, climateContext,
                                                    cellChunkSize, *cellStepAeolianCraterExposureOut, workQueue);
    }

    if (!(localSubaerialMacroDiffusivity > 0.0) || !(initialProperties.subaerialSolidAngleFraction > 0.0) ||
        edgeCount == 0U || !(initialProperties.maximumFluxRatePerSecond > 0.0)) {
        return summary;
    }

    const double rawSubsteps =
        std::ceil((initialProperties.maximumFluxRatePerSecond * durationSeconds) / aeolianExplicitStabilityNumber);
    const std::uint32_t substepCount =
        static_cast<std::uint32_t>(std::clamp(rawSubsteps, 1.0, static_cast<double>(maximumAeolianSubstepCount)));
    const double substepDurationSeconds = durationSeconds / static_cast<double>(substepCount);
    planetColumns::ColumnMechanicalEnergyCapture mechanicalCapture(columns, workQueue);

    // Restrict explicit aeolian diffusion substeps strictly to subaerial exposed cells + 1-ring halo (with automatic
    // dense fallback above 80% active), deferring global zero-mean isostasy re-centering to one final pass on exit.
    const bool useActiveSubaerialSet = detail::buildAeolianActiveSubaerialIndexSets(
        columns, *compactGeometry, cellChunkSize, edgeChunkSize, workspace, workQueue);
    const bool useLocalActiveBedrockRefresh =
        useActiveSubaerialSet && (bedrockRefreshHook == nullptr) && (substepCount > 1U);
    double anchorMantleTemperatureKelvin = 1600.0;
    if (useLocalActiveBedrockRefresh) {
        anchorMantleTemperatureKelvin = planetColumns::resolveIsostasyAnchorMantleTemperatureKelvin(columns);
        workspace.cellPreviousRawIsostaticElevationMeters.resize(cellCount);
        planetColumns::captureActiveColumnRawIsostaticElevations(
            columns, workspace.activeSubaerialCellIndices, anchorMantleTemperatureKelvin,
            workspace.cellPreviousRawIsostaticElevationMeters, workQueue);
    }

    world::CompensatedSum totalTransportedMassSum{};
    std::uint32_t executedSubsteps = 0U;
    for (std::uint32_t substepIndex = 0U; substepIndex < substepCount; ++substepIndex) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Column aeolian evolution cancelled");
        }
        if (substepIndex > 0U) {
            if (hasUnroutedCondensedSurfaceWater) {
                seaLevelElevationMeters = computeHydrostaticSeaLevelElevationMeters(columns, workQueue);
            }
            static_cast<void>(detail::refreshAeolianSurfacePropertiesAndAbrasionMetrics(
                columns, *compactGeometry, seaLevelElevationMeters, useAuthoritativeSpatialWater,
                localSubaerialMacroDiffusivity, false, cellChunkSize, workspace, workQueue, useActiveSubaerialSet));
        }

        detail::computeAeolianTopographicFluxesAndLimiters(columns, *compactGeometry, localSubaerialMacroDiffusivity,
                                                           substepDurationSeconds, cellChunkSize, edgeChunkSize,
                                                           workspace, workQueue, useActiveSubaerialSet);

        const double substepTransportedMass = detail::finalizeAeolianEdgeTransfers(
            columns, *compactGeometry, edgeChunkSize, workspace, workQueue, useActiveSubaerialSet);
        if (!(substepTransportedMass > 0.0)) {
            break;
        }
        world::accumulate(totalTransportedMassSum, substepTransportedMass);
        ++executedSubsteps;

        detail::gatherAeolianCellTransfers(columns, cellChunkSize, workspace, workQueue, useActiveSubaerialSet);
        if (useLocalActiveBedrockRefresh) {
            if (substepIndex + 1U < substepCount) {
                planetColumns::refreshActiveColumnBedrockElevationsFromDelta(
                    columns, workspace.activeSubaerialCellIndices, anchorMantleTemperatureKelvin,
                    workspace.cellPreviousRawIsostaticElevationMeters, workQueue);
            }
        } else {
            planetColumns::invokeBedrockElevationRefresh(columns, workQueue, bedrockRefreshHook);
        }
    }

    if (useLocalActiveBedrockRefresh && executedSubsteps > 0U) {
        planetColumns::refreshColumnIsostasyPreservingFlexure(columns, workQueue);
    }

    summary.transportSubsteps = executedSubsteps;
    summary.transportedCrustMassKilograms = world::combined(totalTransportedMassSum);
    planetColumns::reconcileColumnMechanicalEnergy(columns, mechanicalCapture, workQueue);
    return summary;
}

} // namespace derivean::simulation::columnAeolian
