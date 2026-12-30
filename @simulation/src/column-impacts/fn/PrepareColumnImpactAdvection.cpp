#include "column-impacts/fn/AdvectColumnImpactCatalogInternal.hpp"

#include "column-impacts/fn/SampleColumnImpactProperties.hpp"
#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/EvaluateBolideAtmosphericEntry.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnImpacts::detail {

ColumnImpactAdvectionParameters prepareColumnImpactAdvectionParametersAndSynchronizeBands(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& interval,
    const ColumnImpactSurfaceResurfacing& surfaceResurfacing, core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = grid.totalCellCount;
    auto& catalog = columns.impactCraters;

    ColumnImpactAdvectionParameters parameters{};
    parameters.durationSeconds = interval.durationSeconds.toDouble();
    const double beginSeconds = interval.beginSeconds.toDouble();
    const double endSeconds = (interval.beginSeconds + interval.durationSeconds).toDouble();
    parameters.planetRadiusMeters = std::max(columns.parameters.referenceRadiusMeters, 1.0);
    parameters.gravityMetersPerSecondSquared =
        std::clamp(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.1, 100.0);
    const double escapeVelocityMetersPerSecond =
        std::sqrt(std::max(1.0, 2.0 * parameters.gravityMetersPerSecondSquared * parameters.planetRadiusMeters));

    double atmosphericMesoscaleTransmission = 1.0;
    std::array<double, crustalImpacts::mesoscaleBandCount> bandAtmosphericTransmissions{};
    bandAtmosphericTransmissions.fill(1.0);
    if (columns.parameters.enableAtmosphere && columns.atmosphere.surfacePressurePascals > 0.0) {
        const double meanSurfaceTemperature = planetColumns::computeSolidAngleWeightedMean(
            grid.cellSolidAnglesSteradians, columns.surfaceTemperatureKelvin, 288.0, workQueue);
        double surfaceAirDensity = 0.0;
        double scaleHeight = 8'400.0;
        resolveColumnAtmosphericEntryProfile(columns, meanSurfaceTemperature, surfaceAirDensity, scaleHeight);
        atmosphericMesoscaleTransmission = crustalImpacts::computeAtmosphericMesoscaleFluenceTransmission(
            surfaceAirDensity, scaleHeight, escapeVelocityMetersPerSecond);
        bandAtmosphericTransmissions = crustalImpacts::computeAtmosphericMesoscaleBandFluenceTransmissions(
            surfaceAirDensity, scaleHeight, escapeVelocityMetersPerSecond, parameters.gravityMetersPerSecondSquared,
            planetColumns::referenceBasaltDensityKilogramsPerCubicMeter);
    }

    const double baseStepFluencePerSquareKilometer =
        columns.parameters.enableBolideBombardment ? crustalImpacts::integrateBombardmentFluencePerSquareKilometer(
                                                         beginSeconds, endSeconds, escapeVelocityMetersPerSecond)
                                                   : 0.0;
    parameters.stepFluencePerSquareKilometer = baseStepFluencePerSquareKilometer * atmosphericMesoscaleTransmission;
    const double aeolianCraterDiffusivity =
        std::max(surfaceResurfacing.aeolianCraterDiffusivitySquareMetersPerSecond, 0.0);
    constexpr double mesoscaleReferenceRadiusMeters =
        0.5 * crustalImpacts::craterMesoscaleThermalRelaxationReferenceDiameterMeters;
    const auto referenceCraterDimensions = crustalImpacts::computeVolumeConservingCraterDimensions(
        crustalImpacts::craterMesoscaleThermalRelaxationReferenceDiameterMeters,
        parameters.gravityMetersPerSecondSquared);
    parameters.referenceDenudationReliefScaleMeters = computeCraterDenudationReliefScaleMeters(
        referenceCraterDimensions.rimHeightMeters, referenceCraterDimensions.excavationDepthMeters);
    parameters.aeolianBaseOpticalIncrement = aeolianCraterDiffusivity > 0.0
                                                 ? ((4.0 * aeolianCraterDiffusivity * parameters.durationSeconds) /
                                                    (mesoscaleReferenceRadiusMeters * mesoscaleReferenceRadiusMeters))
                                                 : 0.0;
    for (std::uint32_t bandIndex = 0U; bandIndex < crustalImpacts::mesoscaleBandCount; ++bandIndex) {
        parameters.stepBandFluencePerSquareKilometer[bandIndex] =
            baseStepFluencePerSquareKilometer * bandAtmosphericTransmissions[bandIndex];
        const double characteristicDiameterMeters =
            std::sqrt(crustalImpacts::mesoscaleBandMinimumDiameterMeters[bandIndex] *
                      crustalImpacts::mesoscaleBandMaximumDiameterMeters[bandIndex]);
        parameters.bandCharacteristicDiameterMeters[bandIndex] = characteristicDiameterMeters;
        const auto bandCraterDimensions = crustalImpacts::computeVolumeConservingCraterDimensions(
            characteristicDiameterMeters, parameters.gravityMetersPerSecondSquared);
        parameters.bandDenudationReliefScaleMeters[bandIndex] = computeCraterDenudationReliefScaleMeters(
            bandCraterDimensions.rimHeightMeters, bandCraterDimensions.excavationDepthMeters);
        const double bandRadiusMeters = 0.5 * characteristicDiameterMeters;
        parameters.bandAeolianBaseOpticalIncrement[bandIndex] =
            aeolianCraterDiffusivity > 0.0 ? ((4.0 * aeolianCraterDiffusivity * parameters.durationSeconds) /
                                              (bandRadiusMeters * bandRadiusMeters))
                                           : 0.0;
    }

    // Ensure per-band fluence and cohort history arrays exist and re-sync any cell whose scalar fluence was overridden.
    const bool hadUninitializedBandArrays =
        catalog.cellMesoscaleBandFluencePerSquareKilometer.size() != cellCount ||
        catalog.cellMesoscaleBandReferenceFluencePerSquareKilometer.size() != cellCount ||
        catalog.cellMesoscaleBandHistoryTracks.size() != cellCount;
    if (hadUninitializedBandArrays) {
        catalog.cellMesoscaleBandFluencePerSquareKilometer.resize(cellCount);
        catalog.cellMesoscaleBandReferenceFluencePerSquareKilometer.resize(cellCount);
        catalog.cellMesoscaleBandHistoryTracks.resize(cellCount);
    }
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const float currentScalarFluence = catalog.cellImpactFluencePerSquareKilometer[cellIndex];
        if (hadUninitializedBandArrays ||
            catalog.cellMesoscaleBandReferenceFluencePerSquareKilometer[cellIndex] != currentScalarFluence) {
            catalog.cellMesoscaleBandFluencePerSquareKilometer[cellIndex].fill(currentScalarFluence);
            catalog.cellMesoscaleBandReferenceFluencePerSquareKilometer[cellIndex] = currentScalarFluence;
            catalog.cellMesoscaleBandHistoryTracks[cellIndex].fill(catalog.cellImpactHistoryTracks[cellIndex]);
        }
    }

    return parameters;
}

bool prepareColumnImpactAdvectionWorkspace(planetColumns::PlanetColumns& columns, std::size_t chunkSize,
                                           ColumnImpactAdvectionWorkspace& workspace, core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = grid.totalCellCount;
    auto& catalog = columns.impactCraters;

    workspace.cellPlateVelocityVectors.resize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    workspace.chunkHasMotion.assign(chunkCount, 0U);

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            std::uint8_t localMotion = 0U;
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const double velocityEast = columns.plateVelocityEastMetersPerSecond[index];
                const double velocityNorth = columns.plateVelocityNorthMetersPerSecond[index];
                if (velocityEast != 0.0 || velocityNorth != 0.0) {
                    localMotion = 1U;
                    workspace.cellPlateVelocityVectors[index] =
                        core::addVectors(core::scaleVector(grid.cellEastTangents[index], velocityEast),
                                         core::scaleVector(grid.cellNorthTangents[index], velocityNorth));
                } else {
                    workspace.cellPlateVelocityVectors[index] = core::Vector3Double{};
                }
            }
            workspace.chunkHasMotion[chunkIndex] = localMotion;
        });
    const bool hasAnyPlateMotion = std::ranges::any_of(workspace.chunkHasMotion, [](std::uint8_t flag) noexcept {
        return flag != 0U;
    });

    // Ping-pong swap catalog arrays with workspace double buffers when plates move (0 B memcpy instead of 26.7 MB at
    // L6): every cell in the advection pass overwrites all 10 destination arrays unconditionally.
    if (hasAnyPlateMotion) {
        auto swapAndEnsureSize = [cellCount](auto& catalogBuffer, auto& priorBuffer) {
            catalogBuffer.swap(priorBuffer);
            if (catalogBuffer.size() != cellCount) {
                catalogBuffer.resize(cellCount);
            }
        };
        swapAndEnsureSize(catalog.cellSurfaceGenerationId, workspace.priorGenerationIdentifier);
        swapAndEnsureSize(catalog.cellImpactFluencePerSquareKilometer, workspace.priorFluence);
        swapAndEnsureSize(catalog.cellImpactBurialDepthMeters, workspace.priorBurial);
        swapAndEnsureSize(catalog.cellImpactDegradation, workspace.priorDegradation);
        swapAndEnsureSize(catalog.cellImpactHistoryTracks, workspace.priorTracks);
        swapAndEnsureSize(catalog.cellMesoscaleBandFluencePerSquareKilometer, workspace.priorBandFluence);
        swapAndEnsureSize(catalog.cellMesoscaleBandHistoryTracks, workspace.priorBandTracks);
        swapAndEnsureSize(catalog.cellMaterialOriginX, workspace.priorOriginX);
        swapAndEnsureSize(catalog.cellMaterialOriginY, workspace.priorOriginY);
        swapAndEnsureSize(catalog.cellMaterialOriginZ, workspace.priorOriginZ);
    }
    return hasAnyPlateMotion;
}

} // namespace derivean::simulation::columnImpacts::detail
