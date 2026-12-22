// Cohesive parallel RK2 semi-Lagrangian impact catalog advection and dt-independent resurfacing owner (583 lines):
// reuses double-buffered thread-local snapshots only when plates move, advects surface generations, material origins,
// overall and per-band atmospheric-screened fluences, burial, R_band^-2 aeolian abrasion, large-band viscoelastic
// relaxation, and strictly monotonic cohort history tracks with exact 1T == NT parity, then advances macro craters.
#include "column-impacts/constant/ColumnImpactConstants.hpp"
#include "column-impacts/fn/EvolveColumnImpacts.hpp"
#include "column-impacts/fn/EvolveMacroCraterCatalog.hpp"
#include "column-impacts/fn/InterpolateColumnPlateVelocity.hpp"
#include "column-impacts/fn/SampleColumnImpactProperties.hpp"
#include "column-impacts/fn/ValidateColumnImpactCatalog.hpp"
#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/EvaluateBolideAtmosphericEntry.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "crustal-impacts/fn/MaterialCoordinateMapping.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>

namespace derivean::simulation::columnImpacts {
namespace {

struct CatalogAdvectionWorkspace {
    std::vector<core::Vector3Double> cellPlateVelocityVectors;
    std::vector<std::uint8_t> chunkHasMotion;
    std::vector<std::uint32_t> priorGenerationIdentifier;
    std::vector<float> priorFluence;
    std::vector<float> priorBurial;
    std::vector<float> priorDegradation;
    std::vector<crustalImpacts::CellImpactHistoryTrack> priorTracks;
    std::vector<std::array<float, crustalImpacts::mesoscaleBandCount>> priorBandFluence;
    std::vector<std::array<crustalImpacts::CellImpactHistoryTrack, crustalImpacts::mesoscaleBandCount>> priorBandTracks;
    std::vector<float> priorOriginX;
    std::vector<float> priorOriginY;
    std::vector<float> priorOriginZ;
};

// Synchronizes an advected donor CellImpactHistoryTrack monotonically to interpolated (fluence, burial, opticalDepth)
// so cohort queries remain strictly non-decreasing and well-defined across semi-Lagrangian float rounding.
inline void synchronizeTrackToAdvectedEndpoints(crustalImpacts::CellImpactHistoryTrack& track, double advectedFluence,
                                                double advectedBurial, double advectedOpticalDepth) noexcept {
    if (!(advectedFluence > 0.0) && !(advectedBurial > 0.0) && !(advectedOpticalDepth > 0.0)) {
        track = crustalImpacts::CellImpactHistoryTrack{};
        return;
    }
    if (track.knotCount == 0U || track.knotCount > crustalImpacts::maximumCellImpactHistoryKnotCount) {
        track = crustalImpacts::CellImpactHistoryTrack{};
        crustalImpacts::appendCellImpactHistoryKnot(track, advectedFluence, advectedBurial, advectedOpticalDepth);
        return;
    }
    const auto& last = track.knots[track.knotCount - 1U];
    const double lastFluence = static_cast<double>(last.fluencePerSquareKilometer);
    const double lastBurial = static_cast<double>(last.cumulativeBurialDepthMeters);
    const double lastOptical = static_cast<double>(last.cumulativeDegradationOpticalDepth);
    const double fluenceScale = lastFluence > 1.0e-12 ? (advectedFluence / lastFluence) : 1.0;
    const double burialScale = lastBurial > 1.0e-12 ? (advectedBurial / lastBurial) : 1.0;
    const double opticalScale = lastOptical > 1.0e-12 ? (advectedOpticalDepth / lastOptical) : 1.0;
    const float endpointFluence = static_cast<float>(std::max(0.0, advectedFluence));
    const float endpointBurial = static_cast<float>(std::max(0.0, advectedBurial));
    const float endpointOptical = static_cast<float>(std::max(0.0, advectedOpticalDepth));
    float runningFluence = 0.0F;
    float runningBurial = 0.0F;
    float runningOptical = 0.0F;
    for (std::uint8_t slot = 0U; slot < track.knotCount; ++slot) {
        auto& knot = track.knots[slot];
        runningFluence = std::clamp(
            static_cast<float>(std::max(0.0, static_cast<double>(knot.fluencePerSquareKilometer) * fluenceScale)),
            runningFluence, endpointFluence);
        runningBurial = std::clamp(
            static_cast<float>(std::max(0.0, static_cast<double>(knot.cumulativeBurialDepthMeters) * burialScale)),
            runningBurial, endpointBurial);
        runningOptical =
            std::clamp(static_cast<float>(
                           std::max(0.0, static_cast<double>(knot.cumulativeDegradationOpticalDepth) * opticalScale)),
                       runningOptical, endpointOptical);
        knot.fluencePerSquareKilometer = runningFluence;
        knot.cumulativeBurialDepthMeters = runningBurial;
        knot.cumulativeDegradationOpticalDepth = runningOptical;
    }
    track.knots[track.knotCount - 1U] = crustalImpacts::CellImpactHistoryKnot{
        .fluencePerSquareKilometer = endpointFluence,
        .cumulativeBurialDepthMeters = endpointBurial,
        .cumulativeDegradationOpticalDepth = endpointOptical,
    };
}

} // namespace

std::expected<void, std::string> advectAndRelaxColumnImpactCatalog(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& interval,
    const ColumnImpactSurfaceResurfacing& surfaceResurfacing, const NewlyCreatedMacroCraters* newlyCreated,
    std::stop_token cancellation, core::WorkQueue* workQueue) {
    if (auto valid = validateCatalogStructureForEvolution(columns); !valid) {
        return std::unexpected(std::move(valid.error()));
    }
    const double durationSeconds = interval.durationSeconds.toDouble();
    if (!std::isfinite(durationSeconds) || !(durationSeconds > 0.0)) {
        return std::unexpected("Column impacts catalog evolution requires a positive step duration");
    }
    if (cancellation.stop_requested()) {
        return std::unexpected("Column impacts evolution cancelled");
    }

    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = grid.totalCellCount;
    auto& catalog = columns.impactCraters;
    const double beginSeconds = interval.beginSeconds.toDouble();
    const double endSeconds = (interval.beginSeconds + interval.durationSeconds).toDouble();
    const double planetRadiusMeters = std::max(columns.parameters.referenceRadiusMeters, 1.0);
    const double gravityMetersPerSecondSquared =
        std::clamp(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.1, 100.0);
    const double escapeVelocityMetersPerSecond =
        std::sqrt(std::max(1.0, 2.0 * gravityMetersPerSecondSquared * planetRadiusMeters));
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
            surfaceAirDensity, scaleHeight, escapeVelocityMetersPerSecond, gravityMetersPerSecondSquared,
            planetColumns::referenceBasaltDensityKilogramsPerCubicMeter);
    }
    const double baseStepFluencePerSquareKilometer =
        columns.parameters.enableBolideBombardment ? crustalImpacts::integrateBombardmentFluencePerSquareKilometer(
                                                         beginSeconds, endSeconds, escapeVelocityMetersPerSecond)
                                                   : 0.0;
    const double stepFluencePerSquareKilometer = baseStepFluencePerSquareKilometer * atmosphericMesoscaleTransmission;
    std::array<double, crustalImpacts::mesoscaleBandCount> stepBandFluencePerSquareKilometer{};
    std::array<double, crustalImpacts::mesoscaleBandCount> bandCharacteristicDiameterMeters{};
    std::array<double, crustalImpacts::mesoscaleBandCount> bandAeolianBaseOpticalIncrement{};
    const double aeolianCraterDiffusivity =
        std::max(surfaceResurfacing.aeolianCraterDiffusivitySquareMetersPerSecond, 0.0);
    constexpr double mesoscaleReferenceRadiusMeters =
        0.5 * crustalImpacts::craterMesoscaleThermalRelaxationReferenceDiameterMeters;
    const double aeolianBaseOpticalIncrement = aeolianCraterDiffusivity > 0.0
                                                   ? ((4.0 * aeolianCraterDiffusivity * durationSeconds) /
                                                      (mesoscaleReferenceRadiusMeters * mesoscaleReferenceRadiusMeters))
                                                   : 0.0;
    for (std::uint32_t bandIndex = 0U; bandIndex < crustalImpacts::mesoscaleBandCount; ++bandIndex) {
        stepBandFluencePerSquareKilometer[bandIndex] =
            baseStepFluencePerSquareKilometer * bandAtmosphericTransmissions[bandIndex];
        const double characteristicDiameterMeters =
            std::sqrt(crustalImpacts::mesoscaleBandMinimumDiameterMeters[bandIndex] *
                      crustalImpacts::mesoscaleBandMaximumDiameterMeters[bandIndex]);
        bandCharacteristicDiameterMeters[bandIndex] = characteristicDiameterMeters;
        const double bandRadiusMeters = 0.5 * characteristicDiameterMeters;
        bandAeolianBaseOpticalIncrement[bandIndex] =
            aeolianCraterDiffusivity > 0.0
                ? ((4.0 * aeolianCraterDiffusivity * durationSeconds) / (bandRadiusMeters * bandRadiusMeters))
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

    thread_local CatalogAdvectionWorkspace threadLocalWorkspace{};
    // Bind caller-thread workspace via automatic pointer so WorkQueue worker lambdas never resolve their own empty TLS.
    CatalogAdvectionWorkspace* const workspacePointer = &threadLocalWorkspace;
    CatalogAdvectionWorkspace& workspace = *workspacePointer;
    workspace.cellPlateVelocityVectors.resize(cellCount);
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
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

    // Double-buffer catalog arrays only when plates move; stationary steps update each cell strictly in place.
    if (hasAnyPlateMotion) {
        workspace.priorGenerationIdentifier = catalog.cellSurfaceGenerationId;
        workspace.priorFluence = catalog.cellImpactFluencePerSquareKilometer;
        workspace.priorBurial = catalog.cellImpactBurialDepthMeters;
        workspace.priorDegradation = catalog.cellImpactDegradation;
        workspace.priorTracks = catalog.cellImpactHistoryTracks;
        workspace.priorBandFluence = catalog.cellMesoscaleBandFluencePerSquareKilometer;
        workspace.priorBandTracks = catalog.cellMesoscaleBandHistoryTracks;
        workspace.priorOriginX = catalog.cellMaterialOriginX;
        workspace.priorOriginY = catalog.cellMaterialOriginY;
        workspace.priorOriginZ = catalog.cellMaterialOriginZ;
    }

    const auto& sourceGenerationIdentifier =
        hasAnyPlateMotion ? workspace.priorGenerationIdentifier : catalog.cellSurfaceGenerationId;
    const auto& sourceFluence =
        hasAnyPlateMotion ? workspace.priorFluence : catalog.cellImpactFluencePerSquareKilometer;
    const auto& sourceBurial = hasAnyPlateMotion ? workspace.priorBurial : catalog.cellImpactBurialDepthMeters;
    const auto& sourceDegradation = hasAnyPlateMotion ? workspace.priorDegradation : catalog.cellImpactDegradation;
    const auto& sourceTracks = hasAnyPlateMotion ? workspace.priorTracks : catalog.cellImpactHistoryTracks;
    const auto& sourceBandFluence =
        hasAnyPlateMotion ? workspace.priorBandFluence : catalog.cellMesoscaleBandFluencePerSquareKilometer;
    const auto& sourceBandTracks =
        hasAnyPlateMotion ? workspace.priorBandTracks : catalog.cellMesoscaleBandHistoryTracks;
    const auto& sourceOriginX = hasAnyPlateMotion ? workspace.priorOriginX : catalog.cellMaterialOriginX;
    const auto& sourceOriginY = hasAnyPlateMotion ? workspace.priorOriginY : catalog.cellMaterialOriginY;
    const auto& sourceOriginZ = hasAnyPlateMotion ? workspace.priorOriginZ : catalog.cellMaterialOriginZ;

    const auto readSourceOrigin = [&](std::uint32_t cellIndex) noexcept -> core::Vector3Double {
        const auto& worldDirection = grid.cellDirections[cellIndex];
        if (sourceOriginX[cellIndex] == static_cast<float>(worldDirection.coordinateX) &&
            sourceOriginY[cellIndex] == static_cast<float>(worldDirection.coordinateY) &&
            sourceOriginZ[cellIndex] == static_cast<float>(worldDirection.coordinateZ)) {
            return worldDirection;
        }
        const core::Vector3Double raw{static_cast<double>(sourceOriginX[cellIndex]),
                                      static_cast<double>(sourceOriginY[cellIndex]),
                                      static_cast<double>(sourceOriginZ[cellIndex])};
        const double lengthSquared = core::computeDotProduct(raw, raw);
        return lengthSquared > 1.0e-12 ? core::scaleVector(raw, 1.0 / std::sqrt(lengthSquared)) : worldDirection;
    };

    const auto incidentTriangles = detail::acquireCellIncidentTriangles(grid);
    const std::uint32_t* cellIncidentTrianglePointer = incidentTriangles->cellIncidentTriangleIndex.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const auto cellIndex = static_cast<std::uint32_t>(index);
                std::uint32_t triangleHint = cellIncidentTrianglePointer[cellIndex];
                const double competence = computeColumnSolidCrustCompetence(columns, cellIndex);
                const auto& cellDirection = grid.cellDirections[cellIndex];

                if (!(competence > 0.0)) {
                    const std::uint32_t previousGeneration = sourceGenerationIdentifier[cellIndex];
                    catalog.cellImpactFluencePerSquareKilometer[cellIndex] = 0.0F;
                    catalog.cellImpactBurialDepthMeters[cellIndex] = 0.0F;
                    catalog.cellImpactDegradation[cellIndex] = 0.0F;
                    catalog.cellImpactHistoryTracks[cellIndex] = crustalImpacts::CellImpactHistoryTrack{};
                    catalog.cellMesoscaleBandFluencePerSquareKilometer[cellIndex].fill(0.0F);
                    catalog.cellMesoscaleBandReferenceFluencePerSquareKilometer[cellIndex] = 0.0F;
                    catalog.cellMesoscaleBandHistoryTracks[cellIndex].fill(crustalImpacts::CellImpactHistoryTrack{});
                    catalog.cellMaterialOriginX[cellIndex] = static_cast<float>(cellDirection.coordinateX);
                    catalog.cellMaterialOriginY[cellIndex] = static_cast<float>(cellDirection.coordinateY);
                    catalog.cellMaterialOriginZ[cellIndex] = static_cast<float>(cellDirection.coordinateZ);
                    catalog.cellSurfaceGenerationId[cellIndex] =
                        (previousGeneration & 1U) == 0U ? (previousGeneration + 1U) : previousGeneration;
                    continue;
                }

                std::uint32_t advectedGeneration = sourceGenerationIdentifier[cellIndex];
                if ((advectedGeneration & 1U) == 1U) {
                    advectedGeneration += 1U;
                }
                core::Vector3Double advectedOrigin = readSourceOrigin(cellIndex);
                bool originModified = false;
                double advectedFluence = std::max(static_cast<double>(sourceFluence[cellIndex]), 0.0);
                double advectedBurial = std::max(static_cast<double>(sourceBurial[cellIndex]), 0.0);
                double advectedOpticalDepth =
                    readPriorDegradationOpticalDepth(sourceTracks[cellIndex], sourceDegradation[cellIndex]);
                crustalImpacts::CellImpactHistoryTrack advectedTrack = sourceTracks[cellIndex];
                std::array<double, crustalImpacts::mesoscaleBandCount> advectedBandFluence{};
                std::array<double, crustalImpacts::mesoscaleBandCount> advectedBandOpticalDepth{};
                std::array<crustalImpacts::CellImpactHistoryTrack, crustalImpacts::mesoscaleBandCount>
                    advectedBandTracks = sourceBandTracks[cellIndex];
                for (std::uint32_t bandIndex = 0U; bandIndex < crustalImpacts::mesoscaleBandCount; ++bandIndex) {
                    advectedBandFluence[bandIndex] =
                        std::max(static_cast<double>(sourceBandFluence[cellIndex][bandIndex]), 0.0);
                    advectedBandOpticalDepth[bandIndex] =
                        advectedBandTracks[bandIndex].knotCount > 0U
                            ? readPriorDegradationOpticalDepth(advectedBandTracks[bandIndex],
                                                               sourceDegradation[cellIndex])
                            : advectedOpticalDepth;
                }

                if (hasAnyPlateMotion) {
                    const auto& velocityStart = workspace.cellPlateVelocityVectors[cellIndex];
                    const bool cellHasMotion = velocityStart.coordinateX != 0.0 || velocityStart.coordinateY != 0.0 ||
                                               velocityStart.coordinateZ != 0.0;
                    if (cellHasMotion) {
                        originModified = true;
                        const core::Vector3Double midpointDirection = core::normalizeVector(core::addVectors(
                            cellDirection,
                            core::scaleVector(velocityStart, (-0.5 * durationSeconds) / planetRadiusMeters)));
                        const core::Vector3Double velocityMidpoint = interpolateTangentPlateVelocity(
                            grid, workspace.cellPlateVelocityVectors, midpointDirection, triangleHint);
                        const core::Vector3Double departureDirection = core::normalizeVector(core::addVectors(
                            cellDirection,
                            core::scaleVector(velocityMidpoint, (-durationSeconds) / planetRadiusMeters)));
                        const auto departureLocation = world::voronoiSphere::locateDelaunayBarycentricWithHint(
                            grid, departureDirection, triangleHint);

                        std::uint32_t dominantSolidGeneration = std::numeric_limits<std::uint32_t>::max();
                        double dominantWeight = -1.0;
                        for (std::size_t corner = 0U; corner < 3U; ++corner) {
                            const std::uint32_t vertex = departureLocation.vertexCellIndices[corner];
                            const std::uint32_t vertexGeneration = sourceGenerationIdentifier[vertex];
                            if ((vertexGeneration & 1U) != 0U) {
                                continue;
                            }
                            double totalGenerationWeight = 0.0;
                            for (std::size_t probe = 0U; probe < 3U; ++probe) {
                                if (sourceGenerationIdentifier[departureLocation.vertexCellIndices[probe]] ==
                                    vertexGeneration) {
                                    totalGenerationWeight += departureLocation.barycentricWeights[probe];
                                }
                            }
                            if (totalGenerationWeight > dominantWeight) {
                                dominantWeight = totalGenerationWeight;
                                dominantSolidGeneration = vertexGeneration;
                            }
                        }

                        if (dominantSolidGeneration != std::numeric_limits<std::uint32_t>::max()) {
                            advectedGeneration = dominantSolidGeneration;
                            const bool allMatch = sourceGenerationIdentifier[departureLocation.vertexCellIndices[0U]] ==
                                                      dominantSolidGeneration &&
                                                  sourceGenerationIdentifier[departureLocation.vertexCellIndices[1U]] ==
                                                      dominantSolidGeneration &&
                                                  sourceGenerationIdentifier[departureLocation.vertexCellIndices[2U]] ==
                                                      dominantSolidGeneration;

                            double matchingWeightSum = 0.0;
                            double blendedFluence = 0.0;
                            double blendedBurial = 0.0;
                            double blendedOptical = 0.0;
                            std::array<double, crustalImpacts::mesoscaleBandCount> blendedBandFluence{};
                            std::array<double, crustalImpacts::mesoscaleBandCount> blendedBandOptical{};
                            std::array<std::uint32_t, crustalImpacts::mesoscaleBandCount> donorBandTrackVertex{};
                            donorBandTrackVertex.fill(departureLocation.nearestCellIndex);
                            std::array<double, crustalImpacts::mesoscaleBandCount> bestBandDonorScore{};
                            bestBandDonorScore.fill(-1.0);
                            core::Vector3Double blendedOrigin{};
                            std::uint32_t anchorVertex = departureLocation.nearestCellIndex;
                            double bestAnchorWeight = -1.0;
                            std::uint32_t donorTrackVertex = departureLocation.nearestCellIndex;
                            double bestDonorScore = -1.0;

                            for (std::size_t corner = 0U; corner < 3U; ++corner) {
                                const std::uint32_t vertex = departureLocation.vertexCellIndices[corner];
                                if (sourceGenerationIdentifier[vertex] != dominantSolidGeneration) {
                                    continue;
                                }
                                const double weight = departureLocation.barycentricWeights[corner];
                                matchingWeightSum += weight;
                                const double vertexFluence = std::max(static_cast<double>(sourceFluence[vertex]), 0.0);
                                const double vertexOptical =
                                    readPriorDegradationOpticalDepth(sourceTracks[vertex], sourceDegradation[vertex]);
                                blendedFluence += weight * vertexFluence;
                                blendedBurial += weight * std::max(static_cast<double>(sourceBurial[vertex]), 0.0);
                                blendedOptical += weight * vertexOptical;
                                for (std::uint32_t bandIndex = 0U; bandIndex < crustalImpacts::mesoscaleBandCount;
                                     ++bandIndex) {
                                    const double vertexBandFluence =
                                        std::max(static_cast<double>(sourceBandFluence[vertex][bandIndex]), 0.0);
                                    const double vertexBandOptical =
                                        sourceBandTracks[vertex][bandIndex].knotCount > 0U
                                            ? readPriorDegradationOpticalDepth(sourceBandTracks[vertex][bandIndex],
                                                                               sourceDegradation[vertex])
                                            : vertexOptical;
                                    blendedBandFluence[bandIndex] += weight * vertexBandFluence;
                                    blendedBandOptical[bandIndex] += weight * vertexBandOptical;
                                    const double bandDonorScore = weight * std::max(vertexBandFluence, 1.0e-12);
                                    if (bandDonorScore > bestBandDonorScore[bandIndex]) {
                                        bestBandDonorScore[bandIndex] = bandDonorScore;
                                        donorBandTrackVertex[bandIndex] = vertex;
                                    }
                                }
                                const core::Vector3Double vertexOrigin = readSourceOrigin(vertex);
                                blendedOrigin =
                                    core::addVectors(blendedOrigin, core::scaleVector(vertexOrigin, weight));
                                if (weight > bestAnchorWeight) {
                                    bestAnchorWeight = weight;
                                    anchorVertex = vertex;
                                }
                                const double donorScore = weight * std::max(vertexFluence, 1.0e-12);
                                if (donorScore > bestDonorScore) {
                                    bestDonorScore = donorScore;
                                    donorTrackVertex = vertex;
                                }
                            }

                            if (matchingWeightSum > 1.0e-12) {
                                advectedFluence = blendedFluence / matchingWeightSum;
                                advectedBurial = blendedBurial / matchingWeightSum;
                                advectedOpticalDepth = blendedOptical / matchingWeightSum;
                                if (allMatch && core::computeDotProduct(blendedOrigin, blendedOrigin) > 1.0e-12) {
                                    advectedOrigin = core::normalizeVector(blendedOrigin);
                                } else {
                                    advectedOrigin = crustalImpacts::rotateDirectionMinimal(
                                        grid.cellDirections[anchorVertex], readSourceOrigin(anchorVertex),
                                        departureDirection);
                                }
                                advectedTrack = sourceTracks[donorTrackVertex];
                                synchronizeTrackToAdvectedEndpoints(advectedTrack, advectedFluence, advectedBurial,
                                                                    advectedOpticalDepth);
                                for (std::uint32_t bandIndex = 0U; bandIndex < crustalImpacts::mesoscaleBandCount;
                                     ++bandIndex) {
                                    advectedBandFluence[bandIndex] = blendedBandFluence[bandIndex] / matchingWeightSum;
                                    advectedBandOpticalDepth[bandIndex] =
                                        blendedBandOptical[bandIndex] / matchingWeightSum;
                                    advectedBandTracks[bandIndex] =
                                        sourceBandTracks[donorBandTrackVertex[bandIndex]][bandIndex];
                                    synchronizeTrackToAdvectedEndpoints(advectedBandTracks[bandIndex],
                                                                        advectedBandFluence[bandIndex], advectedBurial,
                                                                        advectedBandOpticalDepth[bandIndex]);
                                }
                            }
                        } else {
                            advectedOrigin = cellDirection;
                            advectedFluence = 0.0;
                            advectedBurial = 0.0;
                            advectedOpticalDepth = 0.0;
                            advectedTrack = crustalImpacts::CellImpactHistoryTrack{};
                            advectedBandFluence.fill(0.0);
                            advectedBandOpticalDepth.fill(0.0);
                            advectedBandTracks.fill(crustalImpacts::CellImpactHistoryTrack{});
                        }
                    }
                }

                double resurfacingOpticalIncrement = 0.0;
                if (cellIndex < surfaceResurfacing.cellStepResurfacingFraction.size()) {
                    const double survival = std::clamp(
                        1.0 - static_cast<double>(surfaceResurfacing.cellStepResurfacingFraction[cellIndex]), 0.0, 1.0);
                    if (survival <= completeResurfacingSurvivalThreshold) {
                        advectedGeneration += 2U;
                        advectedOrigin = cellDirection;
                        originModified = true;
                        advectedFluence = 0.0;
                        advectedBurial = 0.0;
                        advectedOpticalDepth = 0.0;
                        advectedTrack = crustalImpacts::CellImpactHistoryTrack{};
                        advectedBandFluence.fill(0.0);
                        advectedBandOpticalDepth.fill(0.0);
                        advectedBandTracks.fill(crustalImpacts::CellImpactHistoryTrack{});
                    } else if (survival < 1.0) {
                        resurfacingOpticalIncrement = -std::log(survival);
                    }
                }

                const double eruptiveBurialIncrement =
                    cellIndex < surfaceResurfacing.cellStepEruptiveBurialMeters.size()
                        ? std::max(0.0, static_cast<double>(surfaceResurfacing.cellStepEruptiveBurialMeters[cellIndex]))
                        : 0.0;
                const double addedFluence = stepFluencePerSquareKilometer * competence;
                const double tectonicOpticalIncrement = (columns.strainRatePerSecond[cellIndex] * durationSeconds) /
                                                        crustalImpacts::craterTectonicDegradationStrainScale;
                const double aeolianOpticalIncrement = aeolianBaseOpticalIncrement * competence;

                const double updatedFluence = advectedFluence + addedFluence;
                const double updatedBurial = std::min(advectedBurial + eruptiveBurialIncrement,
                                                      crustalImpacts::maximumCumulativeBurialDepthMeters);
                const double updatedOpticalDepth = advectedOpticalDepth + std::max(0.0, tectonicOpticalIncrement) +
                                                   resurfacingOpticalIncrement + aeolianOpticalIncrement;

                catalog.cellSurfaceGenerationId[cellIndex] = advectedGeneration;
                if (originModified) {
                    catalog.cellMaterialOriginX[cellIndex] = static_cast<float>(advectedOrigin.coordinateX);
                    catalog.cellMaterialOriginY[cellIndex] = static_cast<float>(advectedOrigin.coordinateY);
                    catalog.cellMaterialOriginZ[cellIndex] = static_cast<float>(advectedOrigin.coordinateZ);
                } else {
                    catalog.cellMaterialOriginX[cellIndex] = sourceOriginX[cellIndex];
                    catalog.cellMaterialOriginY[cellIndex] = sourceOriginY[cellIndex];
                    catalog.cellMaterialOriginZ[cellIndex] = sourceOriginZ[cellIndex];
                }
                catalog.cellImpactFluencePerSquareKilometer[cellIndex] = static_cast<float>(updatedFluence);
                catalog.cellImpactBurialDepthMeters[cellIndex] = static_cast<float>(updatedBurial);
                catalog.cellImpactDegradation[cellIndex] =
                    static_cast<float>(std::clamp(1.0 - std::exp(-std::min(updatedOpticalDepth, 60.0)), 0.0, 1.0));
                if (addedFluence > 0.0 || eruptiveBurialIncrement > 0.0 || tectonicOpticalIncrement > 0.0 ||
                    resurfacingOpticalIncrement > 0.0 || aeolianOpticalIncrement > 0.0) {
                    if (advectedTrack.knotCount == 0U &&
                        (advectedFluence > 0.0 || advectedBurial > 0.0 || advectedOpticalDepth > 0.0)) {
                        crustalImpacts::appendCellImpactHistoryKnot(advectedTrack, advectedFluence, advectedBurial,
                                                                    advectedOpticalDepth);
                    }
                    crustalImpacts::appendCellImpactHistoryKnot(advectedTrack, updatedFluence, updatedBurial,
                                                                updatedOpticalDepth);
                }
                catalog.cellImpactHistoryTracks[cellIndex] = advectedTrack;

                // Per-band transmitted fluence, band-radius-scaled aeolian abrasion (~R_band^-2), and
                // Solomon-Comer-Head viscoelastic relaxation on large mesoscale bands (Band 0: 4-30 km, Band 1: 1.2-4
                // km).
                for (std::uint32_t bandIndex = 0U; bandIndex < crustalImpacts::mesoscaleBandCount; ++bandIndex) {
                    const double bandAddedFluence = stepBandFluencePerSquareKilometer[bandIndex] * competence;
                    const double bandAeolianOpticalIncrement = bandAeolianBaseOpticalIncrement[bandIndex] * competence;
                    const double bandViscousOpticalIncrement =
                        bandIndex <= 1U ? (computeColumnCraterViscousRelaxationRatePerSecond(
                                               columns, cellIndex, bandCharacteristicDiameterMeters[bandIndex],
                                               gravityMetersPerSecondSquared) *
                                           durationSeconds)
                                        : 0.0;
                    const double updatedBandFluence = advectedBandFluence[bandIndex] + bandAddedFluence;
                    const double updatedBandOpticalDepth =
                        advectedBandOpticalDepth[bandIndex] + std::max(0.0, tectonicOpticalIncrement) +
                        resurfacingOpticalIncrement + bandAeolianOpticalIncrement + bandViscousOpticalIncrement;
                    catalog.cellMesoscaleBandFluencePerSquareKilometer[cellIndex][bandIndex] =
                        static_cast<float>(updatedBandFluence);
                    if (bandAddedFluence > 0.0 || eruptiveBurialIncrement > 0.0 || tectonicOpticalIncrement > 0.0 ||
                        resurfacingOpticalIncrement > 0.0 || bandAeolianOpticalIncrement > 0.0 ||
                        bandViscousOpticalIncrement > 0.0) {
                        if (advectedBandTracks[bandIndex].knotCount == 0U &&
                            (advectedBandFluence[bandIndex] > 0.0 || advectedBurial > 0.0 ||
                             advectedBandOpticalDepth[bandIndex] > 0.0)) {
                            crustalImpacts::appendCellImpactHistoryKnot(advectedBandTracks[bandIndex],
                                                                        advectedBandFluence[bandIndex], advectedBurial,
                                                                        advectedBandOpticalDepth[bandIndex]);
                        }
                        crustalImpacts::appendCellImpactHistoryKnot(advectedBandTracks[bandIndex], updatedBandFluence,
                                                                    updatedBurial, updatedBandOpticalDepth);
                    }
                    catalog.cellMesoscaleBandHistoryTracks[cellIndex][bandIndex] = advectedBandTracks[bandIndex];
                }
                catalog.cellMesoscaleBandReferenceFluencePerSquareKilometer[cellIndex] =
                    catalog.cellImpactFluencePerSquareKilometer[cellIndex];
            }
        });

    if (cancellation.stop_requested()) {
        return std::unexpected("Column impacts evolution cancelled");
    }

    if (auto evolvedCraters = evolveSurvivingSubResolutionMacroCraters(
            columns, beginSeconds, endSeconds, durationSeconds, planetRadiusMeters, gravityMetersPerSecondSquared,
            workspace.cellPlateVelocityVectors, hasAnyPlateMotion, surfaceResurfacing, newlyCreated, workQueue);
        !evolvedCraters) {
        return std::unexpected(std::move(evolvedCraters.error()));
    }

    const time::ExactSeconds intervalEnd = interval.beginSeconds + interval.durationSeconds;
    catalog.elapsedBombardmentSeconds = endSeconds;
    catalog.elapsedBombardmentWholeSeconds = intervalEnd.wholeSeconds;
    catalog.elapsedBombardmentFractionalSeconds = intervalEnd.fractionalNumerator == 0U
                                                      ? 0.0
                                                      : (static_cast<double>(intervalEnd.fractionalNumerator) /
                                                         static_cast<double>(intervalEnd.fractionalDenominator));
    catalog.completedStepCount += 1U;
    return {};
}

} // namespace derivean::simulation::columnImpacts
