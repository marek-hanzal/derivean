#include "column-impacts/fn/AdvectColumnImpactCatalogInternal.hpp"

#include "column-impacts/fn/InterpolateColumnPlateVelocity.hpp"
#include "column-impacts/fn/SampleColumnImpactProperties.hpp"
#include "crustal-impacts/fn/MaterialCoordinateMapping.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace derivean::simulation::columnImpacts::detail {
namespace {

// Synchronizes an advected donor CellImpactHistoryTrack monotonically to interpolated (fluence, burial, opticalDepth)
// so cohort queries remain strictly non-decreasing and well-defined across semi-Lagrangian float rounding.
void synchronizeTrackToAdvectedEndpoints(crustalImpacts::CellImpactHistoryTrack& track, double advectedFluence,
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

[[nodiscard]] core::Vector3Double readPriorSourceOrigin(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                        const ColumnImpactAdvectionWorkspace& workspace,
                                                        std::uint32_t cellIndex) noexcept {
    const auto& worldDirection = grid.cellDirections[cellIndex];
    if (workspace.priorOriginX[cellIndex] == static_cast<float>(worldDirection.coordinateX) &&
        workspace.priorOriginY[cellIndex] == static_cast<float>(worldDirection.coordinateY) &&
        workspace.priorOriginZ[cellIndex] == static_cast<float>(worldDirection.coordinateZ)) {
        return worldDirection;
    }
    const core::Vector3Double raw{static_cast<double>(workspace.priorOriginX[cellIndex]),
                                  static_cast<double>(workspace.priorOriginY[cellIndex]),
                                  static_cast<double>(workspace.priorOriginZ[cellIndex])};
    const double lengthSquared = core::computeDotProduct(raw, raw);
    return lengthSquared > 1.0e-12 ? core::scaleVector(raw, 1.0 / std::sqrt(lengthSquared)) : worldDirection;
}

} // namespace

void advectMovingCellImpactStateMidpoint(const planetColumns::PlanetColumns& columns,
                                         const ColumnImpactAdvectionWorkspace& workspace,
                                         const ColumnImpactAdvectionParameters& parameters, std::uint32_t cellIndex,
                                         std::uint32_t& triangleHintInOut,
                                         AdvectedCellImpactState& stateInOut) noexcept {
    const auto& grid = *columns.grid;
    const auto& cellDirection = grid.cellDirections[cellIndex];
    const auto& velocityStart = workspace.cellPlateVelocityVectors[cellIndex];
    stateInOut.materialOrigin = readPriorSourceOrigin(grid, workspace, cellIndex);
    stateInOut.originModified = true;

    const core::Vector3Double midpointDirection = core::normalizeVector(core::addVectors(
        cellDirection,
        core::scaleVector(velocityStart, (-0.5 * parameters.durationSeconds) / parameters.planetRadiusMeters)));
    const core::Vector3Double velocityMidpoint =
        interpolateTangentPlateVelocity(grid, workspace.cellPlateVelocityVectors, midpointDirection, triangleHintInOut);
    const core::Vector3Double departureDirection = core::normalizeVector(core::addVectors(
        cellDirection,
        core::scaleVector(velocityMidpoint, (-parameters.durationSeconds) / parameters.planetRadiusMeters)));
    const auto departureLocation =
        world::voronoiSphere::locateDelaunayBarycentricWithHint(grid, departureDirection, triangleHintInOut);

    std::uint32_t dominantSolidGeneration = std::numeric_limits<std::uint32_t>::max();
    double dominantWeight = -1.0;
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const std::uint32_t vertex = departureLocation.vertexCellIndices[corner];
        const std::uint32_t vertexGeneration = workspace.priorGenerationIdentifier[vertex];
        if ((vertexGeneration & 1U) != 0U) {
            continue;
        }
        double totalGenerationWeight = 0.0;
        for (std::size_t probe = 0U; probe < 3U; ++probe) {
            if (workspace.priorGenerationIdentifier[departureLocation.vertexCellIndices[probe]] == vertexGeneration) {
                totalGenerationWeight += departureLocation.barycentricWeights[probe];
            }
        }
        if (totalGenerationWeight > dominantWeight) {
            dominantWeight = totalGenerationWeight;
            dominantSolidGeneration = vertexGeneration;
        }
    }

    if (dominantSolidGeneration == std::numeric_limits<std::uint32_t>::max()) {
        stateInOut.materialOrigin = cellDirection;
        stateInOut.fluencePerSquareKilometer = 0.0;
        stateInOut.burialDepthMeters = 0.0;
        stateInOut.degradationOpticalDepth = 0.0;
        stateInOut.historyTrack = crustalImpacts::CellImpactHistoryTrack{};
        stateInOut.bandFluencePerSquareKilometer.fill(0.0);
        stateInOut.bandDegradationOpticalDepth.fill(0.0);
        stateInOut.bandHistoryTracks.fill(crustalImpacts::CellImpactHistoryTrack{});
        return;
    }

    stateInOut.generationIdentifier = dominantSolidGeneration;
    const bool allMatch =
        workspace.priorGenerationIdentifier[departureLocation.vertexCellIndices[0U]] == dominantSolidGeneration &&
        workspace.priorGenerationIdentifier[departureLocation.vertexCellIndices[1U]] == dominantSolidGeneration &&
        workspace.priorGenerationIdentifier[departureLocation.vertexCellIndices[2U]] == dominantSolidGeneration;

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
        if (workspace.priorGenerationIdentifier[vertex] != dominantSolidGeneration) {
            continue;
        }
        const double weight = departureLocation.barycentricWeights[corner];
        matchingWeightSum += weight;
        const double vertexFluence = std::max(static_cast<double>(workspace.priorFluence[vertex]), 0.0);
        const double vertexOptical =
            readPriorDegradationOpticalDepth(workspace.priorTracks[vertex], workspace.priorDegradation[vertex]);
        blendedFluence += weight * vertexFluence;
        blendedBurial += weight * std::max(static_cast<double>(workspace.priorBurial[vertex]), 0.0);
        blendedOptical += weight * vertexOptical;
        for (std::uint32_t bandIndex = 0U; bandIndex < crustalImpacts::mesoscaleBandCount; ++bandIndex) {
            const double vertexBandFluence =
                std::max(static_cast<double>(workspace.priorBandFluence[vertex][bandIndex]), 0.0);
            const double vertexBandOptical =
                workspace.priorBandTracks[vertex][bandIndex].knotCount > 0U
                    ? readPriorDegradationOpticalDepth(workspace.priorBandTracks[vertex][bandIndex],
                                                       workspace.priorDegradation[vertex])
                    : vertexOptical;
            blendedBandFluence[bandIndex] += weight * vertexBandFluence;
            blendedBandOptical[bandIndex] += weight * vertexBandOptical;
            const double bandDonorScore = weight * std::max(vertexBandFluence, 1.0e-12);
            if (bandDonorScore > bestBandDonorScore[bandIndex]) {
                bestBandDonorScore[bandIndex] = bandDonorScore;
                donorBandTrackVertex[bandIndex] = vertex;
            }
        }
        const core::Vector3Double vertexOrigin = readPriorSourceOrigin(grid, workspace, vertex);
        blendedOrigin = core::addVectors(blendedOrigin, core::scaleVector(vertexOrigin, weight));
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
        stateInOut.fluencePerSquareKilometer = blendedFluence / matchingWeightSum;
        stateInOut.burialDepthMeters = blendedBurial / matchingWeightSum;
        stateInOut.degradationOpticalDepth = blendedOptical / matchingWeightSum;
        if (allMatch && core::computeDotProduct(blendedOrigin, blendedOrigin) > 1.0e-12) {
            stateInOut.materialOrigin = core::normalizeVector(blendedOrigin);
        } else {
            stateInOut.materialOrigin = crustalImpacts::rotateDirectionMinimal(
                grid.cellDirections[anchorVertex], readPriorSourceOrigin(grid, workspace, anchorVertex),
                departureDirection);
        }
        stateInOut.historyTrack = workspace.priorTracks[donorTrackVertex];
        synchronizeTrackToAdvectedEndpoints(stateInOut.historyTrack, stateInOut.fluencePerSquareKilometer,
                                            stateInOut.burialDepthMeters, stateInOut.degradationOpticalDepth);
        for (std::uint32_t bandIndex = 0U; bandIndex < crustalImpacts::mesoscaleBandCount; ++bandIndex) {
            stateInOut.bandFluencePerSquareKilometer[bandIndex] = blendedBandFluence[bandIndex] / matchingWeightSum;
            stateInOut.bandDegradationOpticalDepth[bandIndex] = blendedBandOptical[bandIndex] / matchingWeightSum;
            stateInOut.bandHistoryTracks[bandIndex] =
                workspace.priorBandTracks[donorBandTrackVertex[bandIndex]][bandIndex];
            synchronizeTrackToAdvectedEndpoints(
                stateInOut.bandHistoryTracks[bandIndex], stateInOut.bandFluencePerSquareKilometer[bandIndex],
                stateInOut.burialDepthMeters, stateInOut.bandDegradationOpticalDepth[bandIndex]);
        }
    }
}

} // namespace derivean::simulation::columnImpacts::detail
