// Cohesive deterministic planetary-column anchor solver for Sandbox Checklist scenes (308 lines): resolves alpine
// summit/valley vantages, Voronoi coastline shelf bisections, and active flowing river/cascade sites from real columns.
#include "checklist/fn/ResolveSandboxChecklistPose.hpp"

#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeFluidFast.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/SampleWorldArchetypeContext.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <limits>
#include <numbers>

namespace derivean::sandbox {
namespace {

[[nodiscard]] glm::dvec3 directionFromDegrees(double latitudeDegrees, double longitudeDegrees) noexcept {
    const auto direction = simulation::sphere::computeDirectionFromGeographicDegrees(latitudeDegrees, longitudeDegrees);
    return glm::normalize(glm::dvec3{direction.coordinateX, direction.coordinateY, direction.coordinateZ});
}

[[nodiscard]] double computeHorizontalYawToward(const glm::dvec3& observerUnit,
                                                const glm::dvec3& targetDirectionWorldUnit) noexcept {
    const glm::dvec3 referenceAxis =
        std::abs(observerUnit.y) < 0.99 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{1.0, 0.0, 0.0};
    const glm::dvec3 eastUnit = glm::normalize(glm::cross(referenceAxis, observerUnit));
    const glm::dvec3 southUnit = glm::normalize(glm::cross(eastUnit, observerUnit));
    return std::atan2(glm::dot(targetDirectionWorldUnit, eastUnit), -glm::dot(targetDirectionWorldUnit, southUnit));
}

[[nodiscard]] double sampleReliefGroundElevation(const engine::surfaceExplorer::SurfaceRelief& relief,
                                                 double radiusMeters, const glm::dvec3& unitDirection) noexcept {
    return engine::surfaceExplorer::sampleSurfaceReliefElevationMeters(relief, unitDirection, radiusMeters);
}

[[nodiscard]] glm::dvec3 refineLocalSummitDirection(const engine::surfaceExplorer::SurfaceRelief& relief,
                                                    double radiusMeters, const glm::dvec3& seedDirection) noexcept {
    const auto baseGeographic =
        simulation::sphere::computeGeographicCoordinatesDegrees({seedDirection.x, seedDirection.y, seedDirection.z});
    glm::dvec3 bestDirection = glm::normalize(seedDirection);
    double bestElevation = sampleReliefGroundElevation(relief, radiusMeters, bestDirection);
    constexpr int halfSteps = 3;
    constexpr double angularStepDegrees = 0.12;
    for (int deltaLatitude = -halfSteps; deltaLatitude <= halfSteps; ++deltaLatitude) {
        for (int deltaLongitude = -halfSteps; deltaLongitude <= halfSteps; ++deltaLongitude) {
            const double latitude = std::clamp(
                baseGeographic.latitudeDegrees + static_cast<double>(deltaLatitude) * angularStepDegrees, -88.0, 88.0);
            const double longitude =
                baseGeographic.longitudeDegrees + static_cast<double>(deltaLongitude) * angularStepDegrees;
            const glm::dvec3 candidate = directionFromDegrees(latitude, longitude);
            const double elevation = sampleReliefGroundElevation(relief, radiusMeters, candidate);
            if (elevation > bestElevation) {
                bestElevation = elevation;
                bestDirection = candidate;
            }
        }
    }
    return bestDirection;
}

[[nodiscard]] ResolvedSandboxChecklistAnchor resolveAlpineVantageAnchor(
    const SandboxChecklistItemDescriptor& item, const ResolvedSandboxChecklistParameters& parameters,
    const engine::surfaceExplorer::SurfaceRelief& relief, double radiusMeters, bool valleyVantage) noexcept {
    const glm::dvec3 summitDirection = refineLocalSummitDirection(
        relief, radiusMeters, directionFromDegrees(item.latitudeDegrees, item.longitudeDegrees));
    ResolvedSandboxChecklistAnchor anchor{
        .unitDirection = summitDirection,
        .yawRadians = item.defaultYawRadians,
        .pitchRadians = parameters.pitchRadians,
    };
    if (!valleyVantage) {
        return anchor;
    }

    const auto summitGeographic = simulation::sphere::computeGeographicCoordinatesDegrees(
        {summitDirection.x, summitDirection.y, summitDirection.z});
    double lowestElevation = std::numeric_limits<double>::infinity();
    glm::dvec3 valleyDirection = summitDirection;
    constexpr int azimuthSamples = 16;
    constexpr double ringRadiusDegrees = 0.035;
    for (int sampleIndex = 0; sampleIndex < azimuthSamples; ++sampleIndex) {
        const double azimuth =
            (2.0 * std::numbers::pi * static_cast<double>(sampleIndex)) / static_cast<double>(azimuthSamples);
        const double latitude =
            std::clamp(summitGeographic.latitudeDegrees + ringRadiusDegrees * std::cos(azimuth), -88.0, 88.0);
        const double longitude =
            summitGeographic.longitudeDegrees +
            (ringRadiusDegrees * std::sin(azimuth)) /
                std::max(0.25, std::cos(summitGeographic.latitudeDegrees * std::numbers::pi / 180.0));
        const glm::dvec3 candidate = directionFromDegrees(latitude, longitude);
        const double elevation = sampleReliefGroundElevation(relief, radiusMeters, candidate);
        if (elevation < lowestElevation) {
            lowestElevation = elevation;
            valleyDirection = candidate;
        }
    }
    anchor.unitDirection = valleyDirection;
    const glm::dvec3 towardSummit = summitDirection - valleyDirection * glm::dot(summitDirection, valleyDirection);
    if (glm::length(towardSummit) > 1.0e-9) {
        anchor.yawRadians = computeHorizontalYawToward(valleyDirection, glm::normalize(towardSummit));
    }
    return anchor;
}

[[nodiscard]] ResolvedSandboxChecklistAnchor resolveCoastalShelfAnchor(
    const SandboxChecklistItemDescriptor& item, const ResolvedSandboxChecklistParameters& parameters,
    const simulation::planetColumns::PlanetColumns& columns,
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary) noexcept {
    const glm::dvec3 centerUnit = directionFromDegrees(item.latitudeDegrees, item.longitudeDegrees);
    ResolvedSandboxChecklistAnchor selected{
        .unitDirection = centerUnit,
        .yawRadians = item.defaultYawRadians,
        .pitchRadians = parameters.pitchRadians,
    };
    if (!columns.grid) {
        return selected;
    }

    const auto& grid = *columns.grid;
    const auto& waterDepths = planetary.hydrosphere.cellWaterDepthMeters;
    const auto& surfaceIce = planetary.hydrosphere.cellSurfaceIceFraction;
    const double minimumCenterCosine =
        std::cos(std::clamp(item.searchRadiusDegrees, 1.0, 45.0) * std::numbers::pi / 180.0);
    const bool preferNorthernCoast = item.cameraAimMode == SandboxChecklistCameraAimMode::TowardNorthAuroralOval;

    double bestScore = -std::numeric_limits<double>::infinity();
    std::uint32_t triangleHint = engine::surfaceExplorer::invalidDelaunayTriangleHint;
    for (const auto& edge : grid.edges) {
        const std::uint32_t firstIndex = edge.firstCellIndex;
        const std::uint32_t secondIndex = edge.secondCellIndex;
        const bool firstWet = firstIndex < waterDepths.size() && waterDepths[firstIndex] > 8.0f &&
                              (firstIndex >= surfaceIce.size() || surfaceIce[firstIndex] < 0.05f);
        const bool secondWet = secondIndex < waterDepths.size() && waterDepths[secondIndex] > 8.0f &&
                               (secondIndex >= surfaceIce.size() || surfaceIce[secondIndex] < 0.05f);
        const bool firstDry = firstIndex >= waterDepths.size() || waterDepths[firstIndex] <= 0.0f;
        const bool secondDry = secondIndex >= waterDepths.size() || waterDepths[secondIndex] <= 0.0f;
        if (!((firstWet && secondDry) || (secondWet && firstDry))) {
            continue;
        }
        const std::uint32_t wetIndex = firstWet ? firstIndex : secondIndex;
        const std::uint32_t dryIndex = firstWet ? secondIndex : firstIndex;
        const auto& wetRaw = grid.cellDirections[wetIndex];
        const auto& dryRaw = grid.cellDirections[dryIndex];
        const glm::dvec3 wetUnit{wetRaw.coordinateX, wetRaw.coordinateY, wetRaw.coordinateZ};
        const glm::dvec3 dryUnit{dryRaw.coordinateX, dryRaw.coordinateY, dryRaw.coordinateZ};
        const glm::dvec3 midpoint = glm::normalize(wetUnit + dryUnit);
        if (glm::dot(midpoint, centerUnit) < minimumCenterCosine) {
            continue;
        }

        double lowWetFraction = 0.0;
        double highWetFraction = 1.0;
        double chosenDepth = 0.0;
        double chosenSeabed = -item.targetCoastalWaterDepthMeters;
        double chosenWaterSurface = 0.0;
        glm::dvec3 chosenUnit = midpoint;
        for (int iteration = 0; iteration < 14; ++iteration) {
            const double midpointFraction = 0.5 * (lowWetFraction + highWetFraction);
            const glm::dvec3 probeUnit =
                glm::normalize(wetUnit * midpointFraction + dryUnit * (1.0 - midpointFraction));
            const auto sample =
                engine::surfaceExplorer::samplePlanetarySurfaceWithHint(planetary, probeUnit, triangleHint);
            const double depthMeters = sample.oceanSurfaceDecomposition.hasWater
                                           ? sample.oceanSurfaceDecomposition.effectiveWaterDepthMeters
                                           : 0.0;
            if (depthMeters < item.targetCoastalWaterDepthMeters) {
                lowWetFraction = midpointFraction;
            } else {
                highWetFraction = midpointFraction;
                chosenDepth = depthMeters;
                chosenWaterSurface = sample.oceanSurfaceDecomposition.waterSurfaceReferenceElevationMeters;
                chosenSeabed = sample.oceanSurfaceDecomposition.solidBedElevationMeters;
                chosenUnit = probeUnit;
            }
        }
        if (chosenDepth < 4.5 || chosenDepth > 60.0) {
            continue;
        }

        const glm::dvec3 inlandRaw = dryUnit - chosenUnit * glm::dot(dryUnit, chosenUnit);
        if (!(glm::length(inlandRaw) > 1.0e-12)) {
            continue;
        }
        const glm::dvec3 inlandUnit = glm::normalize(inlandRaw);
        const glm::dvec3 tangentUnit = glm::normalize(glm::cross(chosenUnit, inlandUnit));
        const double northInlandBonus = preferNorthernCoast ? (inlandUnit.y * 6.0) : 0.0;
        const double reliefBonus = std::clamp(columns.elevationMeters[dryIndex] / 500.0, 0.0, 3.0);
        const double score =
            reliefBonus + northInlandBonus - std::abs(chosenDepth - item.targetCoastalWaterDepthMeters) * 0.15;
        if (score > bestScore) {
            bestScore = score;
            selected.unitDirection = chosenUnit;
            selected.yawRadians =
                computeHorizontalYawToward(chosenUnit, glm::normalize(inlandUnit * 0.78 + tangentUnit * 0.62));
            selected.hasWaterSurface = true;
            selected.seabedElevationMeters = chosenSeabed;
            selected.waterSurfaceElevationMeters = chosenWaterSurface;
        }
    }
    return selected;
}

[[nodiscard]] ResolvedSandboxChecklistAnchor resolveActiveRiverCascadeAnchor(
    const SandboxChecklistItemDescriptor& item, const ResolvedSandboxChecklistParameters& parameters,
    const engine::surfaceExplorer::SurfaceRelief& relief, double radiusMeters) noexcept {
    const glm::dvec3 centerUnit = directionFromDegrees(item.latitudeDegrees, item.longitudeDegrees);
    ResolvedSandboxChecklistAnchor selected{
        .unitDirection = centerUnit,
        .yawRadians = item.defaultYawRadians,
        .pitchRadians = parameters.pitchRadians,
    };
    const glm::dvec3 referenceAxis =
        std::abs(centerUnit.y) < 0.99 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{1.0, 0.0, 0.0};
    const glm::dvec3 eastUnit = glm::normalize(glm::cross(referenceAxis, centerUnit));
    const glm::dvec3 southUnit = glm::normalize(glm::cross(eastUnit, centerUnit));

    std::uint32_t triangleHint = engine::surfaceExplorer::invalidDelaunayTriangleHint;
    double bestScore = -std::numeric_limits<double>::infinity();
    glm::dvec3 bestChannelUnit = centerUnit;
    glm::dvec3 bestDownstreamWorld = eastUnit;

    constexpr int halfGrid = 12;
    constexpr double stepMeters = 200.0;
    for (int southIndex = -halfGrid; southIndex <= halfGrid; ++southIndex) {
        for (int eastIndex = -halfGrid; eastIndex <= halfGrid; ++eastIndex) {
            const double eastMeters = static_cast<double>(eastIndex) * stepMeters;
            const double southMeters = static_cast<double>(southIndex) * stepMeters;
            const glm::dvec3 candidateUnit = glm::normalize(centerUnit + eastUnit * (eastMeters / radiusMeters) +
                                                            southUnit * (southMeters / radiusMeters));
            const core::Vector3Double candidateCore{candidateUnit.x, candidateUnit.y, candidateUnit.z};
            const auto worldContext = engine::terrainArchetypes::sampleWorldArchetypeContextDirect(
                relief, candidateCore, radiusMeters, triangleHint);
            const auto weights = engine::terrainArchetypes::evaluateRegionalArchetype(worldContext);
            const auto fluidSample = engine::terrainArchetypes::evaluateTerrestrialArchetypeFluidFast(
                candidateCore, worldContext, weights, 4.0, 64);
            if (!fluidSample.hasFluid || fluidSample.fluidDepthMeters < 0.06) {
                continue;
            }
            const double score = static_cast<double>(fluidSample.flowVelocityMetersPerSecond) * 10.0 +
                                 fluidSample.fluidDepthMeters * 4.0 +
                                 static_cast<double>(fluidSample.aerationFraction) * 8.0;
            if (score > bestScore) {
                bestScore = score;
                bestChannelUnit = candidateUnit;
                bestDownstreamWorld =
                    glm::dvec3{fluidSample.flowDirectionWorldUnit.x, fluidSample.flowDirectionWorldUnit.y,
                               fluidSample.flowDirectionWorldUnit.z};
            }
        }
    }

    if (bestScore > 0.0) {
        const glm::dvec3 downstreamTangent =
            bestDownstreamWorld - bestChannelUnit * glm::dot(bestDownstreamWorld, bestChannelUnit);
        if (glm::length(downstreamTangent) > 1.0e-6) {
            const glm::dvec3 downstreamUnit = glm::normalize(downstreamTangent);
            selected.unitDirection = glm::normalize(bestChannelUnit + downstreamUnit * (18.0 / radiusMeters));
            selected.yawRadians = computeHorizontalYawToward(selected.unitDirection, -downstreamUnit);
        } else {
            selected.unitDirection = bestChannelUnit;
        }
    }
    return selected;
}

} // namespace

ResolvedSandboxChecklistAnchor resolveSandboxChecklistAnchor(
    const SandboxChecklistItemDescriptor& item, const ResolvedSandboxChecklistParameters& parameters,
    const engine::planetRun::Snapshot& snapshot, const engine::surfaceExplorer::SurfaceRelief& relief) noexcept {
    const double radiusMeters = snapshot.reference.meanSurfaceRadiusMeters;
    switch (item.anchorKind) {
    case SandboxChecklistAnchorKind::GeographicCoordinate:
    case SandboxChecklistAnchorKind::ShadowedBasaltEscarpment:
        return ResolvedSandboxChecklistAnchor{
            .unitDirection = directionFromDegrees(item.latitudeDegrees, item.longitudeDegrees),
            .yawRadians = item.defaultYawRadians,
            .pitchRadians = parameters.pitchRadians,
        };
    case SandboxChecklistAnchorKind::AlpineValleyVantage:
        return resolveAlpineVantageAnchor(item, parameters, relief, radiusMeters, true);
    case SandboxChecklistAnchorKind::AlpineSummitVista:
        return resolveAlpineVantageAnchor(item, parameters, relief, radiusMeters, false);
    case SandboxChecklistAnchorKind::CoastalShelfBisection:
        if (snapshot.columns() != nullptr && relief.planetaryCells != nullptr) {
            return resolveCoastalShelfAnchor(item, parameters, *snapshot.columns(), *relief.planetaryCells);
        }
        return ResolvedSandboxChecklistAnchor{
            .unitDirection = directionFromDegrees(item.latitudeDegrees, item.longitudeDegrees),
            .yawRadians = item.defaultYawRadians,
            .pitchRadians = parameters.pitchRadians,
        };
    case SandboxChecklistAnchorKind::ActiveRiverCascade:
        return resolveActiveRiverCascadeAnchor(item, parameters, relief, radiusMeters);
    }
    return ResolvedSandboxChecklistAnchor{
        .unitDirection = directionFromDegrees(item.latitudeDegrees, item.longitudeDegrees),
        .yawRadians = item.defaultYawRadians,
        .pitchRadians = parameters.pitchRadians,
    };
}

} // namespace derivean::sandbox
