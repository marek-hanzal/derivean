#include "surface-explorer/fn/ApplySurfaceAimTeleport.hpp"

#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/InternalSurfaceSupportHelpers.hpp"
#include "surface-explorer/fn/SurfaceExplorerFlightStep.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/fn/SurfaceExplorerSmoothing.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/LocateSurfaceReliefTriangle.hpp"
#include "surface-rock-formations/fn/EvaluateRockFormationPotential.hpp"
#include "surface-rock-formations/fn/EvaluateRockFormationSignedDistance.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceExplorer {
namespace {

constexpr double walkLandingClearanceMeters = 0.35;
constexpr double minimumFlightTeleportClearanceMeters = 4.0;
constexpr double longRangeTeleportReanchorMeters = 5'000.0;

[[nodiscard]] double evaluateSurfaceAimRockSupportMeters(const SurfaceExplorer& destinationExplorer,
                                                         const SurfaceRelief* relief, double radiusMeters,
                                                         glm::dvec3 hitDirectionUnit, double solidFloorElevationMeters,
                                                         std::uint32_t& hintTriangleIndexInOut) noexcept {
    if (relief == nullptr || !relief->planetaryCells || !hasValidPlanetarySurfaceRelief(*relief->planetaryCells) ||
        !relief->planetaryCells->processFields.valid) {
        return solidFloorElevationMeters;
    }
    const auto& planetary = *relief->planetaryCells;
    const auto located =
        locatePlanetaryDelaunayTriangleWithHint(planetary, hitDirectionUnit, hintTriangleIndexInOut, true);
    if (!surfaceRockFormations::triangleMayActivateRockFormations(planetary, located.vertexCellIndices)) {
        return solidFloorElevationMeters;
    }
    const auto context = surfaceRockFormations::evaluateRockFormationPointContext(planetary, located, hitDirectionUnit,
                                                                                  solidFloorElevationMeters);
    if (!context.provinceWeights.hasActiveFormation()) {
        return solidFloorElevationMeters;
    }
    const glm::dvec2 strikeAxisChart = surfaceRockFormations::projectStrikeDirectionToChartBasis(
        destinationExplorer, radiusMeters, destinationExplorer.chartMeters, hitDirectionUnit,
        context.provinceWeights.strikeEast, context.provinceWeights.strikeNorth);
    constexpr double probeMeters = static_cast<double>(surfacePlayerRadiusMeters) + 0.04;
    constexpr double diagonalProbeMeters = probeMeters * 0.70710678118654752440;
    constexpr std::array<glm::dvec2, 9U> offsets{{
        {0.0, 0.0},
        {probeMeters, 0.0},
        {-probeMeters, 0.0},
        {0.0, probeMeters},
        {0.0, -probeMeters},
        {diagonalProbeMeters, diagonalProbeMeters},
        {diagonalProbeMeters, -diagonalProbeMeters},
        {-diagonalProbeMeters, diagonalProbeMeters},
        {-diagonalProbeMeters, -diagonalProbeMeters},
    }};
    double maximumTopMeters = solidFloorElevationMeters;
    for (const glm::dvec2& offset : offsets) {
        const double topMeters = surfaceRockFormations::evaluateRockFormationTopEnvelopeMeters(
            destinationExplorer.chartMeters + offset, context.localElevationMeters, context.provinceWeights,
            strikeAxisChart, planetary.planetSeed);
        if (std::isfinite(topMeters)) {
            maximumTopMeters = std::max(maximumTopMeters, topMeters);
        }
    }
    return maximumTopMeters;
}

} // namespace

SurfaceExplorer relocateSurfaceAimExplorer(const SurfaceExplorer& explorer, glm::dvec3 unitDirection,
                                           double radiusMeters, const SurfaceRelief* relief,
                                           bool forceReferenceReanchor) noexcept {
    SurfaceExplorer sourceExplorer = explorer;
    if (hasPlanetarySurfaceRelief(relief) && !sourceExplorer.terrainChartYawOffsetRadians) {
        static_cast<void>(alignTerrainChart(sourceExplorer, radiusMeters));
    }
    SurfaceExplorer destinationExplorer = relocateSurfaceExplorer(sourceExplorer, unitDirection, radiusMeters);
    if (hasPlanetarySurfaceRelief(relief)) {
        static_cast<void>(alignTerrainChart(destinationExplorer, radiusMeters));
    } else if (forceReferenceReanchor) {
        destinationExplorer = placeSurfaceExplorer(unitDirection);
        destinationExplorer.yawRadians = explorer.yawRadians;
        destinationExplorer.pitchRadians = explorer.pitchRadians;
        destinationExplorer.flying = explorer.flying;
    }
    return destinationExplorer;
}

SurfaceAimTeleportDestination finalizeSurfaceAimTeleportDestination(const SurfaceExplorer& explorer,
                                                                    const SurfaceRelief* relief, double radiusMeters,
                                                                    glm::dvec3 hitDirectionUnit,
                                                                    double sampledSupportMeters, double solidBedMeters,
                                                                    double rayHitDistanceMeters,
                                                                    std::uint32_t& hintTriangleIndexInOut) noexcept {
    const double chordLength = glm::length(hitDirectionUnit - surfaceGroundDirection(explorer, radiusMeters));
    const double surfaceArcMeters = 2.0 * radiusMeters * std::asin(std::clamp(0.5 * chordLength, 0.0, 1.0));
    const bool exceedsLongRange = surfaceArcMeters > longRangeTeleportReanchorMeters;
    const SurfaceExplorer destinationExplorer =
        relocateSurfaceAimExplorer(explorer, hitDirectionUnit, radiusMeters, relief, exceedsLongRange);
    const bool chartChanged = destinationExplorer.surfaceGridOriginCells != explorer.surfaceGridOriginCells ||
                              glm::dot(destinationExplorer.up, explorer.up) < 1.0 - 1.0e-12;

    const double groundMeters = readSurfaceExplorerGroundElevationMeters(destinationExplorer, radiusMeters, relief);
    double footprintMaximumMeters = groundMeters;
    if (relief != nullptr) {
        const double sampledFootprintMaximum =
            detail::computeContinuousFootprintMaximumElevationMeters(destinationExplorer, radiusMeters, *relief);
        if (std::isfinite(sampledFootprintMaximum)) {
            footprintMaximumMeters = sampledFootprintMaximum;
        }
    }
    const double rockTopMeters = evaluateSurfaceAimRockSupportMeters(
        destinationExplorer, relief, radiusMeters, hitDirectionUnit, solidBedMeters, hintTriangleIndexInOut);
    const double hitSupportMeters =
        std::max({groundMeters, footprintMaximumMeters, sampledSupportMeters, rockTopMeters});

    double clearanceAboveSupportMeters = walkLandingClearanceMeters;
    if (explorer.flying) {
        const double safeAltitudeMeters = std::clamp(explorer.altitudeMeters, 0.0, maximumSurfaceAltitudeMeters);
        const double cosinePitch = std::clamp(std::cos(explorer.pitchRadians), 0.0, 1.0);
        clearanceAboveSupportMeters = std::clamp(safeAltitudeMeters * cosinePitch * cosinePitch * cosinePitch,
                                                 minimumFlightTeleportClearanceMeters,
                                                 std::max(minimumFlightTeleportClearanceMeters, safeAltitudeMeters));
    }
    const double targetAltitudeMeters =
        std::clamp((hitSupportMeters + clearanceAboveSupportMeters) - groundMeters, 0.0, maximumSurfaceAltitudeMeters);
    return SurfaceAimTeleportDestination{
        .unitDirection = hitDirectionUnit,
        .hitSurfaceElevationMeters = sampledSupportMeters,
        .hitSupportElevationMeters = hitSupportMeters,
        .targetFeetElevationMeters = groundMeters + targetAltitudeMeters,
        .targetAltitudeMeters = targetAltitudeMeters,
        .rayHitDistanceMeters = rayHitDistanceMeters,
        .requiresLongRangeReanchor = exceedsLongRange || chartChanged,
    };
}

SurfaceExplorer applySurfaceAimTeleport(const SurfaceExplorer& explorer,
                                        const SurfaceAimTeleportDestination& destination, double radiusMeters,
                                        const SurfaceRelief* relief) noexcept {
    SurfaceExplorer relocated = relocateSurfaceAimExplorer(explorer, glm::normalize(destination.unitDirection),
                                                           radiusMeters, relief, destination.requiresLongRangeReanchor);
    relocated.radialVelocityMetersPerSecond = 0.0;
    relocated.horizontalVelocityMetersPerSecond = {0.0, 0.0};
    relocated.lastObservedFlightVelocityMetersPerSecond = {0.0, 0.0};
    resetSurfaceExplorerMotionState(relocated);
    relocated.grounded = false;
    relocated.insideSurfaceGap = false;
    relocated.altitudeMeters = std::clamp(destination.targetAltitudeMeters, 0.0, maximumSurfaceAltitudeMeters);
    if (relocated.flying) {
        synchronizeFlightElevationState(relocated, destination.targetFeetElevationMeters, maximumSurfaceAltitudeMeters);
    } else {
        relocated.hasAbsoluteFlightElevation = false;
        relocated.absoluteFlightElevationMeters = 0.0;
        relocated.synchronizedFlightAltitudeMeters = 0.0;
    }
    return relocated;
}

} // namespace derivean::engine::surfaceExplorer
