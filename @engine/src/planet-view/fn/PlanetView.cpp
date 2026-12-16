// Cohesive planet-view camera & Voronoi inspection module (311 lines): owns free 360-degree trackball orbital
// framing, 2:1 flat-map clamping and 1:1 pan/zoom, screen raycasting, and radial column inspection.
#include "planet-view/fn/PlanetView.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "camera/fn/OrbitalGlobeConstants.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "gravity/fn/Gravity.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "vector/fn/SphericalGeometry.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::engine::planetView {
namespace {

constexpr double minimumOrbitZoom = 0.35;
constexpr double maximumOrbitZoom = 12.0;

void synchronizeDerivedSphericalAngles(View& view) noexcept {
    const camera::OrbitalBasis basis = camera::computeOrbitalBasis(view.orbitalOrientation);
    view.latitudeRadians = std::asin(std::clamp(basis.backDirection.y, -1.0, 1.0));
    if (std::hypot(basis.backDirection.x, basis.backDirection.z) > 1.0e-9) {
        view.longitudeRadians = std::atan2(basis.backDirection.z, basis.backDirection.x);
    }
}

[[nodiscard]] core::Vector3Double surfaceContactPosition(const core::Vector3Double& unitDirection,
                                                         double surfaceRadiusMeters) noexcept {
    // Offset inward by 1e-12 * R (~7 um) so IEEE-754 vector length rounding never classifies a surface hit as vacuum.
    const double contactRadius = std::max(0.0, surfaceRadiusMeters * (1.0 - 1.0e-12));
    return core::scaleVector(core::normalizeVector(unitDirection), contactRadius);
}

} // namespace

camera::CameraState toCameraState(const View& view) noexcept {
    const double clampedZoom = std::clamp(view.zoom, minimumOrbitZoom, maximumOrbitZoom);
    const double distanceUnits = std::clamp(static_cast<double>(camera::defaultOrbitalDistanceUnits) / clampedZoom,
                                            static_cast<double>(camera::orbitalGlobeRenderRadius) *
                                                static_cast<double>(camera::minimumOrbitalDistanceMultiplier),
                                            static_cast<double>(camera::maximumOrbitalDistanceUnits));
    return camera::CameraState{
        .orbitalAzimuthRadians = view.longitudeRadians,
        .orbitalElevationRadians = static_cast<float>(view.latitudeRadians),
        .orbitalOrientation = camera::normalizeOrbitalOrientation(view.orbitalOrientation),
        .orbitalDistanceUnits = static_cast<float>(distanceUnits),
        .verticalFieldOfViewRadians = camera::defaultOrbitalVerticalFieldOfViewRadians,
        .orbitalFlatMapEnabled = view.flatMap,
        .orbitalFlatZoom = static_cast<float>(std::clamp(view.flatZoom, 1.0, 8.0)),
        .orbitalFlatCenterLongitudeRadians = static_cast<float>(view.flatCenterLongitudeRadians),
        .orbitalFlatCenterLatitudeRadians = static_cast<float>(view.flatCenterLatitudeRadians),
        .orbitalDaylightEnabled = view.daylight,
    };
}

View setViewSphericalAngles(View view, double longitudeRadians, double latitudeRadians) noexcept {
    view.orbitalOrientation = camera::orbitalOrientationFromSpherical(longitudeRadians, latitudeRadians);
    synchronizeDerivedSphericalAngles(view);
    return view;
}

View resetViewCamera(View view) noexcept {
    // Upright default framing: North Pole (+Y) straight up, Prime Meridian (+X) facing camera, default zoom.
    view.orbitalOrientation = camera::OrbitalOrientation{};
    view.longitudeRadians = 0.0;
    view.latitudeRadians = 0.0;
    view.zoom = 1.0;
    view.flatZoom = 1.0;
    view.flatCenterLongitudeRadians = 0.0;
    view.flatCenterLatitudeRadians = 0.0;
    return view;
}

View clampFlatMapView(View view, double aspectRatio) noexcept {
    view.flatZoom = std::clamp(view.flatZoom, 1.0, 8.0);
    view.flatCenterLongitudeRadians = std::remainder(view.flatCenterLongitudeRadians, 2.0 * std::numbers::pi);
    const glm::vec2 projectionScale =
        camera::computeOrbitalFlatMapScale(static_cast<float>(aspectRatio), static_cast<float>(view.flatZoom));
    view.flatCenterLatitudeRadians = static_cast<double>(camera::clampOrbitalFlatMapCenterLatitude(
        static_cast<float>(view.flatCenterLatitudeRadians), projectionScale.y));
    return view;
}

View panFlatMapView(View view, double aspectRatio, double horizontalClipDelta, double verticalClipDelta) noexcept {
    view.flatZoom = std::clamp(view.flatZoom, 1.0, 8.0);
    const glm::vec2 projectionScale =
        camera::computeOrbitalFlatMapScale(static_cast<float>(aspectRatio), static_cast<float>(view.flatZoom));
    const double longitudeMotionRadians =
        (horizontalClipDelta / static_cast<double>(std::max(projectionScale.x, 1.0e-5f))) * std::numbers::pi;
    const double latitudeMotionRadians =
        (verticalClipDelta / static_cast<double>(std::max(projectionScale.y, 1.0e-5f))) * (std::numbers::pi * 0.5);
    view.flatCenterLongitudeRadians =
        std::remainder(view.flatCenterLongitudeRadians - longitudeMotionRadians, 2.0 * std::numbers::pi);
    view.flatCenterLatitudeRadians = static_cast<double>(camera::clampOrbitalFlatMapCenterLatitude(
        static_cast<float>(view.flatCenterLatitudeRadians - latitudeMotionRadians), projectionScale.y));
    return view;
}

View rotateView(View view, double deltaHorizontalRadians, double deltaVerticalRadians, double aspectRatio) noexcept {
    if (view.flatMap) {
        const double scale = 1.0 / std::clamp(view.flatZoom, 1.0, 8.0);
        view.flatCenterLongitudeRadians =
            std::remainder(view.flatCenterLongitudeRadians + deltaHorizontalRadians * scale, 2.0 * std::numbers::pi);
        view.flatCenterLatitudeRadians += deltaVerticalRadians * scale;
        return clampFlatMapView(view, aspectRatio);
    }
    view.orbitalOrientation =
        camera::rotateOrbitalTrackball(view.orbitalOrientation, deltaHorizontalRadians, deltaVerticalRadians);
    synchronizeDerivedSphericalAngles(view);
    return view;
}

View zoomView(View view, double factor, double aspectRatio) noexcept {
    if (!(factor > 0.0) || !std::isfinite(factor)) {
        return view;
    }
    if (view.flatMap) {
        view.flatZoom = std::clamp(view.flatZoom * factor, 1.0, 8.0);
        return clampFlatMapView(view, aspectRatio);
    } else {
        view.zoom = std::clamp(view.zoom * factor, minimumOrbitZoom, maximumOrbitZoom);
    }
    return view;
}

Reading inspectPosition(const planetRun::Snapshot& snapshot, const core::Vector3Double& positionMeters) {
    Reading reading{};
    if (!snapshot.sample || !snapshot.sample->matter || !snapshot.sample->matter->fields) {
        return reading;
    }
    const auto& matter = *snapshot.sample->matter;
    const auto& fields = *matter.fields;
    const auto query = world::queryPoint(matter, positionMeters);
    const auto geo = simulation::sphere::computeGeographicCoordinatesDegrees(
        {query.unitDirection.coordinateX, query.unitDirection.coordinateY, query.unitDirection.coordinateZ});

    reading.occupied = query.occupied;
    reading.isCentralCore = query.occupied && query.columnIndex == world::centralCoreColumnSentinel;
    reading.positionMeters = positionMeters;
    reading.unitDirection = query.unitDirection;
    reading.columnIndex = query.columnIndex;
    reading.cellIndex = query.cellIndex;
    reading.layerIndex = query.layerIndex;
    reading.latitudeDegrees = geo.latitudeDegrees;
    reading.longitudeDegrees = geo.longitudeDegrees;
    reading.radiusMeters = query.radiusMeters;
    reading.surfaceRadiusMeters = query.surfaceRadiusMeters;
    reading.depthBelowSurfaceMeters = query.depthBelowSurfaceMeters;
    reading.signedHeightMeters = query.signedHeightMeters;

    if (snapshot.mechanics.field) {
        if (const auto sample = simulation::gravity::gravityAt(snapshot.mechanics.field, positionMeters); sample) {
            reading.gravityAccelerationMetersPerSecondSquared = sample->accelerationMetersPerSecondSquared;
            reading.gravityMetersPerSecondSquared =
                core::computeVectorLength(sample->accelerationMetersPerSecondSquared);
        }
    }

    if (query.occupied && query.cellIndex < snapshot.material.size()) {
        const auto& state = snapshot.material.at(query.cellIndex);
        const auto componentLaws = simulation::thermodynamics::defaultComponentLaws();
        const double cellMass = world::cellMassKilograms(fields, query.cellIndex);
        // Surface queries (depth ~ 0) report the authoritative outer radiating skin temperature (Stefan conductive
        // lid + active lava), while subsurface/core queries report the interior cell bulk temperature.
        const bool isOuterSurfaceQuery = !reading.isCentralCore && query.depthBelowSurfaceMeters <= 1.0e-3;
        reading.temperatureKelvin =
            isOuterSurfaceQuery ? snapshot.surfaceSkinTemperatureKelvin(query.columnIndex) : state.temperatureKelvin;
        reading.pressurePascals = state.pressurePascals;
        reading.densityKilogramsPerCubicMeter = state.densityKilogramsPerCubicMeter;
        reading.massKilograms = cellMass;
        reading.volumeCubicMeters = fields.volumeCubicMeters[query.cellIndex];
        reading.components = state.components;

        double ironMass = 0.0;
        double silicateMass = 0.0;
        double liquidMass = 0.0;
        for (const auto& phase : state.components) {
            const double speciesMass = phase.solidMassKilograms + phase.liquidMassKilograms;
            if (phase.component == simulation::thermodynamics::ironComponent) {
                ironMass += speciesMass;
            } else if (const auto* equation =
                           simulation::thermodynamics::findMaterialEquationOfState(componentLaws, phase.component);
                       equation != nullptr &&
                       equation->conservedChemicalFamily == simulation::thermodynamics::silicateChemicalFamily) {
                silicateMass += speciesMass;
            }
            liquidMass += phase.liquidMassKilograms;
        }
        if (cellMass > 0.0) {
            reading.ironMassFraction = ironMass / cellMass;
            reading.silicateMassFraction = silicateMass / cellMass;
            reading.liquidMassFraction = std::clamp(liquidMass / cellMass, 0.0, 1.0);
        }
    }
    return reading;
}

std::expected<Selection, std::string> selectAtPosition(const planetRun::Snapshot& snapshot,
                                                       const core::Vector3Double& positionMeters) {
    if (!core::finitePosition(positionMeters)) {
        return std::unexpected("Selection position must be finite");
    }
    if (!snapshot.sample || !snapshot.sample->matter) {
        return std::unexpected("No committed planet available");
    }
    const auto query = world::queryPoint(*snapshot.sample->matter, positionMeters);
    return Selection{
        .positionMeters = positionMeters,
        .surfaceDirectionUnit = query.unitDirection,
        .columnIndex = query.columnIndex,
        .depthMeters = query.occupied ? query.depthBelowSurfaceMeters : 0.0,
    };
}

std::expected<Selection, std::string> selectAtDepth(const planetRun::Snapshot& snapshot, const Selection& selection,
                                                    double depthMeters) {
    if (!std::isfinite(depthMeters) || depthMeters < 0.0) {
        return std::unexpected("Depth below surface must be finite and nonnegative");
    }
    if (!snapshot.sample || !snapshot.sample->matter) {
        return std::unexpected("No committed planet available");
    }
    const auto surface = world::querySurfaceAtDirection(*snapshot.sample->matter, selection.surfaceDirectionUnit);
    if (depthMeters > surface.surfaceRadiusMeters) {
        return std::unexpected("Depth exceeds the local radius to the planet center");
    }
    const double targetRadius = depthMeters == 0.0 ? std::max(0.0, surface.surfaceRadiusMeters * (1.0 - 1.0e-12))
                                                   : std::max(0.0, surface.surfaceRadiusMeters - depthMeters);
    const core::Vector3Double position = core::scaleVector(surface.unitDirection, targetRadius);
    return Selection{
        .positionMeters = position,
        .surfaceDirectionUnit = surface.unitDirection,
        .columnIndex = surface.columnIndex,
        .depthMeters = depthMeters,
    };
}

std::expected<Selection, std::string> pickScreen(const planetRun::Snapshot& snapshot, const View& view,
                                                 double aspectRatio, double normalizedHorizontal,
                                                 double normalizedVertical) {
    if (!snapshot.sample || !snapshot.sample->matter) {
        return std::unexpected("No committed planet available");
    }
    if (!(normalizedHorizontal >= 0.0 && normalizedHorizontal <= 1.0 && normalizedVertical >= 0.0 &&
          normalizedVertical <= 1.0)) {
        return std::unexpected("Pick coordinates must lie in [0, 1]");
    }
    const auto& matter = *snapshot.sample->matter;
    const auto cameraState = toCameraState(view);

    if (view.flatMap) {
        const auto clampedView = clampFlatMapView(view, aspectRatio);
        const auto mapScale = camera::computeOrbitalFlatMapScale(static_cast<float>(aspectRatio),
                                                                 static_cast<float>(clampedView.flatZoom));
        const double clipX = normalizedHorizontal * 2.0 - 1.0;
        const double clipY = 1.0 - normalizedVertical * 2.0;
        const double normalizedMapX = clipX / static_cast<double>(mapScale.x);
        const double normalizedMapY = clipY / static_cast<double>(mapScale.y);
        const double longitudeRadians = std::remainder(
            normalizedMapX * std::numbers::pi + clampedView.flatCenterLongitudeRadians, 2.0 * std::numbers::pi);
        const double longitudeDegrees = longitudeRadians * (180.0 / std::numbers::pi);
        const double latitudeDegrees =
            normalizedMapY * 90.0 + clampedView.flatCenterLatitudeRadians * (180.0 / std::numbers::pi);
        if (std::abs(normalizedMapX) > 1.0 + 1.0e-5 || std::abs(latitudeDegrees) > 90.0 + 1.0e-3) {
            return std::unexpected("No planet surface at the selected map coordinate");
        }
        const double clampedLatitudeDegrees = std::clamp(latitudeDegrees, -90.0, 90.0);
        const auto direction =
            simulation::sphere::computeDirectionFromGeographicDegrees(clampedLatitudeDegrees, longitudeDegrees);
        const auto surface = world::querySurfaceAtDirection(
            matter, {direction.coordinateX, direction.coordinateY, direction.coordinateZ});
        return Selection{
            .positionMeters = surfaceContactPosition(surface.unitDirection, surface.surfaceRadiusMeters),
            .surfaceDirectionUnit = surface.unitDirection,
            .columnIndex = surface.columnIndex,
            .depthMeters = 0.0,
        };
    }

    const auto ray = camera::computeCameraRayFromNormalizedScreen(cameraState, static_cast<float>(aspectRatio),
                                                                  static_cast<float>(normalizedHorizontal),
                                                                  static_cast<float>(normalizedVertical));
    const double metersPerOrbitalUnit =
        matter.reference.meanSurfaceRadiusMeters / static_cast<double>(camera::orbitalGlobeRenderRadius);
    const core::Vector3Double originMeters{
        static_cast<double>(ray.origin.x) * metersPerOrbitalUnit,
        static_cast<double>(ray.origin.y) * metersPerOrbitalUnit,
        static_cast<double>(ray.origin.z) * metersPerOrbitalUnit,
    };
    const core::Vector3Double directionUnit =
        core::normalizeVector({static_cast<double>(ray.directionUnit.x), static_cast<double>(ray.directionUnit.y),
                               static_cast<double>(ray.directionUnit.z)});

    const auto hit = world::traceSurfaceRay(matter, originMeters, directionUnit);
    if (!hit) {
        return std::unexpected("No planet surface under the selected screen coordinate");
    }
    return Selection{
        .positionMeters = surfaceContactPosition(hit->surfaceNormalUnit, hit->surfaceRadiusMeters),
        .surfaceDirectionUnit = hit->surfaceNormalUnit,
        .columnIndex = hit->columnIndex,
        .depthMeters = 0.0,
    };
}

} // namespace derivean::engine::planetView
