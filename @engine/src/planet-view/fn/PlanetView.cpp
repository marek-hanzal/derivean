// Cohesive planet-view camera & Voronoi inspection module (~275 lines): owns orbital/2:1 flat-map camera mapping,
// latitude clamping, 1:1 pan/zoom, screen raycasting, and radial column inspection.
#include "planet-view/fn/PlanetView.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "camera/fn/OrbitalGlobeConstants.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "gravity/fn/Gravity.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "world-vector/fn/SphericalGeometry.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::engine::planetView {
namespace {

constexpr double minimumOrbitZoom = 0.35;
constexpr double maximumOrbitZoom = 12.0;
constexpr double maximumLatitudeRadians = 1.54;
constexpr double defaultOrbitDistanceMultiplier = 3.15;

[[nodiscard]] double wrapRadiansMinusPiPi(double radians) noexcept {
    double wrapped = std::fmod(radians + std::numbers::pi, 2.0 * std::numbers::pi);
    if (wrapped < 0.0) {
        wrapped += 2.0 * std::numbers::pi;
    }
    return wrapped - std::numbers::pi;
}

} // namespace

camera::CameraState toCameraState(const View& view) noexcept {
    const double clampedZoom = std::clamp(view.zoom, minimumOrbitZoom, maximumOrbitZoom);
    const double distanceUnits =
        std::clamp(static_cast<double>(camera::orbitalGlobeRenderRadius) * defaultOrbitDistanceMultiplier / clampedZoom,
                   static_cast<double>(camera::orbitalGlobeRenderRadius) * 1.18, 95.0);
    return camera::CameraState{
        .orbitalAzimuthRadians = view.longitudeRadians,
        .orbitalElevationRadians =
            static_cast<float>(std::clamp(view.latitudeRadians, -maximumLatitudeRadians, maximumLatitudeRadians)),
        .orbitalDistanceUnits = static_cast<float>(distanceUnits),
        .verticalFieldOfViewRadians = 1.082104f,
        .orbitalFlatMapEnabled = view.flatMap,
        .orbitalFlatZoom = static_cast<float>(std::clamp(view.flatZoom, 1.0, 8.0)),
        .orbitalFlatCenterLongitudeRadians = static_cast<float>(view.flatCenterLongitudeRadians),
        .orbitalFlatCenterLatitudeRadians = static_cast<float>(view.flatCenterLatitudeRadians),
        .orbitalUnlitEnabled = !view.daylight,
    };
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

View rotateView(View view, double deltaLongitudeRadians, double deltaLatitudeRadians, double aspectRatio) noexcept {
    if (view.flatMap) {
        const double scale = 1.0 / std::clamp(view.flatZoom, 1.0, 8.0);
        view.flatCenterLongitudeRadians =
            std::remainder(view.flatCenterLongitudeRadians + deltaLongitudeRadians * scale, 2.0 * std::numbers::pi);
        view.flatCenterLatitudeRadians += deltaLatitudeRadians * scale;
        return clampFlatMapView(view, aspectRatio);
    }
    view.longitudeRadians = wrapRadiansMinusPiPi(view.longitudeRadians + deltaLongitudeRadians);
    view.latitudeRadians =
        std::clamp(view.latitudeRadians + deltaLatitudeRadians, -maximumLatitudeRadians, maximumLatitudeRadians);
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

Reading inspectPosition(const planetRun::Snapshot& snapshot, const world::Vector3Double& positionMeters) {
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
                world::computeVectorLength(sample->accelerationMetersPerSecondSquared);
        }
    }

    if (query.occupied && query.cellIndex < snapshot.material.size()) {
        const auto& state = snapshot.material.at(query.cellIndex);
        const double cellMass = world::cellMassKilograms(fields, query.cellIndex);
        reading.temperatureKelvin = state.temperatureKelvin;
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
            } else if (phase.component == simulation::thermodynamics::forsteriteComponent) {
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
                                                       const world::Vector3Double& positionMeters) {
    if (!world::finitePosition(positionMeters)) {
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
    const double targetRadius = std::max(0.0, surface.surfaceRadiusMeters - depthMeters);
    const world::Vector3Double position = world::scaleVector(surface.unitDirection, targetRadius);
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
        if (std::abs(normalizedMapX) > 1.0 || std::abs(latitudeDegrees) > 90.0) {
            return std::unexpected("No planet surface at the selected map coordinate");
        }
        const auto direction =
            simulation::sphere::computeDirectionFromGeographicDegrees(latitudeDegrees, longitudeDegrees);
        const auto surface = world::querySurfaceAtDirection(
            matter, {direction.coordinateX, direction.coordinateY, direction.coordinateZ});
        return Selection{
            .positionMeters = world::scaleVector(surface.unitDirection, surface.surfaceRadiusMeters),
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
    const world::Vector3Double originMeters{
        static_cast<double>(ray.origin.x) * metersPerOrbitalUnit,
        static_cast<double>(ray.origin.y) * metersPerOrbitalUnit,
        static_cast<double>(ray.origin.z) * metersPerOrbitalUnit,
    };
    const world::Vector3Double directionUnit =
        world::normalizeVector({static_cast<double>(ray.directionUnit.x), static_cast<double>(ray.directionUnit.y),
                                static_cast<double>(ray.directionUnit.z)});

    const auto hit = world::traceSurfaceRay(matter, originMeters, directionUnit);
    if (!hit) {
        return std::unexpected("No planet surface under the selected screen coordinate");
    }
    return Selection{
        .positionMeters = hit->hitPositionMeters,
        .surfaceDirectionUnit = hit->surfaceNormalUnit,
        .columnIndex = hit->columnIndex,
        .depthMeters = 0.0,
    };
}

} // namespace derivean::engine::planetView
