#include "planet-view/fn/PlanetView.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "camera/fn/OrbitalGlobeConstants.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-view/fn/InternalPlanetViewHelpers.hpp"
#include "vector/fn/SphericalGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::engine::planetView {
namespace {

[[nodiscard]] core::Vector3Double surfaceContactPosition(const core::Vector3Double& unitDirection,
                                                         double surfaceRadiusMeters) noexcept {
    const double contactRadius = std::max(0.0, surfaceRadiusMeters * (1.0 - 1.0e-12));
    return core::scaleVector(core::normalizeVector(unitDirection), contactRadius);
}

[[nodiscard]] Selection buildSurfacePickSelection(const planetRun::Snapshot& snapshot,
                                                  const simulation::planetColumns::PlanetColumns& columns,
                                                  const core::Vector3Double& unitDirection,
                                                  bool includeFullProcessRelief) noexcept {
    const std::uint32_t columnIndex = world::voronoiSphere::locateVoronoiCell(*columns.grid, unitDirection);
    const double surfaceRadius =
        detail::authoritativeSurfaceRadiusMeters(snapshot, unitDirection, columnIndex, includeFullProcessRelief);
    return Selection{
        .positionMeters = surfaceContactPosition(unitDirection, surfaceRadius),
        .surfaceDirectionUnit = unitDirection,
        .columnIndex = columnIndex,
        .depthMeters = 0.0,
        .followsSurfaceDepth = true,
    };
}

} // namespace

std::expected<Selection, std::string> selectAtPosition(const planetRun::Snapshot& snapshot,
                                                       const core::Vector3Double& positionMeters,
                                                       bool includeFullProcessRelief,
                                                       const surfaceExplorer::SurfaceRelief* liveSurfaceRelief) {
    if (!core::finitePosition(positionMeters)) {
        return std::unexpected("Selection position must be finite");
    }
    const auto* columns = snapshot.columns();
    if (columns == nullptr || !columns->grid || columns->columnCount() == 0U) {
        return std::unexpected("No committed planet available");
    }
    const double radiusMeters = core::computeVectorLength(positionMeters);
    const core::Vector3Double unitDirection = radiusMeters > 1.0e-9
                                                  ? core::scaleVector(positionMeters, 1.0 / radiusMeters)
                                                  : core::Vector3Double{1.0, 0.0, 0.0};
    const std::uint32_t columnIndex = world::voronoiSphere::locateVoronoiCell(*columns->grid, unitDirection);
    const double surfaceRadius = detail::authoritativeSurfaceRadiusMeters(snapshot, unitDirection, columnIndex,
                                                                          includeFullProcessRelief, liveSurfaceRelief);
    return Selection{
        .positionMeters = positionMeters,
        .surfaceDirectionUnit = unitDirection,
        .columnIndex = columnIndex,
        .depthMeters = radiusMeters <= surfaceRadius ? (surfaceRadius - radiusMeters) : 0.0,
        .followsSurfaceDepth = false,
    };
}

std::expected<Selection, std::string> selectAtDepth(const planetRun::Snapshot& snapshot, const Selection& selection,
                                                    double depthMeters, bool includeFullProcessRelief,
                                                    const surfaceExplorer::SurfaceRelief* liveSurfaceRelief) {
    if (!std::isfinite(depthMeters) || depthMeters < 0.0) {
        return std::unexpected("Depth below surface must be finite and nonnegative");
    }
    const auto* columns = snapshot.columns();
    if (columns == nullptr || !columns->grid || columns->columnCount() == 0U) {
        return std::unexpected("No committed planet available");
    }
    const core::Vector3Double unitDirection = core::normalizeVector(selection.surfaceDirectionUnit);
    const std::uint32_t columnIndex = world::voronoiSphere::locateVoronoiCell(*columns->grid, unitDirection);
    const double surfaceRadius = detail::authoritativeSurfaceRadiusMeters(snapshot, unitDirection, columnIndex,
                                                                          includeFullProcessRelief, liveSurfaceRelief);
    if (depthMeters > surfaceRadius) {
        return std::unexpected("Depth exceeds the local radius to the planet center");
    }
    const double targetRadius = depthMeters == 0.0 ? std::max(0.0, surfaceRadius * (1.0 - 1.0e-12))
                                                   : std::max(0.0, surfaceRadius - depthMeters);
    return Selection{
        .positionMeters = core::scaleVector(unitDirection, targetRadius),
        .surfaceDirectionUnit = unitDirection,
        .columnIndex = columnIndex,
        .depthMeters = depthMeters,
        .followsSurfaceDepth = true,
    };
}

std::expected<Selection, std::string> selectAtCenter(const planetRun::Snapshot& snapshot, const Selection& selection,
                                                     bool includeFullProcessRelief) {
    const auto* columns = snapshot.columns();
    if (columns == nullptr || !columns->grid || columns->columnCount() == 0U) {
        return std::unexpected("No committed planet available");
    }
    const core::Vector3Double unitDirection = core::normalizeVector(selection.surfaceDirectionUnit);
    const std::uint32_t columnIndex = world::voronoiSphere::locateVoronoiCell(*columns->grid, unitDirection);
    const double surfaceRadius =
        detail::authoritativeSurfaceRadiusMeters(snapshot, unitDirection, columnIndex, includeFullProcessRelief);
    return Selection{
        .positionMeters = core::Vector3Double{0.0, 0.0, 0.0},
        .surfaceDirectionUnit = unitDirection,
        .columnIndex = columnIndex,
        .depthMeters = surfaceRadius,
        .followsSurfaceDepth = true,
    };
}

std::expected<Selection, std::string> pickScreen(const planetRun::Snapshot& snapshot, const View& view,
                                                 double aspectRatio, double normalizedHorizontal,
                                                 double normalizedVertical, bool includeFullProcessRelief) {
    const auto* columns = snapshot.columns();
    if (columns == nullptr || !columns->grid || columns->columnCount() == 0U) {
        return std::unexpected("No committed planet available");
    }
    if (!(normalizedHorizontal >= 0.0 && normalizedHorizontal <= 1.0 && normalizedVertical >= 0.0 &&
          normalizedVertical <= 1.0)) {
        return std::unexpected("Pick coordinates must lie in [0, 1]");
    }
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
        const auto direction = simulation::sphere::computeDirectionFromGeographicDegrees(
            std::clamp(latitudeDegrees, -90.0, 90.0), longitudeDegrees);
        const core::Vector3Double unitDirection{direction.coordinateX, direction.coordinateY, direction.coordinateZ};
        return buildSurfacePickSelection(snapshot, *columns, unitDirection, includeFullProcessRelief);
    }

    const auto ray = camera::computeCameraRayFromNormalizedScreen(cameraState, static_cast<float>(aspectRatio),
                                                                  static_cast<float>(normalizedHorizontal),
                                                                  static_cast<float>(normalizedVertical));
    const double sphereRadiusMeters = snapshot.reference.meanSurfaceRadiusMeters;
    const double metersPerOrbitalUnit = sphereRadiusMeters / static_cast<double>(camera::orbitalGlobeRenderRadius);
    const core::Vector3Double originMeters{
        static_cast<double>(ray.origin.x) * metersPerOrbitalUnit,
        static_cast<double>(ray.origin.y) * metersPerOrbitalUnit,
        static_cast<double>(ray.origin.z) * metersPerOrbitalUnit,
    };
    const core::Vector3Double rayDirection =
        core::normalizeVector({static_cast<double>(ray.directionUnit.x), static_cast<double>(ray.directionUnit.y),
                               static_cast<double>(ray.directionUnit.z)});

    const double halfProjection = core::computeDotProduct(originMeters, rayDirection);
    const double originDistanceSquared = core::computeDotProduct(originMeters, originMeters);
    const double discriminant =
        halfProjection * halfProjection - (originDistanceSquared - sphereRadiusMeters * sphereRadiusMeters);
    if (discriminant < 0.0) {
        return std::unexpected("No planet surface under the selected screen coordinate");
    }
    const double hitDistance = -halfProjection - std::sqrt(discriminant);
    if (!(hitDistance > 0.0)) {
        return std::unexpected("No planet surface under the selected screen coordinate");
    }
    const core::Vector3Double hitPoint = core::addVectors(originMeters, core::scaleVector(rayDirection, hitDistance));
    return buildSurfacePickSelection(snapshot, *columns, core::normalizeVector(hitPoint), includeFullProcessRelief);
}

} // namespace derivean::engine::planetView
