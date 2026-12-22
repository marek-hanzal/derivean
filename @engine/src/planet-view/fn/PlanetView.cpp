// Cohesive planet-view camera, flat-map projection, sphere picking, and authoritative surface inspection (438 lines).
#include "planet-view/fn/PlanetView.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "camera/fn/OrbitalGlobeConstants.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnCrustProperties.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "surface-relief/fn/SampleAuthoritativeSurfaceElevation.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"
#include "vector/fn/SphericalGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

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
    const double contactRadius = std::max(0.0, surfaceRadiusMeters * (1.0 - 1.0e-12));
    return core::scaleVector(core::normalizeVector(unitDirection), contactRadius);
}

[[nodiscard]] double authoritativeSurfaceRadiusMeters(const planetRun::Snapshot& snapshot,
                                                      const core::Vector3Double& unitDirection,
                                                      std::uint32_t fallbackColumnIndex) noexcept {
    const auto datum = surfaceExplorer::sampleAuthoritativeSurfaceDatum(snapshot, unitDirection);
    if (datum.usesCrustalSurface && datum.surfaceRadiusMeters > 1.0) {
        return datum.surfaceRadiusMeters;
    }
    const auto* columns = snapshot.columns();
    return columns != nullptr ? std::max(1.0, columns->parameters.referenceRadiusMeters +
                                                  columns->elevationMeters[fallbackColumnIndex])
                              : 1.0;
}

[[nodiscard]] double computeRadialGravityMetersPerSecondSquared(const simulation::planetColumns::PlanetColumns& columns,
                                                                double radiusMeters) noexcept {
    constexpr double gravitationalConstant =
        simulation::gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;
    const double referenceRadius = std::max(columns.parameters.referenceRadiusMeters, 1.0);
    const double coreRadius = std::max(columns.core.radiusMeters, 1.0);
    if (radiusMeters <= 1.0e-6) {
        return 0.0;
    }
    if (radiusMeters >= referenceRadius) {
        return gravitationalConstant * columns.parameters.totalMassKilograms / (radiusMeters * radiusMeters);
    }
    if (radiusMeters <= coreRadius) {
        const double fraction = radiusMeters / coreRadius;
        return gravitationalConstant * columns.core.massKilograms * fraction / (coreRadius * coreRadius);
    }
    const double mantleVolumeFraction =
        (radiusMeters * radiusMeters * radiusMeters - coreRadius * coreRadius * coreRadius) /
        std::max(referenceRadius * referenceRadius * referenceRadius - coreRadius * coreRadius * coreRadius, 1.0);
    const double silicateMass = columns.parameters.totalMassKilograms - columns.core.massKilograms;
    const double enclosedMass = columns.core.massKilograms + silicateMass * std::clamp(mantleVolumeFraction, 0.0, 1.0);
    return gravitationalConstant * enclosedMass / (radiusMeters * radiusMeters);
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
    }
    view.zoom = std::clamp(view.zoom * factor, minimumOrbitZoom, maximumOrbitZoom);
    return view;
}

Reading inspectPosition(const planetRun::Snapshot& snapshot, const core::Vector3Double& positionMeters) {
    Reading reading{};
    const auto* columns = snapshot.columns();
    if (columns == nullptr || !columns->grid || columns->columnCount() == 0U) {
        return reading;
    }

    const double radiusMeters = core::computeVectorLength(positionMeters);
    const core::Vector3Double unitDirection = radiusMeters > 1.0e-9
                                                  ? core::scaleVector(positionMeters, 1.0 / radiusMeters)
                                                  : core::Vector3Double{1.0, 0.0, 0.0};
    const std::uint32_t columnIndex = world::voronoiSphere::locateVoronoiCell(*columns->grid, unitDirection);
    const double surfaceRadius = authoritativeSurfaceRadiusMeters(snapshot, unitDirection, columnIndex);
    const auto geographic = simulation::sphere::computeGeographicCoordinatesDegrees(
        {unitDirection.coordinateX, unitDirection.coordinateY, unitDirection.coordinateZ});

    reading.positionMeters = positionMeters;
    reading.unitDirection = unitDirection;
    reading.columnIndex = columnIndex;
    reading.cellIndex = columnIndex;
    reading.latitudeDegrees = geographic.latitudeDegrees;
    reading.longitudeDegrees = geographic.longitudeDegrees;
    reading.radiusMeters = radiusMeters;
    reading.surfaceRadiusMeters = surfaceRadius;
    reading.signedHeightMeters = radiusMeters - columns->parameters.referenceRadiusMeters;
    reading.depthBelowSurfaceMeters = std::max(0.0, surfaceRadius - radiusMeters);
    reading.occupied = (radiusMeters <= surfaceRadius);
    reading.isCentralCore = reading.occupied && (radiusMeters <= columns->core.radiusMeters);

    const double gravityMagnitude = computeRadialGravityMetersPerSecondSquared(*columns, radiusMeters);
    reading.gravityMetersPerSecondSquared = gravityMagnitude;
    reading.gravityAccelerationMetersPerSecondSquared = core::scaleVector(unitDirection, -gravityMagnitude);
    if (!reading.occupied) {
        return reading;
    }

    using namespace simulation::planetColumns;
    using namespace simulation::thermodynamics;
    const ColumnCrustBulkProperties crustProperties = computeColumnCrustBulkProperties(*columns, columnIndex);
    const double crustThickness = crustProperties.totalThicknessMeters;
    const double surfaceGravity = columns->parameters.surfaceGravityMetersPerSecondSquared;

    const double referenceAtmosphericPressurePascals =
        columns->parameters.enableAtmosphere ? std::max(0.0, columns->atmosphere.surfacePressurePascals) : 0.0;
    const double atmosphericScaleHeightMeters = std::max(columns->atmosphere.scaleHeightMeters, 1000.0);
    const double localSurfaceAtmosphericPressurePascals =
        referenceAtmosphericPressurePascals > 0.0
            ? (referenceAtmosphericPressurePascals *
               std::exp(std::clamp(-columns->elevationMeters[columnIndex] / atmosphericScaleHeightMeters, -20.0, 20.0)))
            : 0.0;

    if (reading.isCentralCore) {
        reading.cellIndex = 0U;
        reading.layerIndex = 0U;
        reading.temperatureKelvin = columns->core.temperatureKelvin;
        reading.densityKilogramsPerCubicMeter = meanCompressedCoreDensityKilogramsPerCubicMeter;
        reading.pressurePascals = localSurfaceAtmosphericPressurePascals +
                                  meanCompressedSilicateDensityKilogramsPerCubicMeter * surfaceGravity *
                                      std::max(0.0, surfaceRadius - columns->core.radiusMeters) +
                                  meanCompressedCoreDensityKilogramsPerCubicMeter * surfaceGravity *
                                      std::max(0.0, columns->core.radiusMeters - radiusMeters);
        reading.massKilograms = columns->core.massKilograms;
        reading.volumeCubicMeters = columns->core.massKilograms / meanCompressedCoreDensityKilogramsPerCubicMeter;
        reading.ironMassFraction = 1.0;
        reading.components.push_back(
            {ironComponent, columns->core.massKilograms, 0.0, reading.volumeCubicMeters, 0.0,
             columns->core.specificHeatCapacityJoulesPerKilogramKelvin * columns->core.temperatureKelvin});
    } else if (reading.depthBelowSurfaceMeters <= std::max(crustThickness, 1.0)) {
        reading.layerIndex = 2U;
        const double basaltMass = columns->basaltMassKilograms[columnIndex];
        const double felsicMass = columns->felsicMassKilograms[columnIndex];
        const double surfaceIronMass = columns->surfaceIronMassKilograms[columnIndex];
        const double crustMass = basaltMass + felsicMass + surfaceIronMass;
        const double liquidFraction = std::clamp(columns->surfaceLiquidFraction[columnIndex], 0.0, 1.0);
        const bool isOuterSkin = reading.depthBelowSurfaceMeters <= 1.0e-3;
        reading.temperatureKelvin =
            isOuterSkin ? columns->surfaceTemperatureKelvin[columnIndex] : columns->crustTemperatureKelvin[columnIndex];
        const double totalVolume = crustProperties.totalVolumeCubicMeters;
        reading.densityKilogramsPerCubicMeter = crustProperties.bulkDensityKilogramsPerCubicMeter;
        reading.pressurePascals = localSurfaceAtmosphericPressurePascals + reading.densityKilogramsPerCubicMeter *
                                                                               surfaceGravity *
                                                                               reading.depthBelowSurfaceMeters;
        reading.massKilograms = crustMass;
        reading.volumeCubicMeters = totalVolume;
        reading.ironMassFraction = crustProperties.ironMassFraction;
        reading.silicateMassFraction = 1.0 - reading.ironMassFraction;
        reading.liquidMassFraction = crustMass > 0.0 ? liquidFraction : 0.0;
        if (basaltMass > 0.0) {
            reading.components.push_back(
                {basaltComponent, basaltMass * (1.0 - liquidFraction), basaltMass * liquidFraction,
                 (basaltMass * (1.0 - liquidFraction)) / referenceBasaltDensityKilogramsPerCubicMeter,
                 (basaltMass * liquidFraction) / referenceBasaltDensityKilogramsPerCubicMeter,
                 basaltSpecificHeatCapacityJoulesPerKilogramKelvin * reading.temperatureKelvin +
                     liquidFraction * basaltLatentHeatOfFusionJoulesPerKilogram});
        }
        if (felsicMass > 0.0) {
            reading.components.push_back(
                {felsicComponent, felsicMass * (1.0 - liquidFraction), felsicMass * liquidFraction,
                 (felsicMass * (1.0 - liquidFraction)) / referenceFelsicDensityKilogramsPerCubicMeter,
                 (felsicMass * liquidFraction) / referenceFelsicDensityKilogramsPerCubicMeter,
                 felsicSpecificHeatCapacityJoulesPerKilogramKelvin * reading.temperatureKelvin +
                     liquidFraction * felsicLatentHeatOfFusionJoulesPerKilogram});
        }
        if (surfaceIronMass > 0.0) {
            reading.components.push_back(
                {ironComponent, surfaceIronMass * (1.0 - liquidFraction), surfaceIronMass * liquidFraction,
                 (surfaceIronMass * (1.0 - liquidFraction)) / referenceIronDensityKilogramsPerCubicMeter,
                 (surfaceIronMass * liquidFraction) / referenceIronDensityKilogramsPerCubicMeter,
                 coreSpecificHeatCapacityJoulesPerKilogramKelvin * reading.temperatureKelvin +
                     liquidFraction * ironEquationOfState.latentHeatOfFusionJoulesPerKilogram});
        }
    } else {
        reading.layerIndex = 1U;
        const double mantleMass = columns->mantleMassKilograms[columnIndex];
        const double mantleSpecificEnthalpy =
            mantleMass > 0.0 ? (columns->mantleInternalEnergyJoules[columnIndex] / mantleMass) : 0.0;
        const MantleThermalState mantleThermalState = invertMantleSpecificEnthalpy(mantleSpecificEnthalpy);
        const double mantleLiquidFraction = mantleMass > 0.0 ? mantleThermalState.liquidFraction : 0.0;
        reading.temperatureKelvin =
            mantleMass > 0.0 ? mantleThermalState.temperatureKelvin : columns->mantleTemperatureKelvin[columnIndex];
        reading.densityKilogramsPerCubicMeter = meanCompressedSilicateDensityKilogramsPerCubicMeter;
        reading.pressurePascals =
            localSurfaceAtmosphericPressurePascals +
            meanCompressedSilicateDensityKilogramsPerCubicMeter * surfaceGravity * reading.depthBelowSurfaceMeters;
        reading.massKilograms = mantleMass;
        reading.volumeCubicMeters = mantleMass / meanCompressedSilicateDensityKilogramsPerCubicMeter;
        reading.silicateMassFraction = 1.0;
        reading.liquidMassFraction = mantleLiquidFraction;
        const double solidMantleMass = mantleMass * (1.0 - mantleLiquidFraction);
        const double liquidMantleMass = mantleMass * mantleLiquidFraction;
        const double solidMantleVolume = reading.volumeCubicMeters * (1.0 - mantleLiquidFraction);
        const double liquidMantleVolume = reading.volumeCubicMeters * mantleLiquidFraction;
        reading.components.push_back({forsteriteComponent, solidMantleMass, liquidMantleMass, solidMantleVolume,
                                      liquidMantleVolume, mantleSpecificEnthalpy});
    }
    return reading;
}

std::expected<Selection, std::string> selectAtPosition(const planetRun::Snapshot& snapshot,
                                                       const core::Vector3Double& positionMeters) {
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
    const double surfaceRadius = authoritativeSurfaceRadiusMeters(snapshot, unitDirection, columnIndex);
    return Selection{
        .positionMeters = positionMeters,
        .surfaceDirectionUnit = unitDirection,
        .columnIndex = columnIndex,
        .depthMeters = radiusMeters <= surfaceRadius ? (surfaceRadius - radiusMeters) : 0.0,
        .followsSurfaceDepth = false,
    };
}

std::expected<Selection, std::string> selectAtDepth(const planetRun::Snapshot& snapshot, const Selection& selection,
                                                    double depthMeters) {
    if (!std::isfinite(depthMeters) || depthMeters < 0.0) {
        return std::unexpected("Depth below surface must be finite and nonnegative");
    }
    const auto* columns = snapshot.columns();
    if (columns == nullptr || !columns->grid || columns->columnCount() == 0U) {
        return std::unexpected("No committed planet available");
    }
    const core::Vector3Double unitDirection = core::normalizeVector(selection.surfaceDirectionUnit);
    const std::uint32_t columnIndex = world::voronoiSphere::locateVoronoiCell(*columns->grid, unitDirection);
    const double surfaceRadius = authoritativeSurfaceRadiusMeters(snapshot, unitDirection, columnIndex);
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

std::expected<Selection, std::string> pickScreen(const planetRun::Snapshot& snapshot, const View& view,
                                                 double aspectRatio, double normalizedHorizontal,
                                                 double normalizedVertical) {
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
        const std::uint32_t columnIndex = world::voronoiSphere::locateVoronoiCell(*columns->grid, unitDirection);
        const double surfaceRadius = authoritativeSurfaceRadiusMeters(snapshot, unitDirection, columnIndex);
        return Selection{
            .positionMeters = surfaceContactPosition(unitDirection, surfaceRadius),
            .surfaceDirectionUnit = unitDirection,
            .columnIndex = columnIndex,
            .depthMeters = 0.0,
            .followsSurfaceDepth = true,
        };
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
    const core::Vector3Double unitDirection = core::normalizeVector(hitPoint);
    const std::uint32_t columnIndex = world::voronoiSphere::locateVoronoiCell(*columns->grid, unitDirection);
    const double surfaceRadius = authoritativeSurfaceRadiusMeters(snapshot, unitDirection, columnIndex);
    return Selection{
        .positionMeters = surfaceContactPosition(unitDirection, surfaceRadius),
        .surfaceDirectionUnit = unitDirection,
        .columnIndex = columnIndex,
        .depthMeters = 0.0,
        .followsSurfaceDepth = true,
    };
}

} // namespace derivean::engine::planetView
