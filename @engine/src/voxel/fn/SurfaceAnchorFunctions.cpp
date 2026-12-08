#include "voxel/fn/SurfaceAnchorFunctions.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "geography/type/GeographicCoordinatesDegrees.hpp"
#include "math/type/Vector3Double.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

#include <cmath>

namespace derivean::engine::voxel {

SurfaceAnchor buildSurfaceAnchorAtDirection(
    const simulation::sphere::VoronoiSphereGrid& grid,
    const simulation::math::Vector3Double& unitDirection
) noexcept {
    const simulation::math::Vector3Double normalizedDirection = simulation::math::normalizeVector(unitDirection);
    const std::uint32_t hostingCellIndex = simulation::sphere::locateVoronoiCell(grid, normalizedDirection);
    const simulation::sphere::GeographicCoordinatesDegrees geographic =
        simulation::sphere::computeGeographicCoordinatesDegrees(normalizedDirection);

    const simulation::math::Vector3Double northPoleAxis{0.0, 1.0, 0.0};
    simulation::math::Vector3Double eastCandidate =
        simulation::math::computeCrossProduct(northPoleAxis, normalizedDirection);
    if (simulation::math::computeVectorLengthSquared(eastCandidate) < 1.0e-12) {
        const simulation::math::Vector3Double fallbackAxis{0.0, 0.0, 1.0};
        eastCandidate = simulation::math::computeCrossProduct(fallbackAxis, normalizedDirection);
    }
    const simulation::math::Vector3Double eastAxis = simulation::math::normalizeVector(eastCandidate);
    const simulation::math::Vector3Double northAxis =
        simulation::math::normalizeVector(simulation::math::computeCrossProduct(normalizedDirection, eastAxis));

    return SurfaceAnchor{
        normalizedDirection,
        eastAxis,
        northAxis,
        normalizedDirection,
        grid.planetRadiusMeters,
        geographic.latitudeDegrees,
        geographic.longitudeDegrees,
        hostingCellIndex,
    };
}

simulation::math::Vector3Double convertLocalOffsetToPlanetDirection(
    const SurfaceAnchor& surfaceAnchor,
    double offsetEastMeters,
    double offsetNorthMeters
) noexcept {
    const double horizontalDistanceMeters =
        std::sqrt(offsetEastMeters * offsetEastMeters + offsetNorthMeters * offsetNorthMeters);
    if (horizontalDistanceMeters < 1.0e-9) {
        return surfaceAnchor.anchorDirection;
    }

    const double centralAngleRadians = horizontalDistanceMeters / surfaceAnchor.planetRadiusMeters;
    const double cosineAngle = std::cos(centralAngleRadians);
    const double sineOverDistance = std::sin(centralAngleRadians) / horizontalDistanceMeters;

    const simulation::math::Vector3Double tangentDisplacement = simulation::math::addVectors(
        simulation::math::scaleVector(surfaceAnchor.eastAxis, offsetEastMeters * sineOverDistance),
        simulation::math::scaleVector(surfaceAnchor.northAxis, offsetNorthMeters * sineOverDistance)
    );
    const simulation::math::Vector3Double displacedDirection = simulation::math::addVectors(
        simulation::math::scaleVector(surfaceAnchor.upAxis, cosineAngle),
        tangentDisplacement
    );
    return simulation::math::normalizeVector(displacedDirection);
}

SurfaceAnchor transportSurfaceAnchorToDirection(
    const simulation::sphere::VoronoiSphereGrid& grid,
    const SurfaceAnchor& currentAnchor,
    const simulation::math::Vector3Double& targetUnitDirection
) noexcept {
    const simulation::math::Vector3Double sourceUp = simulation::math::normalizeVector(currentAnchor.upAxis);
    const simulation::math::Vector3Double targetUp = simulation::math::normalizeVector(targetUnitDirection);
    const double cosineAngle = simulation::math::computeDotProduct(sourceUp, targetUp);
    if (cosineAngle <= -0.999999) {
        return buildSurfaceAnchorAtDirection(grid, targetUp);
    }

    const simulation::math::Vector3Double sumUp = simulation::math::addVectors(sourceUp, targetUp);
    const double denominator = 1.0 + cosineAngle;
    auto transportTangent = [&](const simulation::math::Vector3Double& tangent) noexcept {
        const double projection = simulation::math::computeDotProduct(tangent, targetUp) / denominator;
        const simulation::math::Vector3Double transported = simulation::math::subtractVectors(
            tangent,
            simulation::math::scaleVector(sumUp, projection)
        );
        // Re-orthogonalize against targetUp to eliminate floating-point drift across repeated shifts.
        const double residualUp = simulation::math::computeDotProduct(transported, targetUp);
        return simulation::math::normalizeVector(
            simulation::math::subtractVectors(transported, simulation::math::scaleVector(targetUp, residualUp))
        );
    };

    const simulation::math::Vector3Double transportedEast = transportTangent(currentAnchor.eastAxis);
    const simulation::math::Vector3Double transportedNorth =
        simulation::math::normalizeVector(simulation::math::computeCrossProduct(targetUp, transportedEast));
    const std::uint32_t hostingCellIndex = simulation::sphere::locateVoronoiCell(grid, targetUp);
    const simulation::sphere::GeographicCoordinatesDegrees geographic =
        simulation::sphere::computeGeographicCoordinatesDegrees(targetUp);

    return SurfaceAnchor{
        targetUp,
        transportedEast,
        transportedNorth,
        targetUp,
        grid.planetRadiusMeters,
        geographic.latitudeDegrees,
        geographic.longitudeDegrees,
        hostingCellIndex,
    };
}

SurfaceAnchor advanceSurfaceAnchorByLocalMeters(
    const simulation::sphere::VoronoiSphereGrid& grid,
    const SurfaceAnchor& currentAnchor,
    double deltaEastMeters,
    double deltaNorthMeters
) noexcept {
    const simulation::math::Vector3Double movedDirection =
        convertLocalOffsetToPlanetDirection(currentAnchor, deltaEastMeters, deltaNorthMeters);
    return transportSurfaceAnchorToDirection(grid, currentAnchor, movedDirection);
}

double computeSphericalCurvatureDropMeters(
    double offsetEastMeters,
    double offsetNorthMeters,
    double planetRadiusMeters
) noexcept {
    const double horizontalDistanceMeters =
        std::sqrt(offsetEastMeters * offsetEastMeters + offsetNorthMeters * offsetNorthMeters);
    const double centralAngleRadians = horizontalDistanceMeters / planetRadiusMeters;
    if (centralAngleRadians < 1.0e-4) {
        return (horizontalDistanceMeters * horizontalDistanceMeters) / (2.0 * planetRadiusMeters);
    }
    return planetRadiusMeters * (1.0 - std::cos(centralAngleRadians));
}

} // namespace derivean::engine::voxel
