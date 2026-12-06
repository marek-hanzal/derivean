#include "voxel/fn/SurfaceAnchorFunctions.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"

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

SurfaceAnchor advanceSurfaceAnchorByLocalMeters(
    const simulation::sphere::VoronoiSphereGrid& grid,
    const SurfaceAnchor& currentAnchor,
    double deltaEastMeters,
    double deltaNorthMeters
) noexcept {
    const simulation::math::Vector3Double movedDirection =
        convertLocalOffsetToPlanetDirection(currentAnchor, deltaEastMeters, deltaNorthMeters);
    return buildSurfaceAnchorAtDirection(grid, movedDirection);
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
