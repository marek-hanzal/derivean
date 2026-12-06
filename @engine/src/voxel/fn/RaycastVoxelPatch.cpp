#include "voxel/fn/RaycastVoxelPatch.hpp"

#include "fluid/fn/NestedFluidCascadeSolver.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "voxel/constant/VoxelConstants.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::voxel {

VoxelColumnSample raycastPlanetSurfaceWithCascade(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    const simulation::planet::PlanetState& planetState,
    const SurfaceAnchor& surfaceAnchor,
    const fluid::NestedFluidCascade& fluidCascade,
    const glm::vec3& rayOriginMeters,
    const glm::vec3& rayDirectionUnit,
    float maximumDistanceMeters
) noexcept {
    const simulation::planet::PlanetContinuousSample anchorSample =
        simulation::planet::samplePlanetContinuousAtDirection(
            planetGrid, planetConfiguration, planetState, surfaceAnchor.anchorDirection
        );
    const double anchorElevationMeters = anchorSample.surfaceElevationOffsetMeters;
    const double inverseDoubleRadius = 1.0 / (2.0 * surfaceAnchor.planetRadiusMeters);

    double previousDistance = 0.05;
    double distanceMeters = 0.05;
    const double maxDistanceDouble = static_cast<double>(maximumDistanceMeters);

    auto evaluateSurfaceHeightY = [&](double pointEast, double pointNorth) noexcept -> double {
        double waveHeightOffset = 0.0;
        double temperatureOffset = 0.0;
        double velocityEast = 0.0;
        double velocityNorth = 0.0;
        double depthRate = 0.0;
        double temperatureRate = 0.0;
        fluid::evaluateCascadeWaveOffsetAtLocalMeters(
            fluidCascade, pointEast, pointNorth, 0U,
            waveHeightOffset, temperatureOffset, velocityEast, velocityNorth, depthRate, temperatureRate
        );
        const simulation::math::Vector3Double direction =
            convertLocalOffsetToPlanetDirection(surfaceAnchor, pointEast, pointNorth);
        const simulation::planet::PlanetContinuousSample planetSample =
            simulation::planet::samplePlanetContinuousAtDirection(planetGrid, planetConfiguration, planetState, direction);
        const double curvatureDrop = (pointEast * pointEast + pointNorth * pointNorth) * inverseDoubleRadius;
        return (planetSample.surfaceElevationOffsetMeters - anchorElevationMeters) + waveHeightOffset - curvatureDrop;
    };

    while (distanceMeters <= maxDistanceDouble) {
        const double pointEast = static_cast<double>(rayOriginMeters.x) + static_cast<double>(rayDirectionUnit.x) * distanceMeters;
        const double pointUp = static_cast<double>(rayOriginMeters.y) + static_cast<double>(rayDirectionUnit.y) * distanceMeters;
        const double pointNorth = -(static_cast<double>(rayOriginMeters.z) + static_cast<double>(rayDirectionUnit.z) * distanceMeters);

        const double surfaceY = evaluateSurfaceHeightY(pointEast, pointNorth);
        if (pointUp <= surfaceY) {
            // Refine intersection point with 5 binary bisection steps for crisp column precision.
            double lowDistance = previousDistance;
            double highDistance = distanceMeters;
            for (int iteration = 0; iteration < 5; ++iteration) {
                const double midDistance = 0.5 * (lowDistance + highDistance);
                const double midEast = static_cast<double>(rayOriginMeters.x) + static_cast<double>(rayDirectionUnit.x) * midDistance;
                const double midUp = static_cast<double>(rayOriginMeters.y) + static_cast<double>(rayDirectionUnit.y) * midDistance;
                const double midNorth = -(static_cast<double>(rayOriginMeters.z) + static_cast<double>(rayDirectionUnit.z) * midDistance);
                if (midUp <= evaluateSurfaceHeightY(midEast, midNorth)) {
                    highDistance = midDistance;
                } else {
                    lowDistance = midDistance;
                }
            }
            const double hitEast = static_cast<double>(rayOriginMeters.x) + static_cast<double>(rayDirectionUnit.x) * highDistance;
            const double hitNorth = -(static_cast<double>(rayOriginMeters.z) + static_cast<double>(rayDirectionUnit.z) * highDistance);
            return fluid::samplePlanetSurfaceWithCascade(
                planetGrid, planetConfiguration, planetState, surfaceAnchor, fluidCascade, hitEast, hitNorth
            );
        }

        previousDistance = distanceMeters;
        const double altitudeAboveSurface = std::max(0.05, pointUp - surfaceY);
        const double stepSize = std::clamp(altitudeAboveSurface * 0.45, 0.08, std::max(2.0, distanceMeters * 0.08));
        distanceMeters += stepSize;
    }

    return VoxelColumnSample{};
}

} // namespace derivean::engine::voxel
