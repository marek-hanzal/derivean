#include "voxel/fn/RaycastVoxelPatch.hpp"

#include "voxel/constant/VoxelConstants.hpp"
#include "voxel/fn/LocalVoxelMagmaSolver.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"

#include <cmath>

namespace derivean::engine::voxel {

VoxelColumnSample raycastLocalVoxelPatch(
    const LocalVoxelPatch& patch,
    const SurfaceAnchor& surfaceAnchor,
    const glm::vec3& rayOriginMeters,
    const glm::vec3& rayDirectionUnit,
    float maximumDistanceMeters
) noexcept {
    const double cellStep = patch.columnSpacingMeters;
    const double halfWidthEast = 0.5 * static_cast<double>(patch.columnCountEast) * cellStep;
    const double halfWidthNorth = 0.5 * static_cast<double>(patch.columnCountNorth) * cellStep;
    const double marchStepMeters = cellStep * 0.35;

    for (double distanceMeters = 0.05; distanceMeters <= static_cast<double>(maximumDistanceMeters); distanceMeters += marchStepMeters) {
        const double pointEast = static_cast<double>(rayOriginMeters.x) + static_cast<double>(rayDirectionUnit.x) * distanceMeters;
        const double pointUp = static_cast<double>(rayOriginMeters.y) + static_cast<double>(rayDirectionUnit.y) * distanceMeters;
        const double pointNorth = -(static_cast<double>(rayOriginMeters.z) + static_cast<double>(rayDirectionUnit.z) * distanceMeters);

        if (pointEast < -halfWidthEast || pointEast >= halfWidthEast ||
            pointNorth < -halfWidthNorth || pointNorth >= halfWidthNorth) {
            continue;
        }

        const std::uint32_t eastIndex = static_cast<std::uint32_t>(std::floor((pointEast + halfWidthEast) / cellStep));
        const std::uint32_t northIndex = static_cast<std::uint32_t>(std::floor((pointNorth + halfWidthNorth) / cellStep));
        if (eastIndex >= patch.columnCountEast || northIndex >= patch.columnCountNorth) {
            continue;
        }

        const std::size_t columnIndex = static_cast<std::size_t>(northIndex) * patch.columnCountEast + eastIndex;
        const double quantizedTop =
            static_cast<double>(patch.integerVoxelTopIndex[columnIndex]) * voxelSizeMeters +
            static_cast<double>(patch.surfaceLayerSixteenths[columnIndex]) * surfaceLayerStepMeters -
            computeSphericalCurvatureDropMeters(pointEast, pointNorth, surfaceAnchor.planetRadiusMeters);

        if (pointUp <= quantizedTop) {
            return sampleLocalVoxelColumn(patch, eastIndex, northIndex);
        }
    }

    return VoxelColumnSample{};
}

} // namespace derivean::engine::voxel
