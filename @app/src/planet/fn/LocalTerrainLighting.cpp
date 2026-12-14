#include "planet/fn/LocalTerrainLighting.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "planetary-light/fn/Evaluate.hpp"
#include "sky/constant/ReflectionExposure.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "voxel-grid/constant/VoxelScale.hpp"
#include "voxel-view/fn/VoxelView.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>

namespace derivean::application {
std::expected<render::VoxelLighting, std::string> localTerrainLighting(const engine::planetRun::Snapshot& snapshot,
                                                                       const engine::voxelView::Projection& projection,
                                                                       bool daylight) {
    const auto sample = engine::planetaryLight::evaluate(engine::planetRun::describeRevision(snapshot));
    if (!sample) {
        return std::unexpected(sample.error());
    }
    const auto& light = sample->light;
    render::VoxelLighting lighting{daylight ? light.irradianceWattsPerSquareMeter : 0, light.towardStar};
    lighting.distanceMeters = light.distanceMeters;
    lighting.reflectionExposure = render::stellarReflectionExposure;
    if (daylight) {
        // Use the physical receiver under the center of this projection, including after a pan.
        // On a miss use the focus in the displayed frame. The eye's disc has independent clipping.
        const auto center = engine::voxelView::cameraRay(projection, 0.5, 0.5);
        if (!center) {
            return std::unexpected(center.error());
        }
        const auto& matter = snapshot.sample->matter;
        const auto visible = world::readSurfaceRay(matter, center->originMeters, center->direction);
        if (!visible) {
            return std::unexpected(visible.error());
        }
        const auto& crossings = visible->crossings;
        const auto receiver = !crossings.empty() && crossings.front().distanceMeters <= center->maximumDistanceMeters
                                  ? crossings.front().positionMeters
                                  : world::addVectors(projection.originMeters, projection.centerRelativeMeters);
        const auto ray = world::readSurfaceRay(matter, receiver, light.towardStar);
        if (!ray) {
            return std::unexpected(ray.error());
        }
        // A rounded contact can start inside its own voxel. The patch shares one horizon test.
        lighting.occluded = std::ranges::any_of(ray->crossings, [](const auto& crossing) {
            return !crossing.entering && crossing.distanceMeters > engine::voxelGrid::VoxelEdgeMeters;
        });
    }
    return lighting;
}
} // namespace derivean::application
