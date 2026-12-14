#include "planet/fn/LocalTerrainLighting.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "planetary-light/fn/Evaluate.hpp"
#include "sky/constant/ReflectionExposure.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "voxel-grid/constant/VoxelScale.hpp"
#include <algorithm>

namespace derivean::application {
std::expected<render::VoxelLighting, std::string> localTerrainLighting(const engine::planetRun::Snapshot& snapshot,
                                                                       world::Vector3Double siteMeters, bool daylight) {
    const auto sample = engine::planetaryLight::evaluate(engine::planetRun::describeRevision(snapshot));
    if (!sample) {
        return std::unexpected(sample.error());
    }
    const auto& light = sample->light;
    render::VoxelLighting lighting{daylight ? light.irradianceWattsPerSquareMeter : 0, light.towardStar};
    lighting.distanceMeters = light.distanceMeters;
    lighting.reflectionExposure = render::stellarReflectionExposure;
    if (daylight) {
        const auto ray = world::readSurfaceRay(snapshot.sample->matter, siteMeters, light.towardStar);
        if (!ray) {
            return std::unexpected(ray.error());
        }
        // A rounded surface pick can start just inside its own voxel. Resolve the planetary horizon
        // once at the fixed site. Face incidence and eventual local shadows belong to the terrain pass.
        lighting.occluded = std::ranges::any_of(ray->crossings, [](const auto& crossing) {
            return !crossing.entering && crossing.distanceMeters > engine::voxelGrid::VoxelEdgeMeters;
        });
    }
    return lighting;
}
} // namespace derivean::application
