#include "planet/fn/LocalTerrainLighting.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "planetary-light/fn/Evaluate.hpp"
#include "sky/constant/ReflectionExposure.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "surface-ray/fn/ReadSurfaceTraceRay.hpp"
#include "voxel-render/schema/VoxelTerrain.hpp"
#include "voxel-view/fn/VoxelView.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::application {
std::expected<render::VoxelLighting, std::string> withDirectShadow(const world::MatterView& matter,
                                                                   const engine::voxelView::Projection& projection,
                                                                   render::VoxelLighting lighting,
                                                                   const render::VoxelTerrain* appearance) {
    const auto towardStar = lighting.towardLight;
    // The inspector reports the entire centre ray. Only defer its shadow to individual
    // fragments when every blocker is represented in the same local S01 exterior.
    lighting.occluded = false;
    lighting.shadowResolvedLocally = false;
    const auto block = [&](std::uint32_t point) {
        lighting.occluded = true;
        lighting.shadowResolvedLocally =
            appearance && std::ranges::any_of(appearance->lightSurfaces, [point](const auto& surface) {
                return surface.triangle.point == point;
            });
    };
    // Use the physical receiver under the center of this projection, including after a pan.
    // On a miss use the focus in the displayed frame. The eye's disc has independent clipping.
    const auto center = engine::voxelView::cameraRay(projection, 0.5, 0.5);
    if (!center) {
        return std::unexpected(center.error());
    }
    const auto visible = world::readSurfaceTraceRay(matter, center->originMeters, center->direction);
    if (!visible) {
        return std::unexpected(visible.error());
    }
    const auto& crossings = visible->crossings;
    auto receiver = world::addVectors(projection.originMeters, projection.centerRelativeMeters);
    bool orientedContact = false;
    if (!crossings.empty() && crossings.front().crossing.distanceMeters <= center->maximumDistanceMeters) {
        const auto& contact = crossings.front();
        receiver = contact.crossing.positionMeters;
        if (contact.outwardUnitNormal) {
            // The exact S01 contact determines which side contains matter. An outward beam can
            // have a spurious initial exit after rounding, arbitrarily far away at grazing angles.
            if (world::computeDotProduct(*contact.outwardUnitNormal, towardStar) <= 0) {
                block(contact.crossing.point);
                if (!lighting.shadowResolvedLocally) {
                    return lighting;
                }
                // A local back face blocks the centre, but a more distant body can also
                // block the light reaching other faces and their diffuse reflection.
            }
            orientedContact = true;
        } else {
            // No unique normal at an edge or vertex. Move a few coordinate spacings along the
            // known vacuum side of the camera ray, then let S01 classify the stellar direction.
            const auto [first, second, third] = receiver;
            const double scale = std::max({1., std::abs(first), std::abs(second), std::abs(third)});
            const double offsetMeters = 4 * std::numeric_limits<double>::epsilon() * scale;
            receiver = world::addVectors(
                receiver,
                world::scaleVector(center->direction, contact.crossing.entering ? -offsetMeters : offsetMeters));
        }
    }
    const auto beam = world::readSurfaceRay(matter, receiver, towardStar);
    if (!beam) {
        return std::unexpected(beam.error());
    }
    for (const auto& crossing : beam->crossings) {
        if (crossing.entering || (!orientedContact && crossing.distanceMeters > 0)) {
            block(crossing.point);
            if (!lighting.shadowResolvedLocally) {
                break;
            }
        }
    }
    return lighting;
}

std::expected<render::VoxelLighting, std::string> localTerrainLighting(const engine::planetRun::Snapshot& snapshot,
                                                                       const engine::voxelView::Projection& projection,
                                                                       bool daylight,
                                                                       const render::VoxelTerrain* appearance) {
    const auto sample = engine::planetaryLight::evaluate(engine::planetRun::describeRevision(snapshot));
    if (!sample) {
        return std::unexpected(sample.error());
    }
    const auto& light = sample->light;
    render::VoxelLighting lighting{daylight ? light.irradianceWattsPerSquareMeter : 0, light.towardStar};
    lighting.distanceMeters = light.distanceMeters;
    lighting.emissionOnly = !daylight;
    lighting.reflectionExposure = render::stellarReflectionExposure;
    if (daylight) {
        return withDirectShadow(snapshot.sample->matter, projection, lighting, appearance);
    }
    return lighting;
}
} // namespace derivean::application
