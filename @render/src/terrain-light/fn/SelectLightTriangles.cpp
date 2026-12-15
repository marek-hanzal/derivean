#include "terrain-light/fn/SelectLightTriangles.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "voxel-render/fn/MakeVoxelLighting.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace derivean::render {
namespace {
using world::Vector3Double;

// Broad phase only. Intersect the expanded receiver box with the ray from each potential caster
// back along the beam. A nearby surface may also intercept a local direction without casting a shadow.
double distanceSquared(const engine::terrainDetail::Triangle& triangle, world::SpaceBox receivers,
                       Vector3Double towardStar, double reachMeters) {
    const auto& [first, second, third] = triangle.cornersMeters;
    const auto normal = triangle.outward;
    Vector3Double positive{};
    double nearMeters = 0;
    double farMeters = world::computeDotProduct(normal, towardStar) < 0 ? std::numeric_limits<double>::infinity() : -1;
    double squared = 0;
    for (auto axis : world::coordinateAxes) {
        positive.*axis = (normal.*axis >= 0 ? receivers.upperMeters : receivers.lowerMeters).*axis;
        const double lower = std::min({first.*axis, second.*axis, third.*axis}) - receivers.upperMeters.*axis;
        const double upper = std::max({first.*axis, second.*axis, third.*axis}) - receivers.lowerMeters.*axis;
        const double gap = std::max({0., lower, -upper});
        squared += gap * gap;
        if (towardStar.*axis != 0) {
            const double enter = lower / (towardStar.*axis);
            const double leave = upper / (towardStar.*axis);
            nearMeters = std::max(nearMeters, std::min(enter, leave));
            farMeters = std::min(farMeters, std::max(enter, leave));
        } else if (gap > 0) {
            farMeters = -1;
        }
    }
    if ((squared > reachMeters * reachMeters && nearMeters > farMeters) ||
        world::computeDotProduct(normal, world::subtractVectors(positive, first)) <= 0) {
        return std::numeric_limits<double>::infinity();
    }
    return squared;
}
} // namespace

void selectLightTriangles(VoxelPassLighting& lighting, std::span<const LightSurface> surfaces,
                          Vector3Double originMeters, world::SpaceBox receivers) {
    lighting.towardCamera[3] = 0;
    if (surfaces.empty()) {
        return;
    }
    constexpr double reachMeters = 1;
    // A stellar beam can also terminate on a neighbour before bouncing to this receiver.
    for (auto axis : world::coordinateAxes) {
        receivers.lowerMeters.*axis -= reachMeters;
        receivers.upperMeters.*axis += reachMeters;
    }
    const auto& beam = lighting.directionAndIrradiance;
    const Vector3Double towardStar{beam[0], beam[1], beam[2]};
    using Candidate = std::pair<double, std::size_t>;
    std::array<Candidate, maximumLightTriangles> nearest;
    std::size_t count = 0;
    for (std::size_t index = 0; index < surfaces.size(); ++index) {
        const double squared = surfaces.size() <= nearest.size()
                                   ? 0
                                   : distanceSquared(surfaces[index].triangle, receivers, towardStar, reachMeters);
        if (!std::isfinite(squared)) {
            continue;
        }
        const Candidate candidate{squared, index};
        if (count < nearest.size()) {
            nearest[count++] = candidate;
            if (count == nearest.size() && surfaces.size() > nearest.size()) {
                std::ranges::make_heap(nearest);
            }
        } else if (candidate < nearest.front()) {
            std::ranges::pop_heap(nearest);
            nearest.back() = candidate;
            std::ranges::push_heap(nearest);
        }
    }
    lighting.towardCamera[3] = static_cast<float>(count);
    for (std::size_t index = 0; index < count; ++index) {
        const auto& [triangle, material] = surfaces[nearest[index].second];
        const auto& [first, second, third] = triangle.cornersMeters;
        const auto normal = triangle.outward;
        lighting.surfaces[index] = {passComponents(world::subtractVectors(first, originMeters), normal.coordinateX),
                                    passComponents(world::subtractVectors(second, first), normal.coordinateY),
                                    passComponents(world::subtractVectors(third, first), normal.coordinateZ),
                                    material.reflectanceAndRoughness, material.emissionAndGloss};
    }
}
} // namespace derivean::render
