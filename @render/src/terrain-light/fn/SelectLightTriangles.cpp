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

// A stellar blocker can matter at any distance. Screen with the box swept toward the
// star, including a one-metre margin for neighbours that could reflect light to the receiver.
// Rank possible beam crossings by projected area, then local-only sources by squared box gap.
double selectionKey(const engine::terrainDetail::Triangle& triangle, world::SpaceBox receivers,
                    Vector3Double towardStar) {
    constexpr double reachMeters = 1;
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
            const double enter = (lower - reachMeters) / (towardStar.*axis);
            const double leave = (upper + reachMeters) / (towardStar.*axis);
            nearMeters = std::max(nearMeters, std::min(enter, leave));
            farMeters = std::min(farMeters, std::max(enter, leave));
        } else if (gap > reachMeters) {
            farMeters = -1;
        }
    }
    const double separation = world::computeDotProduct(normal, world::subtractVectors(positive, first));
    if (nearMeters <= farMeters && separation > -reachMeters) {
        const auto area =
            world::computeCrossProduct(world::subtractVectors(second, first), world::subtractVectors(third, first));
        return -std::abs(world::computeDotProduct(area, towardStar));
    }
    return squared <= reachMeters * reachMeters && separation > 0 ? squared : std::numeric_limits<double>::infinity();
}
} // namespace

void selectLightTriangles(VoxelPassLighting& lighting, std::span<const LightSurface> surfaces,
                          Vector3Double originMeters, world::SpaceBox receivers) {
    lighting.towardCamera[3] = 0;
    if (surfaces.empty()) {
        return;
    }
    const auto& beam = lighting.directionAndIrradiance;
    const Vector3Double towardStar = beam[3] > 0 ? Vector3Double{beam[0], beam[1], beam[2]} : Vector3Double{};
    using Candidate = std::pair<double, std::size_t>;
    std::array<Candidate, maximumLightTriangles> selected;
    std::size_t count = 0;
    for (std::size_t index = 0; index < surfaces.size(); ++index) {
        const double key =
            surfaces.size() <= selected.size() ? 0 : selectionKey(surfaces[index].triangle, receivers, towardStar);
        if (!std::isfinite(key)) {
            continue;
        }
        const Candidate candidate{key, index};
        if (count < selected.size()) {
            selected[count++] = candidate;
            if (count == selected.size() && surfaces.size() > selected.size()) {
                std::ranges::make_heap(selected);
            }
        } else if (candidate < selected.front()) {
            std::ranges::pop_heap(selected);
            selected.back() = candidate;
            std::ranges::push_heap(selected);
        }
    }
    lighting.towardCamera[3] = static_cast<float>(count);
    for (std::size_t index = 0; index < count; ++index) {
        const auto& [triangle, material] = surfaces[selected[index].second];
        const auto& [first, second, third] = triangle.cornersMeters;
        const auto normal = triangle.outward;
        lighting.surfaces[index] = {passComponents(world::subtractVectors(first, originMeters), normal.coordinateX),
                                    passComponents(world::subtractVectors(second, first), normal.coordinateY),
                                    passComponents(world::subtractVectors(third, first), normal.coordinateZ),
                                    material.reflectanceAndRoughness, material.emissionAndGloss};
    }
}
} // namespace derivean::render
