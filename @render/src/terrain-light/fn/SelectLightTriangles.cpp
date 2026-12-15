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

enum class Role { directBlocker, neighbour, indirectBlocker, irrelevant };
using Key = std::pair<Role, double>;

bool crossesBeam(world::SpaceBox difference, Vector3Double towardStar, double margin) {
    double nearMeters = 0;
    double farMeters = std::numeric_limits<double>::infinity();
    for (auto axis : world::coordinateAxes) {
        const double lower = difference.lowerMeters.*axis - margin;
        const double upper = difference.upperMeters.*axis + margin;
        if (towardStar.*axis != 0) {
            const double enter = lower / (towardStar.*axis);
            const double leave = upper / (towardStar.*axis);
            nearMeters = std::max(nearMeters, std::min(enter, leave));
            farMeters = std::min(farMeters, std::max(enter, leave));
        } else if (lower > 0 || upper < 0) {
            return false;
        }
    }
    return nearMeters <= farMeters;
}

// Only secondary stellar rays can start beyond the actual receivers. Never spend the
// direct shadow budget on a triangle that crosses only the expanded bounds.
Key selectionKey(const engine::terrainDetail::Triangle& triangle, world::SpaceBox receivers, Vector3Double towardStar) {
    constexpr double reachMeters = 1;
    const auto& [first, second, third] = triangle.cornersMeters;
    const auto normal = triangle.outward;
    Vector3Double positive{};
    world::SpaceBox difference{};
    double squared = 0;
    for (auto axis : world::coordinateAxes) {
        positive.*axis = (normal.*axis >= 0 ? receivers.upperMeters : receivers.lowerMeters).*axis;
        difference.lowerMeters.*axis = std::min({first.*axis, second.*axis, third.*axis}) - receivers.upperMeters.*axis;
        difference.upperMeters.*axis = std::max({first.*axis, second.*axis, third.*axis}) - receivers.lowerMeters.*axis;
        const double gap = std::max({0., difference.lowerMeters.*axis, -(difference.upperMeters.*axis)});
        squared += gap * gap;
    }
    const double separation = world::computeDotProduct(normal, world::subtractVectors(positive, first));
    const bool entering = world::computeDotProduct(normal, towardStar) < 0;
    const auto blocker = [&](Role role) {
        const auto area =
            world::computeCrossProduct(world::subtractVectors(second, first), world::subtractVectors(third, first));
        return Key{role, -std::abs(world::computeDotProduct(area, towardStar))};
    };
    if (entering && separation > 0 && crossesBeam(difference, towardStar, 0)) {
        return blocker(Role::directBlocker);
    }
    if (squared <= reachMeters * reachMeters && separation > 0) {
        return {Role::neighbour, squared};
    }
    if (entering && separation > -reachMeters && crossesBeam(difference, towardStar, reachMeters)) {
        return blocker(Role::indirectBlocker);
    }
    return {Role::irrelevant, 0};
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
    using Candidate = std::pair<Key, std::size_t>;
    std::array<Candidate, maximumLightTriangles> selected;
    std::size_t count = 0;
    for (std::size_t index = 0; index < surfaces.size(); ++index) {
        const auto key =
            surfaces.size() <= selected.size() ? Key{} : selectionKey(surfaces[index].triangle, receivers, towardStar);
        if (key.first == Role::irrelevant) {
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
