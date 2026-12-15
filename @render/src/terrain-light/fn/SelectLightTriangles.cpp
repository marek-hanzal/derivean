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
    // A close emitter remains local even when it also intercepts the stellar beam.
    if (squared <= reachMeters * reachMeters && separation > 0) {
        return {Role::neighbour, squared};
    }
    if (entering && separation > 0 && crossesBeam(difference, towardStar, 0)) {
        return blocker(Role::directBlocker);
    }
    if (entering && separation > -reachMeters && crossesBeam(difference, towardStar, reachMeters)) {
        return blocker(Role::indirectBlocker);
    }
    return {Role::irrelevant, 0};
}

using Candidate = std::pair<Key, std::size_t>;
using Candidates = std::array<Candidate, maximumLightTriangles>;

void retain(Candidates& candidates, std::size_t& count, Candidate candidate) {
    if (count == candidates.size()) {
        if (candidate >= candidates.front()) {
            return;
        }
        std::ranges::pop_heap(candidates);
        --count;
    }
    candidates[count++] = candidate;
    std::push_heap(candidates.begin(), candidates.begin() + count);
}

void choose(std::span<const LightSurface> surfaces, world::SpaceBox receivers, Vector3Double towardStar, auto append) {
    Candidates direct, other;
    std::size_t directCount = 0, otherCount = 0, neighbours = 0;
    for (std::size_t index = 0; index < surfaces.size(); ++index) {
        const auto key = selectionKey(surfaces[index].triangle, receivers, towardStar);
        if (key.first == Role::directBlocker) {
            retain(direct, directCount, {key, index});
        } else if (key.first != Role::irrelevant) {
            if (key.first == Role::neighbour) {
                ++neighbours;
            }
            retain(other, otherCount, {key, index});
        }
    }
    // Leave room for one complete eight-triangle corner even under a stack of redundant
    // stellar blockers. Spare slots stay available to the other paths.
    constexpr std::size_t neighbourReserve = 8;
    const auto take = [&](Candidates& candidates, std::size_t count, std::size_t limit) {
        while (count > limit) {
            std::pop_heap(candidates.begin(), candidates.begin() + count);
            --count;
        }
        for (std::size_t index = 0; index < count; ++index) {
            append(surfaces[candidates[index].second]);
        }
        return count;
    };
    const auto taken = take(direct, directCount, maximumLightTriangles - std::min(neighbours, neighbourReserve));
    take(other, otherCount, maximumLightTriangles - taken);
}
} // namespace

void selectLightTriangles(VoxelPassLighting& lighting, std::span<const LightSurface> surfaces,
                          Vector3Double originMeters, world::SpaceBox receivers) {
    std::size_t count = 0;
    const auto append = [&](const LightSurface& surface) {
        const auto& [triangle, material] = surface;
        const auto& [first, second, third] = triangle.cornersMeters;
        const auto normal = triangle.outward;
        lighting.surfaces[count++] = {passComponents(world::subtractVectors(first, originMeters), normal.coordinateX),
                                      passComponents(world::subtractVectors(second, first), normal.coordinateY),
                                      passComponents(world::subtractVectors(third, first), normal.coordinateZ),
                                      material.reflectanceAndRoughness, material.emissionAndGloss};
    };
    if (surfaces.size() <= maximumLightTriangles) {
        std::ranges::for_each(surfaces, append);
    } else {
        const auto& beam = lighting.directionAndIrradiance;
        const Vector3Double towardStar = beam[3] > 0 ? Vector3Double{beam[0], beam[1], beam[2]} : Vector3Double{};
        choose(surfaces, receivers, towardStar, append);
    }
    lighting.towardCamera[3] = static_cast<float>(count);
}
} // namespace derivean::render
