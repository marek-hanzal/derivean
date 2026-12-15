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

enum class Role { directBlocker, neighbour, indirectBlocker };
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
void rankSurface(const engine::terrainDetail::Triangle& triangle, world::SpaceBox receivers, Vector3Double towardStar,
                 auto add) {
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
    // A close surface can be both a local source and a stellar blocker. Let it compete
    // independently in both lists, even if it is too far to win the local comparison.
    const bool local = squared <= reachMeters * reachMeters && separation > 0;
    if (local) {
        add(Role::neighbour, squared);
    }
    if (!entering || separation <= -reachMeters) {
        return;
    }
    const bool direct = separation > 0 && crossesBeam(difference, towardStar, 0);
    if (direct || (!local && crossesBeam(difference, towardStar, reachMeters))) {
        const auto area =
            world::computeCrossProduct(world::subtractVectors(second, first), world::subtractVectors(third, first));
        add(direct ? Role::directBlocker : Role::indirectBlocker,
            -std::abs(world::computeDotProduct(area, towardStar)));
    }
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
        rankSurface(surfaces[index].triangle, receivers, towardStar, [&](Role role, double score) {
            const Candidate candidate{{role, score}, index};
            if (role == Role::directBlocker) {
                retain(direct, directCount, candidate);
            } else {
                if (role == Role::neighbour) {
                    ++neighbours;
                }
                retain(other, otherCount, candidate);
            }
        });
    }
    const auto blockers = std::span(direct).first(directCount);
    const auto remaining = std::span(other).first(otherCount);
    std::ranges::sort_heap(blockers);
    std::ranges::sort_heap(remaining);
    // Keep room for the eight interacting triangles of one perpendicular corner.
    // Unused slots and overlaps remain available to either group.
    constexpr std::size_t neighbourReserve = 8;
    const auto reserved = std::min(neighbours, neighbourReserve);
    std::array<std::size_t, maximumLightTriangles> chosen;
    std::size_t count = 0;
    const auto take = [&](std::span<const Candidate> candidates) {
        for (const auto& candidate : candidates) {
            if (count == chosen.size()) {
                break;
            }
            const auto index = candidate.second;
            if (!std::ranges::contains(std::span(chosen).first(count), index)) {
                chosen[count++] = index;
                append(surfaces[index]);
            }
        }
    };
    take(remaining.first(reserved));
    take(blockers);
    take(remaining.subspan(reserved));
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
