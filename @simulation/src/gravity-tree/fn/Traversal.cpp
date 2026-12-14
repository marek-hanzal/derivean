#include "gravity-tree/fn/Multipoles.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include <algorithm>
#include <numeric>

namespace derivean::simulation::gravity::tree {
namespace {
using world::Vector3Double;

// A shared diagonal gives adjoining tetrahedra the same spatial key.
// Physical bounds and moments always use the full volumes.
Vector3Double partitionPoint(const world::MaterialVolume& volume) {
    double longestSquared = 0;
    Vector3Double midpoint{};
    const auto& corners = volume.cornersMeters;
    for (std::size_t first = 0; first < corners.size(); ++first) {
        for (std::size_t second = first + 1; second < corners.size(); ++second) {
            const auto displacement = subtractVectors(corners[second], corners[first]);
            const auto squared = computeVectorLengthSquared(displacement);
            if (squared > longestSquared) {
                longestSquared = squared;
                midpoint = scaleVector(addVectors(corners[first], corners[second]), 0.5);
            }
        }
    }
    return midpoint;
}

std::size_t divide(std::span<std::size_t> members, std::span<const Vector3Double> positions) {
    const std::array axes{&Vector3Double::coordinateX, &Vector3Double::coordinateY, &Vector3Double::coordinateZ};
    auto selected = axes.front();
    double width = 0;
    for (const auto axis : axes) {
        const auto bounds = std::ranges::minmax(members, {}, [&](auto index) {
            return positions[index].*axis;
        });
        const double extent = positions[bounds.max].*axis - positions[bounds.min].*axis;
        if (extent > width) {
            width = extent;
            selected = axis;
        }
    }
    const auto coordinate = [&](std::size_t index) {
        return positions[index].*selected;
    };
    const auto median = members.size() / 2;
    std::ranges::nth_element(members, members.begin() + median, [&](auto first, auto second) {
        return std::pair{coordinate(first), first} < std::pair{coordinate(second), second};
    });
    const double pivot = coordinate(members[median]);
    const auto lower = std::ranges::partition(members, [&](auto index) {
                           return coordinate(index) < pivot;
                       }).begin();
    const auto upper = std::partition(lower, members.end(), [&](auto index) {
        return coordinate(index) == pivot;
    });
    const auto boundary =
        median - std::size_t(lower - members.begin()) < std::size_t(upper - members.begin()) - median ? lower : upper;
    const auto count = std::size_t(boundary - members.begin());
    if (count > members.size() / 4 && members.size() - count > members.size() / 4) {
        return count;
    }
    std::ranges::sort(lower, upper);
    return median;
}

std::size_t build(std::vector<GravityNode>& nodes, std::span<std::size_t> members,
                  std::span<const Vector3Double> positions, std::span<const GravityBody> bodies) {
    const auto root = nodes.size();
    nodes.emplace_back().members = members;
    constexpr std::size_t leafCapacity = 8;
    if (members.size() > leafCapacity) {
        const auto count = divide(members, positions);
        const auto left = build(nodes, members.first(count), positions, bodies);
        const auto right = build(nodes, members.subspan(count), positions, bodies);
        nodes[root].left = left;
        nodes[root].right = right;
    } else {
        std::ranges::sort(members);
    }
    if (root != 0) {
        prepareNode(nodes[root], bodies);
    }
    return root;
}

Status visit(std::span<GravityNode> nodes, std::size_t first, std::size_t second, GravityTotals& totals) {
    auto& left = nodes[first];
    auto& right = nodes[second];
    if (first == second && left.left != 0) {
        if (auto status = visit(nodes, left.left, left.left, totals); !status) {
            return status;
        }
        if (auto status = visit(nodes, left.right, left.right, totals); !status) {
            return status;
        }
        return visit(nodes, left.left, left.right, totals);
    }
    if (first != second && interactIfSeparated(left, right)) {
        ++totals.statistics.mutualInteractions;
        totals.statistics.representedPairs += left.members.size() * right.members.size();
        return {};
    }
    if (left.left != 0 || right.left != 0) {
        // Zero marks an unprepared node. Open it first, keeping the left side on ties.
        const bool preferRight =
            left.radiusMeters > 0 && (right.radiusMeters == 0 || right.radiusMeters > left.radiusMeters);
        if (right.left != 0 && (left.left == 0 || preferRight)) {
            return visit(nodes, second, first, totals);
        }
        if (auto status = visit(nodes, left.left, second, totals); !status) {
            return status;
        }
        return visit(nodes, left.right, second, totals);
    }
    for (const auto source : left.members) {
        for (const auto partner : right.members) {
            if (first == second && partner < source) {
                continue;
            }
            if (auto status = directInteraction(totals, std::min(source, partner), std::max(source, partner));
                !status) {
                return status;
            }
        }
    }
    return {};
}
} // namespace

Status traverse(GravityTotals& totals) {
    std::vector<std::size_t> members(totals.bodies.size());
    std::iota(members.begin(), members.end(), std::size_t{});
    std::vector<Vector3Double> positions;
    positions.reserve(members.size());
    for (const auto& volume : totals.mechanics.field->fields->extents) {
        positions.push_back(partitionPoint(volume));
    }
    std::vector<GravityNode> nodes;
    nodes.reserve(members.size() / 2);
    build(nodes, members, positions, totals.bodies);
    if (auto status = visit(nodes, 0, 0, totals); !status) {
        return status;
    }
    for (const auto& node : nodes) {
        if (node.active) {
            if (auto status = applyField(node, totals); !status) {
                return status;
            }
        }
    }
    return {};
}
} // namespace derivean::simulation::gravity::tree
