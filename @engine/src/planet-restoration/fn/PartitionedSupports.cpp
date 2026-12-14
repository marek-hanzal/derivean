#include "planet-restoration/fn/PartitionedSupports.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <limits>
#include <map>
#include <optional>
#include <set>

namespace derivean::engine::planetRestoration {
namespace {
using Position = std::array<double, 3>;
using Edge = std::array<Position, 2>;
using Corners = std::array<Position, 4>;
using Incidence = std::map<Position, std::set<std::size_t>>;
using Siblings = std::pair<std::size_t, std::size_t>;

bool sameComposition(const world::MaterialFields& fields, Siblings pair, double tolerance) {
    const auto left = world::pointComponents(fields, pair.first);
    const auto right = world::pointComponents(fields, pair.second);
    const auto leftMass = world::componentMassKilograms(left);
    const auto rightMass = world::componentMassKilograms(right);
    return std::ranges::equal(left, right, [&](const auto& original, const auto& other) {
        return original.component == other.component &&
               std::abs(original.kilograms / leftMass - other.kilograms / rightMass) <= tolerance;
    });
}

// bisectMaterialVolume replaces the higher slot in the retained child and the lower in the appended one.
// The inserted vertex may have moved off the original segment. Its identity survives at both slots.
std::optional<Edge> splitEdge(const Corners& retained, const Corners& appended, Position inserted) {
    const auto first = std::ranges::find(appended, inserted);
    const auto second = std::ranges::find(retained, inserted);
    if (first == appended.end() || second == retained.end()) {
        return std::nullopt;
    }
    const auto lower = static_cast<std::size_t>(first - appended.begin());
    const auto upper = static_cast<std::size_t>(second - retained.begin());
    if (lower >= upper || retained[lower] == appended[upper]) {
        return std::nullopt;
    }
    for (std::size_t corner = 0; corner < 4; ++corner) {
        if (corner != lower && corner != upper && retained[corner] != appended[corner]) {
            return std::nullopt;
        }
    }
    Edge edge{retained[lower], appended[upper]};
    std::ranges::sort(edge);
    return edge;
}

std::optional<Edge> sharedEdge(const Incidence& owners, std::span<const Corners> corners, Position inserted,
                               std::size_t initialPointCount, std::vector<Siblings>& pairs) {
    const auto& incident = owners.at(inserted);
    if (incident.empty() || incident.size() % 2 != 0) {
        return {};
    }
    // A conforming repair splits every owner of this edge at once. S09e visits those owners in
    // ascending index order, retaining the lower half of these slots and appending the upper half.
    auto retained = incident.begin();
    auto appended = std::next(retained, static_cast<std::ptrdiff_t>(incident.size() / 2));
    std::optional<Edge> common;
    for (; appended != incident.end(); ++appended, ++retained) {
        if (*appended < initialPointCount) {
            return {};
        }
        const auto edge = splitEdge(corners[*retained], corners[*appended], inserted);
        if (!edge || (common && *common != *edge)) {
            return {};
        }
        common = edge;
        pairs.emplace_back(*retained, *appended);
    }
    // A missing pair can leave an intact copy of the bisected edge in the same fan.
    for (const auto point : owners.at(common->front())) {
        if (owners.at(common->back()).contains(point)) {
            return {};
        }
    }
    return common;
}

void foldEdge(Incidence& owners, std::span<Corners> corners, Position inserted, std::span<const Siblings> pairs) {
    for (const auto& [retained, appended] : pairs) {
        for (std::size_t corner = 0; corner < 4; ++corner) {
            const auto position = corners[appended][corner];
            owners.at(position).erase(appended);
            if (corners[retained][corner] == inserted) {
                corners[retained][corner] = position;
                owners.at(position).insert(retained);
            }
        }
        corners[appended] = {};
    }
    owners.erase(inserted);
}
} // namespace

std::expected<void, std::string> checkPartition(const world::MaterialFields& fields,
                                                std::span<const std::size_t> layers, std::size_t initialPointCount) {
    const auto count = fields.extents.size();
    if (count < initialPointCount || count != layers.size()) {
        return std::unexpected("Incomplete S09e motion partition");
    }
    if (count == initialPointCount) {
        return {};
    }
    // Check incidence on a private copy only. No parent is ever used to evaluate a physical property.
    std::vector<Corners> corners(count);
    Incidence owners;
    for (std::size_t point = 0; point < count; ++point) {
        for (std::size_t corner = 0; corner < 4; ++corner) {
            const auto& [coordinateX, coordinateY, coordinateZ] = fields.extents[point].cornersMeters[corner];
            const Position position{coordinateX, coordinateY, coordinateZ};
            corners[point][corner] = position;
            owners[position].insert(point);
        }
    }
    // A common homogeneous parent gives identical component shares. Allow one rounding of each
    // mass per generation on both lineages, plus two compensated totals and two divisions.
    const auto tolerance =
        (8 + 2 * static_cast<double>(count - initialPointCount)) * std::numeric_limits<double>::epsilon();
    for (std::size_t end = count; end > initialPointCount; --end) {
        const auto point = end - 1;
        if (corners[point] == Corners{}) {
            continue;
        }
        std::array<std::optional<Edge>, 3> edges;
        std::array<std::vector<Siblings>, 3> pairings;
        for (std::size_t lower = 0; lower < edges.size(); ++lower) {
            edges[lower] = sharedEdge(owners, corners, corners[point][lower], initialPointCount, pairings[lower]);
        }
        // A transverse split can leave both generations locally pairable. A vertex used as an
        // endpoint of another split predates it and must survive until that split is folded.
        std::optional<std::size_t> selected;
        for (std::size_t lower = 0; lower < edges.size(); ++lower) {
            const auto usedByAnotherSplit = [&](const auto& edge) {
                return edge && std::ranges::contains(*edge, corners[point][lower]);
            };
            if (!edges[lower] || std::ranges::any_of(edges, usedByAnotherSplit)) {
                continue;
            }
            if (selected) {
                return std::unexpected(std::format("Ambiguous S09e motion edge at point {}", point));
            }
            selected = lower;
        }
        if (!selected) {
            return std::unexpected(std::format("Incomplete S09e motion edge at point {}", point));
        }
        const auto inserted = corners[point][*selected];
        const auto& pairs = pairings[*selected];
        for (const auto& pair : pairs) {
            if (layers[pair.first] != layers[pair.second] || !sameComposition(fields, pair, tolerance)) {
                return std::unexpected(std::format("Inconsistent S09e layer or composition at point {}", pair.second));
            }
        }
        foldEdge(owners, corners, inserted, pairs);
    }
    return {};
}
} // namespace derivean::engine::planetRestoration
