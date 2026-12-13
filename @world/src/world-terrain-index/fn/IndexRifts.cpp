#include "world-terrain-index/fn/IndexRifts.hpp"

#include "world-face/fn/FaceParts.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-terrain/fn/BuildTerrain.hpp"
#include "world-terrain/fn/RiftSection.hpp"

#include <algorithm>
#include <limits>
#include <numbers>
#include <numeric>

namespace derivean::world {
namespace {

bool validRift(const TerrainRift& rift, double radius) {
    const auto& [normal, strike, up] = rift.frame.axes;
    const auto unit = [](Vector3Double vector) {
        return std::abs(computeVectorLengthSquared(vector) - 1.) <= projectionRoundoff;
    };
    const auto orientation = computeCrossProduct(normal, strike);
    return unit(normal) && unit(strike) && unit(up) &&
           std::abs(computeDotProduct(normal, strike)) <= projectionRoundoff &&
           computeVectorLength(subtractVectors(orientation, up)) <= projectionRoundoff &&
           computeVectorLength(subtractVectors(scaleVector(up, radius), rift.frame.originMeters)) <=
               projectionRoundoff * radius &&
           rift.halfLengthMeters > 0. && rift.halfLengthMeters < radius && rift.tipLengthMeters >= 0. &&
           rift.tipLengthMeters <= rift.halfLengthMeters && rift.halfMouthMeters >= 0. &&
           rift.halfBaseMeters >= rift.halfMouthMeters && rift.flankWidthMeters > 0. &&
           rift.halfBaseMeters <= riftHalfWidthMeters(rift) && riftHalfWidthMeters(rift) < radius &&
           rift.overlapMeters >= 0. && std::isfinite(rift.overlapMeters) && std::isfinite(rift.halfStepMeters) &&
           std::isfinite(riftOpeningSquareMeters(rift));
}

// Chord distance is bounded by the sum of the strike arc and the
// transverse arc. For 0 <= t <= 1, asin(t) <= (pi / 2) t.
double reachMeters(const TerrainRift& rift) {
    return rift.halfLengthMeters + std::numbers::pi / 2. * riftHalfWidthMeters(rift);
}

bool mayCross(const std::array<Vector3Double, 4>& corners, unsigned edge, Vector3Double center, double reach) {
    const auto begin = corners[edge];
    const auto normal = computeCrossProduct(begin, subtractVectors(corners[(edge + 1) % 4], begin));
    const auto distance = computeDotProduct(normal, subtractVectors(center, begin));
    return distance * distance <= reach * reach * computeVectorLengthSquared(normal);
}

// Only the domains assigned to two different contacts can conflict.
// Share the available distance in proportion to each undepleted span.
// Compute all bounds before shortening any span, independently of order.
bool separateContacts(Terrain& terrain) {
    std::vector<double> factors(terrain.rifts.size(), 1.);
    for (std::size_t cell = 0; cell + 1 < terrain.offsets.size(); ++cell) {
        const auto indices = terrainRiftIndices(terrain, static_cast<std::uint32_t>(cell));
        for (std::size_t second = 1; second < indices.size(); ++second) {
            const auto next = indices[second];
            const auto& other = terrain.rifts[next];
            for (std::size_t first = 0; first < second; ++first) {
                const auto index = indices[first];
                const auto& rift = terrain.rifts[index];
                const auto difference = subtractVectors(rift.frame.originMeters, other.frame.originMeters);
                const double squared = computeVectorLengthSquared(difference);
                const double range = reachMeters(rift) + reachMeters(other);
                if (squared < range * range) {
                    const double factor = std::sqrt(squared) / range;
                    if (!(factor > 0.)) {
                        return false;
                    }
                    factors[index] = std::min(factors[index], factor);
                    factors[next] = std::min(factors[next], factor);
                }
            }
        }
    }
    for (std::size_t index = 0; index < factors.size(); ++index) {
        const double factor = factors[index];
        if (factor < 1.) {
            auto& rift = terrain.rifts[index];
            rift.halfLengthMeters *= factor;
            rift.tipLengthMeters *= factor;
            rift.halfMouthMeters *= factor;
            rift.halfBaseMeters *= factor;
            rift.overlapMeters *= factor;
            rift.halfStepMeters *= factor;
            rift.flankWidthMeters *= factor;
        }
    }
    return true;
}

} // namespace

bool indexRifts(Terrain& terrain, const WorldGrid& grid) {
    if (terrain.rifts.size() > grid.totalCellCount || grid.cellPolygonCornerDirections.size() != grid.totalCellCount) {
        return false;
    }
    const auto count = grid.totalCellCount;
    auto& offsets = terrain.offsets;
    offsets.assign(count + 1, 0);
    std::vector<std::pair<std::uint32_t, std::uint32_t>> intersections;
    intersections.reserve(terrain.rifts.size());
    std::vector<std::uint32_t> visited(count, std::numeric_limits<std::uint32_t>::max());
    std::vector<std::uint32_t> pending;
    // Corner order on the sphere is low row, high column, high row, low column.
    constexpr std::array sides{2U, 1U, 3U, 0U};
    for (std::uint32_t index = 0; index < terrain.rifts.size(); ++index) {
        const auto& rift = terrain.rifts[index];
        if (!validRift(rift, grid.planetRadiusMeters)) {
            return false;
        }
        const auto center = rift.frame.axes[2];
        const auto origin = locateSurfaceCell(grid, center);
        if (origin >= count) {
            return false;
        }
        pending.push_back(origin);
        visited[origin] = index;
        const double reach = reachMeters(rift) / grid.planetRadiusMeters + projectionRoundoff;
        while (!pending.empty()) {
            const auto cell = pending.back();
            pending.pop_back();
            intersections.emplace_back(cell, index);
            ++offsets[cell];
            const auto& corners = grid.cellPolygonCornerDirections[cell];
            for (unsigned edge = 0; edge < 4; ++edge) {
                if (mayCross(corners, edge, center, reach)) {
                    const auto neighbor = surfaceNeighbors(grid, cell)[sides[edge]];
                    if (visited[neighbor] != index) {
                        pending.push_back(neighbor);
                        visited[neighbor] = index;
                    }
                }
            }
        }
    }
    if (intersections.size() > std::numeric_limits<std::uint32_t>::max()) {
        return false;
    }
    std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
    terrain.indices.resize(intersections.size());
    for (const auto& [cell, index] : intersections) {
        terrain.indices[--offsets[cell]] = index;
    }
    return separateContacts(terrain);
}

} // namespace derivean::world
