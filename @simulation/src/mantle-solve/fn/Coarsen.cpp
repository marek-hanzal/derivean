#include "mantle-solve/fn/LayeredSystem.hpp"

#include <algorithm>
#include <numeric>
#include <unordered_map>

namespace derivean::simulation::mantle {
namespace {

Stencil connectivity(std::size_t count, std::size_t depths, std::vector<std::size_t> neighbour) {
    Stencil level;
    level.depths = depths;
    level.neighbour = std::move(neighbour);
    level.firstSide.resize(count + 1);
    for (auto column : level.neighbour) {
        ++level.firstSide[column + 1];
    }
    std::partial_sum(level.firstSide.begin(), level.firstSide.end(), level.firstSide.begin());
    auto cursor = level.firstSide;
    level.sides.resize(level.neighbour.size());
    for (std::size_t side = 0; side < level.sides.size(); ++side) {
        level.sides[cursor[level.neighbour[side ^ 1U]]++] = side;
    }
    const auto size = count * depths;
    level.storage.resize(size);
    level.above.resize(size);
    level.below.resize(size);
    level.incoming.resize(level.sides.size() * depths);
    level.inversePivot.resize(size);
    level.lowerFactor.resize(size);
    level.upperFactor.resize(size);
    level.residual.resize(size);
    level.correction.resize(size);
    level.load.resize(size);
    return level;
}

// Horizontal aggregation for the linear algebra only. Keep the tightly
// coupled radial lines intact. No material or time step lives on these levels.
Stencil aggregate(Stencil& fine) {
    const auto columns = fine.firstSide.size() - 1;
    auto& parent = fine.parentColumn;
    parent.assign(columns, columns);
    std::size_t count = 0;
    for (std::size_t column = 0; column < columns; ++column) {
        if (parent[column] != columns) {
            continue;
        }
        parent[column] = count;
        for (auto cursor = fine.firstSide[column]; cursor < fine.firstSide[column + 1]; ++cursor) {
            auto& neighbour = parent[fine.neighbour[fine.sides[cursor]]];
            if (neighbour == columns) {
                neighbour = count;
            }
        }
        ++count;
    }
    std::vector<std::size_t> neighbour;
    std::unordered_map<std::size_t, std::size_t> edges;
    fine.parentSide.resize(fine.sides.size());
    for (std::size_t side = 0; side < fine.sides.size(); side += 2) {
        const auto first = parent[fine.neighbour[side + 1]];
        const auto second = parent[fine.neighbour[side]];
        if (first == second) {
            fine.parentSide[side] = fine.parentSide[side + 1] = fine.sides.size();
            continue;
        }
        const auto [low, high] = std::minmax(first, second);
        const auto [entry, added] = edges.emplace(low * count + high, neighbour.size());
        if (added) {
            neighbour.push_back(high);
            neighbour.push_back(low);
        }
        fine.parentSide[side] = entry->second + (first == high);
        fine.parentSide[side + 1] = fine.parentSide[side] ^ 1U;
    }
    return connectivity(count, fine.depths, std::move(neighbour));
}

} // namespace

Levels makeLevels(const sphere::VoronoiSphereGrid& grid, std::size_t depths) {
    std::vector<std::size_t> neighbours;
    neighbours.reserve(grid.edges.size() * 2);
    for (const auto& edge : grid.edges) {
        if (!validSide(edge, grid.totalCellCount)) {
            return {};
        }
        neighbours.push_back(edge.secondCellIndex);
        neighbours.push_back(edge.firstCellIndex);
    }
    Levels levels;
    levels.push_back(connectivity(grid.totalCellCount, depths, std::move(neighbours)));
    while (levels.back().firstSide.size() > 2) {
        auto coarse = aggregate(levels.back());
        if (coarse.firstSide.size() >= levels.back().firstSide.size()) {
            return {};
        }
        levels.push_back(std::move(coarse));
    }
    return levels;
}

} // namespace derivean::simulation::mantle
