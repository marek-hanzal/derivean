#include "mantle-solve/fn/LayeredSystem.hpp"

#include "mantle-solve/service/ColumnTeam.hpp"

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
    // Keep fine column order within each coarse sum.
    fine.firstChild.resize(count + 1);
    for (auto index : parent) {
        ++fine.firstChild[index + 1];
    }
    std::partial_sum(fine.firstChild.begin(), fine.firstChild.end(), fine.firstChild.begin());
    auto cursor = fine.firstChild;
    fine.children.resize(columns);
    for (std::size_t column = 0; column < columns; ++column) {
        fine.children[cursor[parent[column]]++] = column;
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

// Every face orders its two columns as in the serial sweep. A wave
// contains no neighbours, so a whole wave may run in either direction.
void assignColumnTeam(Stencil& level, const std::shared_ptr<ColumnTeam>& team) {
    level.team = team;
    const auto count = level.firstSide.size() - 1;
    if (!team || !count) {
        return;
    }
    std::vector<std::size_t> wave(count);
    for (std::size_t column = 0; column < count; ++column) {
        for (auto cursor = level.firstSide[column]; cursor < level.firstSide[column + 1]; ++cursor) {
            const auto neighbour = level.neighbour[level.sides[cursor]];
            if (neighbour < column) {
                wave[column] = std::max(wave[column], wave[neighbour] + 1);
            }
        }
    }
    auto& starts = level.waveStarts;
    starts.assign(*std::ranges::max_element(wave) + 2, 0);
    for (auto group : wave) {
        ++starts[group + 1];
    }
    std::partial_sum(starts.begin(), starts.end(), starts.begin());
    auto cursor = starts;
    level.sweepColumns.resize(count);
    for (std::size_t column = 0; column < count; ++column) {
        level.sweepColumns[cursor[wave[column]]++] = column;
    }
}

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
    // Bound this private solve to half the reported cores, including
    // the planet worker. Keep small coarse grids on that worker alone.
    constexpr unsigned maximumParticipants = 8;
    constexpr std::size_t minimumParallelRows = 50000;
    const auto participants = std::min(maximumParticipants, std::thread::hardware_concurrency() / 2);
    if (participants > 1) {
        std::shared_ptr<ColumnTeam> team;
        for (auto& level : levels) {
            if (level.storage.size() < minimumParallelRows) {
                break;
            }
            if (!team) {
                team = std::make_shared<ColumnTeam>(participants);
            }
            assignColumnTeam(level, team);
        }
    }
    return levels;
}

} // namespace derivean::simulation::mantle
