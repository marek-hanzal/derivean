#pragma once
#include "flight-coverage/schema/CoverageGrid.hpp"
#include <algorithm>
#include <bit>
#include <iterator>
#include <limits>
#include <utility>

namespace derivean::render::flightCoverage {
static_assert(FlightCoverageBudget::tileEdgePixels == std::numeric_limits<std::uint16_t>::digits);

inline std::uint32_t columnsInTile(std::uint32_t first, std::uint32_t width) {
    return ((1U << width) - 1U) << first;
}

inline void includeFootprint(engine::camera::FlightViewport& footprint, engine::camera::FlightViewport crop) {
    if (!footprint.widthPixels) {
        footprint = crop;
        return;
    }
    const auto left = std::min(footprint.leftPixels, crop.leftPixels);
    const auto top = std::min(footprint.topPixels, crop.topPixels);
    const auto right = std::max(footprint.leftPixels + footprint.widthPixels, crop.leftPixels + crop.widthPixels);
    const auto bottom = std::max(footprint.topPixels + footprint.heightPixels, crop.topPixels + crop.heightPixels);
    footprint = {left, top, right - left, bottom - top};
}

inline void includeSupport(CoverageTile& tile, engine::camera::FlightViewport crop) {
    constexpr auto edge = FlightCoverageBudget::tileEdgePixels;
    const auto [left, top, width, height] = crop;
    const auto mask = columnsInTile(left % edge, width);
    for (auto line = top % edge; line < top % edge + height; ++line) {
        tile.support[line] |= mask;
    }
    includeFootprint(tile.footprint, crop);
}

// Only a projected native bound reaching the crop requires a per-pixel proof.
// Remove every pixel the native pass may write, including the projection guard.
inline bool retainUncovered(CoverageTile& tile, engine::camera::FlightViewport bounds) {
    constexpr auto edge = FlightCoverageBudget::tileEdgePixels;
    const auto [left, top, width, height] = tile.footprint;
    const auto first = std::max(left, bounds.leftPixels);
    const auto last = std::min(left + width, bounds.leftPixels + bounds.widthPixels);
    const auto upper = std::max(top, bounds.topPixels);
    const auto lower = std::min(top + height, bounds.topPixels + bounds.heightPixels);
    const auto mask = columnsInTile(first % edge, last - first);
    tile.split = true;
    for (auto line = upper; line < lower; ++line) {
        auto& row = tile.support[line % edge];
        tile.nativeOverlap |= (row & mask) != 0;
        row &= ~mask;
    }
    return std::ranges::any_of(tile.support, [](auto row) {
        return row != 0;
    });
}

// One current envelope precedes the merged history at this grid index.
// After native subtraction it owns either its whole unsplit crop or just
// the surviving support bits. Subtract that ownership exactly once.
inline void reserveCurrent(CoverageGrid& grid, decltype(CoverageGrid::tiles)::iterator current) {
    auto prior = std::next(current);
    if (prior == grid.tiles.end() || prior->first != current->first) {
        return;
    }
    if (!current->second.split) {
        includeSupport(current->second, current->second.footprint);
    }
    const auto& owned = current->second.support;
    auto& request = prior->second;
    for (std::size_t row = 0; row < owned.size(); ++row) {
        request.split |= (request.support[row] & owned[row]) != 0;
        request.support[row] &= ~static_cast<unsigned>(owned[row]);
    }
}

// Extract disjoint runs from the selected pixels left after all native faces.
// Each run is independently paired with the current S01 buffers in bindRegions.
inline void splitSupport(CoverageGrid& grid) {
    constexpr auto edge = FlightCoverageBudget::tileEdgePixels;
    for (auto entry = grid.tiles.begin(); entry != grid.tiles.end();) {
        if (!entry->second.departed) {
            reserveCurrent(grid, entry);
        }
        if (!entry->second.split) {
            ++entry;
            continue;
        }
        const auto index = entry->first;
        auto tile = std::move(entry->second);
        entry = grid.tiles.erase(entry);
        if (tile.nativeOverlap) {
            grid.plan.nativeExcludedTiles.push_back(index);
        }
        const auto left = static_cast<std::uint32_t>(index % grid.columns) * edge;
        const auto top = static_cast<std::uint32_t>(index / grid.columns) * edge;
        for (std::uint32_t row = 0; row < edge; ++row) {
            while (tile.support[row]) {
                if (grid.plan.tileVisits == grid.visitLimit) {
                    grid.plan.budgetExceeded = true;
                    grid.plan.budgetExcludedTiles.push_back(index);
                    tile.support.fill(0);
                    break;
                }
                ++grid.plan.tileVisits;
                const auto first = static_cast<std::uint32_t>(std::countr_zero(tile.support[row]));
                const auto width =
                    static_cast<std::uint32_t>(std::countr_one(static_cast<unsigned>(tile.support[row]) >> first));
                const auto mask = columnsInTile(first, width);
                auto bottom = row;
                while (bottom < edge && (tile.support[bottom] & mask) == mask) {
                    tile.support[bottom++] &= ~mask;
                }
                CoverageTile piece{};
                piece.footprint = {left + first, top + row, width, bottom - row};
                piece.departed = tile.departed;
                // Keep the new piece behind the iterator so it cannot claim pixels a second time.
                grid.tiles.emplace_hint(entry, index, std::move(piece));
            }
        }
    }
}
} // namespace derivean::render::flightCoverage
