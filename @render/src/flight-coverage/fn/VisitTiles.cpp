#include "flight-coverage/fn/VisitTiles.hpp"
#include "flight-coverage/fn/ClassifySupport.hpp"
#include "flight-coverage/fn/TileSupport.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::render::flightCoverage {
namespace {
constexpr auto edge = FlightCoverageBudget::tileEdgePixels;

bool chargeVisit(CoverageGrid& grid) {
    if (grid.plan.tileVisits == grid.visitLimit) {
        grid.plan.budgetExceeded = true;
        return false;
    }
    ++grid.plan.tileVisits;
    return true;
}

std::size_t coordinate(double pixels, std::uint32_t extent) {
    return static_cast<std::size_t>(std::clamp(pixels, 0., extent - 1.)) / edge;
}

// Intersect the convex triangle with this padded horizontal strip. Extrema are at
// retained vertices or edge crossings (Sutherland and Hodgman, docs/credits.md).
// A long diagonal visits its narrow strip, not every tile in the enclosing rectangle.
std::pair<double, double> strip(const ProjectedTriangle& triangle, double top, double bottom) {
    const auto& horizontal = triangle.horizontal;
    const auto& vertical = triangle.vertical;
    double left = std::numeric_limits<double>::infinity(), right = -left;
    const auto include = [&](double value) {
        left = std::min(left, value);
        right = std::max(right, value);
    };
    for (std::size_t vertex = 0; vertex < 3; ++vertex) {
        const auto next = (vertex + 1) % 3;
        const double first = vertical[vertex], last = vertical[next];
        if (first >= top && first <= bottom) {
            include(horizontal[vertex]);
        }
        for (const double line : {top, bottom}) {
            if ((first < line && last > line) || (first > line && last < line)) {
                include(std::lerp(horizontal[vertex], horizontal[next], (line - first) / (last - first)));
            }
        }
    }
    return {left - triangle.paddingPixels, right + triangle.paddingPixels};
}

double projectedSpan(const ProjectedTriangle& triangle) {
    const auto [left, right] = std::ranges::minmax(triangle.horizontal);
    const auto [top, bottom] = std::ranges::minmax(triangle.vertical);
    return std::max(right - left, bottom - top);
}

void includeFootprint(engine::camera::FlightViewport& footprint, engine::camera::FlightViewport crop) {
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

template <typename Range, typename Visitor>
void visit(CoverageGrid& grid, double top, double bottom, Range range, bool insert, Visitor visitor) {
    const auto viewport = grid.plan.view.viewport;
    if (bottom < 0 || top >= viewport.heightPixels || (!insert && grid.tiles.empty())) {
        return;
    }
    const auto lastRow = coordinate(bottom, viewport.heightPixels);
    auto row = coordinate(top, viewport.heightPixels);
    while (row <= lastRow && chargeVisit(grid)) {
        if (!insert) {
            const auto next = grid.tiles.lower_bound(row * grid.columns);
            if (next == grid.tiles.end() || next->first / grid.columns > lastRow) {
                return;
            }
            row = next->first / grid.columns;
        }
        const auto [left, right] = range(row * edge, (row + 1) * edge);
        const auto start = row++ * grid.columns;
        if (right < 0 || left >= viewport.widthPixels) {
            continue;
        }
        const auto first = start + coordinate(left, viewport.widthPixels);
        const auto last = start + coordinate(right, viewport.widthPixels);
        if (insert) {
            for (auto index = first; index <= last && chargeVisit(grid); ++index) {
                const auto tileLeft = static_cast<std::uint32_t>(index % grid.columns) * edge;
                const auto tileTop = static_cast<std::uint32_t>(index / grid.columns) * edge;
                const auto firstColumn = static_cast<std::uint32_t>(std::max<double>(tileLeft, std::floor(left)));
                const auto firstRow = static_cast<std::uint32_t>(std::max<double>(tileTop, std::floor(top)));
                const auto lastColumn = static_cast<std::uint32_t>(
                    std::min({double(tileLeft) + edge, double(viewport.widthPixels), std::ceil(right)}));
                const auto lastLine = static_cast<std::uint32_t>(
                    std::min({double(tileTop) + edge, double(viewport.heightPixels), std::ceil(bottom)}));
                if (firstColumn >= lastColumn || firstRow >= lastLine) {
                    continue;
                }
                auto tile = grid.tiles.lower_bound(index);
                if (tile == grid.tiles.end() || tile->first != index) {
                    tile = grid.tiles.emplace_hint(tile, index, CoverageTile{});
                }
                includeFootprint(tile->second.footprint,
                                 {firstColumn, firstRow, lastColumn - firstColumn, lastLine - firstRow});
                const auto mask = columnsInTile(firstColumn - tileLeft, lastColumn - firstColumn);
                for (auto line = firstRow; line < lastLine; ++line) {
                    tile->second.support[line - tileTop] |= mask;
                }
                visitor(tile->second);
            }
        } else {
            for (auto tile = grid.tiles.lower_bound(first);
                 tile != grid.tiles.end() && tile->first <= last && chargeVisit(grid); ++tile) {
                visitor(tile->second);
            }
        }
    }
}

template <typename Visitor>
void visitTriangle(CoverageGrid& grid, const ProjectedTriangle& triangle, bool insert, Visitor visitor) {
    const auto [top, bottom] = std::ranges::minmax(triangle.vertical);
    const double padding = triangle.paddingPixels;
    visit(
        grid, top - padding, bottom + padding,
        [&](double first, double last) {
            return strip(triangle, first - padding, last + padding);
        },
        insert, visitor);
}

} // namespace

void selectTiles(CoverageGrid& grid, std::span<const ProjectedTriangle> triangles) {
    for (const auto& triangle : triangles) {
        if (grid.plan.tileVisits == grid.visitLimit) {
            return;
        }
        if (triangle.crossesEye) {
            continue;
        }
        const double span = projectedSpan(triangle);
        const double twiceArea = projectedDoubleArea(triangle);
        // A four-pixel patch or a strip at most one pixel thick can lose a large
        // fraction to centre testing. The longest axis span bounds edge length below.
        const bool small = span <= 4;
        const bool narrow = triangle.narrow;
        if (twiceArea > 0 && (narrow || small || twiceArea <= span)) {
            visitTriangle(grid, triangle, true, [small, narrow](CoverageTile& tile) {
                tile.narrow |= narrow;
                tile.small |= small;
            });
        }
    }
}

void bindRegions(CoverageGrid& grid, std::span<const ProjectedTriangle> triangles) {
    for (const auto& triangle : triangles) {
        if (grid.plan.tileVisits == grid.visitLimit) {
            return;
        }
        const bool positive = !triangle.crossesEye && projectedDoubleArea(triangle) > 0;
        const bool small = positive && projectedSpan(triangle) <= 4;
        const auto bind = [&](CoverageTile& tile) {
            if (!triangle.crossesEye) {
                const auto& box = tile.footprint;
                const auto [left, right] = strip(triangle, box.topPixels - triangle.paddingPixels,
                                                 box.topPixels + box.heightPixels + triangle.paddingPixels);
                if (left > box.leftPixels + box.widthPixels || right < box.leftPixels) {
                    return;
                }
                // Priority belongs to the actual bound piece. A narrow surface
                // elsewhere in the same tile cannot promote a broad neighbour.
                if (positive && !tile.departed && (triangle.narrow || small) &&
                    left < box.leftPixels + box.widthPixels && right > box.leftPixels) {
                    const auto [top, bottom] = std::ranges::minmax(triangle.vertical);
                    if (top - triangle.paddingPixels < box.topPixels + box.heightPixels &&
                        bottom + triangle.paddingPixels > box.topPixels) {
                        tile.narrow |= triangle.narrow;
                        tile.small |= small;
                    }
                }
            }
            ++grid.plan.triangleTilePairs;
            // Triangles arrive grouped by region. A paired region replays its
            // entire buffer, including triangles rejected by the atlas scissor.
            if (tile.regions.empty() || tile.regions.back() != triangle.region) {
                tile.regions.push_back(triangle.region);
                tile.triangles += triangle.drawCount;
            }
        };
        if (triangle.crossesEye) {
            const auto viewport = grid.plan.view.viewport;
            visit(
                grid, 0, viewport.heightPixels,
                [&](double, double) {
                    return std::pair{0., static_cast<double>(viewport.widthPixels)};
                },
                false, bind);
        } else {
            visitTriangle(grid, triangle, false, bind);
        }
    }
}

} // namespace derivean::render::flightCoverage
