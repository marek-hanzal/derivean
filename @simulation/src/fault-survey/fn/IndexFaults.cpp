#include "fault-survey/fn/IndexFaults.hpp"

#include "fault-survey/schema/FaultSurvey.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <span>
#include <utility>

namespace derivean::simulation::planet {
namespace {

using TraceLists = decltype(FaultSurvey::tracesByCell);
using FractionRange = std::array<double, 2>;
using LinearCoordinate = std::array<double, 2>; // Origin and signed half-length projection, in metres.

// Equiangular projection from @world (Putman and Lin, section 3, docs/credits.md).
// The index allowance is projectionRoundoff * width. Convert to radians and
// bound the tangent derivative by two over the panel, including both seams.
constexpr double tangentRoundoff = std::numbers::pi * world::projectionRoundoff;

// Only the ownership of a point can break a tie. Use the same grid
// projection to prove strict interior and ask @world at ambiguous cuts.
bool ownsCenter(const world::WorldGrid& grid, std::span<const double> cuts, const FaultTrace& trace) {
    const auto width = grid.panelWidth;
    const auto axes = world::frameAxes(trace.cellIndex / (width * width));
    const auto center = trace.frame.originMeters;
    const double outward = world::projectAxis(center, axes[2]);
    const auto interior = [&](int axis, std::uint32_t strip) {
        const double value = world::projectAxis(center, axis);
        return (cuts[strip] + tangentRoundoff) * outward < value &&
               value < (cuts[strip + 1] - tangentRoundoff) * outward;
    };
    return (interior(axes[0], trace.cellIndex % width) && interior(axes[1], trace.cellIndex / width % width)) ||
           world::locateSurfaceCell(grid, center) == trace.cellIndex;
}

// For a point origin + fraction * offset, each cut bounds a linear expression
// before radial normalization. Keep equality even for a line along an edge.
bool clip(FractionRange& fractions, double origin, double offset) {
    if (offset > 0.) {
        fractions[0] = std::max(fractions[0], -origin / offset);
    } else if (offset < 0.) {
        fractions[1] = std::min(fractions[1], -origin / offset);
    } else {
        return origin >= 0.;
    }
    return fractions[0] <= fractions[1];
}

bool clipStrip(FractionRange& fractions, LinearCoordinate lateral, LinearCoordinate outward, double lower,
               double upper) {
    lower -= tangentRoundoff;
    upper += tangentRoundoff;
    return clip(fractions, lateral[0] - lower * outward[0], lateral[1] - lower * outward[1]) &&
           clip(fractions, upper * outward[0] - lateral[0], upper * outward[1] - lateral[1]);
}

// Outward is positive inside the panel. Each ratio of linear functions is
// monotone there, so the two ends of the clipped interval bound every strip.
std::pair<std::uint32_t, std::uint32_t> stripRange(std::span<const double> cuts, FractionRange fractions,
                                                   std::uint32_t hint, LinearCoordinate lateral,
                                                   LinearCoordinate outward) {
    const auto tangent = [&](double fraction) {
        return (lateral[0] + fraction * lateral[1]) / (outward[0] + fraction * outward[1]);
    };
    const auto [lower, upper] = std::minmax({tangent(fractions[0]), tangent(fractions[1])});
    // Search from the owning cell or previous row. On another panel the
    // starting strip may be distant, so both search directions stay open.
    const auto width = cuts.size() - 1;
    auto first = hint;
    while (first && cuts[first] >= lower - tangentRoundoff) {
        --first;
    }
    while (first + 1 < width && cuts[first + 1] < lower - tangentRoundoff) {
        ++first;
    }
    auto last = first;
    while (last + 1 < width && cuts[last + 1] <= upper + tangentRoundoff) {
        ++last;
    }
    return {first, last};
}

// Return true only if the entire segment lies strictly inside this panel.
// Then even the closest possible outward point beats both lateral extrema.
bool indexPanel(TraceLists& byCell, std::span<const double> cuts, std::uint32_t panel, std::uint32_t traceIndex,
                const FaultTrace& trace, world::Vector3Double offset) {
    const auto axes = world::frameAxes(panel);
    const auto project = [&](int axis) {
        return LinearCoordinate{world::projectAxis(trace.frame.originMeters, axis), world::projectAxis(offset, axis)};
    };
    const auto outward = project(axes[2]);
    const auto across = project(axes[0]);
    const auto up = project(axes[1]);
    FractionRange fractions{-1., 1.};
    const double extent = std::max(std::abs(across[0]) + std::abs(across[1]), std::abs(up[0]) + std::abs(up[1]));
    const bool enclosed = outward[0] - std::abs(outward[1]) > extent * (1. + tangentRoundoff);
    if (!enclosed && (!clipStrip(fractions, across, outward, -1., 1.) || !clipStrip(fractions, up, outward, -1., 1.))) {
        return false;
    }
    const auto width = static_cast<std::uint32_t>(cuts.size() - 1);
    const auto [firstRow, lastRow] = stripRange(cuts, fractions, trace.cellIndex / width % width, up, outward);
    auto columnHint = trace.cellIndex % width;
    for (auto row = firstRow; row <= lastRow; ++row) {
        auto rowFractions = fractions;
        if (firstRow != lastRow && !clipStrip(rowFractions, up, outward, cuts[row], cuts[row + 1])) {
            continue;
        }
        const auto [firstColumn, lastColumn] = stripRange(cuts, rowFractions, columnHint, across, outward);
        columnHint = firstColumn;
        for (auto column = firstColumn; column <= lastColumn; ++column) {
            auto& indices = byCell[world::surfaceIndex(width, panel, column, row)];
            if (indices.empty()) {
                indices.reserve(4); // One 16-byte allocation covers typical cell occupancy.
            }
            indices.push_back(traceIndex);
        }
    }
    return enclosed;
}

} // namespace

bool indexFaults(const world::WorldGrid& grid, FaultSurvey& survey) {
    if (!grid.panelWidth || grid.panelWidth > world::planetPanelWidth ||
        grid.totalCellCount != world::surfaceCellCount(grid.panelWidth) ||
        survey.traces.size() > std::numeric_limits<std::uint32_t>::max()) {
        return false;
    }

    TraceLists byCell(grid.totalCellCount);
    std::vector<double> cuts(grid.panelWidth + 1);
    for (std::uint32_t cut = 0; cut <= grid.panelWidth; ++cut) {
        cuts[cut] = world::tangentCoordinate(cut, grid.panelWidth);
    }
    // Each panel, row and contiguous column interval is visited at most
    // once per trace, keeping every list ordered without deduplication.
    for (std::uint32_t traceIndex = 0; traceIndex < survey.traces.size(); ++traceIndex) {
        const auto& trace = survey.traces[traceIndex];
        const auto offset = world::scaleVector(trace.frame.axes[1], trace.lengthMeters * 0.5);
        const auto areaSquared =
            world::computeVectorLengthSquared(world::computeCrossProduct(trace.frame.originMeters, offset));
        if (!(trace.lengthMeters > 0. && areaSquared > 0. && std::isfinite(areaSquared)) ||
            trace.cellIndex >= grid.totalCellCount || !ownsCenter(grid, cuts, trace)) {
            return false;
        }
        const auto owner = trace.cellIndex / (grid.panelWidth * grid.panelWidth);
        for (std::uint32_t step = 0; step < world::centerBlock; ++step) {
            const auto panel = (owner + step) % world::centerBlock;
            if (indexPanel(byCell, cuts, panel, traceIndex, trace, offset)) {
                break;
            }
        }
    }
    survey.tracesByCell = std::move(byCell);
    return true;
}

} // namespace derivean::simulation::planet
