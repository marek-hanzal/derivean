#include "fault-survey/fn/IndexFaults.hpp"

#include "fault-survey/schema/FaultSurvey.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-voxel/fn/FacePolygonOperations.hpp"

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
using world::Vector3Double;

// Equiangular projection from @world (Putman and Lin, section 3, docs/credits.md).
// The index allowance is projectionRoundoff * width. Convert to radians and
// bound the tangent derivative by two over the panel, including both seams.
constexpr double tangentRoundoff = std::numbers::pi * world::projectionRoundoff;

// A cut is linear in planet axes before normalization. The complete segment
// contributes its projected half length. For any cut in [-1,1], the projection
// of either half aperture is at most openingMeters, even before accounting for slip.
bool insideOwner(const world::WorldGrid& grid, std::span<const double> cuts, const FaultTrace& trace,
                 Vector3Double offset, double openingMeters) {
    const auto width = grid.panelWidth;
    const auto axes = world::frameAxes(trace.cellIndex / (width * width));
    const auto center = trace.frame.originMeters;
    const double outward = world::projectAxis(center, axes[2]);
    const double along = world::projectAxis(offset, axes[2]);
    const auto interior = [&](int axis, std::uint32_t strip) {
        const double value = world::projectAxis(center, axis);
        const double change = world::projectAxis(offset, axis);
        const double lower = cuts[strip] + tangentRoundoff;
        const double upper = cuts[strip + 1] - tangentRoundoff;
        return value - lower * outward > std::abs(change - lower * along) + openingMeters &&
               upper * outward - value > std::abs(change - upper * along) + openingMeters;
    };
    return interior(axes[0], trace.cellIndex % width) && interior(axes[1], trace.cellIndex / width % width);
}

std::pair<std::uint32_t, std::uint32_t> stripRange(std::span<const double> cuts, std::uint32_t hint, double lower,
                                                   double upper) {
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

void record(TraceLists& byCell, std::uint32_t cell, std::uint32_t traceIndex) {
    auto& indices = byCell[cell];
    if (indices.empty()) {
        indices.reserve(4); // One 16-byte allocation covers typical cell occupancy.
    } else if (indices.back() == traceIndex) {
        return; // The centreline and opening can cover the same cell.
    }
    indices.push_back(traceIndex);
}

void indexRows(TraceLists& byCell, std::span<const double> cuts, std::uint32_t panel, std::uint32_t traceIndex,
               std::uint32_t cellIndex, std::span<Vector3Double> vertices) {
    // Central projection preserves straight edges. A clipped rectangle has at
    // most eight vertices. A row's column extrema are vertices or row crossings.
    double bottom = 1.;
    double top = -1.;
    for (auto& point : vertices) {
        point.coordinateX /= point.coordinateZ;
        point.coordinateY /= point.coordinateZ;
        bottom = std::min(bottom, point.coordinateY);
        top = std::max(top, point.coordinateY);
    }
    const auto width = static_cast<std::uint32_t>(cuts.size() - 1);
    const auto [firstRow, lastRow] = stripRange(cuts, cellIndex / width % width, bottom, top);
    auto columnHint = cellIndex % width;
    for (auto row = firstRow; row <= lastRow; ++row) {
        double left = std::numeric_limits<double>::infinity();
        double right = -left;
        const auto include = [&](double column) {
            left = std::min(left, column);
            right = std::max(right, column);
        };
        const double lower = cuts[row] - tangentRoundoff;
        const double upper = cuts[row + 1] + tangentRoundoff;
        auto previous = vertices.back();
        for (const auto current : vertices) {
            if (lower <= current.coordinateY && current.coordinateY <= upper) {
                include(current.coordinateX);
            }
            for (double cut : {lower, upper}) {
                if ((previous.coordinateY < cut) != (current.coordinateY < cut)) {
                    const double fraction = (cut - previous.coordinateY) / (current.coordinateY - previous.coordinateY);
                    include(previous.coordinateX + fraction * (current.coordinateX - previous.coordinateX));
                }
            }
            previous = current;
        }
        if (right < left) {
            continue;
        }
        const auto [firstColumn, lastColumn] = stripRange(cuts, columnHint, left, right);
        columnHint = firstColumn;
        for (auto column = firstColumn; column <= lastColumn; ++column) {
            record(byCell, world::surfaceIndex(width, panel, column, row), traceIndex);
        }
    }
}

// Sutherland and Hodgman via @world (docs/credits.md). Only a seam crossing
// needs clipping. A line or rectangle gains at most one vertex per plane.
template <std::size_t count>
void indexFootprint(TraceLists& byCell, std::span<const double> cuts, std::uint32_t traceIndex, std::uint32_t cellIndex,
                    const std::array<Vector3Double, count>& corners) {
    const auto width = static_cast<std::uint32_t>(cuts.size() - 1);
    const auto owner = cellIndex / (width * width);
    for (std::uint32_t step = 0; step < world::centerBlock; ++step) {
        const auto panel = (owner + step) % world::centerBlock;
        const auto axes = world::frameAxes(panel);
        std::array<Vector3Double, count> points;
        bool enclosed = true;
        for (std::size_t vertex = 0; vertex < count; ++vertex) {
            const auto corner = corners[vertex];
            auto& point = points[vertex];
            point = {world::projectAxis(corner, axes[0]), world::projectAxis(corner, axes[1]),
                     world::projectAxis(corner, axes[2])};
            enclosed &= (1. + tangentRoundoff) * std::max(std::abs(point.coordinateX), std::abs(point.coordinateY)) <
                        point.coordinateZ;
        }
        if (enclosed) {
            indexRows(byCell, cuts, panel, traceIndex, cellIndex, points);
            break;
        }
        // One separating plane suffices to discard an unrelated panel.
        const auto outside = [&](int axis) {
            return std::ranges::all_of(points, [&](auto point) {
                return (1. + tangentRoundoff) * point.coordinateZ < world::projectAxis(point, axis);
            });
        };
        if (outside(1) || outside(-1) || outside(2) || outside(-2)) {
            continue;
        }
        world::intersection::FacePolygon face;
        std::ranges::copy(points, face.vertices.begin());
        face.count = count;
        for (double sign : {-1., 1.}) {
            world::intersection::clip(face, [&](auto point) {
                return (1. + tangentRoundoff) * point.coordinateZ - sign * point.coordinateX;
            });
            world::intersection::clip(face, [&](auto point) {
                return (1. + tangentRoundoff) * point.coordinateZ - sign * point.coordinateY;
            });
        }
        if (face.count) {
            indexRows(byCell, cuts, panel, traceIndex, cellIndex, {face.vertices.data(), face.count});
        }
    }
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
    // Finish both footprints before moving on to the next marker.
    for (std::uint32_t traceIndex = 0; traceIndex < survey.traces.size(); ++traceIndex) {
        const auto& trace = survey.traces[traceIndex];
        const auto offset = world::scaleVector(trace.frame.axes[1], trace.lengthMeters * 0.5);
        const auto areaSquared =
            world::computeVectorLengthSquared(world::computeCrossProduct(trace.frame.originMeters, offset));
        if (!(trace.lengthMeters > 0. && areaSquared > 0. && std::isfinite(areaSquared)) ||
            !(trace.openingMeters >= 0. && std::isfinite(trace.openingMeters)) ||
            (trace.openingMeters > 0. && !std::isnormal(world::computeVectorLengthSquared(trace.frame.axes[0]))) ||
            !std::isfinite(trace.strikeSlipMeters) || !std::isfinite(trace.verticalSlipMeters) ||
            !(trace.depthMeters >= 0. && std::isfinite(trace.depthMeters)) || trace.cellIndex >= grid.totalCellCount) {
            return false;
        }
        if (insideOwner(grid, cuts, trace, offset, trace.openingMeters)) {
            record(byCell, trace.cellIndex, traceIndex);
            continue;
        }
        const auto center = trace.frame.originMeters;
        if (!insideOwner(grid, cuts, trace, {}, 0.) && world::locateSurfaceCell(grid, center) != trace.cellIndex) {
            return false;
        }
        // Opposite half slips leave the common interval centred on the marker.
        // Vertical slip can remove this overlap but cannot move its surface rays.
        const double overlapMeters = trace.lengthMeters - std::abs(trace.strikeSlipMeters);
        if (trace.openingMeters > 0. && overlapMeters > 0. && trace.depthMeters > std::abs(trace.verticalSlipMeters)) {
            const auto normal = world::scaleVector(trace.frame.axes[0], trace.openingMeters * .5);
            const auto strike = world::scaleVector(trace.frame.axes[1], overlapMeters * .5);
            const auto left = world::subtractVectors(center, normal);
            const auto right = world::addVectors(center, normal);
            indexFootprint(byCell, cuts, traceIndex, trace.cellIndex,
                           std::array{world::subtractVectors(left, strike), world::subtractVectors(right, strike),
                                      world::addVectors(right, strike), world::addVectors(left, strike)});
            if (overlapMeters == trace.lengthMeters) {
                continue;
            }
        }
        indexFootprint(byCell, cuts, traceIndex, trace.cellIndex,
                       std::array{world::subtractVectors(center, offset), world::addVectors(center, offset)});
    }
    survey.tracesByCell = std::move(byCell);
    return true;
}

} // namespace derivean::simulation::planet
