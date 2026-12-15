#include "flight-coverage/fn/ProjectCoverage.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "terrain-selection/fn/Visibility.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace derivean::render::flightCoverage {
namespace {
using Components = std::array<float, 4>;
using Position = std::array<double, 3>;

// Enclose binary32 anchor and corner narrowing, lattice remainder, addition and
// three-term shader dot product. Sum absolute operands before cancellation.
constexpr double roundoff = 32 * std::numeric_limits<float>::epsilon();
constexpr double rasterGuardPixels = 1;

std::pair<double, double> projectedInterval(const Components& axis, const FlightPassCamera& camera,
                                            const Position& lower, const Position& upper) {
    double minimum = 0, maximum = 0, magnitude = 0;
    for (std::size_t index = 0; index < 3; ++index) {
        const double anchor = camera.originFromEyeAndEdge[index];
        const double first = (anchor + lower[index]) * axis[index];
        const double last = (anchor + upper[index]) * axis[index];
        minimum += std::min(first, last);
        maximum += std::max(first, last);
        magnitude +=
            std::abs(axis[index]) * (std::abs(anchor) + std::max(std::abs(lower[index]), std::abs(upper[index])) +
                                     camera.originFromEyeAndEdge[3]);
    }
    return {minimum - magnitude * roundoff, maximum + magnitude * roundoff};
}

std::pair<double, double> pixelRange(std::pair<double, double> numerator, std::pair<double, double> depth,
                                     std::uint32_t extent) {
    const auto [low, high] = numerator;
    const auto [near, far] = depth;
    const auto convert = [extent](double value) {
        return 0.5 * extent * (1 + value);
    };
    const double first = low < 0 && near <= 0 ? 0 : convert(low / (low < 0 ? near : far));
    const double last = high > 0 && near <= 0 ? extent : convert(high / (high > 0 ? near : far));
    return {std::max(0., std::floor(first - rasterGuardPixels)),
            std::min<double>(extent, std::ceil(last + rasterGuardPixels))};
}

} // namespace

std::optional<Viewport> projectBox(const Viewport& viewport, const FlightPassCamera& camera, world::SpaceBox relative) {
    const auto [lower, upper] = relative;
    const auto interval = [&](const Components& axis) {
        return projectedInterval(axis, camera, {lower.coordinateX, lower.coordinateY, lower.coordinateZ},
                                 {upper.coordinateX, upper.coordinateY, upper.coordinateZ});
    };
    const auto depth = interval(camera.forward);
    if (depth.second <= 0) {
        return {};
    }
    const auto [left, right] = pixelRange(interval(camera.horizontalAndDepthSlope), depth, viewport.widthPixels);
    const auto [bottom, top] = interval(camera.verticalAndDepthOffset);
    const auto [first, last] = pixelRange({-top, -bottom}, depth, viewport.heightPixels);
    if (!(left < right && first < last)) {
        return {};
    }
    return Viewport{static_cast<std::uint32_t>(left), static_cast<std::uint32_t>(first),
                    static_cast<std::uint32_t>(right - left), static_cast<std::uint32_t>(last - first)};
}

void extend(Viewport& area, Viewport crop) {
    if (!area.widthPixels) {
        area = crop;
        return;
    }
    const auto left = std::min(area.leftPixels, crop.leftPixels);
    const auto top = std::min(area.topPixels, crop.topPixels);
    area = {left, top, std::max(area.leftPixels + area.widthPixels, crop.leftPixels + crop.widthPixels) - left,
            std::max(area.topPixels + area.heightPixels, crop.topPixels + crop.heightPixels) - top};
}

namespace {
using Projected = std::array<world::Vector3Double, 3>;
using Axis = std::array<double, 3>;

void selectStrip(const Axis& horizontal, const Axis& vertical, bool small, FlightCoveragePlan& plan, Tiles& tiles,
                 std::size_t limit) {
    constexpr auto edge = FlightCoverageBudget::tileEdgePixels;
    const auto [left, top, width, height] = plan.view.viewport;
    const auto [first, last] = std::ranges::minmax(horizontal);
    const auto [upper, lower] = std::ranges::minmax(vertical);
    const auto pixel = [](double value, unsigned extent) {
        return static_cast<unsigned>(std::clamp(value, 0., double(extent)));
    };
    // A one-sample guard covers projection rounding at the crop boundary.
    constexpr double guard = 1. / FlightCoverageBudget::samplesPerAxis;
    const auto begin = pixel(std::floor(upper - guard), height), bottom = pixel(std::ceil(lower + guard), height);
    if (begin >= bottom || first >= width + guard || last < -guard) {
        return;
    }
    const auto columns = (width - 1) / edge + 1;
    // Restrict a diagonal to the rows it crosses. Extrema in each strip are
    // corners or edge crossings (Sutherland and Hodgman, docs/credits.md).
    for (auto row = begin / edge; row <= (bottom - 1) / edge; ++row) {
        if (plan.tileVisits == limit) {
            plan.budgetExceeded = true;
            return;
        }
        ++plan.tileVisits;
        double minimum = last, maximum = first;
        const auto include = [&](double value) {
            minimum = std::min(minimum, value);
            maximum = std::max(maximum, value);
        };
        const double low = row * edge - guard, high = (row + 1) * edge + guard;
        for (unsigned index = 0; index < 3; ++index) {
            const auto next = (index + 1) % 3;
            const auto from = vertical[index], to = vertical[next];
            if (from >= low && from <= high) {
                include(horizontal[index]);
            }
            for (double line : {low, high}) {
                if ((from < line && to > line) || (from > line && to < line)) {
                    include(std::lerp(horizontal[index], horizontal[next], (line - from) / (to - from)));
                }
            }
        }
        const auto start = pixel(std::floor(minimum - guard), width), end = pixel(std::ceil(maximum + guard), width);
        if (start >= end) {
            continue;
        }
        for (auto column = start / edge; column <= (end - 1) / edge; ++column) {
            if (plan.tileVisits == limit) {
                plan.budgetExceeded = true;
                return;
            }
            ++plan.tileVisits;
            auto& tile = tiles[row * columns + column];
            const auto across = std::max(column * edge, start), down = std::max(row * edge, begin);
            extend(tile.current, {across, down, std::min((column + 1) * edge, end) - across,
                                  std::min((row + 1) * edge, bottom) - down});
            tile.crop = tile.current;
            tile.small |= small;
        }
    }
}

void selectProjected(const Projected& corners, FlightCoveragePlan& plan, Tiles& tiles, std::size_t limit) {
    const auto [left, top, width, height] = plan.view.viewport;
    Axis horizontal{}, vertical{};
    for (unsigned corner = 0; corner < 3; ++corner) {
        horizontal[corner] = (1 + corners[corner].coordinateX) * (width * .5);
        vertical[corner] = (1 - corners[corner].coordinateY) * (height * .5);
    }
    const auto [first, last] = std::ranges::minmax(horizontal);
    const auto [upper, lower] = std::ranges::minmax(vertical);
    const auto span = std::max(last - first, lower - upper);
    const auto twiceArea = std::abs((horizontal[1] - horizontal[0]) * (vertical[2] - vertical[0]) -
                                    (horizontal[2] - horizontal[0]) * (vertical[1] - vertical[0]));
    if (!(twiceArea > 0)) {
        return;
    }
    constexpr double smallSpanPixels = 4;
    if (span <= smallSpanPixels || twiceArea <= 2 * span) {
        return selectStrip(horizontal, vertical, span <= smallSpanPixels, plan, tiles, limit);
    }

    // Across the long axis the width grows linearly from zero at either end
    // to twiceArea / span at the middle vertex. Keep at most one cell length
    // of each subpixel tip and leave the broad interior at base resolution.
    if (span * span <= smallSpanPixels * twiceArea) {
        return;
    }
    const auto& axis = last - first >= lower - upper ? horizontal : vertical;
    for (unsigned tip = 0; tip < 3; ++tip) {
        const auto next = (tip + 1) % 3, previous = (tip + 2) % 3;
        const double toNext = axis[next] - axis[tip], toPrevious = axis[previous] - axis[tip];
        if (toNext * toPrevious <= 0) {
            continue;
        }
        const double run = std::min(std::abs(toNext), std::abs(toPrevious));
        const double length = std::min<double>(FlightCoverageBudget::tileEdgePixels, run * span / twiceArea);
        if (length <= smallSpanPixels) {
            continue;
        }
        const auto cap = [&](const Axis& values) {
            return Axis{values[tip], std::lerp(values[tip], values[next], length / std::abs(toNext)),
                        std::lerp(values[tip], values[previous], length / std::abs(toPrevious))};
        };
        selectStrip(cap(horizontal), cap(vertical), false, plan, tiles, limit);
    }
}
} // namespace

// Only clip the request. The GPU still tests the complete original geometry at every selected sample.
void selectCoverage(const engine::terrainDetail::Triangle& triangle, const engine::terrainDetail::Visibility& projection,
                    FlightCoveragePlan& plan, Tiles& tiles, std::size_t limit) {
    const auto& view = plan.view;
    Projected corners;
    unsigned visible = 0;
    for (const auto vertex : triangle.cornersMeters) {
        const auto position = engine::camera::clipPosition(view, vertex);
        if (position && position->coordinateZ <= 1) {
            corners[visible++] = *position;
        }
    }
    if (visible == 3) {
        return selectProjected(corners, plan, tiles, limit);
    }
    if (!visible) {
        return;
    }
    std::vector<world::Vector3Double> polygon;
    polygon.reserve(3 + projection.planes.size());
    for (const auto vertex : triangle.cornersMeters) {
        polygon.push_back(world::subtractVectors(vertex, view.eyeMeters));
    }
    polygon = engine::terrainDetail::clipForSelection(std::move(polygon), projection.planes);
    auto relative = view;
    relative.eyeMeters = {};
    for (auto& vertex : polygon) {
        const auto position = engine::camera::clipPosition(relative, vertex);
        if (!position) {
            return;
        }
        vertex = *position;
    }
    for (std::size_t index = 2; index < polygon.size(); ++index) {
        selectProjected({polygon.front(), polygon[index - 1], polygon[index]}, plan, tiles, limit);
    }
}

} // namespace derivean::render::flightCoverage
