#include "flight-coverage/fn/ProjectCoverage.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "terrain-detail/constant/CoverageBudget.hpp"
#include "terrain-detail/schema/Region.hpp"
#include "voxel-render/fn/ClipFlightRegion.hpp"
#include "voxel-render/fn/FlightPass.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::render::flightCoverage {
namespace {
using Viewport = engine::camera::FlightViewport;
using Components = std::array<float, 4>;
using Position = std::array<double, 3>;

// Enclose binary32 anchor and corner narrowing, lattice remainder, addition and
// three-term shader dot product. Sum absolute operands before cancellation. The
// native edge allowance covers the half-edge lattice shift (ProjectFlightVoxel).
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

bool project(const FlightPassCamera& camera, Viewport viewport, const FlightTriangle& triangle,
             ProjectedTriangle& result) {
    bool inFront = false;
    for (std::size_t vertex = 0; vertex < 3; ++vertex) {
        const auto& corner = triangle.cornersMeters[vertex];
        const Position position{corner[0], corner[1], corner[2]};
        const auto [minimumDepth, maximumDepth] = projectedInterval(camera.forward, camera, position, position);
        if (!std::isfinite(minimumDepth) || !std::isfinite(maximumDepth)) {
            return false;
        }
        inFront |= maximumDepth > 0;
        if (minimumDepth <= 0) {
            result.crossesEye = true;
            continue;
        }
        const auto component = [&](const Components& axis, double extent) {
            const auto [lower, upper] = projectedInterval(axis, camera, position, position);
            const double center = (lower + upper) / (minimumDepth + maximumDepth);
            const double error =
                ((upper - lower) + std::abs(center) * (maximumDepth - minimumDepth)) / (2 * minimumDepth);
            result.paddingPixels = std::max(result.paddingPixels, rasterGuardPixels + 0.5 * extent * error);
            return 0.5 * extent * center;
        };
        result.horizontal[vertex] =
            viewport.widthPixels * 0.5 + component(camera.horizontalAndDepthSlope, viewport.widthPixels);
        result.vertical[vertex] =
            viewport.heightPixels * 0.5 - component(camera.verticalAndDepthOffset, viewport.heightPixels);
    }
    return inFront;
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

std::expected<void, std::string> projectCoverage(CoverageGrid& grid, const FlightTerrain& terrain,
                                                 std::vector<ProjectedRegion>& regions,
                                                 std::vector<ProjectedTriangle>& triangles) {
    auto& plan = grid.plan;
    const auto& view = plan.view;
    for (std::size_t index = 0; index < terrain.regions.size(); ++index) {
        const auto& region = terrain.regions[index];
        if (!region || !region->source || region->triangles.size() != region->source->triangles.size() ||
            region->triangles.empty()) {
            return std::unexpected("Incomplete flight coverage geometry");
        }
        const auto& source = *region->source;
        const auto camera = flightPassCamera(view, source.originMeters);
        if (!camera) {
            return std::unexpected("Invalid flight coverage projection");
        }
        if (const auto bounds =
                projectBox(view.viewport, *camera, world::relativeBox(source.bounds, source.originMeters))) {
            regions.push_back({index, *bounds});
        }
    }
    // Process small footprints first. Keep original order for the actual draw (depth ties).
    std::ranges::sort(regions, {}, [](const ProjectedRegion& region) {
        return std::pair{std::uint64_t{region.bounds.widthPixels} * region.bounds.heightPixels, region.index};
    });
    for (auto& projected : regions) {
        const auto& region = *terrain.regions[projected.index];
        if (region.triangles.size() > grid.budget.maximumSourceTriangles - plan.sourceTriangles) {
            plan.budgetExceeded = true;
            plan.unscannedRegions.push_back(projected.index);
            excludeBounds(grid, projected.bounds);
            continue;
        }
        plan.sourceTriangles += region.triangles.size();
        // Exactly the buffer path used by FlightResources::update, including fan expansion.
        const bool relative = requiresEyeCoordinates(view, *region.source);
        const auto camera = flightPassCamera(view, relative ? view.eyeMeters : region.source->originMeters);
        if (!camera) {
            return std::unexpected("Invalid eye-relative flight coverage projection");
        }
        const auto clipped = relative ? clipFlightRegion(view, region) : std::vector<FlightTriangle>{};
        const auto& buffer = relative ? clipped : region.triangles;
        projected.first = triangles.size();
        for (const auto& triangle : buffer) {
            ProjectedTriangle leaf{};
            leaf.region = projected.index;
            // FlightInterfaces puts the owning ordinal in the low bits. Clipped
            // fan triangles preserve that word, including its distinct neighbour.
            leaf.point = triangle.sourcePair & (engine::terrainDetail::maximumSourcePoints - 1);
            leaf.drawCount = buffer.size();
            if (project(*camera, view.viewport, triangle, leaf)) {
                triangles.push_back(leaf);
            }
        }
        projected.count = triangles.size() - projected.first;
    }
    return {};
}
} // namespace derivean::render::flightCoverage
