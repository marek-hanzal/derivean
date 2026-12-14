#include "TerrainControls.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "terrain-detail/fn/SelectDetail.hpp"
#include "terrain-selection/fn/Visibility.hpp"
#include "voxel-stream/constant/RegionBudget.hpp"
#include "voxel-stream/fn/RegionCoordinates.hpp"
#include <format>
#include <numbers>

namespace derivean::engine::test::terrainChecks {
namespace {
void checkImageCorners() {
    ControlPoints terrain;
    addBox(terrain, {-100, -65, -1}, {100, 65, 0});
    const auto coverage = checked(terrainDetail::buildCoverage(makeSource(terrain, 1)));
    const auto view = checked(camera::projectFlight({{0, 0, 100}, {1, 0, 0}, {0, 0, 1}, -std::numbers::pi / 2},
                                                    coverage.source.revision, {17, 13, 1440, 900}));
    const auto pixels = [&](Vector3Double first, Vector3Double second) {
        const auto start = camera::clipPosition(view, first);
        const auto end = camera::clipPosition(view, second);
        require(start && end && std::abs(start->coordinateX) < 1 && std::abs(start->coordinateY) < 1,
                "reference edge outside the viewport");
        return std::hypot((start->coordinateX - end->coordinateX) * view.viewport.widthPixels / 2,
                          (start->coordinateY - end->coordinateY) * view.viewport.heightPixels / 2);
    };
    require(pixels({0, 0, 0}, {0.125, 0, 0}) < 1 && pixels({94, 58, 0}, {94, 58, -0.125}) > 1,
            "control must straddle one pixel at the same depth");
    const auto selection = checked(terrainDetail::selectDetail(coverage, view));
    require(std::ranges::contains(selection.surfaceTiles, voxelGrid::VoxelIndex{736, 448, -32}),
            "resolvable axial edge at the viewport corner was dropped");
    require(!std::ranges::contains(selection.surfaceTiles, voxelGrid::VoxelIndex{0, 0, -32}),
            "subpixel tile at the image centre retained the corner bound");
    const auto repeated = checked(terrainDetail::selectDetail(coverage, view, selection.nativeRegions));
    require(selection.surfaceTiles == repeated.surfaceTiles, "stationary selection expanded on the second frame");
}

void checkNearThreshold() {
    // At 96 m the former centre numerator and minimum denominator together
    // exceeded one pixel, though every native edge of the tile was smaller.
    ControlPoints terrain;
    addBox(terrain, {0, 0, -4}, {4, 4, 0});
    const auto coverage = checked(terrainDetail::buildCoverage(makeSource(terrain, 1)));
    for (double altitude : {93.5, 96.}) {
        const auto view = checked(camera::projectFlight({{2, 2, altitude}, {1, 0, 0}, {0, 0, 1}, -std::numbers::pi / 2},
                                                        coverage.source.revision, {0, 0, 1440, 900}));
        double maximum = 0;
        for (auto axis : world::coordinateAxes) {
            for (unsigned column = 0; column <= 32; ++column) {
                for (unsigned row = 0; row <= 32; ++row) {
                    for (unsigned layer = 0; layer <= 32; ++layer) {
                        const Vector3Double lower{column * .125, row * .125, layer * .125 - 4};
                        auto upper = lower;
                        upper.*axis += .125;
                        if (upper.coordinateX > 4 || upper.coordinateY > 4 || upper.coordinateZ > 0) {
                            continue;
                        }
                        const auto start = camera::clipPosition(view, lower);
                        const auto end = camera::clipPosition(view, upper);
                        require(start && end, "missing grid edge");
                        maximum = std::max(maximum, std::hypot((start->coordinateX - end->coordinateX) * 720,
                                                               (start->coordinateY - end->coordinateY) * 450));
                    }
                }
            }
        }
        const auto selection = checked(terrainDetail::selectDetail(coverage, view));
        const auto retained = std::ranges::contains(selection.surfaceTiles, voxelGrid::VoxelIndex{0, 0, -32});
        require(retained == (maximum >= 1.) && retained == (altitude == 93.5),
                std::format("native edge {:.9f} px at {} m, retained {}", maximum, altitude, retained));
    }
}

void checkPartitioning() {
    // At 448 m the 2x view resolves a vertical or horizontal voxel edge. On the aligned
    // top plane both adjacent tile layers are candidates for the same physical patch.
    const auto select = [](unsigned strips, double zoom) {
        ControlPoints terrain;
        const double width = 256. / strips;
        for (unsigned index = 0; index < strips; ++index) {
            const auto left = -128 + index * width;
            addBox(terrain, {left, -128, -0.125}, {left + width, 128, 0});
        }
        const auto coverage = checked(terrainDetail::buildCoverage(makeSource(terrain, 1)));
        auto view = checked(camera::projectFlight({{0, 0, 448}, {1, 0, 0}, {0, 0, 1}, -std::numbers::pi / 2},
                                                  coverage.source.revision, {0, 0, 3456, 2168}));
        view.tangentHalfVertical /= zoom;
        return checked(terrainDetail::selectDetail(coverage, view));
    };
    for (double zoom : {1., 2.}) {
        const auto complete = select(1, zoom);
        const auto split = select(256, zoom);
        std::printf("S10c | 448 m zoom %.0f | whole %zu split %zu overflow %d\n", zoom, complete.surfaceTiles.size(),
                    split.surfaceTiles.size(), split.surfaceTileBudgetExceeded);
        require(!complete.surfaceTileBudgetExceeded && !split.surfaceTileBudgetExceeded &&
                    complete.surfaceTiles == split.surfaceTiles && complete.surfaceTiles.empty() == (zoom == 1),
                "partitioning identical matter changed tile demand or priority");
    }
}

void checkRequestLimit() {
    ControlPoints terrain;
    addBox(terrain, {-2048, -2048, -1}, {2048, 2048, 0});
    const auto coverage = checked(terrainDetail::buildCoverage(makeSource(terrain, 1)));
    const auto view = checked(camera::projectFlight({{0, 0, 2000}, {1, 0, 0}, {0, 0, 1}, -std::numbers::pi / 2},
                                                    coverage.source.revision, {0, 0, 40000, 40000}));
    const auto selection = checked(terrainDetail::selectDetail(coverage, view));
    require(selection.surfaceTileBudgetExceeded && selection.surfaceTiles.empty() && !selection.nativeRegions.empty(),
            "oversized viewport silently truncated native requests");
    compare(selectedHit(coverage, selection, view.eyeMeters, view.forward), 2000., "fallback depth [m]");
}
} // namespace

void checkSelection() {
    checkImageCorners();
    checkNearThreshold();
    checkPartitioning();
    checkRequestLimit();
    ControlPoints terrain;
    addBox(terrain, {-4, -4, -1}, {4, 4, 0});
    addBox(terrain, {100, 100, 2}, {101, 101, 3});
    const auto coverage = checked(terrainDetail::buildCoverage(makeSource(terrain, 1)));
    const auto project = [&](double distance) {
        return checked(camera::projectFlight({{0, 0, distance}, {1, 0, 0}, {0, 0, 1}, -std::numbers::pi / 2},
                                             coverage.source.revision, {17, 13, 1440, 900}));
    };
    auto view = project(1.5);
    const auto close = checked(terrainDetail::selectDetail(coverage, view));
    require(close.visibleRegions.size() == 1 && !close.nativeRegions.empty() &&
                close.nativeRegions.size() <= voxelStream::maximumRequestedRegions &&
                std::ranges::contains(close.nativeRegions, voxelStream::RegionCoordinate{-1, -1, -1}),
            "wrong near region or frustum rejected visible surface");
    require(!close.surfaceTiles.empty() && !close.surfaceTileBudgetExceeded &&
                std::ranges::contains(close.surfaceTiles, voxelGrid::VoxelIndex{-32, -32, -32}),
            "missing surface tile across signed origin");
    const auto pixelShift = [&](const camera::FlightView& projection, double edge) {
        const auto first = camera::clipPosition(projection, {0, 0, 0});
        const auto second = camera::clipPosition(projection, {edge, 0, 0});
        require(first && second, "missing projection");
        return (second->coordinateX - first->coordinateX) * projection.viewport.widthPixels / 2;
    };
    compare(pixelShift(view, 0.125), close.focalLengthPixels * 0.125 / 1.5, "projected native edge [px]", 1e-12);
    view.originMeters = {-6371000, 1234, 6371000};
    const auto rebased = checked(terrainDetail::selectDetail(coverage, view));
    require(close.visibleRegions == rebased.visibleRegions && close.nativeRegions == rebased.nativeRegions &&
                close.surfaceTiles == rebased.surfaceTiles,
            "rebasing changed global selection");
    view.eyeMeters.coordinateX = -0.01;
    const auto retained = checked(terrainDetail::selectDetail(coverage, view, close.nativeRegions));
    require(std::ranges::is_permutation(retained.nativeRegions, close.nativeRegions),
            "one-centimetre reversal thrashed the native window");

    const double limit = checked(terrainDetail::visibility(project(1))).edgeScalePixelMeters;
    view = project(limit * 1.1);
    require(checked(terrainDetail::selectDetail(coverage, view)).nativeRegions.empty() &&
                !checked(terrainDetail::selectDetail(coverage, view, close.nativeRegions)).nativeRegions.empty(),
            "pixel hysteresis lost its previous direction");
    require(
        checked(terrainDetail::selectDetail(coverage, project(limit * 1.5), close.nativeRegions)).nativeRegions.empty(),
        "subpixel native window never retired");
    view.tangentHalfVertical /= 2;
    require(!checked(terrainDetail::selectDetail(coverage, view)).nativeRegions.empty(),
            "zoom did not recover resolvable voxels");
    view = project(limit * 1.5);
    view.viewport.widthPixels *= 2;
    view.viewport.heightPixels *= 2;
    require(!checked(terrainDetail::selectDetail(coverage, view)).nativeRegions.empty(), "drawable resolution ignored");
    view = project(500000);
    const auto orbit = checked(terrainDetail::selectDetail(coverage, view));
    require(orbit.visibleRegions.size() == coverage.regions.size() && orbit.nativeRegions.empty() &&
                orbit.surfaceTiles.empty(),
            "orbit lost distant exterior or expanded subpixel voxels");
    view.forward.coordinateZ = 1;
    require(checked(terrainDetail::selectDetail(coverage, view)).visibleRegions.empty(), "behind-eye terrain selected");
    view = project(1.5);
    ++view.revision.time.step;
    require(!terrainDetail::selectDetail(coverage, view), "accepted a different physical clock");
    view = project(1.5);
    view.viewport.heightPixels = 0;
    require(!terrainDetail::selectDetail(coverage, view), "accepted zero-height viewport");
}
} // namespace derivean::engine::test::terrainChecks
