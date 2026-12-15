#include "GpuContractTests.hpp"
#include "flight-terrain/FlightControls.hpp"
#include "flight-terrain/FlightSubpixel.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "voxel-render/fn/ClipFlightRegion.hpp"
#include <cstdio>

namespace derivean::application::test {
namespace flightTerrain {
namespace {
void checkClipGuard() {
    // At binary64 precision previously interpolated vertices straddle the last
    // guard plane. A fan of ten vertices is possible despite geometric convexity.
    FlightView view{};
    view.nearMeters = 1;
    view.farMeters = 10;
    view.tangentHalfVertical = 1;
    view.viewport = {0, 0, 1000, 1000};
    view.right = {-1, 0x1.4p-54, 0x1p-53};
    view.forward = {0x1p-53, -0x1.4p-54, 1};
    view.up = {0x1.4p-54, 1, 0x1.4p-54};
    auto source = std::make_shared<engine::terrainDetail::Region>();
    auto& face = source->triangles.emplace_back();
    face.cornersMeters = {Vector3Double{2, 0, 0}, Vector3Double{4, 0x1.800030000000ep+3, 0x1.800000000000ep+3},
                          Vector3Double{-12, 0x1.8000300000001p+2, 0x1.8000000000001p+2}};
    const render::FlightRegion region{source, {{}}};
    const auto clipped = render::clipFlightRegion(view, region);
    for (const auto& triangle : clipped) {
        for (const auto& corner : triangle.cornersMeters) {
            require(std::isfinite(corner[0]) && std::isfinite(corner[1]) && std::isfinite(corner[2]) &&
                        corner[1] > corner[2],
                    "guard-plane clipping added visible geometry");
        }
    }
    std::printf("[flight-terrain] guard-plane fan | %zu triangles outside viewport\n", clipped.size());
}

void nearWideInterface(GraphicsDevice& graphics) {
    checkClipGuard();
    // At this extent one regional binary32 step is larger than the vertical separation from the eye.
    ControlPoints points;
    addBox(points, {-1048576, 0, -1}, {1048576, 1, 0.03125});
    const auto coverage = checked(buildCoverage(makeSource(points, 1)));
    const auto view = side(coverage, {0, -1, 0});
    const auto terrain = prepare(coverage);
    const auto image = renderImage(graphics, view, *terrain);
    const auto crossing = checked(world::readSurfaceRay(coverage.source.matter, {0, 0.5, 1}, {0, 0, -1}));
    require(!crossing.crossings.empty(), "missing S01 top of the wide interface");
    const double height = crossing.crossings.front().positionMeters.coordinateZ;
    const double focal = drawable.heightPixels / (2 * view.tangentHalfVertical);
    const double expected = drawable.heightPixels * 0.5 - focal * height;
    double worst = 0;
    for (unsigned column = 0; column < drawable.widthPixels; ++column) {
        unsigned row = 0;
        while (row < drawable.heightPixels &&
               pixel(image, drawable.leftPixels + column, drawable.topPixels + row) == Color{}) {
            ++row;
        }
        worst = std::max(worst, std::abs(row - expected));
    }
    std::printf("[flight-terrain] 2097152 m interface | eye at 1 m | S01 height %.6f m | worst %.4f px = %.6f m\n",
                height, worst, worst / focal);
    requireNear(worst, 0, 0.51, "near eye on a planetary-scale interface (px)");
}

void depthOrder(GraphicsDevice& graphics) {
    ControlPoints points;
    addBox(points, {-128, 8192, -128}, {128, 8192.125, 128});
    addBox(points, {-129, 8192.25, -128}, {129, 8192.375, 128});
    auto source = makeSource(points, 1, 1800);
    ControlPoints hot(points.begin(), points.begin() + 6);
    ControlPoints cool(points.begin() + 6, points.end());
    engine::test::voxelControl::assignIron(hot, 2700);
    engine::test::voxelControl::assignIron(cool, 1200);
    hot.insert(hot.end(), cool.begin(), cool.end());
    source.matter = checked(world::makeMatterView(hot, 1, source.matter->layout));
    source.material = engine::test::voxelControl::ironColumn(source.matter);
    const auto coverage = checked(buildCoverage(source));
    const auto view = side(coverage, {});
    const render::VoxelLighting dark{0, {0, -1, 0}, 10000};
    auto terrain = prepare(coverage);
    const auto first = renderImage(graphics, view, *terrain, dark);
    require(terrain->regions.size() >= 2, "depth-order control requires separate draws");
    auto reversed = *terrain;
    std::ranges::reverse(reversed.regions);
    requireSameImage(first, renderImage(graphics, view, reversed, dark));
    const auto center =
        pixel(first, drawable.leftPixels + drawable.widthPixels / 2, drawable.topPixels + drawable.heightPixels / 2);
    require(center[0] > 100 && center[0] > center[2], "cold far layer occluded hot front with zero light");
    const auto& transfer = graphics.voxelTerrainResources().flight().transfer();
    require(transfer.uploadedBytes == 0 && transfer.reusedRegions == terrain->regions.size(),
            "unchanged exterior reuploaded on second draw");
    std::printf("[flight-terrain] hot front at 8192 m | depth separation 0.25 m | RGB %d %d %d | repeat upload %zu B\n",
                center[0], center[1], center[2], transfer.uploadedBytes);
}
} // namespace
} // namespace flightTerrain

bool verifyFlightTerrain(render::device::GraphicsDevice& graphics) {
    bool passed = verifyFlightNativeSeam(graphics);
    for (auto check : {flightTerrain::depthOrder,
                       flightTerrain::nearWideInterface,
                       flightTerrain::checkSurfaceTiles,
                       flightTerrain::checkPageCorner,
                       flightTerrain::checkFlightSources,
                       flightTerrain::checkForeground,
                       flightTerrain::checkDiagonal,
                       flightTerrain::checkGrazing,
                       flightTerrain::checkInsideSlope,
                       flightTerrain::checkOutsideSlope,
                       flightTerrain::checkConnected,
                       flightTerrain::checkCandidates,
                       flightTerrain::checkCrossings,
                       flightTerrain::checkDelayedEntry,
                       flightTerrain::checkOptics,
                       flightTerrain::checkTransfers,
                       flightTerrain::checkMotion,
                       flightTerrain::checkPlanet,
                       flightTerrain::checkSubpixel,
                       flightTerrain::checkFlightRecovery,
                       flightTerrain::checkFlightFocus,
                       flightTerrain::checkFlightResize,
                       flightTerrain::checkPageVisibility,
                       flightTerrain::checkCoverageHistory,
                       flightTerrain::checkFlightPresentation}) {
        try {
            check(graphics);
        } catch (const std::exception& failure) {
            std::fprintf(stderr, "[flight-terrain] FAIL | %s\n", failure.what());
            passed = false;
        }
    }
    return passed;
}
} // namespace derivean::application::test
