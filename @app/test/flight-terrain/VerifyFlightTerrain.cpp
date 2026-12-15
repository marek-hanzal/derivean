#include "GpuContractTests.hpp"
#include "flight-coverage/schema/FlightCoveragePlan.hpp"
#include "flight-terrain/FlightControls.hpp"
#include "flight-terrain/FlightSubpixel.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "voxel-collision/service/AcquireJoltLibrary.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "voxel-render/fn/ClipFlightRegion.hpp"
#include "voxel-render/fn/DrawFlightVoxels.hpp"
#include "voxel-stream/schema/Frame.hpp"
#include <cstdio>

namespace derivean::application::test {
namespace flightTerrain {
namespace {
namespace grid = engine::voxelGrid;
namespace collision = engine::voxelCollision;
namespace streaming = engine::voxelStream;
constexpr Vector3Double pole{-0.5, 0, 6371000};

streaming::Frame nativeFrame(const Coverage& coverage) {
    streaming::Frame frame{};
    frame.source = coverage.source;
    const auto origin = *grid::voxelIndexAt(pole);
    std::vector<grid::GeometryView> regions;
    for (const int left : {-4, 0}) {
        const grid::VoxelBox box{{left, 0, origin.coordinateZ}, {left + 4, 8, origin.coordinateZ + 8}};
        const auto geometry = checked(grid::buildGeometry(frame.source.matter, box));
        auto product = std::make_shared<streaming::RegionProduct>();
        product->geometry = geometry;
        regions.push_back(geometry);
        frame.regions.push_back(
            {{left < 0 ? -1 : 0, 0, origin.coordinateZ / 16}, streaming::RegionStatus::ready, product, {}});
    }
    frame.collision = checked(collision::CollisionSnapshot::build(collision::acquireJoltLibrary(), regions, origin));
    return frame;
}

// All 16 samples may hit matter but straddle the lit front at Y=0 and the unlit ledge.
bool crossesEdge(const FlightView& view, const Coverage& coverage, unsigned column, unsigned row, int samples) {
    int hits = 0, front = 0;
    for (int sample = 0; sample < 16; ++sample) {
        const auto ray = checked(engine::camera::cameraRay(view, (column + (sample % 4 + 0.5) / 4) / drawable.widthPixels,
                                                          (row + (sample / 4 + 0.5) / 4) / drawable.heightPixels));
        const auto reading = checked(world::readSurfaceRay(coverage.source.matter, ray.originMeters, ray.direction));
        if (!reading.crossings.empty()) {
            ++hits;
            front += std::abs(reading.crossings.front().positionMeters.coordinateY) < 1e-8;
        }
    }
    require(hits == samples, "S01 and atlas disagree on seam coverage");
    return (hits > 0 && hits < 16) || (front > 0 && front < hits);
}

void nativeSeam(GraphicsDevice& graphics) {
    auto layers = engine::test::voxelControl::separatedLayers();
    for (auto& point : layers) {
        for (auto& corner : point.extent.cornersMeters) {
            corner = world::addVectors(corner, pole);
        }
    }
    const auto coverage = checked(buildCoverage(makeSource(layers, 1)));
    auto native = nativeFrame(coverage);
    auto view = side(coverage, {0, -1.5, pole.coordinateZ + 0.5});
    const auto exterior = prepare(coverage);
    const auto detailed = prepare(coverage, &native, exterior.get());
    const auto coarse = renderImage(graphics, view, *exterior);
    const auto crops = graphics.voxelTerrainResources().flight().coverage().plan.rectangles;
    const auto samples = readCoverage(graphics, view);
    const auto combined = renderImage(graphics, view, *detailed);
    const auto depths = nativeDepths(graphics, view);
    const auto nativeOnly =
        readGpuImage(graphics, coarse->w, coarse->h, {0, 0, 0, 1}, [&](auto* commands, auto* target) {
            return render::drawFlightVoxels(graphics, commands, target, coarse->w, coarse->h, view, detailed->native,
                                            light);
        });
    int maximumDifference = 0;
    for (int row = 0; row < coarse->h; ++row) {
        for (int column = 0; column < coarse->w; ++column) {
            const auto distant = pixel(coarse, column, row);
            const auto close = pixel(combined, column, row);
            require((distant == Color{}) == (close == Color{}), "S01 and native coverage differ on aligned layers");
            const auto wall = pixel(nativeOnly, column, row);
            if (wall == close && distant == close) {
                continue;
            }
            const auto horizontal = column - drawable.leftPixels, vertical = row - drawable.topPixels;
            require(horizontal < drawable.widthPixels && vertical < drawable.heightPixels, "drawing outside viewport");
            const auto index = vertical * drawable.widthPixels + horizontal;
            const bool refined = std::ranges::any_of(crops, [&](const auto& crop) {
                const auto [left, top, width, height] = crop.drawable;
                return column - left < width && row - top < height;
            });
            const bool edge = refined && crossesEdge(view, coverage, horizontal, vertical, samples[index]);
            if (wall != close) {
                require(depths[index] == 0 && edge && samples[index] < 16 && wall == Color{} && close == distant,
                        "native wall changed in composite");
                requireSameColor(wall, close, 1, "subpixel edge over the empty native seam");
            }
            if (edge && depths[index] > 0) {
                continue;
            }
            // Distinct triangulations interpolate the specular view vector before RGB8 rounding.
            for (std::size_t channel = 0; channel < close.size(); ++channel) {
                maximumDifference = std::max(maximumDifference, std::abs(distant[channel] - close[channel]));
            }
        }
    }
    requireNear(maximumDifference, 0, 1, "overhang S01 vs S09b RGB8");
    const int center = drawable.leftPixels + drawable.widthPixels / 2;
    const int middle = drawable.topPixels + drawable.heightPixels / 2;
    const double focal = drawable.heightPixels / (2 * view.tangentHalfVertical);
    for (int column = center - 25; column < center + 25; ++column) {
        require(pixel(combined, column, middle) == Color{}, "native passage sealed by a coarser triangle");
        for (const int sign : {-1, 1}) {
            const int row = middle + sign * static_cast<int>(focal * 0.375 / 1.5);
            require(pixel(combined, column, row) != Color{}, "missing native matter at a region seam");
        }
    }
    const auto ray = checked(engine::camera::pixelRay(view, drawable.widthPixels / 2, drawable.heightPixels / 2));
    const auto empty = checked(world::readSurfaceRay(coverage.source.matter, ray.originMeters, ray.direction));
    require(empty.crossings.empty(), "S01 gap control was not empty");
    view.originMeters = {-3, 5, pole.coordinateZ + 1};
    requireSameImage(combined, renderImage(graphics, view, *detailed));
    saveImage(combined, "flight-polar-gap", graphics);
    ++native.source.revision.runIdentity;
    const std::array<std::size_t, 1> first{0};
    require(!render::prepareFlightTerrain(coverage, first, &native), "foreign native frame accepted");
    ++view.revision.revision;
    const auto rejected = readGpuImage(graphics, coarse->w, coarse->h, {0, 0, 0, 1}, [&](auto* commands, auto* target) {
        return !render::drawFlightTerrain(graphics, commands, target, coarse->w, coarse->h, view, *detailed, light);
    });
    require(pixel(rejected, center, middle + 64) == Color{}, "mixed camera and matter revision reached the target");
    std::printf("[flight-terrain] polar gap | native walls exact | S01 interior RGB8 delta %d | 50 seam columns\n",
                maximumDifference);
}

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
    bool passed = true;
    for (auto check : {flightTerrain::nativeSeam,           flightTerrain::depthOrder,
                       flightTerrain::nearWideInterface,    flightTerrain::checkSurfaceTiles,
                       flightTerrain::checkPageCorner,      flightTerrain::checkFlightSources,
                       flightTerrain::checkForeground,      flightTerrain::checkDiagonal,
                       flightTerrain::checkGrazing,         flightTerrain::checkInsideSlope,
                       flightTerrain::checkOutsideSlope,    flightTerrain::checkConnected,
                       flightTerrain::checkCandidates,      flightTerrain::checkCrossings,
                       flightTerrain::checkDelayedEntry,    flightTerrain::checkOptics,
                       flightTerrain::checkTransfers,       flightTerrain::checkMotion,
                       flightTerrain::checkPlanet,          flightTerrain::checkSubpixel,
                       flightTerrain::checkFlightRecovery,  flightTerrain::checkFlightFocus,
                       flightTerrain::checkFlightResize,    flightTerrain::checkPageVisibility,
                       flightTerrain::checkCoverageHistory, flightTerrain::checkFlightPresentation}) {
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
