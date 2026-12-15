#include "GpuContractTests.hpp"
#include "flight-coverage/schema/FlightCoveragePlan.hpp"
#include "flight-terrain/FlightControls.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "voxel-collision/service/AcquireJoltLibrary.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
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
        const auto ray =
            checked(engine::camera::cameraRay(view, (column + (sample % 4 + 0.5) / 4) / drawable.widthPixels,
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
    const auto standalone = [&](const Terrain& terrain) {
        return readGpuImage(graphics, coarse->w, coarse->h, {0, 0, 0, 1}, [&](auto* commands, auto* target) {
            return render::drawFlightVoxels(graphics, commands, target, coarse->w, coarse->h, view, terrain, light);
        });
    };
    // Flight stores the S01 exterior once for the frame. Give the independent native pipeline
    // the same incident light sources as the composite while preserving its exact wall buffer.
    const auto original = standalone(detailed->native);
    auto reference = std::make_shared<render::VoxelTerrain>(*detailed->native);
    reference->lightSurfaces = *detailed->lightSurfaces;
    const auto nativeOnly = standalone(reference);
    bool reported = false;
    int maximumDifference = 0;
    for (int row = 0; row < coarse->h; ++row) {
        for (int column = 0; column < coarse->w; ++column) {
            const auto distant = pixel(coarse, column, row);
            const auto close = pixel(combined, column, row);
            require((distant == Color{}) == (close == Color{}), "S01 and native coverage differ on aligned layers");
            const auto wall = pixel(nativeOnly, column, row);
            const auto prior = pixel(original, column, row);
            if (wall == close && distant == close && prior == close) {
                continue;
            }
            const auto horizontal = column - drawable.leftPixels, vertical = row - drawable.topPixels;
            require(horizontal < drawable.widthPixels && vertical < drawable.heightPixels, "drawing outside viewport");
            const auto index = vertical * drawable.widthPixels + horizontal;
            if (!reported && prior != close && depths[index] > 0) {
                std::printf(
                    "[flight-native-seam] pixel %d,%d viewport %u,%u D32 %.9g samples %d | "
                    "S01 %d,%d,%d composite %d,%d,%d | standalone %zu sources %d,%d,%d -> %zu sources %d,%d,%d\n",
                    column, row, horizontal, vertical, depths[index], static_cast<int>(samples[index]), distant[0],
                    distant[1], distant[2], close[0], close[1], close[2], detailed->native->lightSurfaces.size(),
                    prior[0], prior[1], prior[2], reference->lightSurfaces.size(), wall[0], wall[1], wall[2]);
                reported = true;
            }
            if (wall == close && distant == close) {
                continue;
            }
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

} // namespace
} // namespace flightTerrain

bool verifyFlightNativeSeam(render::device::GraphicsDevice& graphics) try {
    flightTerrain::nativeSeam(graphics);
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "[flight-native-seam] FAIL | %s\n", failure.what());
    return false;
}
} // namespace derivean::application::test
