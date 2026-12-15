#include "MeasureTerrainDetail.hpp"
#include "CheckFaceBudget.hpp"
#include "CheckSurfaceAdmission.hpp"
#include "CheckSurfacePage.hpp"
#include "TerrainControls.hpp"
#include "camera/fn/FlightMotion.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "terrain-detail/fn/SelectDetail.hpp"
#include "terrain-surface/fn/BuildSurfaceTile.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-stream/fn/Source.hpp"
#include "voxel-view/fn/VoxelView.hpp"
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <numbers>

namespace derivean::engine::test {
namespace {
using namespace terrainChecks;
using Clock = std::chrono::steady_clock;

double elapsed(Clock::time_point start) {
    return std::chrono::duration<double, std::milli>(Clock::now() - start).count();
}

template <class Action> double median(Action action) {
    std::array<double, 11> milliseconds;
    for (auto& sample : milliseconds) {
        const auto start = Clock::now();
        action();
        sample = elapsed(start);
    }
    std::ranges::sort(milliseconds);
    return milliseconds[milliseconds.size() / 2];
}

voxelStream::Source movement(std::uint64_t revision, unsigned moving) {
    ControlPoints shapes;
    for (unsigned index = 0; index < 64; ++index) {
        const double left = 1000. * (index % 8) - 4000;
        const unsigned row = index / 8;
        const double lower = 1000. * row - 4000;
        const double bottom = index < moving ? 100. : 0.;
        addBox(shapes, {left, lower, bottom}, {left + 960, lower + 960, bottom + 10});
    }
    return makeSource(std::move(shapes), revision);
}

void measureMovement() {
    const auto base = checked(terrainDetail::buildCoverage(movement(1, 0)));
    for (const unsigned moved : {0, 1, 64}) {
        const auto source = movement(2, moved);
        const auto current = checked(terrainDetail::buildCoverage(source, &base));
        const auto cold = median([&] {
            require(checked(terrainDetail::buildCoverage(source)).triangleCount == 768, "missing cold control bodies");
        });
        const auto update = median([&] {
            require(checked(terrainDetail::buildCoverage(source, &base)).triangleCount == 768,
                    "missing moving control bodies");
        });
        require(current.reusedRegionCount == 64 - moved, "unexpected detached body reuse");
        std::printf("8 km square | %u/64 bodies moved | cold %.4f ms, incremental %.4f ms | %zu reused | %zu bytes\n",
                    moved, cold, update, current.reusedRegionCount, current.storageBytes);
    }
}

void measureProjection(const Coverage& coverage, const camera::FlightView& view) {
    const auto selection = checked(terrainDetail::selectDetail(coverage, view));
    require(!selection.surfaceTileBudgetExceeded, "viewport exceeds tile selection limit");
    const auto selectionTime = median([&] {
        require(checked(terrainDetail::selectDetail(coverage, view)).surfaceTiles == selection.surfaceTiles,
                "repeated selection changed");
    });
    const auto start = Clock::now();
    std::size_t planes = 0, bytes = 0, walls = 0, prefix = 0;
    for (const auto lower : selection.surfaceTiles) {
        const auto tile = checked(terrainDetail::buildSurfaceTile(coverage, lower));
        planes += tile.singlePlane;
        bytes += tile.storageBytes;
        walls += tile.faceCount;
        prefix += walls <= 3 * 1024 * 1024;
    }
    const auto projectionTime = elapsed(start);
    std::printf("flight %ux%u | %.4f ms select | %zu visible regions | %zu tiles/%zu planes | %.3f ms build | "
                "%zu faces | %zu bytes, %zu instance bytes\n",
                view.viewport.widthPixels, view.viewport.heightPixels, selectionTime, selection.visibleRegions.size(),
                selection.surfaceTiles.size(), planes, projectionTime, walls, bytes, 16 * walls);
    if (prefix < selection.surfaceTiles.size()) {
        checkFaceBudget(coverage, view, selection.surfaceTiles[prefix], prefix);
    }
    if (!selection.surfaceTiles.empty()) {
        const auto found = std::ranges::find_if(selection.surfaceTiles, [&](auto lower) {
            return checked(terrainDetail::buildSurfaceTile(coverage, lower)).faceCount > 0;
        });
        require(found != selection.surfaceTiles.end(), "no occupied tiles");
        const auto tile = checked(terrainDetail::buildSurfaceTile(coverage, *found));
        const auto full = checked(voxelGrid::buildGeometry(coverage.source.matter, tile.box));
        const auto fullBytes = sizeof(*full) + full->voxelIndices.capacity() * sizeof(std::uint32_t) +
                               full->voxels.capacity() * sizeof(voxelGrid::Voxel) +
                               full->volumeContributions.capacity() * sizeof(world::VolumeContribution) +
                               full->exposedContributions.capacity() * sizeof(voxelGrid::ExposedContribution);
        const auto before = median([&] {
            require(!checked(voxelGrid::buildGeometry(coverage.source.matter, tile.box))->voxels.empty(),
                    "native build failed");
        });
        const auto after = median([&] {
            require(checked(terrainDetail::buildSurfaceTile(coverage, *found)).faceCount == tile.faceCount,
                    "tile build failed");
        });
        std::printf("tile (%lld,%lld,%lld) | S09b %.4f ms, %zu bytes | S10c %.4f ms, %zu bytes | %zu faces\n",
                    static_cast<long long>(found->coordinateX), static_cast<long long>(found->coordinateY),
                    static_cast<long long>(found->coordinateZ), before, fullBytes, after, tile.storageBytes,
                    tile.faceCount);
    }
}

void measureApproach(const Coverage& coverage, camera::FlightViewport viewport, Vector3Double center,
                     Vector3Double right, Vector3Double normal) {
    for (const double zoom : {1., 2.}) {
        std::size_t limited = 0, maximum = 0, views = 0, above4096 = 0;
        double worstHeight = 0, worstPitch = 0;
        for (const auto pitch : {0., -0.55, -std::numbers::pi / 2}) {
            std::vector<voxelStream::RegionCoordinate> previous;
            for (const double height : {1.5,  4.,   16.,  32.,  64.,  96.,  128., 160., 192., 224., 256.,
                                        288., 320., 352., 384., 416., 448., 480., 512., 640., 768., 8192.}) {
                const auto eye = world::addVectors(center, world::scaleVector(normal, height));
                auto view =
                    checked(camera::projectFlight({eye, right, normal, pitch}, coverage.source.revision, viewport));
                view.tangentHalfVertical /= zoom;
                auto selection = checked(terrainDetail::selectDetail(coverage, view, previous));
                previous = std::move(selection.nativeRegions);
                if (height == 448 && pitch == -std::numbers::pi / 2) {
                    std::printf("nadir %ux%u zoom %.0f | 448 m | %zu tiles, overflow %d\n", viewport.widthPixels,
                                viewport.heightPixels, zoom, selection.surfaceTiles.size(),
                                selection.surfaceTileBudgetExceeded);
                }
                ++views;
                limited += selection.surfaceTileBudgetExceeded;
                above4096 += selection.surfaceTiles.size() > 4096;
                if (selection.surfaceTiles.size() > maximum) {
                    maximum = selection.surfaceTiles.size();
                    worstHeight = height;
                    worstPitch = pitch;
                }
            }
        }
        std::printf("approach %ux%u zoom %.0f | limited %zu/%zu | above 4096 %zu | peak %zu requests at %.1f m pitch "
                    "%.6f rad\n",
                    viewport.widthPixels, viewport.heightPixels, zoom, limited, views, above4096, maximum, worstHeight,
                    worstPitch);
    }
}

void measurePlanet() {
    WorkQueue queue(2);
    const auto snapshot = checked(planetRun::PlanetModel::initialize({42, 1, 8, 0}, 517, {}, queue));
    const auto source = voxelStream::sourceFrom(snapshot).value();
    const auto coverage = checked(terrainDetail::buildCoverage(source));
    const auto cold = median([&] {
        require(checked(terrainDetail::buildCoverage(source)).triangleCount == 80, "seed 42 outer shell incomplete");
    });
    const auto repeated = median([&] {
        require(checked(terrainDetail::buildCoverage(source, &coverage)).regions == coverage.regions,
                "idle planet rebuilt");
    });
    const auto& triangle = coverage.regions.front()->triangles.front();
    const auto& vertices = triangle.cornersMeters;
    const auto center =
        world::scaleVector(world::addVectors(world::addVectors(vertices[0], vertices[1]), vertices[2]), 1. / 3.);
    const auto right = world::normalizeVector(world::subtractVectors(vertices[1], vertices[0]));
    const auto eye = world::addVectors(center, world::scaleVector(triangle.outward, 1.5));
    const auto ray = checked(world::readSurfaceRay(source.matter, eye, world::scaleVector(triangle.outward, -1.)));
    require(!ray.crossings.empty() && ray.crossings.front().point == triangle.point, "S01 surface owner mismatch");
    // Difference and dot product at planetary distances. Allow 32 spacings at the 2^23 m scale.
    compare(ray.crossings.front().distanceMeters, 1.5, "surface stand-off [m]", std::ldexp(32., -29));
    std::printf("seed 42 refinement 1 step 0/8 revision %llu | %zu triangles/%zu regions | %zu bytes | "
                "%.3f ms cold, %.5f ms idle | point %u | eye (%.9f, %.9f, %.9f) | error %.12g m\n",
                static_cast<unsigned long long>(source.revision.revision), coverage.triangleCount,
                coverage.regions.size(), coverage.storageBytes, cold, repeated, triangle.point, eye.coordinateX,
                eye.coordinateY, eye.coordinateZ, ray.crossings.front().distanceMeters - 1.5);
    checkPlanetVisibility(coverage, center, right, triangle.outward);
    const auto origin = snapshot->reference.centerOfMassMeters;
    const auto site = checked(voxelView::makeView(center, world::subtractVectors(center, origin)));
    const auto initial = checked(camera::beginFlight(site, origin));
    for (const auto viewport : {camera::FlightViewport{0, 0, 1440, 900}, camera::FlightViewport{0, 0, 2880, 1800},
                                camera::FlightViewport{0, 0, 3456, 2168}, camera::FlightViewport{0, 0, 3456, 2234}}) {
        const auto entrance = checked(camera::projectFlight(initial, source.revision, viewport));
        const auto requested = checked(terrainDetail::selectDetail(coverage, entrance));
        require(!requested.surfaceTileBudgetExceeded && !requested.surfaceTiles.empty(), "missing entry coverage");
        std::printf("entry %ux%u | pitch %.6f rad | %zu tiles\n", viewport.widthPixels, viewport.heightPixels,
                    initial.pitchRadians, requested.surfaceTiles.size());
        measureApproach(coverage, viewport, center, right, triangle.outward);
        const auto horizontal =
            checked(camera::projectFlight({eye, right, triangle.outward, 0.}, source.revision, viewport));
        measureProjection(coverage, horizontal);
        if (viewport.heightPixels == 1800 || viewport.heightPixels == 2168) {
            checkSurfaceAdmission(snapshot, horizontal);
        }
        if (viewport.heightPixels >= 2168) {
            const auto above = world::addVectors(center, world::scaleVector(triangle.outward, 128.));
            auto tilted =
                checked(camera::projectFlight({above, right, triangle.outward, -0.55}, source.revision, viewport));
            tilted.tangentHalfVertical /= 2;
            std::printf("tilted 128 m zoom 2 | ");
            checkSurfaceAdmission(snapshot, tilted);
            for (double pitch : {-1.4, -0.4}) {
                const double height = pitch > -1 ? 56. : (viewport.heightPixels == 2168 ? 216. : 224.);
                const auto position = world::addVectors(center, world::scaleVector(triangle.outward, height));
                auto angled = checked(
                    camera::projectFlight({position, right, triangle.outward, pitch}, source.revision, viewport));
                angled.tangentHalfVertical /= pitch > -1 ? 2 : 1;
                std::printf("tilted %.0f m pitch %.1f | ", height, pitch);
                checkObliqueAdmission(snapshot, angled, pitch);
            }
        }
        if (viewport.heightPixels == 2168) {
            for (const double zoom : {1., 2.}) {
                const auto above = world::addVectors(center, world::scaleVector(triangle.outward, 224 * zoom));
                auto nadir = checked(camera::projectFlight({above, right, triangle.outward, -std::numbers::pi / 2},
                                                           source.revision, viewport));
                nadir.tangentHalfVertical /= zoom;
                std::printf("nadir %.0f m zoom %.0f | ", 224 * zoom, zoom);
                checkSurfaceAdmission(snapshot, nadir);
            }
        }
    }
    for (const double altitude : {8192., 16000000.}) {
        const auto above = world::addVectors(center, world::scaleVector(triangle.outward, altitude));
        measureProjection(coverage,
                          checked(camera::projectFlight({above, right, triangle.outward, -std::numbers::pi / 2},
                                                        source.revision, {0, 0, 1440, 900})));
    }
}
} // namespace

bool measureTerrainDetail() try {
    terrainChecks::checkSurfaceOwners();
    terrainChecks::checkInclinedLimit();
    measureMovement();
    measurePlanet();
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "S10c terrain measurement failed | %s\n", failure.what());
    return false;
}
} // namespace derivean::engine::test
