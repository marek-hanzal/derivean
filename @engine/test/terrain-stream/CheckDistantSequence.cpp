#include "terrain-stream/CheckDistantSequence.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "terrain-detail/TerrainControls.hpp"
#include "terrain-stream/service/TerrainStream.hpp"
#include <chrono>
#include <cstdio>
#include <numbers>
#include <numeric>
#include <thread>

namespace derivean::engine::test {
namespace {
using namespace std::chrono_literals;
using terrainChecks::addBox;
using terrainChecks::checked;
using terrainStream::TerrainStream;
using Frame = std::shared_ptr<const terrainStream::TerrainFrame>;

// 8 km by 8 km, with independent exposures below a moving elevated front and an isolated higher body.
// All elevations are inputs to this ordered test series. No interpolation between snapshots.
TerrainStream::Snapshot scene(std::uint64_t revision, int offset, bool widespread, bool present) {
    voxelControl::ControlPoints points;
    for (int column = 0; column < 8; ++column) {
        const double left = -4000 + 1000 * column;
        const double top = widespread ? 30 * std::cos((column - offset) * std::numbers::pi / 4) : 0;
        addBox(points, {left, -4000, -100}, {left + 1000, 4000, top});
    }
    const double center = 512 * offset;
    if (present) {
        addBox(points, {center - 128, -2048, 120}, {center + 128, 2048, 240});
        addBox(points, {center - 32, -32, 320}, {center + 32, 32, 384});
    }
    const auto source = terrainChecks::makeSource(std::move(points), revision);
    using Sample = seededPlanet::Store::Sample;
    auto committed = std::make_shared<const Sample>(Sample{source.matter, source.revision.time, {}});
    return std::make_shared<const planetRun::Snapshot>(
        source.revision.runIdentity, std::move(committed),
        planetRun::MaterialColumn::States(source.material->begin(), source.material->end()),
        simulation::gravity::GravityMechanics{}, std::vector<std::size_t>(source.material->size()),
        world::SurfaceReference{});
}

Frame receive(TerrainStream& stream, const TerrainStream::Snapshot& snapshot, double eyeOffset) {
    const auto view = checked(camera::projectFlight({{eyeOffset, 0, 8192}, {1, 0, 0}, {0, 0, 1}, -std::numbers::pi / 2},
                                                    planetRun::describeRevision(*snapshot), {0, 0, 1440, 900}));
    planetChecks::accept(stream.request(snapshot, view));
    const auto deadline = std::chrono::steady_clock::now() + 10s;
    for (;;) {
        const auto status = stream.read();
        require(status.error.empty(), status.error);
        if (!status.pending) {
            require(status.frame && status.frame->snapshot == snapshot && status.frame->view == view &&
                        status.frame->coverage->source.revision == view.revision && !status.frame->nativeFrame,
                    "far frame mixed a queued camera, source or near collision product");
            return status.frame;
        }
        require(std::chrono::steady_clock::now() < deadline, "distant motion publication timeout");
        std::this_thread::sleep_for(1ms);
    }
}

void checkScene(const Frame& frame, int offset, bool present) {
    const auto& coverage = *frame->coverage;
    const auto cold = checked(terrainDetail::buildCoverage(coverage.source));
    require(cold.regions.size() == coverage.regions.size() && frame->visibleRegions.size() == cold.regions.size(),
            "a visible region disappeared from the 8 km footprint");
    double maximum = -100;
    for (const auto index : frame->visibleRegions) {
        const auto& region = *coverage.regions.at(index);
        require(region.triangles == cold.regions.at(index)->triangles &&
                    region.identifier == cold.regions.at(index)->identifier,
                "incremental frame differs from a cold build at the same revision");
        maximum = std::max(maximum, region.bounds.upperMeters.coordinateZ);
        if (region.bounds.upperMeters.coordinateZ == 384) {
            compare(region.bounds.lowerMeters.coordinateX, 512 * offset - 32, "detached body left bound [m]");
            compare(region.bounds.upperMeters.coordinateX, 512 * offset + 32, "detached body right bound [m]");
        }
    }
    compare(maximum, present ? 384 : 0, "highest moving surface [m]");
    const auto ray = checked(world::readSurfaceRay(coverage.source.matter, {512. * offset, 0, 8192}, {0, 0, -1}));
    require(ray.crossings.size() == (present ? 6 : 2),
            "a moving volume closed a physical gap or survived disappearance");
}
} // namespace

void checkDistantSequence() {
    TerrainStream stream(terrainDetail::buildCoverage,
                         [](const terrainDetail::Coverage& coverage, const camera::FlightView&,
                            std::span<const voxelStream::RegionCoordinate>) {
                             terrainDetail::Selection result;
                             result.visibleRegions.resize(coverage.regions.size());
                             std::iota(result.visibleRegions.begin(), result.visibleRegions.end(), 0);
                             return result;
                         });
    std::uint64_t revision = 0;
    for (const bool widespread : {false, true}) {
        std::size_t reused = 0, peak = 0;
        double longest = 0;
        for (const int offset : {-4, -3, -2, -1, 0, 1, 2, 3, 4, 3, 2, 1, 0, -1, -2, -3, -4}) {
            const auto snapshot = scene(++revision, offset, widespread, true);
            const auto frame = receive(stream, snapshot, widespread ? 32 * offset : 0);
            checkScene(frame, offset, true);
            require(receive(stream, snapshot, widespread ? 32 * offset : 0) == frame, "motion advanced during pause");
            if (revision > 1 && !widespread) {
                require(frame->coverage->reusedRegionCount >= 1, "local motion rebuilt every region");
            }
            reused += frame->coverage->reusedRegionCount;
            longest = std::max(longest, frame->preparationMilliseconds);
            peak = std::max(peak, frame->coverage->storageBytes);
        }
        std::printf(
            "[flight-stream] 8 km x 8 km %s | 17 frames | %zu reused | peak %zu bytes | worst preparation %.3f ms\n",
            widespread ? "widespread" : "local", reused, peak, longest);
        checkScene(receive(stream, scene(++revision, 0, false, false), 0), 0, false);
    }
}
} // namespace derivean::engine::test
