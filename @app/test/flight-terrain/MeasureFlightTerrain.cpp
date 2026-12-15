#include "GpuContractTests.hpp"
#include "flight-terrain/FlightControls.hpp"
#include "flight-terrain/FlightLimit.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "terrain-stream/service/TerrainStream.hpp"
#include "voxel-render/constant/FlightBudget.hpp"
#include "voxel-stream/fn/Source.hpp"
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <numbers>
#include <thread>

namespace derivean::application::test {
namespace flightTerrain {
namespace {
using Clock = std::chrono::steady_clock;
using engine::terrainStream::TerrainStream;
using Prepared = std::shared_ptr<const render::FlightTerrain>;

double elapsed(Clock::time_point start) {
    return std::chrono::duration<double, std::milli>(Clock::now() - start).count();
}

struct FlightCosts {
    double firstImage = 0;
    double packing = 0;
    double recording = 0;
    double worstRecording = 0;
    std::size_t uploaded = 0;
    std::size_t peak = 0;
    std::size_t charged = 0;
    std::size_t waits = 0;
    std::size_t submissions = 0;
};

void measure(GraphicsDevice& graphics, TerrainStream& stream, const TerrainStream::Snapshot& snapshot,
             const FlightView& view, Prepared& previous, double altitude, double translation, double zoom) {
    const auto start = Clock::now();
    const auto requested = stream.request(snapshot, view);
    require(requested.has_value(), requested ? "" : requested.error());
    const render::VoxelLighting illumination{220000, view.outward};
    FlightCosts costs;
    const auto& resources = graphics.voxelTerrainResources().flight();
    std::shared_ptr<const engine::terrainStream::TerrainFrame> displayed;
    Image image{nullptr, SDL_DestroySurface};
    while (true) {
        const auto status = stream.read();
        require(status.error.empty(), status.error);
        require(elapsed(start) < 30000, "flight profile did not obtain a complete publication");
        const auto& frame = status.frame;
        if (frame && frame != displayed && frame->snapshot == snapshot && frame->view == view) {
            const auto packing = Clock::now();
            previous =
                checked(render::prepareFlightTerrain(*frame->coverage, frame->visibleRegions, frame->nativeFrame.get(),
                                                     previous.get(), frame->surface->tiles));
            costs.packing += elapsed(packing);
            double recording = 0;
            image = renderImage(graphics, view, *previous, illumination, &recording);
            if (!displayed) {
                costs.firstImage = elapsed(start);
            }
            costs.recording += recording;
            costs.worstRecording = std::max(costs.worstRecording, recording);
            costs.uploaded += resources.transfer().uploadedBytes;
            const bool native = resources.transfer().uploadedPages || resources.transfer().reusedPages;
            require(native == (resources.nativeDepth() != nullptr) && native == (resources.nativeColor() != nullptr) &&
                        native == (resources.firstInterface().texture != nullptr),
                    "both flight depth attachments must follow native payload lifetime");
            if (native) {
                const auto bytes = 3 * sizeof(float) * view.viewport.widthPixels * view.viewport.heightPixels;
                require(resources.transfer().residentBytes >= bytes, "unaccounted native depth");
            }
            costs.peak = std::max(costs.peak, resources.transfer().residentBytes);
            const auto& transfer = resources.transfer();
            require(transfer.residentBytes <= transfer.chargedBytes &&
                        transfer.chargedBytes <= render::flightBudgetBytes,
                    "flight retirement budget exceeded");
            costs.charged = std::max(costs.charged, transfer.chargedBytes);
            costs.waits += transfer.waitedForRetirement;
            ++costs.submissions;
            displayed = frame;
        }
        // The worker clears pending separately after its last publication.
        if (displayed && frame == displayed && !status.pending) {
            const auto settled = elapsed(start);
            double paused = 0;
            requireSameImage(image, renderImage(graphics, view, *previous, illumination, &paused));
            require(resources.transfer().uploadedBytes == 0 && !resources.transfer().waitedForRetirement,
                    "paused profile uploaded or drained the queue");
            const auto& surface = *frame->surface;
            const auto& lightSurfaces = *previous->lightSurfaces;
            std::printf("[flight-profile] %ux%u height %.3f offset %.3f zoom %.1f | "
                        "%zu/%zu tiles limited %d faces %zu pages %zu | "
                        "first %.3f settled %.3f pack %.3f record %.3f worst %.3f paused %.3f ms | "
                        "%zu submissions %zu B uploaded %zu B peak %zu B charged %zu waits %zu B CPU tiles | "
                        "%zu lighting candidates %zu B CPU storage\n",
                        view.viewport.widthPixels, view.viewport.heightPixels, altitude, translation, zoom,
                        surface.tiles.size(), surface.requestedCount, surface.budgetExceeded, surface.faceCount,
                        previous->pages.size(), costs.firstImage, settled, costs.packing, costs.recording,
                        costs.worstRecording, paused, costs.submissions, costs.uploaded, costs.peak, costs.charged,
                        costs.waits, surface.storageBytes, lightSurfaces.size(),
                        lightSurfaces.capacity() * sizeof(render::LightSurface));
            std::fflush(stdout);
            return;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }
}

void route(GraphicsDevice& graphics, const TerrainStream::Snapshot& snapshot, const Coverage& coverage,
           engine::camera::FlightViewport viewport) {
    TerrainStream stream;
    Prepared previous;
    graphics.voxelTerrainResources().flight().clear();
    const auto& patch = coverage.regions.front()->triangles.front();
    const auto& vertices = patch.cornersMeters;
    const auto center =
        world::scaleVector(world::addVectors(world::addVectors(vertices[0], vertices[1]), vertices[2]), 1. / 3.);
    const auto right = world::normalizeVector(world::subtractVectors(vertices[1], vertices[0]));
    if (viewport.heightPixels == 2168) {
        const auto eye = world::addVectors(center, world::scaleVector(patch.outward, 1.5));
        for (const auto area : {engine::camera::FlightViewport{0, 0, 2880, 1800}, viewport,
                                engine::camera::FlightViewport{0, 0, 3456, 2234}}) {
            compareSurfaceLimit(
                graphics, snapshot,
                checked(engine::camera::projectFlight({eye, right, patch.outward, 0}, coverage.source.revision, area)));
        }
    }
    const auto visit = [&](double altitude, double pitch, double translation, double zoom) {
        const auto displacement =
            world::addVectors(world::scaleVector(patch.outward, altitude), world::scaleVector(right, translation));
        const auto eye = world::addVectors(center, displacement);
        auto view = checked(
            engine::camera::projectFlight({eye, right, patch.outward, pitch}, coverage.source.revision, viewport));
        view.tangentHalfVertical /= zoom;
        measure(graphics, stream, snapshot, view, previous, altitude, translation, zoom);
    };
    for (double offset : {0., 0.125, 4., 8., 4., 0., 0.125, 4., 8., 4., 0.}) {
        visit(1.5, 0, offset, 1);
    }
    for (double zoom : {1., 2., 1.}) {
        visit(448, -std::numbers::pi / 2, 0, zoom);
    }
    visit(16'000'000, -std::numbers::pi / 2, 0, 1);
    const auto& resources = graphics.voxelTerrainResources().flight();
    const auto& released = resources.transfer();
    require(!released.reusedPages && !resources.nativeDepth() && !resources.nativeColor() &&
                !resources.firstInterface().texture,
            "orbit retained native device storage");
}
} // namespace
} // namespace flightTerrain

bool measureFlightTerrain(render::device::GraphicsDevice& graphics) try {
    flightTerrain::compareInclinedLimit(graphics);
    engine::WorkQueue workers(2);
    const auto snapshot =
        voxelTerrain::checked(engine::planetRun::PlanetModel::initialize({42, 1, 8, 0}, 517, {}, workers));
    const auto coverage =
        voxelTerrain::checked(engine::terrainDetail::buildCoverage(engine::voxelStream::sourceFrom(snapshot).value()));
    for (const auto viewport :
         {engine::camera::FlightViewport{0, 0, 1440, 900}, engine::camera::FlightViewport{0, 0, 3456, 2168}}) {
        flightTerrain::route(graphics, snapshot, coverage, viewport);
    }
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "[flight-profile] FAIL | %s\n", failure.what());
    return false;
}
} // namespace derivean::application::test
