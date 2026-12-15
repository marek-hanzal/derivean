#include "terrain-detail/fn/SelectDetail.hpp"
#include "terrain-stream/constant/CoverageBudget.hpp"
#include "terrain-stream/constant/SurfaceBudget.hpp"
#include "terrain-stream/fn/SurfaceReuse.hpp"
#include "terrain-stream/service/TerrainStreamState.hpp"
#include "terrain-surface/fn/BuildSurfaceTile.hpp"
#include "threading/fn/ApplyThreadQualityOfService.hpp"
#include "voxel-stream/fn/PlanFlightRegions.hpp"
#include "voxel-stream/fn/Source.hpp"
#include <algorithm>
#include <chrono>
#include <stdexcept>

namespace derivean::engine::terrainStream {
namespace {
template <class Value> Value requireResult(std::expected<Value, std::string> result) {
    if (!result) {
        throw std::runtime_error(result.error().empty() ? "Flight terrain preparation failed" : result.error());
    }
    return std::move(*result);
}
} // namespace

void TerrainStream::State::work(std::stop_token shutdown) {
    threading::applyCurrentThreadQualityOfService(threading::ThreadQualityOfService::Utility);
    std::unique_lock lock(mutex);
    while (changed.wait(lock, shutdown, [this] {
        return queued;
    })) {
        queued = false;
        auto requested = *latest;
        auto previous = frame;
        const auto stop = active.emplace().get_token();
        lock.unlock();
        std::string failure;
        try {
            prepare(std::move(requested), previous, stop);
        } catch (const std::exception& exception) {
            failure = exception.what();
        } catch (...) {
            failure = "Unknown flight terrain preparation failure";
        }
        previous.reset();
        lock.lock();
        active.reset();
        if (!stop.stop_requested() && !queued && !failure.empty()) {
            error = std::move(failure);
        }
    }
}

void TerrainStream::State::prepare(Request request, const std::shared_ptr<const TerrainFrame>& previous,
                                   std::stop_token stop) {
    const auto source = *voxelStream::sourceFrom(request.snapshot);
    auto coverage = previous ? previous->coverage : nullptr;
    if (!coverage || coverage->source != source) {
        auto built = requireResult(build(source, coverage.get(), stop));
        if (stop.stop_requested()) {
            return;
        }
        if (built.source != source || built.storageBytes > maximumCoverageBytes) {
            throw std::runtime_error("Mismatched or oversized flight terrain coverage");
        }
        coverage = std::make_shared<const terrainDetail::Coverage>(std::move(built));
    }

    {
        const std::lock_guard lock(mutex);
        if (stop.stop_requested()) {
            return;
        }
        // Use the newest camera for this exact source. A newer committed source waits in one replaceable slot
        // so continuous commits cannot starve the admitted exterior.
        if (latest && latest->snapshot == request.snapshot) {
            request = *latest;
            queued = false;
        }
    }
    const std::span<const voxelStream::RegionCoordinate> previousRegions =
        previous ? std::span(previous->nativeRegions) : std::span<const voxelStream::RegionCoordinate>{};
    auto selection = requireResult(terrainDetail::selectDetail(*coverage, request.view, previousRegions));
    auto plan = requireResult(
        voxelStream::planFlightRegions(selection.nativeRegions, request.view.eyeMeters, request.displacementMeters));
    SurfaceSet surface;
    surface.requestedCount = selection.surfaceTiles.size();
    surface.budgetExceeded = selection.surfaceTileBudgetExceeded || surface.requestedCount > maximumSurfaceTiles;
    const auto count = std::min(maximumSurfaceTiles, surface.requestedCount);
    surface.tiles.reserve(count);

    // The renderer reuses pages only from its preceding publication. Keep the current
    // detail through camera motion until the next admitted set is complete.
    const bool retainDetail = previous && previous->snapshot == request.snapshot && previous->surface->faceCount > 0;
    auto initial =
        std::make_shared<TerrainFrame>(std::move(request.snapshot), std::move(request.view), coverage,
                                       std::move(selection.visibleRegions), std::move(plan.visible), nullptr, nullptr);
    const auto publish = [&] {
        auto ready = sortedSurface(surface);
        const std::lock_guard lock(mutex);
        if (stop.stop_requested()) {
            return false;
        }
        auto next = std::move(initial);
        if (!next) {
            // read() can attach collision while the tile set is being sorted.
            next = std::make_shared<TerrainFrame>(*frame);
        } else if (next->nativeRegions.empty()) {
            if (previous && previous->coverage->source == source) {
                native.deactivate();
            } else {
                native.reset();
            }
        } else if (auto submitted =
                       native.request(source, source.revision.runIdentity, next->nativeRegions, plan.ahead);
                   !submitted) {
            throw std::runtime_error(submitted.error());
        }
        next->surface = std::move(ready);
        frame = std::move(next);
        error.clear();
        return !queued;
    };

    // On first entry or a new snapshot, publish the exterior early and batch subsequent detail.
    using Clock = std::chrono::steady_clock;
    auto lastPublication = Clock::now();
    for (std::size_t index = 0; index < count; ++index) {
        if (stop.stop_requested()) {
            return;
        }
        const auto lower = selection.surfaceTiles[index];
        auto tile = previous ? reuseSurface(*previous->surface, lower, source) : nullptr;
        const bool reused = tile != nullptr;
        if (!tile) {
            if (initial && !retainDetail && !publish()) {
                return;
            }
            tile = std::make_shared<const terrainDetail::SurfaceTile>(
                requireResult(terrainDetail::buildSurfaceTile(*coverage, lower, stop)));
        }
        if (!addSurface(surface, std::move(tile))) {
            break;
        }
        surface.reusedCount += reused;
        if (!initial && index + 1 < count && Clock::now() - lastPublication >= std::chrono::milliseconds(16)) {
            if (!publish()) {
                return;
            }
            lastPublication = Clock::now();
        }
    }
    publish();
}
} // namespace derivean::engine::terrainStream
