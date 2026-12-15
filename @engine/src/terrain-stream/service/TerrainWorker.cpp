#include "terrain-stream/constant/CoverageBudget.hpp"
#include "terrain-stream/constant/SurfaceBudget.hpp"
#include "terrain-stream/fn/SurfaceReuse.hpp"
#include "terrain-stream/service/TerrainStreamState.hpp"
#include "threading/fn/ApplyThreadQualityOfService.hpp"
#include "voxel-stream/fn/PlanFlightRegions.hpp"
#include "voxel-stream/fn/Source.hpp"
#include <algorithm>
#include <stdexcept>

namespace derivean::engine::terrainStream {
namespace {
double elapsedMilliseconds(std::chrono::steady_clock::time_point start) {
    return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
}

template <class Value> Value requireResult(std::expected<Value, std::string> result) {
    if (!result) {
        throw std::runtime_error(result.error().empty() ? "Flight terrain preparation failed" : result.error());
    }
    return std::move(*result);
}
} // namespace

void TerrainStream::State::work() {
    threading::applyCurrentThreadQualityOfService(threading::ThreadQualityOfService::Utility);
    for (;;) {
        std::unique_lock lock(mutex);
        changed.wait(lock, [this] {
            return closing || queued;
        });
        if (closing) {
            return;
        }
        queued = false;
        auto requested = *latest;
        auto previous = status.frame;
        const auto stop = active.emplace(Active{requested.view, {}}).cancellation.get_token();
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
        if (!stop.stop_requested() && !queued) {
            status.pending = false;
            if (!failure.empty()) {
                status.error = std::move(failure);
            }
        }
    }
}

void TerrainStream::State::prepare(Request request, const std::shared_ptr<const TerrainFrame>& previous,
                                   std::stop_token stop) {
    const auto source = *voxelStream::sourceFrom(request.snapshot);
    auto coverage = previous ? previous->coverage : nullptr;
    double buildMilliseconds = 0;
    if (!coverage || coverage->source != source) {
        const auto start = Clock::now();
        auto built = requireResult(build(source, coverage.get(), stop));
        if (stop.stop_requested()) {
            return;
        }
        if (built.source != source || built.storageBytes > maximumCoverageBytes) {
            throw std::runtime_error("Mismatched or oversized flight terrain coverage");
        }
        coverage = std::make_shared<const terrainDetail::Coverage>(std::move(built));
        buildMilliseconds = elapsedMilliseconds(start);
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
            active->view = request.view;
            queued = false;
        }
    }
    const std::span<const voxelStream::RegionCoordinate> previousRegions =
        previous ? std::span(previous->nativeRegions) : std::span<const voxelStream::RegionCoordinate>{};
    auto selection = requireResult(select(*coverage, request.view, previousRegions));
    if (selection.visibleRegions.size() > coverage->regions.size() ||
        std::ranges::any_of(selection.visibleRegions, [&](std::size_t index) {
            return index >= coverage->regions.size() || !coverage->regions[index];
        })) {
        throw std::runtime_error("Flight detail selected unavailable coverage");
    }
    auto plan = requireResult(
        voxelStream::planFlightRegions(selection.nativeRegions, request.view.eyeMeters, request.displacementMeters));
    SurfaceSet surface;
    surface.requestedCount = selection.surfaceTiles.size();
    surface.budgetExceeded = selection.surfaceTileBudgetExceeded || surface.requestedCount > maximumSurfaceTiles;
    const auto count = std::min(maximumSurfaceTiles, surface.requestedCount);
    surface.tiles.reserve(count);
    std::vector<MissingTile> missing;
    missing.reserve(count);
    for (const auto lower : std::span(selection.surfaceTiles).first(count)) {
        if (stop.stop_requested()) {
            return;
        }
        auto retained = previous && previous->surface ? reuseSurface(*previous->surface, lower, source) : nullptr;
        if (!retained) {
            missing.push_back({lower, surface.reusedCount});
        } else if (addSurface(surface, std::move(retained))) {
            ++surface.reusedCount;
        }
    }

    auto next = std::make_shared<TerrainFrame>(TerrainFrame{std::move(request.snapshot),
                                                            std::move(request.view),
                                                            coverage,
                                                            std::move(selection.visibleRegions),
                                                            std::move(plan.visible),
                                                            {},
                                                            sortedSurface(surface),
                                                            buildMilliseconds,
                                                            elapsedMilliseconds(request.submitted)});
    {
        const std::lock_guard lock(mutex);
        if (stop.stop_requested()) {
            return;
        }
        if (next->nativeRegions.empty()) {
            if (previous && previous->coverage->source == source) {
                native.deactivate();
            } else {
                // A new distant revision cannot reuse a native cache tied to an earlier matter column.
                native.reset();
            }
        } else if (auto submitted =
                       native.request(source, source.revision.runIdentity, next->nativeRegions, plan.ahead);
                   !submitted) {
            throw std::runtime_error(submitted.error());
        }
        status.frame = std::move(next);
        status.error.clear();
        refreshNative();
        if (queued && latest->snapshot != status.frame->snapshot) {
            return;
        }
    }
    refine(*coverage, std::move(surface), missing, stop);
}
} // namespace derivean::engine::terrainStream
