#include "threading/fn/ApplyThreadQualityOfService.hpp"
#include "voxel-grid/schema/Geometry.hpp"
#include "voxel-stream/constant/RegionBudget.hpp"
#include "voxel-stream/fn/RegionCoordinates.hpp"
#include "voxel-stream/service/RegionStreamState.hpp"
#include <algorithm>
#include <bit>
#include <exception>

namespace derivean::engine::voxelStream {
namespace {
using Clock = std::chrono::steady_clock;

double millisecondsSince(Clock::time_point start) {
    return std::chrono::duration<double, std::milli>(Clock::now() - start).count();
}

template <class Build> auto runBuilder(Build build) -> decltype(build()) {
    try {
        return build();
    } catch (const std::exception& failure) {
        return std::unexpected(failure.what());
    } catch (...) {
        return std::unexpected("Unexpected local terrain builder failure");
    }
}

std::size_t countFaces(const voxelGrid::Geometry& geometry) {
    std::size_t faces = 0;
    for (const auto& voxel : geometry.voxels) {
        faces += static_cast<std::size_t>(std::popcount(voxel.exposedFaces));
    }
    return faces;
}
} // namespace

RegionStream::State::State(GeometryBuilder geometryBuilder, CollisionBuilder collisionBuilder)
    : geometryBuilder(std::move(geometryBuilder)), collisionBuilder(std::move(collisionBuilder)), worker([this] {
          work();
      }) {
}

RegionStream::State::~State() {
    {
        const std::lock_guard lock(mutex);
        closing = true;
        stopWork();
    }
    changed.notify_one();
}

void RegionStream::State::stopWork() {
    if (activeWork) {
        activeWork->request_stop();
    }
}

void RegionStream::State::markReady(Frame& next, RegionEntry& entry, std::shared_ptr<const RegionProduct> product,
                                    bool reused) const {
    entry.status = RegionStatus::ready;
    entry.product = std::move(product);
    ++next.metrics.readyRegionCount;
    next.metrics.surfaceFaceCount += entry.product->surfaceFaceCount;
    if (reused) {
        ++next.metrics.reusedRegionCount;
    } else {
        next.metrics.geometryMilliseconds += entry.product->geometryMilliseconds;
    }
    if (!next.metrics.firstReadyMilliseconds) {
        next.metrics.firstReadyMilliseconds = millisecondsSince(requestedAt);
    }
}

void RegionStream::State::work() {
    threading::applyCurrentThreadQualityOfService(threading::ThreadQualityOfService::EfficiencyCore);
    for (;;) {
        std::unique_lock lock(mutex);
        changed.wait(lock, [this] {
            return closing || (frame && !frame->collision && frame->error.empty());
        });
        if (closing) {
            return;
        }

        const auto requested = frame;
        const auto pending = std::ranges::find(requested->regions, RegionStatus::pending, &RegionEntry::status);
        const auto stop = activeWork.emplace().get_token();
        if (pending == requested->regions.end()) {
            activeRegion.reset();
            lock.unlock();
            buildCollision(*requested, stop);
        } else {
            const auto coordinate = pending->coordinate;
            activeRegion = coordinate;
            lock.unlock();
            buildRegion(requested->source, coordinate, stop);
        }
    }
}

void RegionStream::State::buildRegion(const Source& source, RegionCoordinate region, std::stop_token stop) {
    const auto box = *regionBox(region);
    const auto start = Clock::now();
    auto geometry = runBuilder([&] {
        return geometryBuilder(source, box, stop);
    });
    const auto elapsed = millisecondsSince(start);
    std::shared_ptr<const RegionProduct> product;
    if (geometry && *geometry && (*geometry)->matter == source.matter && (*geometry)->box == box &&
        !stop.stop_requested()) {
        const auto faceCount = countFaces(**geometry);
        product = std::make_shared<const RegionProduct>(RegionProduct{std::move(*geometry), faceCount, elapsed});
    }

    std::shared_ptr<const RegionProduct> retired;
    const std::lock_guard lock(mutex);
    activeWork.reset();
    activeRegion.reset();
    if (stop.stop_requested()) {
        return;
    }

    // Only the same source, selection and requested coordinate can retain this work across a change.
    auto next = std::make_shared<Frame>(*frame);
    auto& entry = *std::ranges::find(next->regions, region, &RegionEntry::coordinate);
    if (product) {
        markReady(*next, entry, product, false);
        cache.push_back({region, std::move(product)});
        if (cache.size() > maximumCachedRegions) {
            retired = std::move(cache.front().product);
            cache.pop_front();
        }
    } else {
        entry.status = RegionStatus::failed;
        entry.error = geometry ? "Local terrain builder returned geometry from a different source or region"
                               : (geometry.error().empty() ? "Local terrain geometry build failed" : geometry.error());
        next->error = entry.error;
    }
    frame = std::move(next);
}

void RegionStream::State::buildCollision(const Frame& previous, std::stop_token stop) {
    std::vector<GeometryView> regions;
    regions.reserve(previous.regions.size());
    for (const auto& entry : previous.regions) {
        regions.push_back(entry.product->geometry);
    }
    std::ranges::sort(regions, {}, [](const auto& geometry) {
        return geometry->box.lower;
    });
    const auto start = Clock::now();
    auto collision = runBuilder([&] {
        return collisionBuilder(previous.source, regions, regions.front()->box.lower, stop);
    });
    const auto elapsed = millisecondsSince(start);

    const std::lock_guard lock(mutex);
    activeWork.reset();
    if (stop.stop_requested()) {
        return;
    }

    auto next = std::make_shared<Frame>(*frame);
    next->metrics.collisionMilliseconds = elapsed;
    if (collision && *collision) {
        next->collision = std::move(*collision);
        next->metrics.completeMilliseconds = millisecondsSince(requestedAt);
    } else {
        next->error =
            collision || collision.error().empty() ? "Local terrain collision build failed" : collision.error();
    }
    frame = std::move(next);
}
} // namespace derivean::engine::voxelStream
