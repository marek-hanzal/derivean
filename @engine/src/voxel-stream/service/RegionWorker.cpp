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
    next.metrics.geometryBytes += entry.product->geometryBytes;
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
    using threading::ThreadQualityOfService;
    auto priority = ThreadQualityOfService::Utility;
    threading::applyCurrentThreadQualityOfService(priority);
    const auto schedule = [&](ThreadQualityOfService next) {
        if (next != priority) {
            priority = next;
            threading::applyCurrentThreadQualityOfService(priority);
        }
    };
    for (;;) {
        std::unique_lock lock(mutex);
        changed.wait(lock, [this] {
            return closing || (frame && frame->error.empty() && (!frame->collision || nextAhead < ahead.size()));
        });
        if (closing) {
            return;
        }

        const auto requested = frame;
        if (requested->collision) {
            const auto coordinate = ahead[nextAhead++];
            if (std::ranges::find(cache, coordinate, &CachedRegion::coordinate) == cache.end()) {
                activeRegion = coordinate;
                const auto stop = activeWork.emplace().get_token();
                lock.unlock();
                schedule(ThreadQualityOfService::EfficiencyCore);
                buildRegion(requested->source, coordinate, stop);
            }
            continue;
        }
        const auto pending = std::ranges::find(requested->regions, RegionStatus::pending, &RegionEntry::status);
        const auto stop = activeWork.emplace().get_token();
        if (pending == requested->regions.end()) {
            activeRegion.reset();
            lock.unlock();
            schedule(ThreadQualityOfService::Utility);
            buildCollision(*requested, stop);
        } else {
            const auto coordinate = pending->coordinate;
            activeRegion = coordinate;
            lock.unlock();
            schedule(ThreadQualityOfService::Utility);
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
        const auto& grid = **geometry;
        const auto bytes = sizeof(RegionProduct) + sizeof(grid) + grid.voxelIndices.capacity() * sizeof(std::uint32_t) +
                           grid.voxels.capacity() * sizeof(voxelGrid::Voxel) +
                           grid.volumeContributions.capacity() * sizeof(world::VolumeContribution) +
                           grid.exposedContributions.capacity() * sizeof(voxelGrid::ExposedContribution);
        product = std::make_shared<const RegionProduct>(RegionProduct{std::move(*geometry), faceCount, bytes, elapsed});
    }

    std::list<CachedRegion> retired;
    const std::lock_guard lock(mutex);
    activeWork.reset();
    activeRegion.reset();
    if (stop.stop_requested()) {
        return;
    }

    // A speculative job may have become visible in the meantime. Only a complete frame admits speculation.
    const bool fits = product && product->geometryBytes <= maximumGeometryBytes - frame->metrics.geometryBytes;
    if (fits) {
        retain(region, product, retired);
    }
    if (frame->collision) {
        return;
    }
    auto next = std::make_shared<Frame>(*frame);
    auto& entry = *std::ranges::find(next->regions, region, &RegionEntry::coordinate);
    if (fits) {
        markReady(*next, entry, std::move(product), false);
    } else {
        entry.status = RegionStatus::failed;
        entry.error = product ? "Native terrain geometry exceeds memory budget"
                      : geometry
                          ? "Local terrain builder returned geometry from a different source or region"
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
