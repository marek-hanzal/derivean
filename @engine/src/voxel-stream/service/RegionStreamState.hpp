#pragma once
#include "voxel-stream/service/RegionStream.hpp"
#include <chrono>
#include <condition_variable>
#include <list>
#include <mutex>
#include <optional>
#include <thread>

namespace derivean::engine::voxelStream {
struct RegionStream::State {
    using Clock = std::chrono::steady_clock;

    struct CachedRegion {
        RegionCoordinate coordinate;
        std::shared_ptr<const RegionProduct> product;
    };

    State(GeometryBuilder geometryBuilder, CollisionBuilder collisionBuilder);
    ~State();

    void work();
    void buildRegion(const Source& source, RegionCoordinate region, std::stop_token stop);
    void buildCollision(const Frame& frame, std::stop_token stop);
    void stopWork();
    void planAhead(std::span<const RegionCoordinate> coordinates);
    void retain(RegionCoordinate region, std::shared_ptr<const RegionProduct> product,
                std::list<CachedRegion>& retired);
    void markReady(Frame& next, RegionEntry& entry, std::shared_ptr<const RegionProduct> product, bool reused) const;

    GeometryBuilder geometryBuilder;
    CollisionBuilder collisionBuilder;
    std::mutex mutex;
    std::condition_variable changed;
    bool closing = false;
    FrameHandle frame;
    Clock::time_point requestedAt;
    std::optional<Source> cacheSource;
    std::list<CachedRegion> cache;
    std::size_t cacheBytes = 0;
    std::vector<RegionCoordinate> ahead;
    std::size_t nextAhead = 0;
    std::optional<std::stop_source> activeWork;
    std::optional<RegionCoordinate> activeRegion;
    std::jthread worker;
};
} // namespace derivean::engine::voxelStream
