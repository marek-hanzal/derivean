#pragma once
#include "terrain-stream/service/TerrainStream.hpp"
#include "voxel-stream/schema/RegionPlan.hpp"
#include "voxel-stream/service/RegionStream.hpp"
#include <chrono>
#include <condition_variable>
#include <mutex>
#include <thread>

namespace derivean::engine::terrainStream {
struct TerrainStream::State {
    using Clock = std::chrono::steady_clock;

    struct MissingTile {
        voxelGrid::VoxelIndex lower;
        std::size_t preferredHits;
    };

    struct Request {
        Snapshot snapshot;
        camera::FlightView view;
        world::Vector3Double displacementMeters;
        Clock::time_point submitted;
    };

    struct Active {
        camera::FlightView view;
        std::stop_source cancellation;
    };

    State(CoverageBuilder build, DetailSelector select);
    ~State();
    void clear();
    void work();
    void prepare(Request request, const std::shared_ptr<const TerrainFrame>& previous, std::stop_token stop);
    void refreshNative();
    void refine(const terrainDetail::Coverage& coverage, SurfaceSet surface, std::span<const MissingTile> missing,
                std::stop_token stop);

    CoverageBuilder build;
    DetailSelector select;
    voxelStream::RegionStream native;
    std::mutex mutex;
    std::condition_variable changed;
    std::optional<Request> latest;
    bool queued = false;
    bool closing = false;
    std::optional<Active> active;
    TerrainStatus status;
    std::jthread worker;
};
} // namespace derivean::engine::terrainStream
