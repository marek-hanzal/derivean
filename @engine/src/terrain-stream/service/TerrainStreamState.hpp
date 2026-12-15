#pragma once
#include "terrain-stream/service/TerrainStream.hpp"
#include "voxel-stream/service/RegionStream.hpp"
#include <condition_variable>
#include <mutex>
#include <thread>

namespace derivean::engine::terrainStream {
struct TerrainStream::State {
    struct Request {
        Snapshot snapshot;
        camera::FlightView view;
        world::Vector3Double displacementMeters;
    };

    explicit State(CoverageBuilder build);
    ~State();
    void clear();
    void work(std::stop_token shutdown);
    void prepare(Request request, const std::shared_ptr<const TerrainFrame>& previous, std::stop_token stop);

    CoverageBuilder build;
    voxelStream::RegionStream native;
    std::mutex mutex;
    std::condition_variable_any changed;
    std::optional<Request> latest;
    bool queued = false;
    std::optional<std::stop_source> active;
    std::shared_ptr<const TerrainFrame> frame;
    std::string error;
    std::jthread worker;
};
} // namespace derivean::engine::terrainStream
