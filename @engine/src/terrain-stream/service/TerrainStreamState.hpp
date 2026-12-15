#pragma once
#include "terrain-stream/service/TerrainStream.hpp"
#include "voxel-stream/schema/RegionPlan.hpp"
#include "voxel-stream/service/RegionStream.hpp"
#include <condition_variable>
#include <mutex>
#include <thread>

namespace derivean::engine::terrainStream {
struct TerrainStream::State {
    struct MissingTile {
        voxelGrid::VoxelIndex lower;
        std::size_t preferredHits;
    };

    struct Request {
        Snapshot snapshot;
        camera::FlightView view;
        world::Vector3Double displacementMeters;
    };

    struct Active {
        camera::FlightView view;
        std::stop_source cancellation;
    };

    explicit State(CoverageBuilder build);
    ~State();
    void discardExcept(const camera::FlightView* retained);
    void work(std::stop_token shutdown);
    void prepare(Request request, const std::shared_ptr<const TerrainFrame>& previous, std::stop_token stop);
    void refine(const terrainDetail::Coverage& coverage, SurfaceSet surface, std::span<const MissingTile> missing,
                std::stop_token stop);

    CoverageBuilder build;
    voxelStream::RegionStream native;
    std::mutex mutex;
    std::condition_variable_any changed;
    std::optional<Request> latest;
    bool queued = false;
    std::optional<Active> active;
    std::shared_ptr<const TerrainFrame> frame;
    std::string error;
    std::jthread worker;
};
} // namespace derivean::engine::terrainStream
