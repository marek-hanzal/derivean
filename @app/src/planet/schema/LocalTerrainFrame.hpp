#pragma once
#include "camera/schema/FlightView.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "planet-view/schema/Reading.hpp"
#include "voxel-collision/schema/CollisionContact.hpp"
#include "voxel-render/schema/VoxelLighting.hpp"

namespace derivean::engine::terrainStream {
struct SurfaceSet;
struct TerrainFrame;
} // namespace derivean::engine::terrainStream

namespace derivean::engine::voxelStream {
struct Frame;
}

namespace derivean::engine::voxelView {
struct Projection;
}

namespace derivean::render {
struct VoxelTerrain;
struct FlightTerrain;
} // namespace derivean::render

namespace derivean::application {
enum class LocalTerrainPhase { pending, ready, stale, failed };

// The optional derived handles and reading all belong to snapshot.
struct LocalTerrainFrame {
    LocalTerrainPhase phase = LocalTerrainPhase::pending;
    std::uint64_t selectionIdentity = 0;
    std::uint64_t requestedRevision = 0;
    std::shared_ptr<const engine::planetRun::Snapshot> snapshot;
    world::Vector3Double focusMeters{};
    double spanMeters = 0;
    bool daylight = false;
    render::VoxelLighting lighting{};
    std::shared_ptr<const render::VoxelTerrain> appearance;
    double appearanceMilliseconds = 0;
    std::shared_ptr<const engine::voxelStream::Frame> terrain;
    std::shared_ptr<const engine::voxelView::Projection> projection;
    std::optional<engine::camera::FlightView> flight;
    std::shared_ptr<const render::FlightTerrain> flightTerrain;
    // Only the drawable-limited exterior needs the original frame for raw collision and restoration.
    std::shared_ptr<const LocalTerrainFrame> fullFlight;
    std::shared_ptr<const engine::terrainStream::SurfaceSet> flightSurface;
    std::shared_ptr<const engine::terrainStream::TerrainFrame> flightSource;
    std::optional<engine::voxelCollision::CollisionContact> selection;
    std::optional<engine::planetView::Reading> reading;
    std::string error;
};
} // namespace derivean::application
