#pragma once
#include "planet-run/schema/Snapshot.hpp"
#include "planet-view/schema/Reading.hpp"

namespace derivean::engine::voxelStream {
struct Publication;
}

namespace derivean::engine::voxelView {
struct Projection;
struct Selection;
}

namespace derivean::application {
enum class LocalTerrainPhase { pending, ready, stale, failed };

// The optional derived handles and reading all belong to snapshot.
struct LocalTerrainFrame {
    LocalTerrainPhase phase = LocalTerrainPhase::pending;
    std::uint64_t requestedRevision = 0;
    std::shared_ptr<const engine::planetRun::Snapshot> snapshot;
    world::Vector3Double focusMeters{};
    double distanceMeters = 0;
    bool daylight = false;
    std::shared_ptr<const engine::voxelStream::Publication> terrain;
    std::shared_ptr<const engine::voxelView::Projection> projection;
    std::shared_ptr<const engine::voxelView::Selection> selection;
    std::optional<engine::planetView::Reading> reading;
    std::string error;
};
} // namespace derivean::application
