#pragma once
#include "camera/schema/FlightMotion.hpp"
#include "voxel-view/schema/FlightStep.hpp"
#include "voxel-view/schema/FlightTarget.hpp"
#include "voxel-view/schema/Ray.hpp"
#include <expected>
#include <string>

namespace derivean::engine::planetRun {
struct Snapshot;
}

namespace derivean::engine::terrainStream {
struct TerrainFrame;
}

namespace derivean::engine::voxelView {
// Use the original displayed ray. Only a clear check against the prepared target frame permits publication.
[[nodiscard]] std::expected<FlightTarget, std::string> findFlightTarget(const planetRun::Snapshot& snapshot,
                                                                        const Ray& ray,
                                                                        const camera::FlightState& previous);
[[nodiscard]] voxelCollision::CollisionStatus checkFlightTarget(const planetRun::Snapshot& snapshot,
                                                                const terrainStream::TerrainFrame& terrain,
                                                                const FlightTarget& target);

// The result retains turn and speed changes even when translation is blocked or lacks coverage.
[[nodiscard]] std::expected<FlightStep, std::string> moveFlight(const camera::FlightState& state,
                                                                const planetRun::Snapshot& snapshot,
                                                                const camera::FlightMotion& motion,
                                                                const terrainStream::TerrainFrame* terrain);
} // namespace derivean::engine::voxelView
