#pragma once

#include "gpu/type/SurfacePlanetSpatialPatch.hpp"
#include "simulation/type/GpuSimulationResources.hpp"
#include "simulation/type/SurfaceRegionPersistenceState.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::render::simulation {

// Clears all caches/histories and seeds the active region origin record for the current anchor.
void resetSurfaceRegionPersistence(
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    bool clearCommittedTimeline
);

// Samples the authoritative hosting SCVT planet cell's interior thermal column at `anchor` (#93).
SurfaceAnchorInteriorColumn sampleAuthoritativeHostInteriorColumn(
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& anchor
) noexcept;

// Records an incremental kinematic shift (e.g. player walking) into the active region's history.
void recordActiveRegionShift(
    SurfaceRegionPersistenceState& persistence,
    const engine::voxel::SurfaceAnchor& updatedAnchor,
    double shiftDeltaEastMeters,
    double shiftDeltaNorthMeters,
    const glm::vec4& planetFallbackState,
    double planetFallbackSpecificEnthalpyEquivalentKelvin,
    double planetThermalColumnDepthMeters = 0.0,
    const SurfaceAnchorInteriorColumn& targetInteriorColumn = {},
    bool updatesInteriorColumn = false,
    const engine::gpu::SurfacePlanetSpatialPatch& planetSpatialPatch = {}
);

// Initiates any pending planetary landing switch: protects target before LRU eviction, saves departing
// region, resolves hot-cached / evicted / nearby-shifted / unvisited destinations, and queues replay.
void preparePendingSurfaceTransition(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState
);

} // namespace derivean::render::simulation
