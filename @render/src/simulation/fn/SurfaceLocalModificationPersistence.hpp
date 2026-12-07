#pragma once

#include "simulation/type/GpuSimulationResources.hpp"
#include "simulation/type/SurfaceRegionPersistenceState.hpp"
#include "time/type/SimulationClock.hpp"
#include "voxel/type/SurfaceAnchor.hpp"
#include "voxel/type/SurfaceLocalModification.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <limits>

namespace derivean::render::simulation {

// Commits a sphere-anchored local modification immediately on the GPU, records it in active region
// replay history, and registers/updates its canonical physical-location persistent site (#113).
bool commitLocalSurfaceModification(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceLocalModification& requestedModification
);

// Returns true if any persistent modified site currently requires GPU compositing onto targetAnchor
// at targetEventIndex (respecting each site's 3-state domainMaterializationState, #113).
bool doesAnchorNeedPersistentSiteCompositing(
    const SurfaceRegionPersistenceState& persistence,
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& targetAnchor,
    std::uint64_t targetEventIndex = (std::numeric_limits<std::uint64_t>::max)(),
    bool forceAllOverlappingDomains = false
) noexcept;

// Marks the persistent site owning modificationIdentifier as materialized across domains currently
// overlapping activeAnchor (used after Path B replay applies a recorded modification in-line, #113).
void markLocalModificationMaterializedOnAnchor(
    SurfaceRegionPersistenceState& persistence,
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& activeAnchor,
    std::uint64_t modificationIdentifier,
    std::uint64_t eventIndex
) noexcept;

// Evolves any persistent modified site requiring compositing at targetAnchor up to targetEventIndex
// strictly on GPU before encoding surface shift/composite passes onto a frame command buffer (#113).
bool preparePersistentModifiedSitesForAnchor(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& targetAnchor,
    std::uint64_t targetEventIndex = (std::numeric_limits<std::uint64_t>::max)(),
    bool forceAllOverlappingDomains = false
);

// Idempotently composites any newly entering persistent modified site domains onto the active
// surface buffer on commandBuffer (direct replace -> zero duplication across revisits, #113).
// Returns false if any required GPU upload or composite compute dispatch failed.
bool compositePersistentModifiedSitesOnCommandBuffer(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& activeAnchor,
    bool forceAllOverlappingDomains = false,
    std::uint64_t targetEventIndex = (std::numeric_limits<std::uint64_t>::max)()
);

// Updates per-domain materialization states for persistent sites already baked into activeAnchor
// (modificationIdentifier <= maximumBakedModificationIdentifier) without compositing, while marking
// external sites Absent so they composite cleanly on arrival (#113).
void refreshPersistentSiteMaterializationFlags(
    SurfaceRegionPersistenceState& persistence,
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& activeAnchor,
    std::uint64_t maximumBakedModificationIdentifier = (std::numeric_limits<std::uint64_t>::max)()
) noexcept;

// Records a canonical orbital macro time-warp radiative step against all existing persistent sites
// without stalling orbital frames (rolled back atomically if the orbital command buffer cancels, #113).
void recordOrbitalMacroWarpStepForPersistentSites(
    SurfaceRegionPersistenceState& persistence,
    const derivean::simulation::time::SimulationClock& stepStartClock,
    double stepDeltaSeconds
);

// Archives unconsumed pre-warp committed events together with pending orbital macro-warp radiative
// cooling steps onto each persistent site BEFORE committedSimulationEvents resets on orbitalMacroEpoch
// advance, preserving physical GPU cooling evolution without resetting or reheating edits (#113).
void archiveCommittedEventsAndOrbitalWarpForPersistentSites(
    SurfaceRegionPersistenceState& persistence
);

} // namespace derivean::render::simulation
