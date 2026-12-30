#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow/schema/SurfaceFlowGraph.hpp"
#include "time/schema/SimulationClock.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <memory>
#include <stop_token>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::surfaceExplorer {
struct UnifiedAuthoritativeElevationSampler;
} // namespace derivean::engine::surfaceExplorer

namespace derivean::engine::surfaceFlowPatch {

// Initializes a world-anchored local surface-flow tile STRICTLY from the authoritative planetSnapshot
// (fields, material, mechanics, tectonicSurface). Reads zero visual relief masks, zero hardcoded wave
// spectra, and zero fallback gravity constants. Produces zero active flow on frozen solid surfaces.
void initializeLocalSurfaceFlowPatch(
    LocalSurfaceFlowPatch& patch, const planetRun::Snapshot& planetSnapshot, glm::dvec3 centerDirectionUnit,
    const simulation::time::SimulationClock& initialClock,
    std::shared_ptr<const simulation::surfaceFlow::SurfaceFlowGraph> sharedGraph = nullptr,
    std::uint64_t explicitPatchRevision = 0U, bool publishInitialSnapshot = true, bool populateBaseOverlay = true,
    const surfaceExplorer::UnifiedAuthoritativeElevationSampler* sharedElevationSampler = nullptr,
    core::WorkQueue* workQueue = nullptr, bool initializeWithAmbientOceanWaves = true,
    bool allowDryScaffoldInitialization = false, std::stop_token cancellation = {});

} // namespace derivean::engine::surfaceFlowPatch
