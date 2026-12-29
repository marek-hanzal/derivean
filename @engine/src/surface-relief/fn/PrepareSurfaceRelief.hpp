#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <memory>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::surfaceExplorer {

// Builds or reuses immutable Voronoi-sphere surface relief, temperatures, and matte material albedos
// from the committed planetary snapshot.
[[nodiscard]] std::shared_ptr<const SurfaceRelief> prepareSurfaceRelief(
    const planetRun::Snapshot& snapshot, const std::shared_ptr<const SurfaceRelief>& previous = {},
    core::WorkQueue* workQueue = nullptr);

// Attaches an immutable dynamic LocalSurfaceFlowSnapshot to an existing SurfaceRelief without copying
// the underlying Voronoi PlanetarySurfaceRelief arrays, preserving baseRevision while bumping revision.
[[nodiscard]] std::shared_ptr<const SurfaceRelief> attachLocalSurfaceFlowSnapshot(
    const std::shared_ptr<const SurfaceRelief>& baseRelief, std::shared_ptr<const LocalSurfaceFlowSnapshot> localFlow);

// Attaches an immutable permanent LiveBolideCraterLedger to an existing SurfaceRelief without copying
// the underlying Voronoi PlanetarySurfaceRelief arrays, preserving baseRevision while bumping revision.
[[nodiscard]] std::shared_ptr<const SurfaceRelief> attachLiveBolideCraterLedger(
    const std::shared_ptr<const SurfaceRelief>& baseRelief,
    std::shared_ptr<const surfaceBolides::LiveBolideCraterLedger> liveBolideCraters);

// Attaches an immutable permanent LiveSeismicLedger (fissures, carved scarps, deposited talus) without copying
// the underlying Voronoi PlanetarySurfaceRelief arrays, preserving baseRevision while bumping revision.
[[nodiscard]] std::shared_ptr<const SurfaceRelief> attachLiveSeismicLedger(
    const std::shared_ptr<const SurfaceRelief>& baseRelief,
    std::shared_ptr<const seismicMechanics::LiveSeismicLedger> liveSeismicEdits);

// Attaches a mutable StratifiedMatterVolumeTileCache without copying the underlying Voronoi PlanetarySurfaceRelief
// arrays, preserving baseRevision while bumping revision.
[[nodiscard]] std::shared_ptr<const SurfaceRelief> attachStratifiedContinuumTileCache(
    const std::shared_ptr<const SurfaceRelief>& baseRelief,
    std::shared_ptr<stratifiedContinuum::StratifiedMatterVolumeTileCache> stratifiedContinuumCache);

} // namespace derivean::engine::surfaceExplorer
