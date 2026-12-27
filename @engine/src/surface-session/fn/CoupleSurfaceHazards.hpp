#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "seismic-mechanics/fn/AdvanceLiveSeismicSystem.hpp"
#include "surface-bolides/fn/AdvanceLiveSurfaceBolides.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/schema/PersistentSurfaceFlowStore.hpp"
#include "surface-session/schema/SurfaceSessionCouplingTarget.hpp"

#include <vector>

namespace derivean::engine::surfaceSession {

[[nodiscard]] std::vector<surfaceFlowPatch::LocalSurfaceFlowPatch*> collectResidentSurfaceFlowPatches(
    surfaceFlowPatch::PersistentSurfaceFlowStore& store);

[[nodiscard]] double resolvePlanetSurfaceGravityMetersPerSecondSquared(const planetRun::Snapshot& snapshot) noexcept;

[[nodiscard]] double readSnapshotAtmosphericPressureScale(const planetRun::Snapshot& snapshot) noexcept;

void republishActiveSurfaceFlowSnapshot(const SurfaceSessionCouplingTarget& target);

// Couples seismic waves, newly opened melt-bearing fissures (including materializing dry-crust flow scaffolds),
// and landed liquid rockfall boulders onto the active relief, collision body, and persistent surface-flow store.
void applySeismicOutcomeToSurfaceAndFlow(const SurfaceSessionCouplingTarget& target,
                                         const planetRun::Snapshot* planetSnapshot,
                                         seismicMechanics::LiveSeismicSystem* liveSeismicSystem,
                                         const seismicMechanics::LiveSeismicStepOutcome& outcome,
                                         double planetRadiusMeters, bool& seismicTerrainChangedOut,
                                         seismicMechanics::LiveSeismicStepOutcome* fallbackOutcomeOut = nullptr);

// Couples newly impacted live bolide events and landed liquid ejecta into the live seismic system, volumetric plumes,
// and persistent surface-flow store. Any unabsorbed liquid ejecta fallback is returned in fallbackBolideOutcomeOut for
// atomic history batch commit by the caller.
void coupleBolideImpactsToSeismicsAndFlow(const planetRun::Snapshot& snapshot,
                                          const surfaceBolides::LiveSurfaceBolideStepOutcome& outcome,
                                          const SurfaceSessionCouplingTarget& target,
                                          surfaceBolides::LiveSurfaceBolideSystem* liveBolideSystem,
                                          seismicMechanics::LiveSeismicSystem& liveSeismicSystem,
                                          surfaceBolides::LiveSurfaceBolideStepOutcome& fallbackBolideOutcomeOut,
                                          bool& fallbackCraterLedgerChangedOut);

} // namespace derivean::engine::surfaceSession
