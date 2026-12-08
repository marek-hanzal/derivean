#include "replay/fn/RecordSurfaceRegionShift.hpp"
#include "replay/fn/CompactSurfaceShiftHistory.hpp"
#include "replay/fn/CommitSurfaceReplayFrame.hpp"

#include "simulation/fn/CommittedSimulationEventLedger.hpp"
#include "replay/fn/VisitedSurfaceRegions.hpp"
#include <utility>

namespace derivean::render::simulation {

void recordActiveRegionShift(
    SurfaceRegionPersistenceState& persistence,
    const engine::voxel::SurfaceAnchor& updatedAnchor,
    double shiftDeltaEastMeters,
    double shiftDeltaNorthMeters,
    const glm::vec4& planetFallbackState,
    double planetFallbackSpecificEnthalpyEquivalentKelvin,
    double planetThermalColumnDepthMeters,
    const SurfaceAnchorInteriorColumn& targetInteriorColumn,
    bool updatesInteriorColumn,
    std::uint64_t planetSnapshotEpoch,
    derivean::simulation::material::MaterialIdentifier primaryFluidMaterial,
    bool hasSpatialPatch,
    const std::array<double, engine::gpu::gpuSurfaceDomainCount>& postShiftRemainderEastMeters,
    const std::array<double, engine::gpu::gpuSurfaceDomainCount>& postShiftRemainderNorthMeters
) {
    persistence.activeRegionHistory.currentAnchor = updatedAnchor;
    persistence.activeRegionHistory.appliedShifts.push_back(RecordedSurfaceShift{
        computeCommittedSimulationEventCount(persistence.committedSimulationEvents),
        shiftDeltaEastMeters,
        shiftDeltaNorthMeters,
        planetFallbackState,
        planetFallbackSpecificEnthalpyEquivalentKelvin,
        planetThermalColumnDepthMeters,
        updatedAnchor,
        targetInteriorColumn,
        planetSnapshotEpoch,
        primaryFluidMaterial,
        postShiftRemainderEastMeters,
        postShiftRemainderNorthMeters,
        updatesInteriorColumn,
        hasSpatialPatch,
    });

    // Keep the checkpoint and confirmed shift prefix until the open frame commits.
    if (persistence.pendingFrameSubmissionSnapshot.isValid) {
        return;
    }
    persistence.activeRegionHistory.hasDepartureBoundaryLedger = false;
    if (compactActiveRegionShiftHistoryIfFullyEvicted(persistence)) {
        compactCommittedSimulationEventLedger(persistence);
    }
}

} // namespace derivean::render::simulation
