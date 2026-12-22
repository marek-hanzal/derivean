#include "surface-bolides/fn/DepositedBolideVoxelGrid.hpp"

namespace derivean::engine::surfaceBolides {

void commitLandedBallisticEjectaIntoLedger(LiveBolideCraterLedger& ledger, const ActiveBallisticEjectaVoxel& ejecta,
                                           double planetRadiusMeters,
                                           simulation::history::CausalHistoryLedger* historyLedger,
                                           std::uint64_t runIdentifier) {
    depositedVoxelGrid::commitLandedVoxelIntoDepositedPatchChannel(
        ledger.depositedVoxelPatches, ejecta, planetRadiusMeters, historyLedger, runIdentifier,
        simulation::history::HistoryDomainKind::SurfaceBolides,
        simulation::history::HistoryEventKind::EjectaDeposition);
}

} // namespace derivean::engine::surfaceBolides
