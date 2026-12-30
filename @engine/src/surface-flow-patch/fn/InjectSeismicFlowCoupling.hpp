#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "seismic-mechanics/fn/TriggerCoseismicFissureAndRockfall.hpp"
#include "seismic-mechanics/schema/SeismicWaveEvent.hpp"
#include "seismic-mechanics/schema/SubsurfaceMeltDonorReservoir.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/schema/PersistentSurfaceFlowStore.hpp"

#include <cstdint>
#include <span>
#include <unordered_map>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::surfaceFlowPatch {

// Jointly injects a single world-space Okada (1985)-style coseismic dipole vertical seabed displacement anchored
// strictly to waveEvent.epicenterDirectionUnit across all participating resident surface-flow tiles, carrying exact
// donor volume, mass, and enthalpy atomically across tile edges and 4-tile junctions.
[[nodiscard]] bool injectCoseismicTsunamiAcrossSurfaceFlowPatches(std::span<LocalSurfaceFlowPatch*> patches,
                                                                  const seismicMechanics::SeismicWaveEvent& waveEvent,
                                                                  double* netVolumeChangeCubicMetersOut = nullptr,
                                                                  double* netMassChangeKilogramsOut = nullptr,
                                                                  double* netEnthalpyChangeJoulesOut = nullptr);

[[nodiscard]] bool injectCoseismicTsunamiOffsetIntoSurfaceFlowPatch(LocalSurfaceFlowPatch& patch,
                                                                    const seismicMechanics::SeismicWaveEvent& waveEvent,
                                                                    double* netVolumeChangeCubicMetersOut = nullptr);

// Transfers the exact donor-withdrawn ConservedFissureMeltTransaction mass, volume, and enthalpy ONCE across all
// owning resident LocalSurfaceFlowPatch cells inside the fissure footprint. Strictly returns false with 0.000000
// change on cold dry rock or exhausted subsurface melt donor reservoirs, and atomically rolls back
// donorLedgerForRollback when supplied and no resident active patch covers the fissure footprint.
[[nodiscard]] bool injectEmergentFissureMeltAcrossSurfaceFlowPatches(
    std::span<LocalSurfaceFlowPatch*> patches, const seismicMechanics::PersistentSeismicFissureEdit& fissure,
    const seismicMechanics::ConservedFissureMeltTransaction& transaction, double* transferredMassKilogramsOut = nullptr,
    double* transferredEnthalpyJoulesOut = nullptr,
    std::unordered_map<std::uint32_t, seismicMechanics::SubsurfaceMeltDonorReservoir>* donorLedgerForRollback =
        nullptr);

[[nodiscard]] bool injectEmergentFissureMeltIntoSurfaceFlowPatch(
    LocalSurfaceFlowPatch& patch, const seismicMechanics::PersistentSeismicFissureEdit& fissure,
    const seismicMechanics::ConservedFissureMeltTransaction& transaction, double* transferredMassKilogramsOut = nullptr,
    double* transferredEnthalpyJoulesOut = nullptr,
    std::unordered_map<std::uint32_t, seismicMechanics::SubsurfaceMeltDonorReservoir>* donorLedgerForRollback =
        nullptr);

// Materializes covering dry-crust tile scaffolds inside store when needed and transfers emergent fissure melt once
// across owning tiles, activating mobile flow (hasActiveMobileFlow = true) with zero lost melt mass.
[[nodiscard]] bool injectEmergentFissureMeltIntoPersistentSurfaceFlowStore(
    PersistentSurfaceFlowStore& store, const planetRun::Snapshot* planetSnapshot,
    const seismicMechanics::PersistentSeismicFissureEdit& fissure,
    const seismicMechanics::ConservedFissureMeltTransaction& transaction, core::WorkQueue* workQueue = nullptr,
    double* transferredMassKilogramsOut = nullptr, double* transferredEnthalpyJoulesOut = nullptr,
    std::unordered_map<std::uint32_t, seismicMechanics::SubsurfaceMeltDonorReservoir>* donorLedgerForRollback =
        nullptr);

} // namespace derivean::engine::surfaceFlowPatch
