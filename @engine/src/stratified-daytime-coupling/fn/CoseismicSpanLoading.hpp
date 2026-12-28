#pragma once

#include "seismic-mechanics/schema/SeismicWaveEvent.hpp"
#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-daytime-coupling/schema/CollapsedDebrisRecord.hpp"
#include "stratified-daytime-coupling/schema/CoseismicLoadingForcing.hpp"
#include "stratified-daytime-coupling/schema/CoupledDaytimeBoundaryFluxes.hpp"
#include "stratified-daytime-coupling/schema/CoupledSurfaceFlowTarget.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstdint>
#include <vector>

namespace derivean::engine::stratifiedDaytimeCoupling {

struct CoseismicSpanLoadingDiagnostics {
    std::uint64_t collapsedSpanCount = 0U;
    std::uint64_t fracturedSpanCount = 0U;
    std::vector<CollapsedDebrisRecord> collapsedDebrisRecords{};
};

// Converts an instantaneous seismic-mechanics ground motion sample into a CoseismicLoadingForcing payload.
[[nodiscard]] CoseismicLoadingForcing makeCoseismicForcingFromGroundMotion(
    const seismicMechanics::SeismicGroundMotionSample& groundMotionSample, double coseismicShearStrain = 0.0,
    bool exportCollapsedMassToBallisticQueue = false) noexcept;

// Applies transient coseismic acceleration and dynamic shear stress to StratifiedMatterVolume:
//  1. Amplifies flexural/shear demands on unsupported bridges, arches, and overhangs.
//  2. Accumulates brittleDamageFraction along stressed zones, dynamically increasing Snow (1969)
//     fracture permeability k_fracture so post-quake groundwater springs surge.
//  3. Collapses overstressed ungrounded spans deterministically (1T == NT) into conserved floor talus
//     or into the ballistic export ledger, emitting CollapsedDebrisRecord entries.
void applyCoseismicSpanLoading(stratifiedContinuum::StratifiedMatterVolume& volume,
                               const stratifiedContinuum::StratifiedContinuumMaterialCatalog& catalog,
                               CoupledSurfaceFlowTarget* surfaceFlowTarget, const CoseismicLoadingForcing& forcing,
                               core::WorkQueue* workQueue, CoupledDaytimeBoundaryFluxes& boundaryFluxesInOut,
                               CoseismicSpanLoadingDiagnostics& diagnosticsInOut);

} // namespace derivean::engine::stratifiedDaytimeCoupling
