#pragma once

#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-daytime-coupling/schema/CoupledDaytimeBoundaryFluxes.hpp"
#include "stratified-daytime-coupling/schema/CoupledSurfaceFlowTarget.hpp"
#include "stratified-daytime-coupling/schema/ImpactorExcavationSpecification.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstdint>

namespace derivean::engine::stratifiedDaytimeCoupling {

struct ImpactorExcavationDiagnostics {
    std::uint64_t excavatedColumnCount = 0U;
    std::uint64_t rimDepositColumnCount = 0U;
    double excavatedSolidMassKilograms = 0.0;
    double depositedRimSolidMassKilograms = 0.0;
    double escapedSolidMassKilograms = 0.0;
};

// Excavates a transient paraboloidal impactor cavity across arbitrary Multi-Span RLE stacks in
// StratifiedMatterVolume, conserving 100% of excavated solid, carrier fluid, and dissolved solute mass
// across the Melosh (1989) r^-3 ejecta rim deposit and the escape boundary ledger while fracturing
// sub-crater rock via brittleDamageFraction.
void applyImpactorSpanExcavation(stratifiedContinuum::StratifiedMatterVolume& volume,
                                 const stratifiedContinuum::StratifiedContinuumMaterialCatalog& catalog,
                                 CoupledSurfaceFlowTarget* surfaceFlowTarget,
                                 const ImpactorExcavationSpecification& specification, core::WorkQueue* workQueue,
                                 CoupledDaytimeBoundaryFluxes& boundaryFluxesInOut,
                                 ImpactorExcavationDiagnostics& diagnosticsInOut);

} // namespace derivean::engine::stratifiedDaytimeCoupling
