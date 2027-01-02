#pragma once

#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-daytime-coupling/schema/CoupledDaytimeBoundaryFluxes.hpp"
#include "stratified-daytime-coupling/schema/CoupledSurfaceFlowTarget.hpp"
#include "stratified-daytime-coupling/schema/ImpactorExcavationDiagnostics.hpp"
#include "stratified-daytime-coupling/schema/ImpactorExcavationSpecification.hpp"

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::stratifiedDaytimeCoupling {

// Excavates a transient paraboloidal impactor cavity across arbitrary Multi-Span RLE stacks in
// StratifiedMatterVolume, conserving 100% of excavated solid, per-row carrier fluid, and dissolved solute mass
// across a full-annulus-normalized Melosh (1989) r^-3 ejecta rim deposit and the escape boundary ledger
// while fracturing sub-crater rock via brittleDamageFraction.
void applyImpactorSpanExcavation(stratifiedContinuum::StratifiedMatterVolume& volume,
                                 const stratifiedContinuum::StratifiedContinuumMaterialCatalog& catalog,
                                 CoupledSurfaceFlowTarget* surfaceFlowTarget,
                                 const ImpactorExcavationSpecification& specification, core::WorkQueue* workQueue,
                                 CoupledDaytimeBoundaryFluxes& boundaryFluxesInOut,
                                 ImpactorExcavationDiagnostics& diagnosticsInOut);

} // namespace derivean::engine::stratifiedDaytimeCoupling
