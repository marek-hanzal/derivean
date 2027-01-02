#pragma once

#include "seismic-mechanics/schema/SeismicWaveEvent.hpp"
#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-daytime-coupling/schema/CoseismicLoadingForcing.hpp"
#include "stratified-daytime-coupling/schema/CoseismicSpanLoadingDiagnostics.hpp"
#include "stratified-daytime-coupling/schema/CoupledDaytimeBoundaryFluxes.hpp"
#include "stratified-daytime-coupling/schema/CoupledSurfaceFlowTarget.hpp"

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::stratifiedDaytimeCoupling {

// Converts an instantaneous seismic-mechanics ground motion sample into a CoseismicLoadingForcing payload,
// preserving signed directional (east, north, up) acceleration components from local chart (east, up, south) axes.
[[nodiscard]] CoseismicLoadingForcing makeCoseismicForcingFromGroundMotion(
    const seismicMechanics::SeismicGroundMotionSample& groundMotionSample, double coseismicShearStrain = 0.0,
    bool exportCollapsedMassToBallisticQueue = false) noexcept;

// Applies transient coseismic acceleration and dynamic shear stress to StratifiedMatterVolume:
//  1. Amplifies flexural/shear demands on unsupported bridges, arches, and overhangs.
//  2. Accumulates brittleDamageFraction along stressed zones, dynamically increasing Snow (1969)
//     fracture permeability k_fracture so post-quake groundwater springs surge.
//  3. Collapses overstressed ungrounded spans deterministically (1T == NT) into conserved floor talus
//     or into the ballistic export ledger, emitting directional CollapsedDebrisRecord entries.
void applyCoseismicSpanLoading(stratifiedContinuum::StratifiedMatterVolume& volume,
                               const stratifiedContinuum::StratifiedContinuumMaterialCatalog& catalog,
                               CoupledSurfaceFlowTarget* surfaceFlowTarget, const CoseismicLoadingForcing& forcing,
                               core::WorkQueue* workQueue, CoupledDaytimeBoundaryFluxes& boundaryFluxesInOut,
                               CoseismicSpanLoadingDiagnostics& diagnosticsInOut);

} // namespace derivean::engine::stratifiedDaytimeCoupling
