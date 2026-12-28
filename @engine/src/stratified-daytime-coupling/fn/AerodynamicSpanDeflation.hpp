#pragma once

#include "stratified-continuum/schema/StratifiedColumnSpan.hpp"
#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"
#include "stratified-daytime-coupling/schema/AerodynamicDeflationForcing.hpp"
#include "stratified-daytime-coupling/schema/CoupledDaytimeBoundaryFluxes.hpp"
#include "stratified-daytime-coupling/schema/CoupledSurfaceFlowTarget.hpp"
#include "work-queue/service/WorkQueue.hpp"

namespace derivean::engine::stratifiedDaytimeCoupling {

struct AerodynamicDeflationDiagnostics {
    double deflatedSolidMassKilograms = 0.0;
    double transportedInTileSolidMassKilograms = 0.0;
    double exportedBoundarySolidMassKilograms = 0.0;
};

// Fecan, Marticorena & Bergametti (1999, Ann. Geophys. 17(1), 149-157, DOI 10.1007/s00585-999-0149-7, Eq. 14)
// residual adsorbed moisture threshold w' [%] as a function of clay mass fraction [%].
[[nodiscard]] double computeFecanThresholdMoisturePercent(double clayMassFractionPercent) noexcept;

// Fecan, Marticorena & Bergametti (1999, Eq. 15) capillary moisture cohesion stiffening factor
// u_*ft_wet / u_*ft_dry = sqrt(1 + 1.21 * (sigma / sigma_ref) * (w - w')^0.68) for w > w', else 1.0.
[[nodiscard]] double computeFecanCapillaryThresholdMultiplier(
    double gravimetricMoisturePercent, double clayMassFractionPercent,
    double fluidSurfaceTensionNewtonsPerMeter =
        stratifiedContinuum::referenceFluidSurfaceTensionNewtonsPerMeter) noexcept;

// Evaluates aerodynamic critical bed shear stress tau_crit [Pa] combining Shao & Lu (2000) / Bagnold (1941)
// granular fluid threshold, Fecan et al. (1999) capillary moisture stiffening, and cementation cohesion.
[[nodiscard]] double computeAerodynamicCriticalShearStressPascals(
    const stratifiedContinuum::StratifiedColumnSpan& topSpan,
    const stratifiedContinuum::StratifiedContinuumMaterialCatalog& catalog, double airDensityKilogramsPerCubicMeter,
    double clayMassFractionPercent = defaultClayMassFractionPercent,
    double cementationShearCouplingFactor = defaultCementationShearCouplingFactor) noexcept;

// Applies aerodynamic wind-shear deflation across subaerial top spans of StratifiedMatterVolume,
// transporting entrained granular matter conservatively downwind (1T == NT two-phase gather/scatter)
// and recording exported aeolian mass at open tile boundaries.
void applyAerodynamicSpanDeflation(stratifiedContinuum::StratifiedMatterVolume& volume,
                                   const stratifiedContinuum::StratifiedContinuumMaterialCatalog& catalog,
                                   CoupledSurfaceFlowTarget* surfaceFlowTarget,
                                   const AerodynamicDeflationForcing& forcing, double stepDeltaSeconds,
                                   core::WorkQueue* workQueue, CoupledDaytimeBoundaryFluxes& boundaryFluxesInOut,
                                   AerodynamicDeflationDiagnostics& diagnosticsInOut);

} // namespace derivean::engine::stratifiedDaytimeCoupling
