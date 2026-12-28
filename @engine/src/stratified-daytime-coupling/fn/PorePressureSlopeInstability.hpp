#pragma once

#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-daytime-coupling/schema/CoseismicLoadingForcing.hpp"
#include "stratified-daytime-coupling/schema/CoupledDaytimeBoundaryFluxes.hpp"
#include "stratified-daytime-coupling/schema/CoupledSurfaceFlowTarget.hpp"
#include "stratified-daytime-coupling/schema/SlopeInstabilityParameters.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstdint>
#include <limits>

namespace derivean::engine::stratifiedDaytimeCoupling {

struct SlopeInstabilityDiagnostics {
    std::uint64_t detachedColumnCount = 0U;
    double movedSolidMassKilograms = 0.0;
    double minimumFactorOfSafety = std::numeric_limits<double>::infinity();
};

// Iverson (2000, Water Resources Research 36(7), 1897-1910, DOI 10.1029/2000WR900090, Eq. 27e)
// dimensionless transient pore-pressure response function R(t*) = sqrt(t*/pi) exp(-1/t*) - erfc(1/sqrt(t*)).
[[nodiscard]] double computeIversonTransientPressureHeadResponse(double normalizedTime) noexcept;

// Iverson (2000, DOI 10.1029/2000WR900090, Eqs. 1-3 & 27) Mohr-Coulomb infinite-slope factor of safety
// including pore saturation S_f, leached cement cohesion c_eff, and pseudo-static seismic accelerations.
[[nodiscard]] double computeIversonSlopeFactorOfSafety(
    double effectiveCohesionPascals, double bulkDensityKilogramsPerCubicMeter,
    double poreFluidDensityKilogramsPerCubicMeter, double poreSaturationFraction,
    double surfaceGravityMetersPerSecondSquared, double slopeNormalThicknessMeters, double slipSlopeAngleRadians,
    double internalFrictionTangent, double seismicNormalAccelerationMetersPerSecondSquared = 0.0,
    double seismicTangentialAccelerationMetersPerSecondSquared = 0.0) noexcept;

// Data-driven granular internal friction coefficient tan(phi) evaluated from SolidMatrixPropertyRow.
[[nodiscard]] double computeDataDrivenInternalFrictionTangent(
    const stratifiedContinuum::SolidMatrixPropertyRow& solidRow, double brittleDamageFraction,
    double internalFrictionAngleOverrideRadians = 0.0) noexcept;

// Evaluates pore-pressure, leaching, and coseismic Mohr-Coulomb slope stability over StratifiedMatterVolume,
// detaches FS < 1 overlying spans along dipping basal contacts, routes detached mass deterministically downslope
// (1T == NT two-phase gather/scatter), deposits conserved valley debris, and updates coupled surface-flow beds.
void applyPorePressureSlopeInstability(stratifiedContinuum::StratifiedMatterVolume& volume,
                                       const stratifiedContinuum::StratifiedContinuumMaterialCatalog& catalog,
                                       CoupledSurfaceFlowTarget* surfaceFlowTarget,
                                       const SlopeInstabilityParameters& parameters,
                                       const CoseismicLoadingForcing* coseismicForcing, core::WorkQueue* workQueue,
                                       CoupledDaytimeBoundaryFluxes& boundaryFluxesInOut,
                                       SlopeInstabilityDiagnostics& diagnosticsInOut);

} // namespace derivean::engine::stratifiedDaytimeCoupling
