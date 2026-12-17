#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::surfaceFlowPatch {

// Canonical non-overlapping world-space surface-flow tile: 64 x 64 cells at 2.0 m spacing = 128 m x 128 m.
// Stride equals physical tile extent (128 m) with zero switch hysteresis so every planet coordinate
// belongs deterministically to exactly one authoritative owning tile regardless of camera trajectory.
inline constexpr std::uint32_t defaultLocalFlowGridSideCells = 64U;
inline constexpr double defaultLocalFlowCellSpacingMeters = 2.0;
inline constexpr double defaultLocalFlowWorldTileStrideMeters =
    static_cast<double>(defaultLocalFlowGridSideCells) * defaultLocalFlowCellSpacingMeters;
inline constexpr double defaultLocalFlowTileSwitchDistanceMeters = 0.0;
// Seamless published neighborhood snapshot window centered on the active tile: 128 x 128 cells (256 m x 256 m).
// Unblended interior disc radius is 128 - 30 = 98 m > 64 * sqrt(2) (~90.51 m), so every point and corner
// of the canonical 128 m x 128 m owning tile samples with blendWeight == 1.0 identically across adjacent snapshots.
inline constexpr std::uint32_t defaultLocalFlowSnapshotGridSideCells = 128U;
inline constexpr double defaultLocalFlowEdgeBlendMarginMeters = 30.0;
inline constexpr double defaultLocalFlowMaximumSubstepSeconds = 0.05;
// Outermost single-cell open-boundary rim for Flather (1976) characteristic radiation (no multi-cell wave sponge).
inline constexpr std::uint32_t defaultLocalFlowOpenBoundaryWidthCells = 1U;
inline constexpr double defaultLocalFlowOpenBoundaryMinimumDepthMeters = 0.5;
// Subcritical Froude cap on Flather open-boundary discharge extrapolation to preserve outgoing characteristic sign.
inline constexpr double defaultLocalFlowFlatherMaximumFroudeNumber = 0.75;
// Conservative Courant-Friedrichs-Lewy cap for explicit upwind momentum advection pre-step.
inline constexpr double defaultLocalFlowAdvectionMaximumCourantNumber = 0.45;
// Physical upper bound on finite-differenced isobaric thermal expansivity [1/K] across sharp phase crossings.
inline constexpr double defaultLocalFlowMaximumThermalExpansivityPerKelvin = 5.0e-4;
// Shallow-water hydrostatic free-surface layer depth budget [m]: H / L = 16 / 128 = 1 / 8 << 1
// (Casulli 1990). Never exceeds a column's authoritative liquid volume per surface area V_liq / A_surf.
inline constexpr double defaultLocalFlowMaximumFreeSurfaceLayerDepthMeters = 16.0;
// Upper radiative magma surface skin thickness [m] (Hon et al. 1994 crust growth ~0.4-1.0 cm over 20-60 s;
// Keszthelyi & Denlinger 1996 initial rapid radiative cooling skin).
inline constexpr double defaultRadiativeSurfaceSkinThicknessMeters = 0.005;
// Effective conductive boundary-layer thickness [m] insulating a stagnant chilled silicate skin from isothermal
// bulk magma underneath (Keszthelyi & Denlinger 1996; Turcotte & Schubert 2014, Chapter 4).
inline constexpr double defaultRadiativeConductiveBoundaryLayerMeters = 0.036;
// Physical bounds [m] on dynamic conductive chilled-crust boundary layer thickness during surface convection
// and Rayleigh-Taylor basal delamination (Hon et al. 1994; Solomatov 2000; Turcotte & Schubert 2014, Ch. 4 & 6).
inline constexpr double defaultMinimumConvectiveCrustThicknessMeters = 0.004;
inline constexpr double defaultMaximumConvectiveCrustThicknessMeters = 0.72;
// Critical thermal boundary-layer Rayleigh number governing negative-buoyancy crustal foundering
// (Turcotte & Schubert 2014, Eq. 6.322; Solomatov 2000).
inline constexpr double defaultCriticalBoundaryLayerRayleighNumber = 1000.0;
// Incubation window [s] over which initial thermal boundary-layer instability matures from uniform t = 0 melt
// into differentiated chilled basaltic plates and incandescent convective rifts.
inline constexpr double defaultConvectiveCrustOnsetStartSeconds = 1.5;
inline constexpr double defaultConvectiveCrustOnsetEndSeconds = 5.0;
// Characteristic 3D world-space convective plate and secondary fracture length scales [m] on active magma oceans.
inline constexpr double defaultConvectivePrimaryCellScaleMeters = 52.0;
inline constexpr double defaultConvectiveSecondaryCellScaleMeters = 24.0;
// Effective porous/vesicular basaltic crust thermal-impedance growth multiplier relative to dense silicate diffusivity
// (Hon et al. 1994; Keszthelyi & Denlinger 1996) and peak buoyant rift upwelling renewal rate [1/s] (Solomatov 2000).
inline constexpr double defaultConvectiveCrustGrowthDiffusivityScale = 7200.0;
inline constexpr double defaultPeakConvectiveRiftRenewalRatePerSecond = 1.95;
// Viscoelastic-brittle silicate crust tensile yield rate [1/s] below which calm long-wavelength tidal swells flex the
// chilled skin plastically without tearing, and brittle tensile rupture strain converting excess positive horizontal
// velocity divergence into localized incandescent crust-tearing renewal rate [1/s] (Hon et al. 1994; Turcotte &
// Schubert 2014, Chapter 3).
inline constexpr double defaultSkinTensileYieldRatePerSecond = 3.5e-4;
inline constexpr double defaultSkinTensileRuptureStrain = 4.5e-4;
// Viscoelastic shear strain-rate threshold [1/s] below which chilled crust plates deform coherently without tearing,
// and characteristic shear rupture strain converting excess shear strain rate into upwelling renewal rate [1/s].
inline constexpr double defaultSkinShearYieldStrainRatePerSecond = 5.0e-3;
inline constexpr double defaultSkinShearRuptureStrain = 4.0e-3;
// Vertical free-surface motion threshold [m/s] and flexure length scale [m] for breaking-crest skin disruption.
// Calibrated above calm tidal swells so quiet ocean stays chilled while steep wave crests and rifts glow brightly.
inline constexpr double defaultSkinWaveFlexureThresholdMetersPerSecond = 1.2e-2;
inline constexpr double defaultSkinWaveFlexureLengthScaleMeters = 0.06;
// Upper bound on physical upwelling skin-renewal rate [1/s] for numerical conditioning of implicit coupling.
inline constexpr double defaultMaximumSkinRenewalRatePerSecond = 12.0;
// Canonical non-overlapping world-fixed coupled fluid domain width in tiles on each cube-face interior (3 x 3 = 9 tiles
// covering 384 m x 384 m symmetrically around (0, 0) so west(-1), center(0), east(+1) and all 8 neighbors around (0, 0)
// evolve jointly with exact conservative +-Q inter-tile transmission and zero camera-route dependence).
inline constexpr std::int64_t defaultLocalFlowDomainSideTiles = 3;
// Deterministic hot runtime solver cache and cold archive limits; evicted domains are archived losslessly, and the
// bounded cold archive prunes oldest archived domains strictly deterministically so marathon RAM remains bounded.
inline constexpr std::size_t defaultLocalFlowMaximumCachedActiveTiles = 18U;
inline constexpr std::size_t defaultLocalFlowMaximumCachedInactiveTiles = 256U;
inline constexpr std::size_t defaultLocalFlowMaximumArchivedTiles = 256U;
inline constexpr std::size_t defaultLocalFlowMaximumSeamHistoryRecordsPerSeam = 256U;
// Internal catch-up batch chunk duration [s]; catch-up loops across batches until physics reaches session time.
inline constexpr double defaultLocalFlowMaximumCatchUpSeconds = 30.0;

// Maps any finite nonnegative session duration onto the canonical 0.05 s fixed-substep integer tick count so live
// stepping at arbitrary frame rates (20 Hz, 40 Hz, 60 Hz, irregular) and catch-up execute identical physical ticks.
[[nodiscard]] inline std::uint64_t computeCanonicalSurfaceFlowSubstepCount(double elapsedSeconds) noexcept {
    if (!std::isfinite(elapsedSeconds) || !(elapsedSeconds > 0.0)) {
        return 0U;
    }
    const double exactRatio = elapsedSeconds / defaultLocalFlowMaximumSubstepSeconds;
    const double rounded = std::round(exactRatio);
    if (rounded >= 0.0 && std::abs(exactRatio - rounded) <= 1.0e-7 * std::max(1.0, rounded)) {
        return static_cast<std::uint64_t>(rounded);
    }
    return static_cast<std::uint64_t>(std::floor(exactRatio + 1.0e-12));
}

} // namespace derivean::engine::surfaceFlowPatch
