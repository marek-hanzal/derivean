#pragma once

#include "chronology/constant/JulianTime.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"

#include <cstdint>

namespace derivean::simulation::columnTectonics {

// Equilibrium mid-ocean ridge decompression basalt thickness on modern Earth (White, McKenzie & O'Nions 1992) and
// lifted physical Archean oceanic-crust cap (Herzberg, Condie & Korenaga 2010; Korenaga 2008: ~15-25 km at T_m ~ 1800 K
// while modern ~1600 K mantle yields ~6-7 km), gated strictly on active extensional divergence.
inline constexpr double equilibriumRidgeBasaltThicknessMeters = planetColumns::initialPrimordialBasaltThicknessMeters;
inline constexpr double maximumRidgeDecompressionBasaltThicknessMeters = 25'000.0;
inline constexpr double ridgeDecompressionEmplacementTimescaleSeconds = 1.0e6 * chronology::secondsPerJulianYear;
inline constexpr double youngRidgeLithosphereThicknessMeters = 6'000.0;
// Extensional divergence rate velocity scale (2 mm/yr divided by local cell width sqrt(A_i) for exact mesh-resolution
// invariance across L2..L7) gating passive MORB ridge emplacement so static, converging, or solid-body-rotating plates
// never spontaneously grow oceanic crust.
inline constexpr double ridgeDivergenceGateVelocityMetersPerSecond = 0.002 / chronology::secondsPerJulianYear;

// Silicate mantle partial-melting latent heat Delta H_melt = 4.0e5 J/kg (Katz, Spiegelman & Langmuir 2003, Table 2:
// Delta S = 300 J/(kg*K) -> T*Delta S ~ 4.0e5 J/kg) drawn conservatively from residual mantle during melt extraction.
inline constexpr double silicateMantleMeltingLatentHeatJoulesPerKilogram = 4.0e5;

// Subduction recycling, gravity-scaled lower-crustal/mantle-lithosphere delamination (Kay & Kay 1993; Bird 1979;
// Houseman & Molnar 1997; Jull & Kelemen 2001), Katz et al. (2003) / Grove et al. (2006) hydrous sub-arc wedge
// melting, and Syracuse & Abers (2006) physical trench-to-arc distance (~100-250 km):
//   - intactInteriorCrustRecyclingMobility = 0.0 eliminates spontaneous basalt disappearance inside immobile plate
//     interiors; oceanic basalt recycles physically at convergent subduction edges or deep eclogitic roots.
//   - subductableOceanicVeneerThicknessLimitMeters = 2.5 km guards continental felsic crust from slab-load subduction.
//   - eclogiteDelaminationPressureThresholdPascals = 1.50 GPa (within 1.2-1.5 GPa) scales eclogitization depth
//     inversely with planetary gravity z_ecl = P_ecl / (rho * g).
inline constexpr double subductionRecyclingBasaltThresholdMeters = 9'000.0;
inline constexpr double lowerCrustEclogiteAnatexisBasaltThresholdMeters = 11'000.0;
inline constexpr double subductableOceanicVeneerThicknessLimitMeters = 2'500.0;
inline constexpr double subductableOceanicVeneerTransitionWidthMeters = 1'000.0;
inline constexpr double eclogiteDelaminationPressureThresholdPascals = 1.50e9;
inline constexpr double eclogiteDelaminationPressureRampPascals = 0.25e9;
inline constexpr double eclogiteDelaminationNonlinearExcessScaleMeters = 15'000.0;
inline constexpr double minimumDelaminatedSubMohoLidMeters = 5'000.0;
inline constexpr double lowerCrustDelaminationFelsicThresholdMeters = 60'000.0;
inline constexpr double lowerCrustDelaminationNonlinearExcessScaleMeters = 12'000.0;
inline constexpr double subductionRecyclingTimescaleSeconds = 4.0e6 * chronology::secondsPerJulianYear;
inline constexpr double subductionArcFelsicConversionFraction = 0.095;
inline constexpr double primaryArcMeltToFelsicEfficiency = 0.75;
inline constexpr double maximumSubductionArcFelsicConversionFraction = 0.12;
inline constexpr double subductionWedgeMeltingPressurePascals = 2.5e9;
inline constexpr double referenceSubductionWedgeWaterWeightPercent = 0.80;
inline constexpr double trenchToArcMinimumDistanceMeters = 100'000.0;
inline constexpr double trenchToArcPreferredDistanceMeters = 175'000.0;
inline constexpr double trenchToArcDistanceSpreadMeters = 60'000.0;
inline constexpr double trenchToArcMaximumDistanceMeters = 300'000.0;
inline constexpr double unconfinedMagmaticFelsicCeilingMeters = 20'000.0;
inline constexpr double confinedMagmaticFelsicCeilingMeters = 36'000.0;
inline constexpr double intactInteriorCrustRecyclingMobility = 0.0;
inline constexpr double recyclingBoundaryDamageScale = 0.25;
inline constexpr double deepMohoEclogiteTotalCrustThresholdMeters = 24'000.0;
inline constexpr double deepMohoEclogiteTotalCrustRampMeters = 10'000.0;

// Anhydrous peridotite adiabatic decompression melting beneath buoyant mantle upwellings and thinned rifts (White &
// McKenzie 1995; McKenzie & Bickle 1988; Katz, Spiegelman & Langmuir 2003; Stolper et al. 1981 3.5 GPa neutral
// buoyancy; Detrick & Crough 1978; Watts 2001).
inline constexpr double decompressionMeltMaximumPressurePascals = 3.5e9;
inline constexpr double maximumMantleBasaltMeltFertilityFraction = 0.22;
inline constexpr double maximumDecompressionMeltExcessThicknessMeters = 35'000.0;
inline constexpr double decompressionMeltEmplacementTimescaleSeconds = 15.0e6 * chronology::secondsPerJulianYear;
inline constexpr double decompressionMeltUnderplateFraction = 0.35;
inline constexpr double decompressionMeltExtrusiveEdificeFraction = 0.35;
inline constexpr double subductionArcExtrusiveEdificeFraction = 0.15;
inline constexpr double decompressionMeltLithosphereThinningFloorMeters = 25'000.0;
inline constexpr double decompressionMeltLithosphereRejuvenationScaleMeters = 20'000.0;
inline constexpr double decompressionMeltKeelRejuvenationScaleMeters = 45'000.0;
inline constexpr double decompressionAmbientReferenceFelsicScaleMeters = 5'000.0;
inline constexpr double decompressionMeltAmbientScatterBandKelvin = 25.0;

// Physical Archean tonalite-trondhjemite-granodiorite (TTG) differentiation by partial melting of thickened hydrated
// basaltic oceanic plateaus / volcanic roots (Moyen & Martin 2012, Lithos 148:312-336; Rapp & Watson 1995, J. Petrol.
// 36:891-931; Bedard 2006, EPSL 241:89-105): draws mass strictly from thickened basalt (30% TTG felsic + 70% dense
// garnet-amphibolite/eclogitic restite returning to mantle), never directly from mantle peridotite or static fabric.
inline constexpr double archeanTtgMinimumMantleTemperatureKelvin = 1810.0;
inline constexpr double archeanTtgTemperatureRampKelvin = 50.0;
inline constexpr double archeanTtgPlumeExcessThresholdKelvin = 25.0;
inline constexpr double archeanTtgPlumeExcessRampKelvin = 30.0;
inline constexpr double archeanTtgMinimumBasaltThicknessMeters = 10'000.0;
inline constexpr double archeanTtgFullBasaltThicknessMeters = 18'000.0;
inline constexpr double archeanTtgBasaltPrecursorSaturationMeters = 6'000.0;
inline constexpr double archeanTtgMinimumMohoPressurePascals = 0.36e9;
inline constexpr double archeanTtgFullMohoPressurePascals = 0.80e9;
inline constexpr double archeanTtgDeepRootMinimumPressurePascals = 0.85e9;
inline constexpr double archeanTtgDeepRootFullPressurePascals = 1.15e9;
inline constexpr double archeanTtgTargetThicknessMeters = 18'000.0;
inline constexpr double archeanTtgDifferentiationTimescaleSeconds = 180.0e6 * chronology::secondsPerJulianYear;

// Hydrous/thermal overriding back-arc weakening belt (~150-350 km behind active subduction trenches; Hyndman, Currie &
// Mazzotti 2005; Currie & Hyndman 2006): propagates softening across continent-continent edges behind trenches so
// Andean-style cordilleran shortening localizes naturally.
inline constexpr double backArcWeakeningInnerDistanceMeters = 180'000.0;
inline constexpr double backArcWeakeningOuterDistanceMeters = 350'000.0;
inline constexpr double backArcHydrousYieldReductionFraction = 0.25;

// Explicit parabolic stability CFL bound for Bird (1991) lower-crustal diffusion (dt * (D_lc / A_i) * sum(L_e / d_e)
// <= 0.40, i.e. dt <= ~0.10 * dx^2 / D_lc on hexagonal Voronoi meshes), paired with the non-inverting edge monotonicity
// cap so extreme hot Archean diffusivities never stall integration with > 16 diffusion-only substeps.
inline constexpr double lowerCrustDiffusionCflNumber = 0.40;
inline constexpr std::uint32_t maximumLowerCrustDiffusionSubsteps = 16U;

} // namespace derivean::simulation::columnTectonics
