#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"

#include <cstdint>
#include <numbers>

namespace derivean::simulation::columnImpacts {

// Incoming heliocentric asteroid radiative equilibrium temperature near 1 AU (~255 K).
inline constexpr double incomingBolideEquilibriumTemperatureKelvin = 255.0;

// Nyquist minimum final crater rim diameter relative to local Voronoi characteristic cell spacing at which the crater
// bowl, raised rim, and continuous r^-3 ejecta blanket are physically excavated and redistributed across PlanetColumns
// (2.0 * h, matching crustalImpacts::defaultBakedResolutionDiameterFactor so center/edge/vertex basins never alias or
// vanish). Smaller macro craters remain tracked analytically in ImpactCraterCatalog::macroCraters without double-count.
inline constexpr double resolvedBasinGridSpacingMultiple = crustalImpacts::defaultBakedResolutionDiameterFactor;

// Column-scale engineering reservoir floor preserving positive crustal thermal mass on thin 7 km oceanic columns while
// allowing full 4-5 km basin excavation on 7-35 km crust. Sensitivity check [0.80..0.95] changes basin rim/bowl relief
// < 1% on 35 km continental crust and keeps thin oceanic crust strictly positive without floor clamping artifacts.
inline constexpr double maximumColumnExcavationCrustFraction = 0.90;

// Column-scale shock-heat partitioning lower bound retaining >= 15% of local shock thermal energy inside the crustal
// column when a giant transient cavity penetrates deep into the upper mantle (d_tc >> H_crust); the remainder directly
// shock-heats the underlying upper mantle. Sensitivity check [0.10..0.30] changes post-step planetary mantle T < 0.2 K.
inline constexpr double minimumThroughCrustShockHeatFraction = 0.15;

// Deterministic Hartmann-saturation retention bound on explicit sub-resolution macro craters in
// ImpactCraterCatalog::macroCraters (~8,192 largest/freshest surviving bowls, leaving the channel's technical
// runaway ceiling defaultMaximumTechnicalMacroCraterCount intact for single-step batch insertion). Any excess
// saturated craters beyond 8,192 are conservatively absorbed into host-cell impact gardening burial depth and
// optical degradation in EvolveMacroCraterCatalog.hpp rather than piling up 300k+ overprinted Hadean records.
inline constexpr std::uint32_t maximumRetainedSubResolutionMacroCraters = 8192U;

// Byerlee frictional-brittle lithospheric strength bounds (Byerlee 1978; Brace & Kohlstedt 1980) paired with modeled
// engineering floor/ceiling bounds [20, 500] MPa when evaluating Melosh (1989) spherical shock-wave attenuation
// P(r) > sigma_y motivated by O'Neill et al. (2017, 2020) giant-impact subduction initiation (see docs/credits.md).
inline constexpr double byerleeFrictionCoefficient = 0.60;
inline constexpr double minimumLithosphericShockYieldStressPascals = 20.0e6;
inline constexpr double maximumLithosphericShockYieldStressPascals = 500.0e6;

// Mean outward cosine factor <cos(psi)> = 1 / sqrt(2) for an axisymmetric 45-degree Maxwell Z-model escaping ejecta
// cone (Maxwell 1977; Housen & Holsapple 2011), guaranteeing |p_escaped| = sqrt(m_escaped * E_escaped) <= sqrt(2*m*E).
inline constexpr double escapingEjectaConeMomentumFactor = 0.5 * std::numbers::sqrt2;

// Physical resurfacing survival threshold below which a column's prior solid crater generation is completely replaced
// (incrementing cellSurfaceGenerationId by 2 and resetting material origin); above this threshold survival degrades
// multiplicatively via optical depth increment -ln(survival) with exact dt-invariance.
inline constexpr double completeResurfacingSurvivalThreshold = 1.0e-6;

// Column-scale upper bound on fractional cratonic keel disruption per through-lithosphere resolved basin excavation.
// Sensitivity check [0.15..0.35] preserves cratonic longevity across LHB while allowing partial local root thinning.
inline constexpr double maximumBasinCratonicKeelDisruptionFraction = 0.25;

// Semigroup-invariant fluvial, glacial, and coastal bedrock denudation relief scale
// H = max(10 m, 0.65 * (rimHeight + 0.5 * excavationDepth)) so eroding one relief scale degrades crater rim/bowl
// relief by 1 - 1/e (Craddock & Howard 2002, JGR Planets 107(E11), 5111; Howard 2007, Geomorphology 91, 332-363).
// Sensitivity [0.50..0.80] rapidly erases humid Earth mesoscale bowls while retaining tens-of-Myr cratonic basins.
inline constexpr double minimumCraterDenudationReliefScaleMeters = 10.0;
inline constexpr double craterDenudationRimHeightWeight = 0.65;
inline constexpr double craterDenudationExcavationDepthFraction = 0.5;

// Resolution-invariant prompt impact-pond metallic-iron diapiric core segregation bounds (Rubie et al. 2003; Monteux
// et al. 2009; Dahl & Stevenson 2010; Golabek et al. 2009; Kendall & Melosh 2016; Marchi et al. 2018):
//   - Impact melt pond mobilization activates across V_melt / V_Fe in [1.0, 5.0] so coalesced liquid metal separates
//     inside a continuous shock-melted silicate pool.
//   - Through-lithosphere diapir breach ramps across d_tc / H_L in [0.50, 1.00] (matching cratonic keel disruption).
//   - On fully solid lithosphere impacts, up to 95% of coalesced metallic iron plunges diapirically into the core,
//     leaving >= 5% finely emulsified late-veneer meteoritic iron in the proximal crust.
inline constexpr double minimumImpactMeltToIronVolumeRatioForDiapirSegregation = 1.0;
inline constexpr double fullImpactMeltToIronVolumeRatioForDiapirSegregation = 5.0;
inline constexpr double impactDiapirLithosphericPenetrationOnsetRatio = 0.50;
inline constexpr double impactDiapirLithosphericPenetrationFullRatio = 1.00;
inline constexpr double maximumSolidImpactPromptCoreIronSegregationFraction = 0.95;

} // namespace derivean::simulation::columnImpacts
