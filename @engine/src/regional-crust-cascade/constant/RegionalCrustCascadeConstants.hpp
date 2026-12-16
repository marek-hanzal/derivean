#pragma once

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>

namespace derivean::engine::regionalCrustCascade {

// Exact power-of-two parent-child regional PDE nesting:
// - Stage A (Macro-Regional, Krusne Hory scale): 256 x 256 core @ ~256 m (~65.5 km) + 24-cell halo -> 304 x 304.
// - Stage B (Micro-Regional, Adrspach scale):    256 x 256 core @ ~16 m  (~4.1 km)  + 24-cell halo -> 304 x 304.
// - Stage C (Outcrop-Scale, boulder/joint scale):256 x 256 core @ ~2.0 m (~512 m)   + 24-cell halo -> 304 x 304.
inline constexpr std::uint32_t regionalTileCoreSideCells = 256U;
inline constexpr std::uint32_t regionalTileHaloCells = 24U;
inline constexpr std::uint32_t regionalTileTotalSideCells = regionalTileCoreSideCells + 2U * regionalTileHaloCells;
inline constexpr std::uint32_t regionalTileTotalCellCount = regionalTileTotalSideCells * regionalTileTotalSideCells;
inline constexpr std::uint32_t stageBSubdivisionsPerStageA = 16U;
inline constexpr std::uint32_t stageCSubdivisionsPerStageB = 8U;

inline constexpr double targetStageACellSpacingMeters = 256.0;
inline constexpr double targetStageACoreWidthMeters =
    targetStageACellSpacingMeters * static_cast<double>(regionalTileCoreSideCells);
inline constexpr double targetStageBCellSpacingMeters = 16.0;
inline constexpr double targetStageCCellSpacingMeters = 2.0;

// Bounded LRU cache capacities (~90 MiB per stage max — strictly exceeds full standing/walking stream footprint).
inline constexpr std::size_t stageALeastRecentlyUsedCapacity = 48U;
inline constexpr std::size_t stageBLeastRecentlyUsedCapacity = 48U;
inline constexpr std::size_t stageCLeastRecentlyUsedCapacity = 48U;

// Explicit double-buffered synchronous PDE iteration counts strictly bounded below the 24-cell halo width (including
// brittle localization divergence + conservative gravity-current steps) so core + monotone bicubic readout cells share
// identical domains of dependence across adjacent tiles (zero boundary seam).
inline constexpr std::uint32_t stageASolverIterationCount = 12U;
inline constexpr std::uint32_t stageBSolverIterationCount = 14U;
inline constexpr std::uint32_t stageCSolverIterationCount = 10U;

// Smooth C^1 cross-face cube-edge blending band (4 core cells on each side of the 12 cube edges).
inline constexpr double cubeFaceEdgeBlendCells = 4.0;

// Visual distance-based LOD transitions (anchored to live explorer surface point):
// - Stage C covers the immediate ~480 m outcrop & walking neighborhood (active below 1,500 m altitude) so explorer
//   grounding, Jolt collision, 0.25 m voxel chunks, and local fluid beds evaluate identical Stage C truth (0.000000 m).
// - Stage B spans the mid-field up to 4.5-5.0 km before cross-fading smoothly into Stage A.
// - Stage A spans the entire 64 km relief horizon and Clipmap Ring 2 before cross-fading into L_surface + craters.
inline constexpr double stageCVisualFullRadiusMeters = 420.0;
inline constexpr double stageCVisualFadeEndRadiusMeters = 480.0;
inline constexpr double stageCActivationMaximumAltitudeMeters = 1'500.0;
inline constexpr double stageBVisualFullRadiusMeters = 4'500.0;
inline constexpr double stageBVisualFadeEndRadiusMeters = 5'000.0;
inline constexpr double stageAVisualFullRadiusMeters = 58'000.0;
inline constexpr double stageAVisualFadeEndRadiusMeters = 64'000.0;

// Dry cohesionless granular Coulomb angle of repose S_c = tan(34 deg) ~= 0.6745 (Carson & Kirkby 1972;
// Roering, Kirchner & Dietrich 1999; see docs/credits.md).
inline constexpr double dryCoulombReposeSlope = 0.6745085168424265;

// Intact cohesive bedrock internal friction angle phi = 35 deg (Hoek & Brown 1997; Schmidt & Montgomery 1995) and
// Hoek-Brown outcrop rock-mass cohesion reduction scaling intact laboratory EOS cohesionPascals to cliff-mass scale.
inline constexpr double intactBedrockFrictionAngleRadians = 35.0 * std::numbers::pi / 180.0;
inline constexpr double intactBedrockFrictionSlope = 0.7002075382097097;
inline constexpr double intactBedrockRockMassCohesionScale = 0.045;
inline constexpr double referenceIntactLaboratoryCohesionPascals = 20.0e6;
inline constexpr double referenceIntactRockDensityKilogramsPerCubicMeter = 2'950.0;

// Thermo-viscous solidifying gravity-current constants (Griffiths & Fink 1992; Kerr, Griffiths & Cashman 2006;
// Roscoe 1952 suspension rheology; see docs/credits.md).
inline constexpr double stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth = 5.670374419e-8;
inline constexpr double maximumCrystalPackingFraction = 0.60;
inline constexpr double einsteinRoscoeViscosityExponent = 2.5;
inline constexpr double referenceSilicateSpecificHeatJoulesPerKilogramKelvin = 1'250.0;
inline constexpr double referenceSilicateLatentHeatOfFusionJoulesPerKilogram = 4.0e5;

// Anderson (1951) / Byerlee (1978) conjugate Coulomb shear half-angle theta_c = pi/4 - atan(0.60)/2 ~= 29.52 deg.
inline constexpr double andersonConjugateCosine = 0.8701829627051586;
inline constexpr double andersonConjugateSine = 0.4927287401985726;

// Reference tectonic strain rate for dimensionless strain-tensor normalization (~1 cm/yr across 1,000 km).
inline constexpr double referenceTectonicStrainRatePerSecond = 3.0e-16;

// Reference silicate rock Young's modulus, Poisson ratio, and mantle-air buoyancy gradient (Turcotte & Schubert 2014).
inline constexpr double referenceLithosphereYoungModulusPascals = 70.0e9;
inline constexpr double referenceLithospherePoissonRatio = 0.25;
inline constexpr double referenceBuoyancyRestoringGradientNewtonsPerCubicMeter = 29'430.0;

} // namespace derivean::engine::regionalCrustCascade
