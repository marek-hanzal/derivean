#pragma once

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>

namespace derivean::engine::regionalCrustCascade {

// Exact power-of-two 16:1 parent-child regional PDE nesting:
// - Stage A (Macro-Regional, Krusne Hory scale): 256 x 256 core @ ~256 m (~65.5 km) + 24-cell halo -> 304 x 304.
// - Stage B (Micro-Regional, Adrspach scale):    256 x 256 core @ ~16 m  (~4.1 km)  + 24-cell halo -> 304 x 304.
inline constexpr std::uint32_t regionalTileCoreSideCells = 256U;
inline constexpr std::uint32_t regionalTileHaloCells = 24U;
inline constexpr std::uint32_t regionalTileTotalSideCells = regionalTileCoreSideCells + 2U * regionalTileHaloCells;
inline constexpr std::uint32_t regionalTileTotalCellCount = regionalTileTotalSideCells * regionalTileTotalSideCells;
inline constexpr std::uint32_t stageBSubdivisionsPerStageA = 16U;

inline constexpr double targetStageACellSpacingMeters = 256.0;
inline constexpr double targetStageACoreWidthMeters =
    targetStageACellSpacingMeters * static_cast<double>(regionalTileCoreSideCells);
inline constexpr double targetStageBCellSpacingMeters = 16.0;

// Bounded least-recently-used cache capacities (~90 MiB worst-case per stage; guarantees zero thrashing across all
// <= 25 Stage B tiles inside ~10.2 km and <= 16 Stage A tiles inside ~70 km, including cross-face boundaries).
inline constexpr std::size_t stageALeastRecentlyUsedCapacity = 48U;
inline constexpr std::size_t stageBLeastRecentlyUsedCapacity = 48U;

// Explicit double-buffered synchronous PDE iteration counts strictly bounded below the 24-cell halo width (including
// brittle localization divergence + conservative gravity-current steps) so core + Catmull-Rom readout cells share
// identical domains of dependence across adjacent tiles (zero boundary seam).
inline constexpr std::uint32_t stageASolverIterationCount = 12U;
inline constexpr std::uint32_t stageBSolverIterationCount = 14U;

// Smooth C^1 cross-face cube-edge blending band (4 core cells on each side of the 12 cube edges).
inline constexpr double cubeFaceEdgeBlendCells = 4.0;

// Visual distance-based LOD transitions (anchored to explorer chart origin):
// - Stage B stays 100% active past the 4,096 m chart reanchor radius so all near chunks, Jolt collision, explorer
//   grounding, and local fluid beds evaluate identical Stage B elevation (0.000000 m mismatch).
// - Stage A spans the entire 64 km Krusne Hory mountain horizon and Clipmap Ring 2 before smoothly cross-fading into
//   authoritative L=7 + macro craters.
inline constexpr double stageBVisualFullRadiusMeters = 4'500.0;
inline constexpr double stageBVisualFadeEndRadiusMeters = 5'000.0;
inline constexpr double stageAVisualFullRadiusMeters = 58'000.0;
inline constexpr double stageAVisualFadeEndRadiusMeters = 64'000.0;

// Dry cohesionless granular Coulomb angle of repose S_c = tan(34 deg) ~= 0.6745 (Carson & Kirkby 1972;
// Roering, Kirchner & Dietrich 1999; see docs/credits.md).
inline constexpr double dryCoulombReposeSlope = 0.6745085168424265;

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
