#pragma once

#include "planet-chronology/constant/PlanetGenerationTime.hpp"

#include <cstddef>
#include <cstdint>

namespace derivean::simulation::tectonicPlates {

// Lithosphere strength, brittle-ductile yielding, damage/healing, and spherical rigid-plate torque-balance constants.
// Literature / physical reference scales (Section 1) and DeRivean continuum-closure parameters (Section 2) are
// separated explicitly. Full bibliography is maintained in docs/credits.md.

// --- 1. Literature & Planetary Physical Reference Parameters ---

// Representative oceanic/mafic lithospheric mantle density ~3,300 kg/m^3 (Turcotte & Schubert 2014 Ch. 4 & 6).
inline constexpr double lithosphereReferenceDensityKilogramsPerCubicMeter = 3'300.0;

// Brittle-ductile lithosphere yield-strength envelope (Byerlee 1978; Moresi & Solomatov 1998; Turcotte & Schubert
// 2014): effective planetary friction coefficient ~0.06-0.10 (reflecting hydrostatic/elevated pore pressure & fault
// fabric), intact rock cohesion ~10 MPa, and reference tectonic ductile strain rate ~1e-15 s^-1.
inline constexpr double lithosphereIntactCohesionPascals = 10.0e6;
inline constexpr double lithosphereEffectiveFrictionCoefficient = 0.08;
inline constexpr double lithosphereReferenceDuctileStrainRatePerSecond = 1.0e-15;

// --- 2. DeRivean Thin-Sheet Closure, Damage/Healing & Plate Kinematics Calibration Parameters ---

// Low-viscosity asthenospheric shear channel closure (qualitatively motivated by Richards et al. 2001 §4, who used a
// ~300 km / 10^-3 viscosity-drop LVZ and ~140 MPa yield stress in 3D spherical shells, and Mitrovica & Forte 2004):
// DeRivean's 2D thin-sheet closure calibrates a 200 km shear channel with 0.25 ratio relative to the upper-mantle
// Arrhenius viscosity scale (~1e20-5e20 Pa*s at modern mantle temperatures) to yield Earth-like cm/yr plate speeds.
inline constexpr double asthenosphereChannelThicknessMeters = 200'000.0;
inline constexpr double asthenosphereViscosityScaleRatio = 0.25;

// Minimum mechanically coherent lithospheric lid thickness required to sustain brittle-ductile membrane stress (5 km).
inline constexpr double minimumMechanicalLithosphereThicknessMeters = 5'000.0;

// Strain-weakening & thermal damage-healing memory (qualitatively motivated by Bercovici & Ricard 2012;
// Foley, Bercovici & Landuyt 2012; DeRivean continuum closure timescales and thresholds):
// - Intact-to-damaged strength reduction factor 0.80 (fully damaged fault retains 20% residual friction).
// - Damage growth timescale 6 Myr at twice yield stress; thermal healing timescale 45 Myr at 1,600 K reference mantle
//   with Arrhenius activation temperature 18,000 K.
// - Edge rupture threshold D >= 0.50 separates broken plate-boundary zones from intact plate interiors.
inline constexpr double lithosphereDamageWeakeningFraction = 0.80;
inline constexpr double lithosphereDamageGrowthTimescaleSeconds = 6.0e6 * chronology::secondsPerJulianYear;
inline constexpr double lithosphereDamageReferenceHealingTimescaleSeconds = 45.0e6 * chronology::secondsPerJulianYear;
inline constexpr double lithosphereDamageHealingActivationTemperatureKelvin = 18'000.0;
inline constexpr double lithosphereMinimumYieldStrengthPascals = 1.0e6;
inline constexpr double lithosphereRuptureDamageThreshold = 0.50;

// Minimum fraction of a connected solid component's internal edge length that must be ruptured (D >= 0.50)
// before that component breaks into multiple coherent plates.
inline constexpr double minimumComponentRupturedEdgeLengthFraction = 0.03;
// DeRivean geometric core-separation calibration (~3,200 km, chosen as the characteristic half-diameter of a ~12-plate
// Earth partition sqrt(4*pi/12)*R / 2 to produce Earth-like ~7-15 major plates independently of SCVT mesh resolution;
// cf. Mallard et al. 2016 for natural subduction-controlled large-plate area distributions).
inline constexpr double minimumPlateCoreSeparationMeters = 3'200'000.0;
// Minimum shear-coupling boundary layer thickness (20 km) preventing unphysical 1/h stress blow-up in very young thin
// lids.
inline constexpr double minimumLithosphereShearCouplingThicknessMeters = 20'000.0;
// Minimum physical plate area fraction (~2.2% of planetary surface, ~11 million km^2, ~60 L=4 SCVT cells) so
// small discretization fragments merge deterministically into their strongest intact neighbor plate.
inline constexpr double minimumTectonicPlateAreaFraction = 0.022;
// Number of midpoint depth quadrature layers integrating the brittle-ductile yield-strength envelope.
inline constexpr std::size_t lithosphereYieldQuadratureLayerCount = 12U;

// Coupled plate-boundary viscous margin resistance length scale relative to basal asthenospheric shear coupling
// (Forsyth & Uyeda 1975: collisional/transform margins resist relative plate motion with equal-and-opposite torques;
// drops linearly with boundary damage down to the damaged retention fraction).
inline constexpr double plateBoundaryResistanceLengthScaleMeters = 120'000.0;
inline constexpr double plateBoundaryDamagedResistanceRetentionFraction = 0.20;

// Kinematic boundary classification (DeMets, Gordon & Argus 2010):
// Edges with relative speed below minimumRelativeSpeed classify as Stationary; otherwise |normal| >= 0.45 *
// |tangential| classifies as Divergent (normal < 0) or Convergent (normal > 0), and more oblique margins classify as
// Transform.
inline constexpr double plateBoundaryNormalToTangentialThreshold = 0.45;
inline constexpr double plateBoundaryMinimumRelativeSpeedMetersPerSecond = 1.0e-13;
// Post-NNR global sanity cap on published plate surface speed (~100 cm/yr equivalent), applied uniformly across all
// plates so exact zero net rotation is preserved.
inline constexpr double maximumPlateSurfaceSpeedMetersPerSecond = 1.0 / chronology::secondsPerJulianYear;

} // namespace derivean::simulation::tectonicPlates
