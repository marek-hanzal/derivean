#pragma once

#include "chronology/constant/JulianTime.hpp"

#include <cstdint>

namespace derivean::simulation::crustalImpacts {

// Primary physical crater morphometry & gravity scaling constants (Pike 1977; Melosh 1989; Holsapple 1993).
inline constexpr double earthReferenceSurfaceGravityMetersPerSecondSquared = 9.81;
inline constexpr double simpleToComplexReferenceDiameterMeters = 3200.0;
inline constexpr double simpleCraterDepthToDiameterRatio = 0.20;
inline constexpr double complexCraterDepthPowerLawExponent = 0.30;
inline constexpr double centralPeakHeightPowerLawExponent = 0.51;
inline constexpr double centralPeakReferenceAmplitudeFactor = 0.22;
inline constexpr double maximumCentralPeakToExcavationRatio = 0.52;
inline constexpr double peakRingTransitionStartDiameterMeters = 60'000.0;
inline constexpr double peakRingTransitionEndDiameterMeters = 120'000.0;
inline constexpr double peakRingNormalizedRadius = 0.28;

// Continuous ejecta outer cutoff multiples and radial power-law exponent (Melosh 1989, Ch. 6).
inline constexpr double simpleEjectaOuterRadiusMultiple = 3.5;
inline constexpr double complexEjectaOuterRadiusMultiple = 3.0;
inline constexpr double ejectaThicknessPowerLawExponent = 3.0;

// Authoritative diameter bounds spanning eye-level mesoscale bowls to giant orbital basins.
inline constexpr double minimumMesoscaleCraterDiameterMeters = 40.0;
inline constexpr double maximumMesoscaleCraterDiameterMeters = 4000.0;
inline constexpr double minimumMacroCraterDiameterMeters = 4000.0;
inline constexpr double maximumMacroCraterDiameterMeters = 300'000.0;

// Early inner Solar System bombardment chronology and size-frequency slope (Neukum, Ivanov & Hartmann 2001;
// Marchi et al. 2014). Exponential e-folding timescale tau = 1 / (6.93 Ga^-1) ~= 144 Myr.
inline constexpr double earlyBombardmentDecayTimescaleSeconds = 144.0e6 * chronology::secondsPerJulianYear;
inline constexpr double hadeanToPresentFluxContrastRatio = 2.0e4;
inline constexpr double initialHadeanOneKilometerFluxPerSquareKilometerPerMegayear = 0.010;
inline constexpr double initialHadeanMacroImpactsPerMegayearAtEarthArea = 260.0;
inline constexpr double earthReferenceSurfaceAreaSquareMeters = 5.100644719e14;
inline constexpr double differentialSizeFrequencyExponent = 3.0;

// Archive-safe upper bound on explicitly tracked planetary macro basins (D = 4 km .. 300 km).
inline constexpr std::uint32_t maximumSurvivingMacroCraterCount = 8192U;

// Mesoscale logarithmic diameter octaves (Band 0: 1.2-4 km, Band 1: 400-1200 m, Band 2: 130-400 m, Band 3: 40-130 m).
inline constexpr std::uint32_t mesoscaleBandCount = 4U;
inline constexpr std::uint32_t mesoscaleSlotsPerTile = 8U;

// Tectonic and visco-plastic relaxation timescale parameters.
inline constexpr double craterTectonicDegradationStrainScale = 0.08;
inline constexpr double maximumCraterDegradationFraction = 0.92;

} // namespace derivean::simulation::crustalImpacts
