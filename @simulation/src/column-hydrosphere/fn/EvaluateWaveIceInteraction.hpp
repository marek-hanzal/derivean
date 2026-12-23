#pragma once

namespace derivean::simulation::columnHydrosphere {

// Meylan, Bennetts & Kohout (2014) GRL 41(14) 5046-5051 (WAVEWATCH III IC4M2) frequency-dependent spatial wave-energy
// attenuation rate alpha_E(f) [1/m] in sea ice with modest sqrt(h / 1 m) thickness modulation (docs/credits.md).
[[nodiscard]] double evaluateMeylanIceEnergyAttenuationRatePerMeter(double frequencyHertz,
                                                                    double seaIceConcentrationFraction,
                                                                    double seaIceThicknessMeters) noexcept;

// Spectral wave amplitude transmission factor exp(-0.5 * alpha_E(f) * penetrationDistanceMeters) in [0, 1].
[[nodiscard]] double evaluateMeylanIceAmplitudeTransmission(double angularFrequencyRadiansPerSecond,
                                                            double seaIceConcentrationFraction,
                                                            double seaIceThicknessMeters,
                                                            double penetrationDistanceMeters) noexcept;

// Squire et al. (1995) Annu. Rev. Fluid Mech. 27, 115-168 Archimedean rigid floating-floe area-averaged heave
// response R_heave(k * D) = sinc(k * D / 2) filtering short chop on macro tabular floes while passing long swell
// and tsunamis (docs/credits.md).
[[nodiscard]] double evaluateSquireRigidFloeHeaveTransfer(double localWavenumberRadiansPerMeter,
                                                          double floeDiameterMeters) noexcept;

// Timco & Weeks (2010) Cold Regions Sci. Technol. 60(2) 107-129 thin-plate wave-induced bending strain
// epsilon = 0.25 * h_ice * k^2 * H_s (docs/credits.md).
[[nodiscard]] double evaluateTimcoWeeksFlexuralStrain(double seaIceThicknessMeters,
                                                      double dominantWavenumberRadiansPerMeter,
                                                      double effectiveSignificantWaveHeightMeters) noexcept;

// Smooth flexural breakup fraction in [0, 1] comparing wave bending strain against Timco & Weeks (2010) critical
// sea-ice flexural failure strain (sigma_f / E* = 1e-4).
[[nodiscard]] double evaluateSeaIceFlexuralBreakupFraction(double seaIceThicknessMeters,
                                                           double dominantWavenumberRadiansPerMeter,
                                                           double effectiveSignificantWaveHeightMeters) noexcept;

// Finite-depth coastal flexural breakup evaluating Fenton & McKee (1990) wavenumber, Airy linear shoaling,
// McCowan (1894) / Miche (1944) depth-and-steepness breaking, and Archimedes floating ice-thickness bounds.
[[nodiscard]] double evaluateFiniteDepthSeaIceFlexuralBreakupFraction(
    double waterDepthMeters, double inFloeIceThicknessMeters, double deepWaveHeightMeters, double peakPeriodSeconds,
    double surfaceGravityMetersPerSecondSquared) noexcept;

} // namespace derivean::simulation::columnHydrosphere
