#pragma once

#include "surface-acoustics/constant/AcousticPropagationConstants.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace derivean::engine::surfaceAcoustics {

// Ideal-gas local speed of sound c = sqrt(gamma * R_specific * T) [m/s].
[[nodiscard]] inline double computeLocalSpeedOfSoundMetersPerSecond(double atmosphericTemperatureKelvin) noexcept {
    const double sanitizedTemperatureKelvin =
        (std::isfinite(atmosphericTemperatureKelvin) && atmosphericTemperatureKelvin > 20.0)
            ? atmosphericTemperatureKelvin
            : standardReferenceTemperatureKelvin;
    const double speedOfSound =
        std::sqrt(adiabaticIndexDryAir * specificGasConstantDryAirJoulesPerKilogramKelvin * sanitizedTemperatureKelvin);
    return std::clamp(speedOfSound, minimumSpeedOfSoundMetersPerSecond, maximumSpeedOfSoundMetersPerSecond);
}

// Continuous pressure-coupled acoustic transmission gain (strictly 0 in vacuum, 1 at >= 1 bar).
[[nodiscard]] inline double computeAtmosphericAcousticTransmissionGain(double atmosphericPressureScale) noexcept {
    if (!std::isfinite(atmosphericPressureScale) || atmosphericPressureScale <= 1.0e-4) {
        return 0.0;
    }
    return std::clamp(std::pow(atmosphericPressureScale, 0.35), 0.0, 1.0);
}

// Continuous two-band surface acoustic absorption (low ~250 Hz, high ~4 kHz) from open-pore visco-thermal dissipation
// parameterized strictly by physical porosity, roughness, and pore-sealing moisture (zero hardcoded material branches).
[[nodiscard]] inline std::pair<double, double> evaluateSurfaceAcousticAbsorptionBands(
    double porosityFraction, double roughnessFraction, double moistureFraction) noexcept {
    const double porosity = std::isfinite(porosityFraction) ? std::clamp(porosityFraction, 0.0, 1.0) : 0.12;
    const double roughness = std::isfinite(roughnessFraction) ? std::clamp(roughnessFraction, 0.0, 1.0) : 0.65;
    const double moisture = std::isfinite(moistureFraction) ? std::clamp(moistureFraction, 0.0, 1.0) : 0.0;

    // Pore fluid seals open air-filled capillaries, lowering viscous frame absorption on saturated surfaces.
    const double openAirPorosity = porosity * (1.0 - 0.68 * moisture);
    const double lowFrequencyAbsorption = std::clamp(0.025 + 0.42 * openAirPorosity + 0.03 * roughness, 0.02, 0.85);
    const double highFrequencyAbsorption = std::clamp(0.055 + 0.72 * openAirPorosity + 0.06 * roughness, 0.04, 0.96);
    return {lowFrequencyAbsorption, highFrequencyAbsorption};
}

// Pressure-scaled atmospheric acoustic intensity attenuation coefficient m [1/m] (Bass et al. 1995; ISO 9613-1).
[[nodiscard]] inline double computeAtmosphericIntensityAbsorptionPerMeter(double baseAbsorptionPerMeter,
                                                                          double atmosphericPressureScale) noexcept {
    if (!std::isfinite(atmosphericPressureScale) || atmosphericPressureScale <= 1.0e-4) {
        return baseAbsorptionPerMeter;
    }
    // High-frequency classical and relaxation losses increase in rarer gas and stay bounded near standard pressure.
    const double pressureScale = std::clamp(1.0 / std::sqrt(std::max(atmosphericPressureScale, 0.05)), 0.5, 4.0);
    return baseAbsorptionPerMeter * pressureScale;
}

// Amplitude transmission exp(-0.5 * m * distance) over propagation path distanceMeters.
[[nodiscard]] inline double computeAirAmplitudeTransmission(double distanceMeters,
                                                            double intensityAbsorptionPerMeter) noexcept {
    if (!std::isfinite(distanceMeters) || distanceMeters <= 0.0) {
        return 1.0;
    }
    return std::exp(-0.5 * std::max(intensityAbsorptionPerMeter, 0.0) * distanceMeters);
}

} // namespace derivean::engine::surfaceAcoustics
