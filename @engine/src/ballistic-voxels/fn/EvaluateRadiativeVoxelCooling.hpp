#pragma once

#include "ballistic-voxels/constant/BallisticVoxelConstants.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::engine::ballisticVoxels {

// Canonical Stefan-Boltzmann radiative cooling rate coefficient k = (epsilon * sigma) / (rho * c_p * d)
// for dT/dt = -k * (T^4 - T_ambient^4), shared across bolide ejecta, crater floors, meteorites, and fissure melt.
[[nodiscard]] inline double computeRadiativeCoolingRateCoefficient(
    double radiativeEmissivity, double densityKilogramsPerCubicMeter, double specificHeatJoulesPerKilogramKelvin,
    double effectiveRadiatingSkinMeters, double minimumDensityKilogramsPerCubicMeter = 1000.0) noexcept {
    const double safeEmissivity = std::max(radiativeEmissivity, 0.0);
    const double safeDensity = std::max(densityKilogramsPerCubicMeter, minimumDensityKilogramsPerCubicMeter);
    const double safeSpecificHeat = std::max(specificHeatJoulesPerKilogramKelvin, 300.0);
    const double safeRadiatingSkinMeters = std::max(effectiveRadiatingSkinMeters, 1.0e-4);
    return (safeEmissivity * stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth) /
           (safeDensity * safeSpecificHeat * safeRadiatingSkinMeters);
}

// Physical thermal-diffusion radiating skin d = min(L / 6, sqrt(kappa * t_flight)) bounded by cube volume-to-surface
// ratio L / 6 (Turcotte & Schubert 2014).
[[nodiscard]] inline double computeDiffusionLimitedVoxelRadiativeCoolingCoefficient(
    float voxelEdgeMeters, float radiativeEmissivity, float densityKilogramsPerCubicMeter,
    float specificHeatJoulesPerKilogramKelvin, double flightDurationSeconds) noexcept {
    const double cubeVolumeToAreaMeters =
        std::max(static_cast<double>(voxelEdgeMeters), ballisticVoxelMinimumEdgeMeters) / 6.0;
    const double diffusionSkinMeters =
        std::sqrt(silicateThermalDiffusivitySquareMetersPerSecond * std::clamp(flightDurationSeconds, 1.0, 20.0));
    const double effectiveSkinMeters = std::clamp(std::min(cubeVolumeToAreaMeters, diffusionSkinMeters), 0.001, 0.15);
    return computeRadiativeCoolingRateCoefficient(
        static_cast<double>(radiativeEmissivity), static_cast<double>(densityKilogramsPerCubicMeter),
        static_cast<double>(specificHeatJoulesPerKilogramKelvin), effectiveSkinMeters, 1000.0);
}

// Cube volume-to-surface radiating skin d = clamp(L / 6, 0.005, 0.15) m for settled meteorite/rockfall blocks.
[[nodiscard]] inline double computeFixedSkinVoxelRadiativeCoolingCoefficient(
    float voxelEdgeMeters, float radiativeEmissivity, double densityKilogramsPerCubicMeter,
    double specificHeatJoulesPerKilogramKelvin) noexcept {
    const double effectiveSkinMeters = std::clamp(static_cast<double>(voxelEdgeMeters) / 6.0, 0.005, 0.15);
    return computeRadiativeCoolingRateCoefficient(static_cast<double>(radiativeEmissivity),
                                                  densityKilogramsPerCubicMeter, specificHeatJoulesPerKilogramKelvin,
                                                  effectiveSkinMeters, 500.0);
}

// Solves the exact Stefan-Boltzmann radiative cooling ODE dT/dt = -k * (T^4 - T_ambient^4) via its implicit analytical
// antiderivative in log-excess coordinates u = ln((T - T_ambient) / T_ambient), eliminating cancellation near ambient:
//   G(u) = u - ln(2 + exp(u)) - 2 * atan(1 + exp(u)) = G(u_0) - 4 * k * T_ambient^3 * t.
[[nodiscard]] inline double evaluateRadiativelyCooledTemperatureKelvin(double initialTemperatureKelvin,
                                                                       double ambientTemperatureKelvin,
                                                                       double radiativeCoolingRateCoefficient,
                                                                       double elapsedSeconds) noexcept {
    const double safeAmbient = std::max(ambientTemperatureKelvin, 0.0);
    const double safeInitial = std::max(initialTemperatureKelvin, safeAmbient);
    const double initialExcess = safeInitial - safeAmbient;
    if (!(initialExcess > 1.0e-6)) {
        return safeAmbient;
    }
    if (!(elapsedSeconds > 0.0) || !(radiativeCoolingRateCoefficient > 0.0)) {
        return safeInitial;
    }
    // Exact T_ambient == 0 closed form: T(t) = (T_0^-3 + 3 * k * t)^(-1/3).
    if (safeAmbient <= 1.0e-9 * safeInitial) {
        const double initialInverseCube = 1.0 / (safeInitial * safeInitial * safeInitial);
        return std::clamp(
            std::cbrt(1.0 / (initialInverseCube + 3.0 * radiativeCoolingRateCoefficient * elapsedSeconds)), safeAmbient,
            safeInitial);
    }

    const double dimensionlessDuration =
        4.0 * radiativeCoolingRateCoefficient * (safeAmbient * safeAmbient * safeAmbient) * elapsedSeconds;
    const auto evaluateAntiderivative = [](double logExcess) noexcept -> double {
        const double excessRatio = std::exp(logExcess);
        return logExcess - std::log(2.0 + excessRatio) - 2.0 * std::atan(1.0 + excessRatio);
    };
    const double initialLogExcess = std::log(initialExcess / safeAmbient);
    const double targetValue = evaluateAntiderivative(initialLogExcess) - dimensionlessDuration;
    // Strict lower bound: G(u) < u - ln(2) - pi/2 for all finite u, so u* > targetValue + ln(2) + pi/2.
    const double lowerBound = targetValue + std::numbers::ln2 + (0.5 * std::numbers::pi);
    if (lowerBound < -36.0) {
        return safeAmbient + safeAmbient * std::exp(lowerBound);
    }

    double bracketLow = lowerBound;
    double bracketHigh = initialLogExcess;
    // Start near the tighter of the zero-ambient asymptote or lower exponential asymptote.
    const double zeroAmbientEstimate = std::cbrt(1.0 / (1.0 / (safeInitial * safeInitial * safeInitial) +
                                                        3.0 * radiativeCoolingRateCoefficient * elapsedSeconds));
    double currentLogExcess =
        zeroAmbientEstimate > safeAmbient * (1.0 + 1.0e-6)
            ? std::clamp(std::log((zeroAmbientEstimate - safeAmbient) / safeAmbient), bracketLow, bracketHigh)
            : 0.5 * (bracketLow + bracketHigh);

    for (int iteration = 0; iteration < 10; ++iteration) {
        const double excessRatio = std::exp(currentLogExcess);
        const double residual =
            (currentLogExcess - std::log(2.0 + excessRatio) - 2.0 * std::atan(1.0 + excessRatio)) - targetValue;
        if (std::abs(residual) <= 1.0e-13) {
            break;
        }
        if (residual < 0.0) {
            bracketLow = currentLogExcess;
        } else {
            bracketHigh = currentLogExcess;
        }
        const double derivative = 4.0 / ((2.0 + excessRatio) * (2.0 + 2.0 * excessRatio + excessRatio * excessRatio));
        const double newtonCandidate = currentLogExcess - residual / derivative;
        if (newtonCandidate > bracketLow && newtonCandidate < bracketHigh) {
            currentLogExcess = newtonCandidate;
        } else {
            currentLogExcess = 0.5 * (bracketLow + bracketHigh);
        }
    }
    return std::clamp(safeAmbient * (1.0 + std::exp(currentLogExcess)), safeAmbient, safeInitial);
}

} // namespace derivean::engine::ballisticVoxels
