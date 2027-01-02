#pragma once

#include "fast-mathematics/fn/FastSineCosine.hpp"
#include "surface-thermal-cycle/constant/SurfaceThermalCycleConstants.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>

namespace derivean::engine::surfaceThermalCycle::detail {

struct HarmonicPair {
    double cosineCoefficient = 0.0;
    double sineCoefficient = 0.0;
};

struct SeasonalColumnResponse {
    double temperatureOffsetKelvin = 0.0;
    double firstHarmonicCosinePart = 0.0;
    double firstHarmonicSinePart = 0.0;
};

[[nodiscard]] inline double sanitizeFiniteDouble(double value, double fallback = 0.0) noexcept {
    return std::isfinite(value) ? value : fallback;
}

[[nodiscard]] inline double sanitizeUnitDouble(double value) noexcept {
    return std::clamp(sanitizeFiniteDouble(value, 0.0), 0.0, 1.0);
}

// Daily-mean top-of-atmosphere insolation [W/m^2] at latitude and solar declination (Berger 1978; Hartmann 2016
// Eq. 2.16; docs/credits.md).
[[nodiscard]] inline double computeDailyMeanInsolationWattsPerSquareMeter(double solarConstantWattsPerSquareMeter,
                                                                          double sineLatitude, double cosineLatitude,
                                                                          double declinationRadians) noexcept {
    const auto declinationPair = fastMathematics::evaluateFastSineCosine(declinationRadians);
    const double sineDeclination = declinationPair.sine;
    const double cosineDeclination = declinationPair.cosine;
    const double denominator = cosineLatitude * cosineDeclination;
    const double cosineSunsetHourAngle = denominator > 1.0e-12
                                             ? std::clamp(-(sineLatitude * sineDeclination) / denominator, -1.0, 1.0)
                                             : ((sineLatitude * sineDeclination >= 0.0) ? -1.0 : 1.0);
    const double sunsetHourAngleRadians = std::acos(cosineSunsetHourAngle);
    const double integratedCosine = sunsetHourAngleRadians * sineLatitude * sineDeclination +
                                    denominator * fastMathematics::evaluateFastSine(sunsetHourAngleRadians);
    return (solarConstantWattsPerSquareMeter / std::numbers::pi) * std::max(0.0, integratedCosine);
}

// Exact Fourier cosine coefficients a_1, a_2, a_3 of max(0, sin(phi)*sin(delta) + cos(phi)*cos(delta)*cos(H)).
[[nodiscard]] inline std::array<double, 3U> computeDiurnalInsolationFourierCoefficients(
    double sineLatitude, double cosineLatitude, double sineDeclination, double cosineDeclination) noexcept {
    const double constantTerm = sineLatitude * sineDeclination;
    const double cosineAmplitude = cosineLatitude * cosineDeclination;
    const double cosineSunsetHourAngle = cosineAmplitude > 1.0e-12
                                             ? std::clamp(-constantTerm / cosineAmplitude, -1.0, 1.0)
                                             : ((constantTerm >= 0.0) ? -1.0 : 1.0);
    const double sunsetHourAngle = std::acos(cosineSunsetHourAngle);
    if (sunsetHourAngle <= 1.0e-12) {
        return {0.0, 0.0, 0.0};
    }
    constexpr double inversePi = 1.0 / std::numbers::pi;
    const std::array<double, 4U> harmonicAngles{
        sunsetHourAngle,
        2.0 * sunsetHourAngle,
        3.0 * sunsetHourAngle,
        4.0 * sunsetHourAngle,
    };
    std::array<double, 4U> harmonicSines{};
    fastMathematics::evaluateFastSineCosineBatch(harmonicAngles.data(), harmonicSines.data(), nullptr,
                                                 harmonicAngles.size());
    const double sineOne = harmonicSines[0U];
    const double sineTwo = harmonicSines[1U];
    const double sineThree = harmonicSines[2U];
    const double sineFour = harmonicSines[3U];
    const double firstHarmonic =
        (2.0 * inversePi) * (constantTerm * sineOne + cosineAmplitude * (0.5 * sunsetHourAngle + 0.25 * sineTwo));
    const double secondHarmonic = inversePi * (constantTerm * sineTwo + cosineAmplitude * (sineOne + sineThree / 3.0));
    const double thirdHarmonic =
        (2.0 * inversePi) * (constantTerm * (sineThree / 3.0) + cosineAmplitude * (0.25 * sineTwo + 0.125 * sineFour));
    return {firstHarmonic, secondHarmonic, thirdHarmonic};
}

// Exact periodic two-harmonic solution of C * dT'/dt + B * T' = F_1 * sin(lambda) + F_2 * cos(2*lambda)
// (North & Coakley 1979; North, Mengel & Short 1983; docs/credits.md). Strictly zero annual mean.
[[nodiscard]] inline SeasonalColumnResponse evaluateSeasonalHarmonicResponse(
    double annualHarmonicFluxWattsPerSquareMeter, double semiAnnualHarmonicFluxWattsPerSquareMeter,
    double orbitalAngularFrequencyRadiansPerSecond, double heatCapacityJoulesPerSquareMeterKelvin,
    double restoringConductanceWattsPerSquareMeterKelvin, double sineOrbitalLongitude,
    double cosineOrbitalLongitude) noexcept {
    const double safeConductance = std::max(restoringConductanceWattsPerSquareMeterKelvin, 1.0e-6);
    const double safeCapacity = std::max(heatCapacityJoulesPerSquareMeterKelvin, 0.0);
    const double reactiveFirst = orbitalAngularFrequencyRadiansPerSecond * safeCapacity;
    const double impedanceFirstSquared = safeConductance * safeConductance + reactiveFirst * reactiveFirst;
    const double firstRealWeight = safeConductance / impedanceFirstSquared;
    const double firstImaginaryWeight = reactiveFirst / impedanceFirstSquared;
    const double firstOffset = annualHarmonicFluxWattsPerSquareMeter *
                               (firstRealWeight * sineOrbitalLongitude - firstImaginaryWeight * cosineOrbitalLongitude);

    const double reactiveSecond = 2.0 * orbitalAngularFrequencyRadiansPerSecond * safeCapacity;
    const double impedanceSecondSquared = safeConductance * safeConductance + reactiveSecond * reactiveSecond;
    const double cosineTwoLongitude = 1.0 - 2.0 * sineOrbitalLongitude * sineOrbitalLongitude;
    const double sineTwoLongitude = 2.0 * sineOrbitalLongitude * cosineOrbitalLongitude;
    const double secondOffset =
        semiAnnualHarmonicFluxWattsPerSquareMeter * ((safeConductance / impedanceSecondSquared) * cosineTwoLongitude +
                                                     (reactiveSecond / impedanceSecondSquared) * sineTwoLongitude);

    return SeasonalColumnResponse{
        .temperatureOffsetKelvin = firstOffset + secondOffset,
        .firstHarmonicCosinePart = annualHarmonicFluxWattsPerSquareMeter * firstRealWeight,
        .firstHarmonicSinePart = annualHarmonicFluxWattsPerSquareMeter * firstImaginaryWeight,
    };
}

// Complex thermal admittance Y(omega_k) = (Lambda + I*sqrt(omega_k/2)) + i*(I*sqrt(omega_k/2) + omega_k*C_slab)
// for a conducting ground coupled to radiative/turbulent damping and a surface mixed layer (Carslaw & Jaeger 1959;
// Deardorff 1978; docs/credits.md). Strictly zero diurnal mean.
[[nodiscard]] inline std::array<HarmonicPair, 3U> evaluateDiurnalHarmonicPairs(
    const std::array<double, 3U>& harmonicFluxesWattsPerSquareMeter, double diurnalAngularFrequencyRadiansPerSecond,
    double substrateThermalInertia, double surfaceConductanceWattsPerSquareMeterKelvin,
    double slabHeatCapacityJoulesPerSquareMeterKelvin) noexcept {
    std::array<HarmonicPair, 3U> pairs{};
    for (std::size_t index = 0U; index < 3U; ++index) {
        const double harmonicFrequency = static_cast<double>(index + 1U) * diurnalAngularFrequencyRadiansPerSecond;
        const double conductiveAdmittance = substrateThermalInertia * std::sqrt(0.5 * harmonicFrequency);
        const double realAdmittance =
            std::max(surfaceConductanceWattsPerSquareMeterKelvin + conductiveAdmittance, 1.0e-6);
        const double imaginaryAdmittance =
            conductiveAdmittance + harmonicFrequency * slabHeatCapacityJoulesPerSquareMeterKelvin;
        const double inverseSquaredMagnitude =
            1.0 / (realAdmittance * realAdmittance + imaginaryAdmittance * imaginaryAdmittance);
        pairs[index] = HarmonicPair{
            .cosineCoefficient = harmonicFluxesWattsPerSquareMeter[index] * realAdmittance * inverseSquaredMagnitude,
            .sineCoefficient = harmonicFluxesWattsPerSquareMeter[index] * imaginaryAdmittance * inverseSquaredMagnitude,
        };
    }
    return pairs;
}

[[nodiscard]] inline double evaluateHarmonicSeriesAtAngle(const std::array<HarmonicPair, 3U>& pairs,
                                                          double hourAngleRadians) noexcept {
    double sum = 0.0;
    for (std::size_t index = 0U; index < 3U; ++index) {
        const double harmonicAngle = static_cast<double>(index + 1U) * hourAngleRadians;
        const auto harmonicPair = fastMathematics::evaluateFastSineCosine(harmonicAngle);
        sum += pairs[index].cosineCoefficient * harmonicPair.cosine + pairs[index].sineCoefficient * harmonicPair.sine;
    }
    return sum;
}

[[nodiscard]] inline double computeDiurnalRangeKelvin(const std::array<HarmonicPair, 3U>& pairs) noexcept {
    constexpr int sampleCount = 24;
    double minimumOffset = 1.0e30;
    double maximumOffset = -1.0e30;
    for (int sampleIndex = 0; sampleIndex < sampleCount; ++sampleIndex) {
        const double angle = -std::numbers::pi + fullCircleRadians * (static_cast<double>(sampleIndex) / sampleCount);
        const double value = evaluateHarmonicSeriesAtAngle(pairs, angle);
        minimumOffset = std::min(minimumOffset, value);
        maximumOffset = std::max(maximumOffset, value);
    }
    return std::max(0.0, maximumOffset - minimumOffset);
}

} // namespace derivean::engine::surfaceThermalCycle::detail
