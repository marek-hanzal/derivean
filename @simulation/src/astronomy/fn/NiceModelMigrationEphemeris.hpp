#pragma once

#include "astronomy/constant/SolarSystemOrbitalElements.hpp"
#include "astronomy/fn/DoubleDoubleAstronomyMath.hpp"
#include "astronomy/fn/OrbitalGeometryMath.hpp"
#include "astronomy/schema/SolarSystemPlanetElements.hpp"

#include <array>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::astronomy {

inline constexpr std::size_t niceModelMigrationQuadratureSubintervalCount = 8U;

// 8-point Gauss-Legendre nodes and weights on [-1, 1] for composite C^2 Nice-model mean-motion integration.
inline constexpr std::array<double, 8U> niceModelGaussLegendreNodes{
    -0.96028985649753623, -0.79666647741362674, -0.52553240991632899, -0.18343464249564980,
    0.18343464249564980,  0.52553240991632899,  0.79666647741362674,  0.96028985649753623,
};
inline constexpr std::array<double, 8U> niceModelGaussLegendreWeights{
    0.10122853629037626, 0.22238103445337447, 0.31370664587788729, 0.36268378337836198,
    0.36268378337836198, 0.31370664587788729, 0.22238103445337447, 0.10122853629037626,
};

// Smoothly bounds linear secular perturbations to +/-3 centuries around J2000 so elements match
// Standish Table 1 (1800-2050 AD) near J2000 while remaining C-infinity smooth across 4.568 Gyr.
[[nodiscard]] inline double evaluateBoundedCenturiesFromJ2000(double geologicalAgeSeconds,
                                                              double referenceJ2000Seconds) noexcept {
    const double centuriesFromJ2000 = (geologicalAgeSeconds - referenceJ2000Seconds) / secondsPerJulianCentury;
    return 3.0 * std::tanh(centuriesFromJ2000 / 3.0);
}

// Evaluates smooth C^2 quintic Nice-model semi-major axis interpolation across 450 Myr..750 Myr
// (Tsiganis et al. 2005; Gomes et al. 2005).
[[nodiscard]] inline double evaluateNiceModelSemimajorAxisAstronomicalUnits(double earlySemimajorAxisAstronomicalUnits,
                                                                            double modernSemimajorAxisAstronomicalUnits,
                                                                            double geologicalAgeSeconds) noexcept {
    if (geologicalAgeSeconds <= niceModelMigrationStartSeconds) {
        return earlySemimajorAxisAstronomicalUnits;
    }
    if (geologicalAgeSeconds >= niceModelMigrationEndSeconds) {
        return modernSemimajorAxisAstronomicalUnits;
    }
    const double normalizedProgress = (geologicalAgeSeconds - niceModelMigrationStartSeconds) /
                                      (niceModelMigrationEndSeconds - niceModelMigrationStartSeconds);
    const double smoothWeight = normalizedProgress * normalizedProgress * normalizedProgress *
                                (normalizedProgress * (6.0 * normalizedProgress - 15.0) + 10.0);
    return earlySemimajorAxisAstronomicalUnits +
           (modernSemimajorAxisAstronomicalUnits - earlySemimajorAxisAstronomicalUnits) * smoothWeight;
}

// Evaluates C^2-continuous planet semi-major axis [AU] for both non-migrating inner planets
// (ungated clamped-secular formula everywhere) and migrating outer giant planets (quintic blend
// from compact early Nice-model semi-major axis into modern + secularRate * boundedCenturies).
[[nodiscard]] inline double evaluatePlanetSemimajorAxisAstronomicalUnits(const SolarSystemPlanetElements& elements,
                                                                         double geologicalAgeSeconds,
                                                                         double referenceJ2000Seconds) noexcept {
    const double boundedCenturies = evaluateBoundedCenturiesFromJ2000(geologicalAgeSeconds, referenceJ2000Seconds);
    const double modernBoundedSemimajorAxis =
        elements.semimajorAxisAstronomicalUnits + elements.semimajorAxisRatePerCentury * boundedCenturies;
    const bool migratesInEarlyEpoch = std::abs(elements.earlyNiceModelSemimajorAxisAstronomicalUnits -
                                               elements.semimajorAxisAstronomicalUnits) > 1.0e-9;
    if (!migratesInEarlyEpoch) {
        return modernBoundedSemimajorAxis;
    }
    return evaluateNiceModelSemimajorAxisAstronomicalUnits(elements.earlyNiceModelSemimajorAxisAstronomicalUnits,
                                                           modernBoundedSemimajorAxis, geologicalAgeSeconds);
}

// Integrates migrated mean longitude phase [rad] over [startGeologicalAgeSeconds, endGeologicalAgeSeconds]
// via composite 8-point Gauss-Legendre quadrature across uniform sub-intervals in 106-bit double-word
// accumulation, keeping Nice-model phase integration error below 2e-7 deg across 300 Myr.
[[nodiscard]] inline DoubleDoubleValue integrateNiceModelMigrationPhaseRadians(
    const SolarSystemPlanetElements& elements, const DoubleDoubleValue& startGeologicalAgeSeconds,
    const DoubleDoubleValue& endGeologicalAgeSeconds, const DoubleDoubleValue& referenceJ2000Seconds,
    std::size_t subintervalCount = niceModelMigrationQuadratureSubintervalCount) noexcept {
    const DoubleDoubleValue totalSpanSeconds = subtractDoubleDouble(endGeologicalAgeSeconds, startGeologicalAgeSeconds);
    if (!(totalSpanSeconds.highPart > 0.0) || subintervalCount == 0U) {
        return makeDoubleDouble(0.0);
    }

    const double modernRateRadiansPerSecond =
        (elements.meanLongitudeRateDegreesPerCentury * orbitalDegreesToRadians) / secondsPerJulianCentury;
    const double referenceJ2000ScalarSeconds = toDoubleValue(referenceJ2000Seconds);
    const DoubleDoubleValue subintervalSpanSeconds =
        divideDoubleDouble(totalSpanSeconds, makeDoubleDouble(static_cast<double>(subintervalCount)));
    const DoubleDoubleValue halfSubintervalSpanSeconds =
        multiplyDoubleDouble(subintervalSpanSeconds, makeDoubleDouble(0.5));

    DoubleDoubleValue totalPhaseRadians = makeDoubleDouble(0.0);
    for (std::size_t subintervalIndex = 0U; subintervalIndex < subintervalCount; ++subintervalIndex) {
        const DoubleDoubleValue subintervalStartSeconds = addDoubleDouble(
            startGeologicalAgeSeconds,
            multiplyDoubleDouble(subintervalSpanSeconds, makeDoubleDouble(static_cast<double>(subintervalIndex))));
        const DoubleDoubleValue subintervalMidpointSeconds =
            addDoubleDouble(subintervalStartSeconds, halfSubintervalSpanSeconds);

        DoubleDoubleValue weightedRateSum = makeDoubleDouble(0.0);
        for (std::size_t quadratureIndex = 0U; quadratureIndex < niceModelGaussLegendreNodes.size();
             ++quadratureIndex) {
            const DoubleDoubleValue sampleOffsetSeconds = multiplyDoubleDouble(
                halfSubintervalSpanSeconds, makeDoubleDouble(niceModelGaussLegendreNodes[quadratureIndex]));
            const double sampleAgeSeconds =
                toDoubleValue(addDoubleDouble(subintervalMidpointSeconds, sampleOffsetSeconds));
            const double sampleSemimajorAxis =
                evaluatePlanetSemimajorAxisAstronomicalUnits(elements, sampleAgeSeconds, referenceJ2000ScalarSeconds);
            const double axisRatio = elements.semimajorAxisAstronomicalUnits / sampleSemimajorAxis;
            const double instantaneousRateRadiansPerSecond =
                modernRateRadiansPerSecond * axisRatio * std::sqrt(axisRatio);
            weightedRateSum = addDoubleDouble(
                weightedRateSum, makeDoubleDoubleFromProduct(niceModelGaussLegendreWeights[quadratureIndex],
                                                             instantaneousRateRadiansPerSecond));
        }
        const DoubleDoubleValue subintervalPhaseRadians =
            multiplyDoubleDouble(weightedRateSum, halfSubintervalSpanSeconds);
        totalPhaseRadians = addDoubleDouble(totalPhaseRadians, subintervalPhaseRadians);
    }
    return totalPhaseRadians;
}

} // namespace derivean::simulation::astronomy
