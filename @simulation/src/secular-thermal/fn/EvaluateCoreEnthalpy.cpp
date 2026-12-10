#include "secular-thermal/fn/EvaluateCoreEnthalpy.hpp"

#include "secular-thermal/constant/SecularThermalConstants.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::secularThermal {

namespace {

constexpr double coreSensibleHeatCapacityJoulesPerKelvin =
    coreTotalMassKilograms * coreSpecificHeatCapacityJoulesPerKilogramKelvin;

[[nodiscard]] double computeInnerCoreMassDerivativeKilogramsPerKelvin(
    double coreMantleBoundaryTemperatureKelvin
) noexcept {
    if (coreMantleBoundaryTemperatureKelvin >= innerCoreNucleationCoreMantleBoundaryTemperatureKelvin) {
        return 0.0;
    }
    const double coolingBelowOnset =
        innerCoreNucleationCoreMantleBoundaryTemperatureKelvin - coreMantleBoundaryTemperatureKelvin;
    if (coolingBelowOnset >= innerCoreFullScaleCoolingSpanKelvin) {
        return 0.0;
    }
    const double fraction = coolingBelowOnset / innerCoreFullScaleCoolingSpanKelvin;
    const double maximumInnerCoreMass =
        (4.0 / 3.0) * std::numbers::pi * innerCoreReferenceDensityKilogramsPerCubicMeter *
        innerCoreMaximumScaleRadiusMeters * innerCoreMaximumScaleRadiusMeters * innerCoreMaximumScaleRadiusMeters;
    // M_ic(T) = M_max * fraction^(3/2), so dM_ic / dT = -1.5 * M_max * sqrt(fraction) / span.
    return -1.5 * maximumInnerCoreMass * std::sqrt(fraction) / innerCoreFullScaleCoolingSpanKelvin;
}

} // namespace

double computeInnerCoreRadiusMeters(double coreMantleBoundaryTemperatureKelvin) noexcept {
    if (coreMantleBoundaryTemperatureKelvin >= innerCoreNucleationCoreMantleBoundaryTemperatureKelvin) {
        return 0.0;
    }
    const double normalizedCooling = std::clamp(
        (innerCoreNucleationCoreMantleBoundaryTemperatureKelvin - coreMantleBoundaryTemperatureKelvin) /
            innerCoreFullScaleCoolingSpanKelvin,
        0.0,
        1.0
    );
    return innerCoreMaximumScaleRadiusMeters * std::sqrt(normalizedCooling);
}

double computeInnerCoreMassKilograms(double coreMantleBoundaryTemperatureKelvin) noexcept {
    const double radiusMeters = computeInnerCoreRadiusMeters(coreMantleBoundaryTemperatureKelvin);
    return (4.0 / 3.0) * std::numbers::pi * innerCoreReferenceDensityKilogramsPerCubicMeter *
        radiusMeters * radiusMeters * radiusMeters;
}

double computeCoreEnthalpyJoules(double coreMantleBoundaryTemperatureKelvin) noexcept {
    const double clampedTemperature = std::max(minimumPhysicalTemperatureKelvin, coreMantleBoundaryTemperatureKelvin);
    return coreSensibleHeatCapacityJoulesPerKelvin * clampedTemperature -
        innerCoreCrystallizationEnergyJoulesPerKilogram * computeInnerCoreMassKilograms(clampedTemperature);
}

double computeCoreEnthalpyDerivativeJoulesPerKelvin(double coreMantleBoundaryTemperatureKelvin) noexcept {
    if (coreMantleBoundaryTemperatureKelvin < minimumPhysicalTemperatureKelvin) {
        return 0.0;
    }
    return coreSensibleHeatCapacityJoulesPerKelvin -
        innerCoreCrystallizationEnergyJoulesPerKilogram *
            computeInnerCoreMassDerivativeKilogramsPerKelvin(coreMantleBoundaryTemperatureKelvin);
}

double invertCoreTemperatureFromEnthalpyKelvin(double coreEnthalpyJoules) noexcept {
    const double minimumEnthalpy = computeCoreEnthalpyJoules(minimumPhysicalTemperatureKelvin);
    if (coreEnthalpyJoules <= minimumEnthalpy) {
        return minimumPhysicalTemperatureKelvin;
    }
    const double onsetEnthalpy = computeCoreEnthalpyJoules(innerCoreNucleationCoreMantleBoundaryTemperatureKelvin);
    if (coreEnthalpyJoules >= onsetEnthalpy) {
        return coreEnthalpyJoules / coreSensibleHeatCapacityJoulesPerKelvin;
    }
    const double fullCoreTemperature =
        innerCoreNucleationCoreMantleBoundaryTemperatureKelvin - innerCoreFullScaleCoolingSpanKelvin;
    const double fullCoreEnthalpy = computeCoreEnthalpyJoules(fullCoreTemperature);
    if (coreEnthalpyJoules <= fullCoreEnthalpy) {
        const double maximumLatentEnergy =
            innerCoreCrystallizationEnergyJoulesPerKilogram * computeInnerCoreMassKilograms(fullCoreTemperature);
        return (coreEnthalpyJoules + maximumLatentEnergy) / coreSensibleHeatCapacityJoulesPerKelvin;
    }

    double lowTemperature = fullCoreTemperature;
    double highTemperature = innerCoreNucleationCoreMantleBoundaryTemperatureKelvin;
    double estimate = 0.5 * (lowTemperature + highTemperature);

    for (int iteration = 0; iteration < 32; ++iteration) {
        const double residual = computeCoreEnthalpyJoules(estimate) - coreEnthalpyJoules;
        if (std::abs(residual) <= 1.0e-13 * std::max(std::abs(coreEnthalpyJoules), 1.0)) {
            break;
        }
        if (residual < 0.0) {
            lowTemperature = estimate;
        } else {
            highTemperature = estimate;
        }
        const double derivative = computeCoreEnthalpyDerivativeJoulesPerKelvin(estimate);
        const double newtonCandidate = estimate - residual / derivative;
        estimate = (newtonCandidate > lowTemperature && newtonCandidate < highTemperature)
            ? newtonCandidate
            : 0.5 * (lowTemperature + highTemperature);
    }
    return estimate;
}

double computeCoreToSurfaceAreaRatio(double planetSurfaceAreaSquareMeters) noexcept {
    if (!std::isfinite(planetSurfaceAreaSquareMeters) || planetSurfaceAreaSquareMeters <= 0.0) {
        return 0.0;
    }
    return coreMantleBoundarySurfaceAreaSquareMeters / planetSurfaceAreaSquareMeters;
}

double computeCoreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter(
    double coreMantleBoundaryTemperatureKelvin,
    double mantlePotentialTemperatureKelvin,
    double mantleMeltFraction,
    double coreToSurfaceAreaRatio,
    double* temperatureJumpDerivativeOut
) noexcept {
    if (!std::isfinite(coreMantleBoundaryTemperatureKelvin) ||
        !std::isfinite(mantlePotentialTemperatureKelvin) ||
        !std::isfinite(coreToSurfaceAreaRatio) ||
        coreToSurfaceAreaRatio <= 0.0) {
        if (temperatureJumpDerivativeOut != nullptr) {
            *temperatureJumpDerivativeOut = 0.0;
        }
        return 0.0;
    }

    const double mantleBaseTemperatureKelvin = mantlePotentialTemperatureKelvin * mantleAdiabaticBaseTemperatureRatio;
    const double temperatureJumpKelvin = coreMantleBoundaryTemperatureKelvin - mantleBaseTemperatureKelvin;

    // Bidirectional Fourier conductive heat exchange across the D'' thermal boundary layer (2nd law for both signs).
    const double conductiveFluxAtCoreMantleBoundary =
        coreMantleBoundaryConductiveTransferCoefficientWattsPerSquareMeterKelvin * temperatureJumpKelvin;
    double convectiveFluxAtCoreMantleBoundary = 0.0;
    double convectiveDerivativeAtCoreMantleBoundary = 0.0;

    // Unidirectional supercritical convective boundary-layer transfer strictly for unstable bottom-heated dT > 0.
    if (temperatureJumpKelvin > 0.0) {
        const double normalizedJump = temperatureJumpKelvin / coreMantleBoundaryReferenceTemperatureDifferenceKelvin;
        const double cubeRootJump = std::cbrt(normalizedJump);
        const double magmaBoost = 1.0 + (coreMantleBoundaryMagmaOceanTransferBoostFactor - 1.0) *
            std::clamp(mantleMeltFraction, 0.0, 1.0);
        convectiveFluxAtCoreMantleBoundary =
            coreMantleBoundaryConvectiveTransferCoefficientWattsPerSquareMeterKelvin *
            magmaBoost * temperatureJumpKelvin * cubeRootJump;
        // q_conv proportional to dT^(4/3), so dq_conv / d(dT) = (4/3) * q_conv / dT (vanishes continuously at dT = 0+).
        convectiveDerivativeAtCoreMantleBoundary =
            (4.0 / 3.0) * convectiveFluxAtCoreMantleBoundary / temperatureJumpKelvin;
    }

    const double fluxAtSurface =
        (conductiveFluxAtCoreMantleBoundary + convectiveFluxAtCoreMantleBoundary) * coreToSurfaceAreaRatio;
    if (temperatureJumpDerivativeOut != nullptr) {
        *temperatureJumpDerivativeOut =
            (coreMantleBoundaryConductiveTransferCoefficientWattsPerSquareMeterKelvin +
             convectiveDerivativeAtCoreMantleBoundary) * coreToSurfaceAreaRatio;
    }
    return fluxAtSurface;
}

} // namespace derivean::simulation::secularThermal
