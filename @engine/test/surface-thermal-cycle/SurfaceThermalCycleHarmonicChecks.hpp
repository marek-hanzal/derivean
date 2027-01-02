#pragma once

#include "geography/fn/GeographicCoordinates.hpp"
#include "surface-thermal-cycle/constant/SurfaceThermalCycleConstants.hpp"
#include "surface-thermal-cycle/fn/EvaluateSurfaceThermalCycle.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <numbers>

namespace derivean::engine::test::surfaceThermalCycleChecks {

using namespace derivean::engine::surfaceThermalCycle;

[[nodiscard]] inline core::Vector3Double makeSurfaceUnitDirection(double latitudeDegrees,
                                                                  double longitudeDegrees) noexcept {
    return simulation::sphere::computeDirectionFromGeographicDegrees(latitudeDegrees, longitudeDegrees);
}

[[nodiscard]] inline SurfaceThermalCycleInputs makeReferenceEarthContinentalInputs(double latitudeDegrees) noexcept {
    SurfaceThermalCycleInputs inputs{};
    inputs.surfaceDirectionUnit = makeSurfaceUnitDirection(latitudeDegrees, 0.0);
    inputs.astronomy.sunDirectionUnit = {1.0, 0.0, 0.0};
    inputs.astronomy.referenceSolarIrradianceWattsPerSquareMeter = 1'361.0;
    inputs.astronomy.sunDistanceMeters = 1.495978707e11;
    inputs.astronomy.solarDaySeconds = earthReferenceSolarDaySeconds;
    inputs.astronomy.solarOrbit.axialObliquityRadians = 23.439 * std::numbers::pi / 180.0;
    inputs.annualMeanSurfaceTemperatureKelvin = 288.15;
    inputs.atmosphereActive = true;
    inputs.surfacePressurePascals = referenceStandardAtmospherePascals;
    inputs.atmosphericSpecificHeatJoulesPerKilogramKelvin = referenceDryAirSpecificHeatJoulesPerKilogramKelvin;
    inputs.surfaceGravityMetersPerSecondSquared = 9.80665;
    inputs.greenhouseBlanketingFactor = 1.65;
    inputs.surfaceSolarTransmittance = 0.85;
    inputs.cloudCoverFraction = 0.0;
    inputs.surfaceBondAlbedo = 0.25;
    inputs.environmentalLapseRateKelvinPerMeter = 0.0065;
    inputs.atmosphericMoistureSupplyFraction = 0.70;
    return inputs;
}

[[nodiscard]] inline bool verifyZeroMeanHarmonicConservation() {
    constexpr std::array<double, 7U> latitudesDegrees{-65.0, -30.0, 0.0, 25.0, 45.0, 65.0, 85.0};
    constexpr double obliquityRadians = 23.439 * std::numbers::pi / 180.0;
    for (const double latitudeDegrees : latitudesDegrees) {
        auto inputs = makeReferenceEarthContinentalInputs(latitudeDegrees);
        constexpr int orbitalSamples = 360;
        double annualSum = 0.0;
        for (int index = 0; index < orbitalSamples; ++index) {
            const double longitude = fullCircleRadians * (static_cast<double>(index) / orbitalSamples);
            inputs.astronomy.wrappedOrbitalLongitudeRadians = longitude;
            inputs.astronomy.solarDeclinationRadians = std::asin(std::sin(obliquityRadians) * std::sin(longitude));
            const auto state = evaluateSurfaceThermalCycle(inputs);
            annualSum += state.seasonalTemperatureOffsetKelvin;
        }
        const double annualMeanOffset = annualSum / static_cast<double>(orbitalSamples);
        if (std::abs(annualMeanOffset) > 1.0e-11) {
            std::fprintf(stderr, "[FAIL] SurfaceThermalCycle: annual mean offset=%.3e K at latitude=%.1f\n",
                         annualMeanOffset, latitudeDegrees);
            return false;
        }

        inputs.astronomy.wrappedOrbitalLongitudeRadians = 0.5 * std::numbers::pi;
        inputs.astronomy.solarDeclinationRadians = obliquityRadians;
        constexpr int diurnalSamples = 48;
        double diurnalSum = 0.0;
        for (int index = 0; index < diurnalSamples; ++index) {
            const double hourAngle =
                -std::numbers::pi + fullCircleRadians * (static_cast<double>(index) / diurnalSamples);
            const double cosineDeclination = std::cos(obliquityRadians);
            inputs.astronomy.sunDirectionUnit = {
                cosineDeclination * std::cos(hourAngle),
                std::sin(obliquityRadians),
                cosineDeclination * std::sin(hourAngle),
            };
            const auto state = evaluateSurfaceThermalCycle(inputs);
            diurnalSum += state.diurnalTemperatureOffsetKelvin;
        }
        const double diurnalMeanOffset = diurnalSum / static_cast<double>(diurnalSamples);
        if (std::abs(diurnalMeanOffset) > 1.0e-11) {
            std::fprintf(stderr, "[FAIL] SurfaceThermalCycle: diurnal mean offset=%.3e K at latitude=%.1f\n",
                         diurnalMeanOffset, latitudeDegrees);
            return false;
        }
    }
    return true;
}

[[nodiscard]] inline bool verifyDiurnalThermalInertiaAndCloudBraking() {
    auto dryInterior = makeReferenceEarthContinentalInputs(30.0);
    dryInterior.surfaceBondAlbedo = 0.30;
    const auto dryNoon = evaluateSurfaceThermalCycle(dryInterior);

    auto openFluid = dryInterior;
    openFluid.surfaceFluidDepthMeters = 3'000.0;
    openFluid.regionalSurfaceFluidAreaFraction = 1.0;
    openFluid.surfaceBondAlbedo = 0.08;
    const auto fluidState = evaluateSurfaceThermalCycle(openFluid);

    auto coastalLand = dryInterior;
    coastalLand.regionalSurfaceFluidAreaFraction = 0.55;
    const auto coastalState = evaluateSurfaceThermalCycle(coastalLand);

    auto wetVegetated = dryInterior;
    wetVegetated.poreMoistureFraction = 0.85;
    wetVegetated.canopyCoverFraction = 0.80;
    const auto wetState = evaluateSurfaceThermalCycle(wetVegetated);

    if (!(dryNoon.diurnalTemperatureRangeKelvin >= 20.0 && dryNoon.diurnalTemperatureRangeKelvin <= 32.0)) {
        std::fprintf(stderr, "[FAIL] SurfaceThermalCycle: dry interior diurnal range=%.2f K outside [20, 32] K\n",
                     dryNoon.diurnalTemperatureRangeKelvin);
        return false;
    }
    if (!(dryNoon.diurnalPhaseLagHours >= 1.2 && dryNoon.diurnalPhaseLagHours <= 3.0)) {
        std::fprintf(stderr, "[FAIL] SurfaceThermalCycle: dry diurnal peak lag=%.2f h outside [1.2, 3.0] h\n",
                     dryNoon.diurnalPhaseLagHours);
        return false;
    }
    if (!(fluidState.diurnalTemperatureRangeKelvin >= 0.4 && fluidState.diurnalTemperatureRangeKelvin <= 2.8)) {
        std::fprintf(stderr, "[FAIL] SurfaceThermalCycle: open fluid diurnal range=%.2f K outside [0.4, 2.8] K\n",
                     fluidState.diurnalTemperatureRangeKelvin);
        return false;
    }
    if (!(coastalState.diurnalTemperatureRangeKelvin < dryNoon.diurnalTemperatureRangeKelvin &&
          coastalState.diurnalTemperatureRangeKelvin > fluidState.diurnalTemperatureRangeKelvin)) {
        std::fprintf(stderr,
                     "[FAIL] SurfaceThermalCycle: coastal diurnal range=%.2f K not between fluid=%.2f and dry=%.2f\n",
                     coastalState.diurnalTemperatureRangeKelvin, fluidState.diurnalTemperatureRangeKelvin,
                     dryNoon.diurnalTemperatureRangeKelvin);
        return false;
    }
    if (!(wetState.diurnalTemperatureRangeKelvin < dryNoon.diurnalTemperatureRangeKelvin * 0.75)) {
        std::fprintf(stderr, "[FAIL] SurfaceThermalCycle: wet diurnal range=%.2f K not damped vs dry=%.2f K\n",
                     wetState.diurnalTemperatureRangeKelvin, dryNoon.diurnalTemperatureRangeKelvin);
        return false;
    }

    auto midnightClear = dryInterior;
    midnightClear.astronomy.sunDirectionUnit = {-1.0, 0.0, 0.0};
    auto midnightHalfCloud = midnightClear;
    midnightHalfCloud.cloudCoverFraction = 0.5;
    auto midnightOvercast = midnightClear;
    midnightOvercast.cloudCoverFraction = 1.0;

    const auto clearNight = evaluateSurfaceThermalCycle(midnightClear);
    const auto halfCloudNight = evaluateSurfaceThermalCycle(midnightHalfCloud);
    const auto overcastNight = evaluateSurfaceThermalCycle(midnightOvercast);
    if (!(clearNight.diurnalTemperatureRangeKelvin > halfCloudNight.diurnalTemperatureRangeKelvin &&
          halfCloudNight.diurnalTemperatureRangeKelvin > overcastNight.diurnalTemperatureRangeKelvin)) {
        std::fprintf(stderr, "[FAIL] SurfaceThermalCycle: cloud diurnal range non-monotonic (%.2f, %.2f, %.2f)\n",
                     clearNight.diurnalTemperatureRangeKelvin, halfCloudNight.diurnalTemperatureRangeKelvin,
                     overcastNight.diurnalTemperatureRangeKelvin);
        return false;
    }
    if (!(overcastNight.instantaneousSurfaceTemperatureKelvin >
          clearNight.instantaneousSurfaceTemperatureKelvin + 4.0)) {
        std::fprintf(
            stderr, "[FAIL] SurfaceThermalCycle: clouds did not brake nocturnal cooling (clear=%.2f overcast=%.2f)\n",
            clearNight.instantaneousSurfaceTemperatureKelvin, overcastNight.instantaneousSurfaceTemperatureKelvin);
        return false;
    }
    return true;
}

} // namespace derivean::engine::test::surfaceThermalCycleChecks
