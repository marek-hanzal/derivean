#pragma once

#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "surface-thermal-cycle/SurfaceThermalCycleHarmonicChecks.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numbers>

namespace derivean::engine::test::surfaceThermalCycleChecks {

[[nodiscard]] inline bool verifySeasonalAstronomyAndPhaseLag() {
    auto orbitConfiguration = simulation::astronomy::makeInitialOrbitConfiguration();
    const auto baseClock = simulation::chronology::planetGenerationEnd;
    auto northLand = makeReferenceEarthContinentalInputs(45.0);
    auto southLand = makeReferenceEarthContinentalInputs(-45.0);
    auto equatorLand = makeReferenceEarthContinentalInputs(0.0);
    auto northFluid = northLand;
    northFluid.surfaceFluidDepthMeters = 3'000.0;
    northFluid.regionalSurfaceFluidAreaFraction = 1.0;
    northFluid.surfaceBondAlbedo = 0.08;

    int solsticeDay = 0;
    double maximumDeclination = -10.0;
    int northPeakDay = 0;
    double northPeakOffset = -1.0e9;
    double northMinimumOffset = 1.0e9;
    int fluidPeakDay = 0;
    double fluidPeakOffset = -1.0e9;
    double equatorPeakAbsoluteOffset = 0.0;
    double maximumHemisphereAntiPhaseError = 0.0;

    constexpr int yearDays = 365;
    for (int day = 0; day < yearDays; ++day) {
        const auto clock = simulation::time::advanceSimulationClock(baseClock, static_cast<double>(day) *
                                                                                   earthReferenceSolarDaySeconds);
        const auto astronomy = simulation::astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, clock);
        if (astronomy.solarDeclinationRadians > maximumDeclination) {
            maximumDeclination = astronomy.solarDeclinationRadians;
            solsticeDay = day;
        }
        northLand.astronomy = astronomy;
        southLand.astronomy = astronomy;
        equatorLand.astronomy = astronomy;
        northFluid.astronomy = astronomy;
        northLand.orbitalPeriodSeconds = orbitConfiguration.orbitalPeriodSeconds;
        southLand.orbitalPeriodSeconds = orbitConfiguration.orbitalPeriodSeconds;
        equatorLand.orbitalPeriodSeconds = orbitConfiguration.orbitalPeriodSeconds;
        northFluid.orbitalPeriodSeconds = orbitConfiguration.orbitalPeriodSeconds;

        const auto northState = evaluateSurfaceThermalCycle(northLand);
        const auto southState = evaluateSurfaceThermalCycle(southLand);
        const auto equatorState = evaluateSurfaceThermalCycle(equatorLand);
        const auto fluidState = evaluateSurfaceThermalCycle(northFluid);
        if (northState.seasonalTemperatureOffsetKelvin > northPeakOffset) {
            northPeakOffset = northState.seasonalTemperatureOffsetKelvin;
            northPeakDay = day;
        }
        northMinimumOffset = std::min(northMinimumOffset, northState.seasonalTemperatureOffsetKelvin);
        if (fluidState.seasonalTemperatureOffsetKelvin > fluidPeakOffset) {
            fluidPeakOffset = fluidState.seasonalTemperatureOffsetKelvin;
            fluidPeakDay = day;
        }
        equatorPeakAbsoluteOffset =
            std::max(equatorPeakAbsoluteOffset, std::abs(equatorState.seasonalTemperatureOffsetKelvin));
        maximumHemisphereAntiPhaseError =
            std::max(maximumHemisphereAntiPhaseError,
                     std::abs(northState.seasonalTemperatureOffsetKelvin + southState.seasonalTemperatureOffsetKelvin));
    }

    const int landLagDays = (northPeakDay - solsticeDay + yearDays) % yearDays;
    const int fluidLagDays = (fluidPeakDay - solsticeDay + yearDays) % yearDays;
    if (!(landLagDays >= 18 && landLagDays <= 35)) {
        std::fprintf(stderr, "[FAIL] SurfaceThermalCycle: continental seasonal lag=%d days outside [18, 35]\n",
                     landLagDays);
        return false;
    }
    if (!(fluidLagDays > landLagDays + 25 && fluidLagDays <= 95)) {
        std::fprintf(stderr, "[FAIL] SurfaceThermalCycle: fluid seasonal lag=%d days invalid vs land=%d\n",
                     fluidLagDays, landLagDays);
        return false;
    }
    if (!(northPeakOffset > 12.0 && northMinimumOffset < -12.0 && fluidPeakOffset < northPeakOffset * 0.5)) {
        std::fprintf(stderr, "[FAIL] SurfaceThermalCycle: seasonal amplitudes land=[%.1f, %.1f] fluid=%.1f K\n",
                     northMinimumOffset, northPeakOffset, fluidPeakOffset);
        return false;
    }
    if (!(equatorPeakAbsoluteOffset < 3.0)) {
        std::fprintf(stderr, "[FAIL] SurfaceThermalCycle: equatorial seasonal offset=%.2f K too large\n",
                     equatorPeakAbsoluteOffset);
        return false;
    }
    if (!(maximumHemisphereAntiPhaseError < 3.0)) {
        std::fprintf(stderr, "[FAIL] SurfaceThermalCycle: hemisphere anti-phase mismatch=%.2f K\n",
                     maximumHemisphereAntiPhaseError);
        return false;
    }

    auto zeroObliquity = northLand;
    zeroObliquity.astronomy.solarOrbit.axialObliquityRadians = 0.0;
    zeroObliquity.astronomy.solarDeclinationRadians = 0.0;
    const auto zeroObliquityState = evaluateSurfaceThermalCycle(zeroObliquity);
    if (std::abs(zeroObliquityState.seasonalTemperatureOffsetKelvin) > 1.0e-12) {
        std::fprintf(stderr, "[FAIL] SurfaceThermalCycle: zero obliquity seasonal offset=%.3e K\n",
                     zeroObliquityState.seasonalTemperatureOffsetKelvin);
        return false;
    }
    return true;
}

[[nodiscard]] inline bool verifyCryosphereCouplingAndExtremeRegimes() {
    auto winterLand = makeReferenceEarthContinentalInputs(50.0);
    winterLand.annualMeanSurfaceTemperatureKelvin = 281.0;
    winterLand.poreMoistureFraction = 0.65;
    winterLand.snowMassKilogramsPerSquareMeter = 30.0;
    winterLand.astronomy.wrappedOrbitalLongitudeRadians = 1.5 * std::numbers::pi + 0.35;
    winterLand.astronomy.solarDeclinationRadians =
        std::asin(std::sin(winterLand.astronomy.solarOrbit.axialObliquityRadians) *
                  std::sin(winterLand.astronomy.wrappedOrbitalLongitudeRadians));
    winterLand.astronomy.sunDirectionUnit = {-1.0, 0.0, 0.0};
    const auto winterNight = evaluateSurfaceThermalCycle(winterLand);

    auto summerLand = winterLand;
    summerLand.astronomy.wrappedOrbitalLongitudeRadians = 0.5 * std::numbers::pi + 0.35;
    summerLand.astronomy.solarDeclinationRadians =
        std::asin(std::sin(summerLand.astronomy.solarOrbit.axialObliquityRadians) *
                  std::sin(summerLand.astronomy.wrappedOrbitalLongitudeRadians));
    summerLand.astronomy.sunDirectionUnit = {1.0, 0.0, 0.0};
    const auto summerNoon = evaluateSurfaceThermalCycle(summerLand);

    if (!(winterNight.precipitationSolidFraction > 0.95 && summerNoon.precipitationSolidFraction < 0.05 &&
          winterNight.surfaceFrostPotential > 0.5 && summerNoon.surfaceFrostPotential < 0.01 &&
          winterNight.seasonalFreezingElevationShiftMeters < -1'500.0 &&
          summerNoon.surfaceCryosphereMeltPotential > 0.95)) {
        std::fprintf(stderr,
                     "[FAIL] SurfaceThermalCycle: cryosphere coupling winter(snow=%.2f frost=%.2f shift=%.0f m) "
                     "summer(snow=%.2f melt=%.2f)\n",
                     winterNight.precipitationSolidFraction, winterNight.surfaceFrostPotential,
                     winterNight.seasonalFreezingElevationShiftMeters, summerNoon.precipitationSolidFraction,
                     summerNoon.surfaceCryosphereMeltPotential);
        return false;
    }

    auto shallowFluidWinter = winterLand;
    shallowFluidWinter.surfaceFluidDepthMeters = 4.0;
    shallowFluidWinter.regionalSurfaceFluidAreaFraction = 0.0;
    const auto frozenFluid = evaluateSurfaceThermalCycle(shallowFluidWinter);
    auto shallowFluidSummer = summerLand;
    shallowFluidSummer.surfaceFluidDepthMeters = 4.0;
    shallowFluidSummer.regionalSurfaceFluidAreaFraction = 0.0;
    const auto thawedFluid = evaluateSurfaceThermalCycle(shallowFluidSummer);
    if (!(frozenFluid.seasonalSurfaceFluidFreezeFraction > 0.9 &&
          thawedFluid.seasonalSurfaceFluidFreezeFraction < 0.05)) {
        std::fprintf(stderr, "[FAIL] SurfaceThermalCycle: shallow fluid freeze winter=%.2f summer=%.2f\n",
                     frozenFluid.seasonalSurfaceFluidFreezeFraction, thawedFluid.seasonalSurfaceFluidFreezeFraction);
        return false;
    }

    auto vacuumWorld = makeReferenceEarthContinentalInputs(20.0);
    vacuumWorld.atmosphereActive = false;
    vacuumWorld.surfacePressurePascals = 0.0;
    vacuumWorld.annualMeanSurfaceTemperatureKelvin = 220.0;
    const auto vacuumState = evaluateSurfaceThermalCycle(vacuumWorld);
    if (!(std::isfinite(vacuumState.instantaneousSurfaceTemperatureKelvin) &&
          vacuumState.instantaneousSurfaceTemperatureKelvin >= minimumPhysicalTemperatureKelvin &&
          vacuumState.precipitationSolidFraction == 0.0 && vacuumState.surfaceFrostPotential == 0.0)) {
        std::fprintf(stderr,
                     "[FAIL] SurfaceThermalCycle: vacuum safety violated (temperature=%.2f snow=%.2f frost=%.2f)\n",
                     vacuumState.instantaneousSurfaceTemperatureKelvin, vacuumState.precipitationSolidFraction,
                     vacuumState.surfaceFrostPotential);
        return false;
    }

    auto denseGreenhouse = makeReferenceEarthContinentalInputs(20.0);
    denseGreenhouse.surfacePressurePascals = 9.0e6;
    denseGreenhouse.greenhouseBlanketingFactor = 18.0;
    denseGreenhouse.cloudCoverFraction = 0.92;
    denseGreenhouse.surfaceSolarTransmittance = 0.08;
    const auto greenhouseState = evaluateSurfaceThermalCycle(denseGreenhouse);
    if (!(greenhouseState.diurnalTemperatureRangeKelvin < 1.5)) {
        std::fprintf(stderr, "[FAIL] SurfaceThermalCycle: 90-bar greenhouse diurnal range=%.2f K >= 1.5 K\n",
                     greenhouseState.diurnalTemperatureRangeKelvin);
        return false;
    }

    auto moltenWorld = makeReferenceEarthContinentalInputs(0.0);
    moltenWorld.annualMeanSurfaceTemperatureKelvin = 1'350.0;
    moltenWorld.surfaceSilicateMeltFraction = 0.95;
    const auto moltenState = evaluateSurfaceThermalCycle(moltenWorld);
    if (!(std::abs(moltenState.diurnalTemperatureOffsetKelvin) < 0.05 &&
          std::abs(moltenState.seasonalTemperatureOffsetKelvin) < 0.05)) {
        std::fprintf(stderr, "[FAIL] SurfaceThermalCycle: molten attenuation failed (seasonal=%.3f diurnal=%.3f)\n",
                     moltenState.seasonalTemperatureOffsetKelvin, moltenState.diurnalTemperatureOffsetKelvin);
        return false;
    }

    auto eclipseNoon = makeReferenceEarthContinentalInputs(0.0);
    eclipseNoon.solarEclipseVisibleFraction = 0.0;
    const auto eclipsedDay = evaluateSurfaceThermalCycle(eclipseNoon);
    auto eclipseNight = eclipseNoon;
    eclipseNight.astronomy.sunDirectionUnit = {-1.0, 0.0, 0.0};
    const auto eclipsedNight = evaluateSurfaceThermalCycle(eclipseNight);
    if (!(eclipsedDay.eclipseTemperatureOffsetKelvin < -1.0 && eclipsedNight.eclipseTemperatureOffsetKelvin == 0.0)) {
        std::fprintf(stderr, "[FAIL] SurfaceThermalCycle: eclipse cooling day=%.2f K night=%.2f K\n",
                     eclipsedDay.eclipseTemperatureOffsetKelvin, eclipsedNight.eclipseTemperatureOffsetKelvin);
        return false;
    }

    auto polarNight = makeReferenceEarthContinentalInputs(85.0);
    polarNight.astronomy.wrappedOrbitalLongitudeRadians = 1.5 * std::numbers::pi;
    polarNight.astronomy.solarDeclinationRadians = -polarNight.astronomy.solarOrbit.axialObliquityRadians;
    const auto polarNightState = evaluateSurfaceThermalCycle(polarNight);
    if (!(polarNightState.diurnalTemperatureRangeKelvin == 0.0 &&
          polarNightState.diurnalTemperatureOffsetKelvin == 0.0)) {
        std::fprintf(stderr, "[FAIL] SurfaceThermalCycle: polar night diurnal range=%.3f K\n",
                     polarNightState.diurnalTemperatureRangeKelvin);
        return false;
    }
    return true;
}

} // namespace derivean::engine::test::surfaceThermalCycleChecks
