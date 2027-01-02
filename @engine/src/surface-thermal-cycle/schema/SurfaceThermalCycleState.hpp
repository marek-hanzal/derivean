#pragma once

namespace derivean::engine::surfaceThermalCycle {

// Deterministic Day-Time seasonal and diurnal temperature cycle output for a surface location.
// Separates seasonal (daily-mean) cryosphere forcing from diurnal (instantaneous skin) temperature swings while
// also exposing the co-located open-fluid thermal offsets for unified terrain and surface-fluid shading.
struct SurfaceThermalCycleState {
    double annualMeanSurfaceTemperatureKelvin = 288.15;
    double seasonalTemperatureOffsetKelvin = 0.0;
    double diurnalTemperatureOffsetKelvin = 0.0;
    double eclipseTemperatureOffsetKelvin = 0.0;
    double dailyMeanSurfaceTemperatureKelvin = 288.15;
    double instantaneousSurfaceTemperatureKelvin = 288.15;
    double diurnalTemperatureRangeKelvin = 0.0;

    // Co-located deep liquid-fluid seasonal and diurnal temperature offsets [K] for GPU fluid freezing/thaw coupling.
    double fluidSeasonalTemperatureOffsetKelvin = 0.0;
    double fluidDiurnalTemperatureOffsetKelvin = 0.0;

    double seasonalPhaseLagSeconds = 0.0;
    double seasonalPhaseLagDays = 0.0;
    double diurnalPhaseLagSeconds = 0.0;
    double diurnalPhaseLagHours = 0.0;

    double localSolarElevationRadians = 0.0;
    double localSolarHourAngleRadians = 0.0;
    double solarDeclinationRadians = 0.0;

    double substrateThermalInertiaJoulesPerSquareMeterKelvinRootSecond = 0.0;
    double effectiveSeasonalHeatCapacityJoulesPerSquareMeterKelvin = 0.0;
    double terrestrialThermalExposureFraction = 1.0;
    double cloudCoverFraction = 0.0;

    // Continuous phase-transition observables ready for precipitation (#726), surface frost/thaw (#716), and
    // data-driven dynamic snowline / surface-fluid freezing (#662 / @render).
    double precipitationSolidFraction = 0.0;
    double surfaceFrostPotential = 0.0;
    double seasonalFreezingElevationShiftMeters = 0.0;
    double seasonalSurfaceFluidFreezeFraction = 0.0;
    double surfaceCryosphereMeltPotential = 0.0;
    double seasonalCryosphereMoistureSupply = 0.0;

    [[nodiscard]] bool operator==(const SurfaceThermalCycleState&) const = default;
};

} // namespace derivean::engine::surfaceThermalCycle
