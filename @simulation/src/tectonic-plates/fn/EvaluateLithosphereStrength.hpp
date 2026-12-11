#pragma once

#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/schema/SecularThermalCellState.hpp"
#include "tectonic-plates/constant/TectonicPlateConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::tectonicPlates {

// Single-owner local mechanical coherence predicate shared by stress/damage evolution and plate segmentation:
// a cell supports rigid lithospheric stress and plate assignment strictly when its load-bearing solid thickness
// reaches the 5 km mechanical minimum (thermalLithosphereThicknessMeters already incorporates continuous
// computeSolidRheologicalFraction below phi = 0.40 for both bare mantle and crust). Thinning or liquefaction below
// 5 km physically erases brittle fault memory (damage -> 0); re-solidification starts intact.
[[nodiscard]] inline bool isLocallySolidLithosphereCell(
    const secularThermal::SecularThermalCellState& thermalCell) noexcept {
    return thermalCell.thermalLithosphereThicknessMeters >= minimumMechanicalLithosphereThicknessMeters;
}

// Arrhenius solid-state ductile creep strength at the reference tectonic strain rate (Solomatov 1995; Korenaga 2008).
// Unlike bulk mantle convection viscosity, this envelope omits the 1e24 Pa*s upper cap so cold shallow crust
// follows the brittle Byerlee branch while warm lower lithosphere transitions smoothly to ductile creep.
[[nodiscard]] inline double computeLithosphereDuctileStrengthPascals(double temperatureKelvin) noexcept {
    const double clampedTemperature = std::max(secularThermal::minimumPhysicalTemperatureKelvin, temperatureKelvin);
    const double activationExponent = std::clamp(
        secularThermal::mantleActivationTemperatureKelvin *
            (1.0 / clampedTemperature - 1.0 / secularThermal::solidMantleReferencePotentialTemperatureKelvin),
        -20.0, 40.0);
    const double ductileViscosityPascalSeconds =
        secularThermal::mantleReferenceDynamicViscosityPascalSeconds * std::exp(activationExponent);
    return 2.0 * ductileViscosityPascalSeconds * lithosphereReferenceDuctileStrainRatePerSecond;
}

// Depth-averaged brittle-ductile lithosphere yield strength (Byerlee 1978; Moresi & Solomatov 1998;
// Turcotte & Schubert 2014 Ch. 6) with linear conductive geotherm and strain-weakening damage D in [0, 1].
[[nodiscard]] inline double computeIntegratedLithosphereYieldStrengthPascals(
    double surfaceTemperatureKelvin, double mantlePotentialTemperatureKelvin, double lithosphereThicknessMeters,
    double surfaceGravityMetersPerSecondSquared, double damage) noexcept {
    if (!std::isfinite(surfaceTemperatureKelvin) || !std::isfinite(mantlePotentialTemperatureKelvin) ||
        !std::isfinite(lithosphereThicknessMeters) || !std::isfinite(surfaceGravityMetersPerSecondSquared) ||
        !std::isfinite(damage) || lithosphereThicknessMeters < minimumMechanicalLithosphereThicknessMeters) {
        return 0.0;
    }

    const double clampedDamage = std::clamp(damage, 0.0, 1.0);
    const double weakeningMultiplier = 1.0 - lithosphereDamageWeakeningFraction * clampedDamage;
    const double effectiveCohesionPascals = lithosphereIntactCohesionPascals * weakeningMultiplier;
    const double effectiveFrictionCoefficient = lithosphereEffectiveFrictionCoefficient * weakeningMultiplier;
    const double lithostaticPressureGradientPascalsPerMeter =
        lithosphereReferenceDensityKilogramsPerCubicMeter * std::max(0.0, surfaceGravityMetersPerSecondSquared);
    const double temperatureSpanKelvin = std::max(0.0, mantlePotentialTemperatureKelvin - surfaceTemperatureKelvin);

    double strengthSumPascals = 0.0;
    constexpr double inverseLayerCount = 1.0 / static_cast<double>(lithosphereYieldQuadratureLayerCount);
    for (std::size_t layerIndex = 0U; layerIndex < lithosphereYieldQuadratureLayerCount; ++layerIndex) {
        const double depthFraction = (static_cast<double>(layerIndex) + 0.5) * inverseLayerCount;
        const double depthMeters = depthFraction * lithosphereThicknessMeters;
        const double layerTemperatureKelvin = surfaceTemperatureKelvin + depthFraction * temperatureSpanKelvin;
        const double brittleStrengthPascals =
            effectiveCohesionPascals +
            effectiveFrictionCoefficient * lithostaticPressureGradientPascalsPerMeter * depthMeters;
        const double ductileStrengthPascals = computeLithosphereDuctileStrengthPascals(layerTemperatureKelvin);
        strengthSumPascals += std::min(brittleStrengthPascals, ductileStrengthPascals);
    }

    return std::max(lithosphereMinimumYieldStrengthPascals, strengthSumPascals * inverseLayerCount);
}

// Exact exponential integrator for strain-weakening damage growth and thermally activated healing
// dD/dt = growthRate * (1 - D) - healingRate * D (Bercovici & Ricard 2012), guaranteeing D in [0, 1] for any dt > 0.
[[nodiscard]] inline double advanceLithosphereEdgeDamage(double currentDamage, double stressPascals,
                                                         double yieldStrengthPascals, double mantleTemperatureKelvin,
                                                         double stepDeltaSeconds) noexcept {
    const double clampedDamage = std::isfinite(currentDamage) ? std::clamp(currentDamage, 0.0, 1.0) : 0.0;
    if (!std::isfinite(stepDeltaSeconds) || stepDeltaSeconds <= 0.0 || !std::isfinite(stressPascals) ||
        !std::isfinite(yieldStrengthPascals) || yieldStrengthPascals <= 0.0 ||
        !std::isfinite(mantleTemperatureKelvin)) {
        return clampedDamage;
    }

    const double overloadRatio = std::max(0.0, stressPascals / yieldStrengthPascals - 1.0);
    const double growthRatePerSecond = overloadRatio / lithosphereDamageGrowthTimescaleSeconds;

    const double clampedMantleTemperature =
        std::max(secularThermal::minimumPhysicalTemperatureKelvin, mantleTemperatureKelvin);
    const double healingActivationExponent = std::clamp(
        lithosphereDamageHealingActivationTemperatureKelvin *
            (1.0 / secularThermal::solidMantleReferencePotentialTemperatureKelvin - 1.0 / clampedMantleTemperature),
        -20.0, 20.0);
    const double healingTemperatureRatio = std::clamp(std::exp(healingActivationExponent), 0.25, 4.0);
    const double healingRatePerSecond = healingTemperatureRatio / lithosphereDamageReferenceHealingTimescaleSeconds;

    const double totalRatePerSecond = growthRatePerSecond + healingRatePerSecond;
    if (totalRatePerSecond <= 0.0) {
        return clampedDamage;
    }
    const double equilibriumDamage = growthRatePerSecond / totalRatePerSecond;
    const double decayFactor = std::exp(-totalRatePerSecond * stepDeltaSeconds);
    const double nextDamage = equilibriumDamage + (clampedDamage - equilibriumDamage) * decayFactor;
    return std::clamp(nextDamage, 0.0, 1.0);
}

} // namespace derivean::simulation::tectonicPlates
