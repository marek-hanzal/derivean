// Portable Google Highway SIMD surface-fluid radiative cooling and viscosity batch kernels (docs/credits.md).
#pragma once

#include "crustal-surface/fn/AdvanceSurfaceFluidGravityCurrent.hpp"
#include "crustal-surface/fn/DistributeBuoyantFluidByPermeability.hpp"
#include "crustal-surface/fn/SurfaceFluidTransportGeometry.hpp"
#include "material/constant/ThermodynamicConstants.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::crustalSurface {

[[nodiscard]] inline double computeSurfaceFluidViscousMobility(const SurfaceFluidRheologyParameters& rheology,
                                                               double thicknessMeters, double temperatureKelvin,
                                                               double gravityMetersPerSecondSquared) noexcept {
    double mobilityNumerator = rheology.fluidDensityKilogramsPerCubicMeter * gravityMetersPerSecondSquared *
                               thicknessMeters * thicknessMeters * thicknessMeters;
    if (rheology.liquidusTemperatureKelvin > rheology.solidusTemperatureKelvin) {
        const double crystalFraction =
            std::clamp((rheology.liquidusTemperatureKelvin - temperatureKelvin) /
                           (rheology.liquidusTemperatureKelvin - rheology.solidusTemperatureKelvin),
                       0.0, rheology.lockupCrystalFraction * 0.99);
        const double mobileLiquidRatio = 1.0 - crystalFraction / rheology.lockupCrystalFraction;
        mobilityNumerator *= mobileLiquidRatio * mobileLiquidRatio * std::sqrt(mobileLiquidRatio);
    }
    return mobilityNumerator / (3.0 * std::max(rheology.liquidViscosityPascalSeconds, 1.0e-6));
}

[[nodiscard]] inline double computeSurfaceFluidEdgeDischarge(double viscousMobility, double thicknessMeters,
                                                             double gravityMetersPerSecondSquared,
                                                             double headDropMeters,
                                                             const SurfaceFluidOutflowNeighborEdge& edge) noexcept {
    const double viscousDischarge = viscousMobility * headDropMeters * edge.edgeWidthOverCenterDistance;
    // Turbulent rough-bed gravity-current discharge bound (Huppert & Sparks 1985; Williams, Kerr & Lesher 1998;
    // docs/credits.md): u_turb = sqrt(g * h * (dEta / dx) / C_d) with C_d = 0.01 (Darcy-Weisbach f = 0.04 roof+bed /
    // 0.08 rough bed), resolution-independent in dx and capped by shallow-water wave flux min(h, dEta)*W*sqrt(g*h).
    constexpr double turbulentBasalDragCoefficient = 0.01;
    const double turbulentSquared = (gravityMetersPerSecondSquared * thicknessMeters * thicknessMeters *
                                     thicknessMeters * headDropMeters / turbulentBasalDragCoefficient) *
                                    (edge.edgeWidthMeters * edge.edgeWidthOverCenterDistance);
    const double gravityWavePrefix = std::min(thicknessMeters, headDropMeters) * edge.edgeWidthMeters;
    const double gravityWaveSquared =
        gravityWavePrefix * gravityWavePrefix * gravityMetersPerSecondSquared * thicknessMeters;
    const double boundSquared = std::min(turbulentSquared, gravityWaveSquared);
    if (viscousDischarge < 1.0e100 && boundSquared < 1.0e200) {
        return (viscousDischarge * viscousDischarge <= boundSquared) ? viscousDischarge : std::sqrt(boundSquared);
    }
    return std::min(viscousDischarge, std::sqrt(boundSquared));
}

// Analytical monotone pairwise free-surface relaxation volume DeltaV = DeltaV_eq * (1 - exp(-Q * dt / DeltaV_eq)).
// Recovers exact explicit flux Q * dt as dt -> 0 via -expm1(-x) and saturates smoothly at DeltaV_eq as dt -> infinity,
// strictly preventing free-surface inversion or checkerboard oscillation at any substep size.
[[nodiscard]] inline double computeSurfaceFluidMonotoneTransferVolume(double dischargeRateCubicMetersPerSecond,
                                                                      double maximumEquilibriumVolumeCubicMeters,
                                                                      double substepSeconds) noexcept {
    if (!(dischargeRateCubicMetersPerSecond > 0.0) || !(maximumEquilibriumVolumeCubicMeters > 0.0) ||
        !(substepSeconds > 0.0)) {
        return 0.0;
    }
    const double relaxationExponent =
        (dischargeRateCubicMetersPerSecond * substepSeconds) / maximumEquilibriumVolumeCubicMeters;
    if (relaxationExponent >= 40.0) {
        return maximumEquilibriumVolumeCubicMeters;
    }
    return maximumEquilibriumVolumeCubicMeters * (-std::expm1(-relaxationExponent));
}

inline void updateSurfaceFluidCellSubstepLimit(const SurfaceFluidRheologyParameters& rheology, double cellArea,
                                               double thicknessMeters, double temperatureKelvin,
                                               double ambientSkinFourthPower, double totalRate,
                                               double totalEquilibriumVolumeCubicMeters,
                                               double significantCoolingThicknessFloor, double exposedCrustFraction,
                                               double& localMinimumSubstepSecondsInOut) noexcept {
    const double cellVolume = cellArea * thicknessMeters;
    // Smooth monotone hydraulic substep limit paired with exact head-drop-weighted spectral conductance:
    // Every advancing dry front (1..3+ dry neighbors) has r_eq in [0.50, 0.75] and steep slopes have r_eq > 0.75,
    // while leveled pools / gentle shields have r_eq <= 0.10. Setting r_min = 0.25 cleanly resolves active bulk fronts
    // while stretching smoothly (C^infinity) to +infinity as pools level, handing off to radiative cooling.
    // Because the exponential edge limiter is unconditionally monotone and mass-conserving at any dt, thin apron
    // films below significantCoolingThicknessFloor drain stably without trapping the bulk current's substep.
    constexpr double equilibriumRatioFloor = 0.20;
    constexpr double maximumHydraulicDrainFraction = 0.25;
    if (thicknessMeters >= significantCoolingThicknessFloor && totalRate > 0.0 && cellVolume > 0.0) {
        const double equilibriumRatio = totalEquilibriumVolumeCubicMeters / cellVolume;
        if (equilibriumRatio > equilibriumRatioFloor) {
            const double effectiveTransferVolume =
                std::min(maximumHydraulicDrainFraction * cellVolume, totalEquilibriumVolumeCubicMeters);
            const double smoothStretchFactor = 1.0 + (0.05 / (equilibriumRatio - equilibriumRatioFloor));
            const double hydraulicSubstepSeconds = (effectiveTransferVolume / totalRate) * smoothStretchFactor;
            localMinimumSubstepSecondsInOut = std::min(localMinimumSubstepSecondsInOut, hydraulicSubstepSeconds);
        }
    }
    if (thicknessMeters >= significantCoolingThicknessFloor) {
        const double meltingBandKelvin =
            std::max(rheology.liquidusTemperatureKelvin - rheology.solidusTemperatureKelvin, 20.0);
        const double radiativeFlux = rheology.thermalEmissivity * exposedCrustFraction *
                                     material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
                                     std::max(0.0, computeFourthPowerValue(temperatureKelvin) - ambientSkinFourthPower);
        const double coolingRate =
            radiativeFlux / std::max(rheology.fluidDensityKilogramsPerCubicMeter *
                                         rheology.effectiveHeatCapacityJoulesPerKilogramKelvin * thicknessMeters,
                                     1.0);
        if (coolingRate > 0.0) {
            // Above liquidus crystalFraction == 0 (viscosity is independent of temperature), so scale the cooling step
            // smoothly with superheat above lockup while preserving tight mush-band resolution (0.25 * meltingBand).
            const double temperatureStepScaleKelvin = std::max(
                0.25 * meltingBandKelvin, 0.35 * std::max(temperatureKelvin - rheology.lockupTemperatureKelvin, 0.0));
            localMinimumSubstepSecondsInOut =
                std::min(localMinimumSubstepSecondsInOut, temperatureStepScaleKelvin / coolingRate);
        }
    }
}

// Portable Google Highway SIMD evaluation of the 4-substep semi-implicit Stefan-Boltzmann radiative cooling law
// (bit-exact arithmetic with coolSurfaceFluidRadiatively; Apache-2.0 Google Highway, docs/credits.md).
template <bool UniformRheology>
inline void coolSurfaceFluidRadiativelyHighwayImpl(
    const double* initialTemperaturesKelvin, const double* ambientTemperaturesKelvin, const double* thicknessesMeters,
    const double* densitiesKilogramsPerCubicMeter, const double* effectiveHeatCapacitiesJoulesPerKilogramKelvin,
    const double* thermalEmissivities, double uniformDensity, double uniformHeatCapacity, double uniformEmissivity,
    std::size_t elementCount, double exposedCrustFraction, double durationSeconds,
    double* cooledTemperaturesOutKelvin) noexcept {
    if (elementCount == 0U) {
        return;
    }
    if (!(durationSeconds > 0.0)) {
        for (std::size_t index = 0U; index < elementCount; ++index) {
            cooledTemperaturesOutKelvin[index] =
                std::max(initialTemperaturesKelvin[index], ambientTemperaturesKelvin[index]);
        }
        return;
    }

    namespace highway = hwy::HWY_NAMESPACE;
    const highway::ScalableTag<double> doubleTag;
    const std::size_t laneCount = highway::Lanes(doubleTag);

    const auto zeroVector = highway::Zero(doubleTag);
    const auto oneVector = highway::Set(doubleTag, 1.0);
    const auto minimumEmissivityFactorVector = highway::Set(doubleTag, 1.0e-3);
    const auto exposedCrustVector = highway::Set(doubleTag, exposedCrustFraction);
    const auto stefanBoltzmannVector =
        highway::Set(doubleTag, material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth);
    const auto substepSecondsVector = highway::Set(doubleTag, durationSeconds * 0.25);
    const auto uniformDensityHeatCapacity = highway::Set(doubleTag, uniformDensity * uniformHeatCapacity);
    const auto uniformRadiationCoefficient =
        highway::Set(doubleTag, std::max(uniformEmissivity * exposedCrustFraction, 1.0e-3) *
                                    material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth);

    std::size_t index = 0U;
    for (; index + laneCount <= elementCount; index += laneCount) {
        const auto initialTemperature = highway::LoadU(doubleTag, initialTemperaturesKelvin + index);
        const auto ambientTemperature = highway::LoadU(doubleTag, ambientTemperaturesKelvin + index);
        const auto thickness = highway::Max(highway::LoadU(doubleTag, thicknessesMeters + index), zeroVector);

        auto heatCapacityPerSquareMeter = zeroVector;
        auto radiationCoefficient = zeroVector;
        if constexpr (UniformRheology) {
            heatCapacityPerSquareMeter = highway::Max(highway::Mul(uniformDensityHeatCapacity, thickness), oneVector);
            radiationCoefficient = uniformRadiationCoefficient;
        } else {
            const auto density = highway::LoadU(doubleTag, densitiesKilogramsPerCubicMeter + index);
            const auto specificHeat = highway::LoadU(doubleTag, effectiveHeatCapacitiesJoulesPerKilogramKelvin + index);
            const auto emissivity = highway::LoadU(doubleTag, thermalEmissivities + index);
            heatCapacityPerSquareMeter =
                highway::Max(highway::Mul(highway::Mul(density, specificHeat), thickness), oneVector);
            radiationCoefficient =
                highway::Mul(highway::Max(highway::Mul(emissivity, exposedCrustVector), minimumEmissivityFactorVector),
                             stefanBoltzmannVector);
        }

        const auto ambientSquared = highway::Mul(ambientTemperature, ambientTemperature);
        const auto ambientFourth = highway::Mul(ambientSquared, ambientSquared);

        auto temperature = highway::Max(initialTemperature, ambientTemperature);
        for (int step = 0; step < 4; ++step) {
            const auto temperatureSquared = highway::Mul(temperature, temperature);
            const auto temperatureFourth = highway::Mul(temperatureSquared, temperatureSquared);
            const auto excessFourth = highway::Max(zeroVector, highway::Sub(temperatureFourth, ambientFourth));
            const auto hasExcess = highway::Gt(excessFourth, zeroVector);
            const auto coolingRate =
                highway::Div(highway::Mul(radiationCoefficient, excessFourth), heatCapacityPerSquareMeter);
            const auto temperatureGap = highway::Sub(temperature, ambientTemperature);
            const auto decayRatio =
                highway::Div(highway::Mul(coolingRate, substepSecondsVector), highway::Max(temperatureGap, oneVector));
            const auto cooledStep =
                highway::Add(ambientTemperature, highway::Div(temperatureGap, highway::Add(oneVector, decayRatio)));
            temperature = highway::IfThenElse(hasExcess, cooledStep, ambientTemperature);
        }
        highway::StoreU(highway::Max(temperature, ambientTemperature), doubleTag, cooledTemperaturesOutKelvin + index);
    }

    for (; index < elementCount; ++index) {
        const double cellDensity = UniformRheology ? uniformDensity : densitiesKilogramsPerCubicMeter[index];
        const double cellHeatCapacity =
            UniformRheology ? uniformHeatCapacity : effectiveHeatCapacitiesJoulesPerKilogramKelvin[index];
        const double cellEmissivity = UniformRheology ? uniformEmissivity : thermalEmissivities[index];
        cooledTemperaturesOutKelvin[index] = coolSurfaceFluidRadiatively(
            initialTemperaturesKelvin[index], ambientTemperaturesKelvin[index], thicknessesMeters[index], cellDensity,
            cellHeatCapacity, cellEmissivity, exposedCrustFraction, durationSeconds);
    }
}

inline void coolSurfaceFluidRadiativelyVectorized(
    const double* initialTemperaturesKelvin, const double* ambientTemperaturesKelvin, const double* thicknessesMeters,
    const double* densitiesKilogramsPerCubicMeter, const double* effectiveHeatCapacitiesJoulesPerKilogramKelvin,
    const double* thermalEmissivities, std::size_t elementCount, double exposedCrustFraction, double durationSeconds,
    double* cooledTemperaturesOutKelvin) noexcept {
    coolSurfaceFluidRadiativelyHighwayImpl<false>(
        initialTemperaturesKelvin, ambientTemperaturesKelvin, thicknessesMeters, densitiesKilogramsPerCubicMeter,
        effectiveHeatCapacitiesJoulesPerKilogramKelvin, thermalEmissivities, 0.0, 0.0, 0.0, elementCount,
        exposedCrustFraction, durationSeconds, cooledTemperaturesOutKelvin);
}

inline void coolSurfaceFluidRadiativelyUniformVectorized(
    const double* initialTemperaturesKelvin, const double* ambientTemperaturesKelvin, const double* thicknessesMeters,
    double uniformDensity, double uniformHeatCapacity, double uniformEmissivity, std::size_t elementCount,
    double exposedCrustFraction, double durationSeconds, double* cooledTemperaturesOutKelvin) noexcept {
    coolSurfaceFluidRadiativelyHighwayImpl<true>(initialTemperaturesKelvin, ambientTemperaturesKelvin,
                                                 thicknessesMeters, nullptr, nullptr, nullptr, uniformDensity,
                                                 uniformHeatCapacity, uniformEmissivity, elementCount,
                                                 exposedCrustFraction, durationSeconds, cooledTemperaturesOutKelvin);
}

} // namespace derivean::simulation::crustalSurface
