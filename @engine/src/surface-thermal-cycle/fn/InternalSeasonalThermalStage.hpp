#pragma once

#include "astronomy/schema/PlanetaryAstronomyState.hpp"
#include "surface-thermal-cycle/constant/SurfaceThermalCycleConstants.hpp"
#include "surface-thermal-cycle/fn/InternalThermalHarmonicHelpers.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::engine::surfaceThermalCycle::detail {

struct ResolvedOrbitalPhase {
    double effectiveObliquityRadians = 0.0;
    double sineOrbitalLongitude = 0.0;
    double cosineOrbitalLongitude = 1.0;
};

struct SeasonalStageParameters {
    double referenceIrradianceWattsPerSquareMeter = 0.0;
    double sineLatitude = 0.0;
    double cosineLatitude = 1.0;
    double bondAlbedo = 0.25;
    double cloudCover = 0.0;
    double pressureActivation = 0.0;
    double radiativeDerivative = 5.0;
    double greenhouseFactor = 1.0;
    double moltenAttenuation = 1.0;
    double orbitalAngularFrequency = 1.0;
    double atmosphericColumnHeatCapacity = 0.0;
    double effectiveSubstrateInertia = 750.0;
    double fluidDepthMeters = 0.0;
    double surfaceIceFraction = 0.0;
    double silicateMelt = 0.0;
    double localFluidCoverage = 0.0;
    double regionalFluidFraction = 0.0;
    ResolvedOrbitalPhase orbitalPhase{};
};

struct SeasonalStageResult {
    double seasonalOffsetKelvin = 0.0;
    double fluidSeasonalOffsetKelvin = 0.0;
    double seasonalPhaseLagSeconds = 0.0;
    double effectiveSeasonalHeatCapacity = 0.0;
};

[[nodiscard]] inline ResolvedOrbitalPhase resolveOrbitalPhaseFromDeclination(
    const simulation::astronomy::PlanetaryAstronomyState& astronomy, double declinationRadians,
    double sineDeclination) noexcept {
    ResolvedOrbitalPhase phase{};
    phase.effectiveObliquityRadians =
        std::clamp(sanitizeFiniteDouble(astronomy.solarOrbit.axialObliquityRadians), 0.0, 0.5 * std::numbers::pi);
    const double sineObliquity = std::sin(phase.effectiveObliquityRadians);
    if (sineObliquity > 1.0e-9) {
        const double sineFromDeclination = std::clamp(sineDeclination / sineObliquity, -1.0, 1.0);
        const double wrappedLongitude = sanitizeFiniteDouble(astronomy.wrappedOrbitalLongitudeRadians);
        if (std::abs(std::sin(wrappedLongitude) - sineFromDeclination) <= 1.0e-3) {
            phase.sineOrbitalLongitude = sineFromDeclination;
            phase.cosineOrbitalLongitude = std::cos(wrappedLongitude);
            const double phaseLength = std::hypot(phase.sineOrbitalLongitude, phase.cosineOrbitalLongitude);
            if (phaseLength > 1.0e-12) {
                phase.sineOrbitalLongitude /= phaseLength;
                phase.cosineOrbitalLongitude /= phaseLength;
            }
        } else {
            phase.sineOrbitalLongitude = sineFromDeclination;
            phase.cosineOrbitalLongitude = std::sqrt(std::max(0.0, 1.0 - sineFromDeclination * sineFromDeclination));
        }
    } else if (std::abs(sineDeclination) > 1.0e-9) {
        phase.effectiveObliquityRadians = std::abs(declinationRadians);
        phase.sineOrbitalLongitude = declinationRadians >= 0.0 ? 1.0 : -1.0;
        phase.cosineOrbitalLongitude = 0.0;
    }
    return phase;
}

[[nodiscard]] inline SeasonalStageResult evaluateSeasonalThermalStage(
    const SeasonalStageParameters& parameters) noexcept {
    const double seasonalRadiativeConductance = parameters.radiativeDerivative / parameters.greenhouseFactor;
    const double topOfAtmosphereAlbedo =
        std::clamp(parameters.bondAlbedo * (1.0 - seasonalCloudSurfaceAlbedoShieldingFraction * parameters.cloudCover) +
                       seasonalCloudTopOfAtmosphereAlbedoSlope * parameters.cloudCover * parameters.pressureActivation,
                   seasonalMinimumTopOfAtmosphereAlbedo, seasonalMaximumTopOfAtmosphereAlbedo);
    const double seasonalAbsorbedFraction = 1.0 - topOfAtmosphereAlbedo;

    const double equinoxInsolation = computeDailyMeanInsolationWattsPerSquareMeter(
        parameters.referenceIrradianceWattsPerSquareMeter, parameters.sineLatitude, parameters.cosineLatitude, 0.0);
    const double northernSolsticeInsolation = computeDailyMeanInsolationWattsPerSquareMeter(
        parameters.referenceIrradianceWattsPerSquareMeter, parameters.sineLatitude, parameters.cosineLatitude,
        parameters.orbitalPhase.effectiveObliquityRadians);
    const double southernSolsticeInsolation = computeDailyMeanInsolationWattsPerSquareMeter(
        parameters.referenceIrradianceWattsPerSquareMeter, parameters.sineLatitude, parameters.cosineLatitude,
        -parameters.orbitalPhase.effectiveObliquityRadians);
    const double annualHarmonicFlux = 0.5 * (northernSolsticeInsolation - southernSolsticeInsolation) *
                                      seasonalAbsorbedFraction * parameters.moltenAttenuation;
    const double semiAnnualHarmonicFlux =
        0.5 * (equinoxInsolation - 0.5 * (northernSolsticeInsolation + southernSolsticeInsolation)) *
        seasonalAbsorbedFraction * parameters.moltenAttenuation;

    const double localSeasonalCapacity =
        parameters.atmosphericColumnHeatCapacity +
        parameters.effectiveSubstrateInertia / std::sqrt(parameters.orbitalAngularFrequency) +
        referenceSeawaterVolumetricHeatCapacityJoulesPerCubicMeterKelvin *
            std::min(parameters.fluidDepthMeters, seasonalSurfaceFluidMixedLayerMaximumDepthMeters) *
            (1.0 - seasonalSeaIceInsulationReductionFraction * parameters.surfaceIceFraction) +
        parameters.silicateMelt * seasonalSilicateMeltMixedLayerHeatCapacityJoulesPerSquareMeterKelvin;
    const double localSeasonalConductance =
        seasonalRadiativeConductance +
        parameters.pressureActivation * (seasonalHemisphericEddyRestoringConductanceWattsPerSquareMeterKelvin +
                                         seasonalContinentalExchangeConductanceWattsPerSquareMeterKelvin *
                                             (1.0 - parameters.regionalFluidFraction));
    const SeasonalColumnResponse localResponse = evaluateSeasonalHarmonicResponse(
        annualHarmonicFlux, semiAnnualHarmonicFlux, parameters.orbitalAngularFrequency, localSeasonalCapacity,
        localSeasonalConductance, parameters.orbitalPhase.sineOrbitalLongitude,
        parameters.orbitalPhase.cosineOrbitalLongitude);

    const double openFluidCapacity =
        parameters.atmosphericColumnHeatCapacity + referenceSeawaterVolumetricHeatCapacityJoulesPerCubicMeterKelvin *
                                                       seasonalSurfaceFluidMixedLayerMaximumDepthMeters;
    const double openFluidConductance =
        seasonalRadiativeConductance +
        parameters.pressureActivation * seasonalHemisphericEddyRestoringConductanceWattsPerSquareMeterKelvin;
    const SeasonalColumnResponse openFluidResponse = evaluateSeasonalHarmonicResponse(
        annualHarmonicFlux, semiAnnualHarmonicFlux, parameters.orbitalAngularFrequency, openFluidCapacity,
        openFluidConductance, parameters.orbitalPhase.sineOrbitalLongitude,
        parameters.orbitalPhase.cosineOrbitalLongitude);

    const double maritimeWeight = parameters.pressureActivation * seasonalMaritimeAdvectionMaximumBlendWeight *
                                  parameters.regionalFluidFraction * (1.0 - parameters.localFluidCoverage);
    const double blendedCosine = (1.0 - maritimeWeight) * localResponse.firstHarmonicCosinePart +
                                 maritimeWeight * openFluidResponse.firstHarmonicCosinePart;
    const double blendedSine = (1.0 - maritimeWeight) * localResponse.firstHarmonicSinePart +
                               maritimeWeight * openFluidResponse.firstHarmonicSinePart;
    const double phaseLagSeconds =
        ((std::hypot(blendedCosine, blendedSine) > 1.0e-12) ? std::atan2(std::abs(blendedSine), std::abs(blendedCosine))
                                                            : 0.0) /
        parameters.orbitalAngularFrequency;

    return SeasonalStageResult{
        .seasonalOffsetKelvin = (1.0 - maritimeWeight) * localResponse.temperatureOffsetKelvin +
                                maritimeWeight * openFluidResponse.temperatureOffsetKelvin,
        .fluidSeasonalOffsetKelvin = openFluidResponse.temperatureOffsetKelvin,
        .seasonalPhaseLagSeconds = phaseLagSeconds,
        .effectiveSeasonalHeatCapacity =
            (1.0 - maritimeWeight) * localSeasonalCapacity + maritimeWeight * openFluidCapacity,
    };
}

} // namespace derivean::engine::surfaceThermalCycle::detail
