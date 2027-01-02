#pragma once

#include "math/fn/Smoothstep.hpp"
#include "surface-thermal-cycle/constant/SurfaceThermalCycleConstants.hpp"
#include "surface-thermal-cycle/fn/InternalThermalHarmonicHelpers.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace derivean::engine::surfaceThermalCycle::detail {

struct DiurnalStageParameters {
    double instantaneousIrradianceWattsPerSquareMeter = 0.0;
    double sineLatitude = 0.0;
    double cosineLatitude = 1.0;
    double sineDeclination = 0.0;
    double cosineDeclination = 1.0;
    double solarZenithCosine = 0.0;
    double localSolarHourAngleRadians = 0.0;
    double bondAlbedo = 0.25;
    double clearSkyTransmittance = 1.0;
    double cloudCover = 0.0;
    double pressurePascals = 0.0;
    double pressureActivation = 0.0;
    double radiativeDerivative = 5.0;
    double greenhouseFactor = 1.0;
    double moltenAttenuation = 1.0;
    double dailyMeanKelvin = 288.15;
    double diurnalAngularFrequency = 1.0;
    double atmosphericColumnHeatCapacity = 0.0;
    double effectiveSubstrateInertia = 750.0;
    double fluidDepthMeters = 0.0;
    double surfaceIceFraction = 0.0;
    double poreMoisture = 0.0;
    double canopyCover = 0.0;
    double silicateMelt = 0.0;
    double localFluidCoverage = 0.0;
    double regionalFluidFraction = 0.0;
    double eclipseVisibleFraction = 1.0;
};

struct DiurnalStageResult {
    double diurnalOffsetKelvin = 0.0;
    double fluidDiurnalOffsetKelvin = 0.0;
    double diurnalRangeKelvin = 0.0;
    double diurnalPhaseLagSeconds = 0.0;
    double eclipseOffsetKelvin = 0.0;
};

[[nodiscard]] inline DiurnalStageResult evaluateDiurnalThermalStage(const DiurnalStageParameters& parameters) noexcept {
    using simulation::math::evaluateSmoothStep;
    const std::array<double, 3U> insolationHarmonics = computeDiurnalInsolationFourierCoefficients(
        parameters.sineLatitude, parameters.cosineLatitude, parameters.sineDeclination, parameters.cosineDeclination);
    const double surfaceShortwaveFactor = parameters.instantaneousIrradianceWattsPerSquareMeter *
                                          (1.0 - parameters.bondAlbedo) * parameters.clearSkyTransmittance *
                                          (1.0 - diurnalCloudShortwaveAttenuationFraction * parameters.cloudCover) *
                                          parameters.moltenAttenuation;
    const std::array<double, 3U> diurnalHarmonicFluxes{
        surfaceShortwaveFactor * insolationHarmonics[0U],
        surfaceShortwaveFactor * insolationHarmonics[1U],
        surfaceShortwaveFactor * insolationHarmonics[2U],
    };
    const double skinRadiativeConductance =
        parameters.radiativeDerivative /
        (1.0 + diurnalGreenhouseSkinDampingWeight * (parameters.greenhouseFactor - 1.0) +
         diurnalCloudLongwaveBlanketingWeight * parameters.cloudCover * parameters.pressureActivation);
    const double sensibleConductance =
        diurnalSensibleHeatTransferReferenceConductanceWattsPerSquareMeterKelvin * parameters.pressureActivation *
        std::clamp(std::sqrt(parameters.pressurePascals / referenceStandardAtmospherePascals), 0.0,
                   diurnalSensibleHeatPressureRootMaximumScale);
    const double evaporativeActivation =
        evaluateSmoothStep(diurnalLatentEvaporationLowerTemperatureKelvin,
                           diurnalLatentEvaporationUpperTemperatureKelvin, parameters.dailyMeanKelvin);
    const double evaporativeAvailability =
        std::clamp(std::max({parameters.poreMoisture, diurnalCanopyEvaporativeCouplingWeight * parameters.canopyCover,
                             parameters.localFluidCoverage}),
                   0.0, 1.0) *
        (1.0 - parameters.surfaceIceFraction);
    const double localConductance = skinRadiativeConductance + sensibleConductance +
                                    diurnalLatentEvaporationReferenceConductanceWattsPerSquareMeterKelvin *
                                        parameters.pressureActivation * evaporativeAvailability * evaporativeActivation;
    const double atmosphericSlabCapacity =
        diurnalAtmosphericBoundaryLayerColumnFraction * parameters.atmosphericColumnHeatCapacity;
    const double localSlabCapacity =
        atmosphericSlabCapacity +
        referenceSeawaterVolumetricHeatCapacityJoulesPerCubicMeterKelvin *
            std::min(parameters.fluidDepthMeters, diurnalSurfaceFluidMixedLayerMaximumDepthMeters) *
            (1.0 - seasonalSeaIceInsulationReductionFraction * parameters.surfaceIceFraction) +
        parameters.silicateMelt * diurnalSilicateMeltMixedLayerHeatCapacityJoulesPerSquareMeterKelvin;
    const auto localPairs =
        evaluateDiurnalHarmonicPairs(diurnalHarmonicFluxes, parameters.diurnalAngularFrequency,
                                     parameters.effectiveSubstrateInertia, localConductance, localSlabCapacity);

    const double openFluidConductance = skinRadiativeConductance + sensibleConductance +
                                        diurnalLatentEvaporationReferenceConductanceWattsPerSquareMeterKelvin *
                                            parameters.pressureActivation * evaporativeActivation;
    const double openFluidSlabCapacity =
        atmosphericSlabCapacity + referenceSeawaterVolumetricHeatCapacityJoulesPerCubicMeterKelvin *
                                      diurnalSurfaceFluidMixedLayerMaximumDepthMeters;
    const auto openFluidPairs = evaluateDiurnalHarmonicPairs(
        diurnalHarmonicFluxes, parameters.diurnalAngularFrequency,
        consolidatedIceThermalInertiaJoulesPerSquareMeterKelvinRootSecond, openFluidConductance, openFluidSlabCapacity);

    const double maritimeWeight = parameters.pressureActivation * diurnalMaritimeAdvectionMaximumBlendWeight *
                                  parameters.regionalFluidFraction * (1.0 - parameters.localFluidCoverage);
    std::array<HarmonicPair, 3U> blendedPairs{};
    for (std::size_t index = 0U; index < 3U; ++index) {
        blendedPairs[index] = HarmonicPair{
            .cosineCoefficient = (1.0 - maritimeWeight) * localPairs[index].cosineCoefficient +
                                 maritimeWeight * openFluidPairs[index].cosineCoefficient,
            .sineCoefficient = (1.0 - maritimeWeight) * localPairs[index].sineCoefficient +
                               maritimeWeight * openFluidPairs[index].sineCoefficient,
        };
    }

    const double phaseLagSeconds =
        std::max(0.0, (std::hypot(blendedPairs[0U].cosineCoefficient, blendedPairs[0U].sineCoefficient) > 1.0e-12)
                          ? std::atan2(blendedPairs[0U].sineCoefficient, blendedPairs[0U].cosineCoefficient)
                          : 0.0) /
        parameters.diurnalAngularFrequency;

    double eclipseOffsetKelvin = 0.0;
    if (parameters.eclipseVisibleFraction < 1.0 && parameters.solarZenithCosine > 0.0 && surfaceShortwaveFactor > 0.0) {
        const double eclipseConductive =
            parameters.effectiveSubstrateInertia *
            std::sqrt(0.5 * solarEclipseEffectiveFrequencyMultiplier * parameters.diurnalAngularFrequency);
        const double eclipseReal = std::max(localConductance + eclipseConductive, 1.0e-6);
        const double eclipseImaginary = eclipseConductive + solarEclipseEffectiveFrequencyMultiplier *
                                                                parameters.diurnalAngularFrequency * localSlabCapacity;
        eclipseOffsetKelvin = -solarEclipseThermalCoolingAmplitudeFraction * (1.0 - parameters.eclipseVisibleFraction) *
                              (surfaceShortwaveFactor * parameters.solarZenithCosine) /
                              std::hypot(eclipseReal, eclipseImaginary);
    }

    return DiurnalStageResult{
        .diurnalOffsetKelvin = evaluateHarmonicSeriesAtAngle(blendedPairs, parameters.localSolarHourAngleRadians),
        .fluidDiurnalOffsetKelvin =
            evaluateHarmonicSeriesAtAngle(openFluidPairs, parameters.localSolarHourAngleRadians),
        .diurnalRangeKelvin = computeDiurnalRangeKelvin(blendedPairs),
        .diurnalPhaseLagSeconds = phaseLagSeconds,
        .eclipseOffsetKelvin = eclipseOffsetKelvin,
    };
}

} // namespace derivean::engine::surfaceThermalCycle::detail
