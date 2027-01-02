#include "surface-thermal-cycle/fn/EvaluateSurfaceThermalCycle.hpp"

#include "astronomy/constant/AstronomicalUnit.hpp"
#include "math/fn/Smoothstep.hpp"
#include "surface-thermal-cycle/constant/SurfaceThermalCycleConstants.hpp"
#include "surface-thermal-cycle/fn/InternalDiurnalThermalStage.hpp"
#include "surface-thermal-cycle/fn/InternalSeasonalThermalStage.hpp"
#include "surface-thermal-cycle/fn/InternalThermalHarmonicHelpers.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::engine::surfaceThermalCycle {

SurfaceThermalCycleState evaluateSurfaceThermalCycle(const SurfaceThermalCycleInputs& inputs) noexcept {
    using simulation::math::evaluateSmoothStep;
    const double annualMeanKelvin =
        std::max(detail::sanitizeFiniteDouble(inputs.annualMeanSurfaceTemperatureKelvin, 288.15),
                 minimumPhysicalTemperatureKelvin);
    const double normalLength = core::computeVectorLength(inputs.surfaceDirectionUnit);
    const core::Vector3Double surfaceNormal = (std::isfinite(normalLength) && normalLength > 1.0e-12)
                                                  ? core::scaleVector(inputs.surfaceDirectionUnit, 1.0 / normalLength)
                                                  : core::Vector3Double{1.0, 0.0, 0.0};
    const core::Vector3Double rawSun{inputs.astronomy.sunDirectionUnit.coordinateX,
                                     inputs.astronomy.sunDirectionUnit.coordinateY,
                                     inputs.astronomy.sunDirectionUnit.coordinateZ};
    const double sunLength = core::computeVectorLength(rawSun);
    const core::Vector3Double sunDirection = (std::isfinite(sunLength) && sunLength > 1.0e-12)
                                                 ? core::scaleVector(rawSun, 1.0 / sunLength)
                                                 : core::Vector3Double{1.0, 0.0, 0.0};

    const double sineLatitude = std::clamp(surfaceNormal.coordinateY, -1.0, 1.0);
    const double cosineLatitude = std::sqrt(std::max(0.0, 1.0 - sineLatitude * sineLatitude));
    const double solarZenithCosine = std::clamp(core::computeDotProduct(surfaceNormal, sunDirection), -1.0, 1.0);
    const double solarElevationRadians = std::asin(solarZenithCosine);
    const double declinationRadians = std::clamp(detail::sanitizeFiniteDouble(inputs.astronomy.solarDeclinationRadians),
                                                 -0.5 * std::numbers::pi, 0.5 * std::numbers::pi);
    const double sineDeclination = std::sin(declinationRadians);
    const double cosineDeclination = std::cos(declinationRadians);
    const double hourCosineRaw =
        surfaceNormal.coordinateX * sunDirection.coordinateX + surfaceNormal.coordinateZ * sunDirection.coordinateZ;
    const double hourSineRaw =
        surfaceNormal.coordinateX * sunDirection.coordinateZ - surfaceNormal.coordinateZ * sunDirection.coordinateX;
    const double localSolarHourAngleRadians = (hourCosineRaw * hourCosineRaw + hourSineRaw * hourSineRaw > 1.0e-24)
                                                  ? std::atan2(hourSineRaw, hourCosineRaw)
                                                  : 0.0;

    const double pressurePascals =
        inputs.atmosphereActive ? std::max(0.0, detail::sanitizeFiniteDouble(inputs.surfacePressurePascals)) : 0.0;
    const double pressureActivation =
        evaluateSmoothStep(0.0, referenceAtmosphericPressureActivationUpperPascals, pressurePascals);
    const double specificHeatAtmosphere =
        std::max(detail::sanitizeFiniteDouble(inputs.atmosphericSpecificHeatJoulesPerKilogramKelvin,
                                              referenceDryAirSpecificHeatJoulesPerKilogramKelvin),
                 200.0);
    const double surfaceGravity =
        std::max(detail::sanitizeFiniteDouble(inputs.surfaceGravityMetersPerSecondSquared, 9.80665), 0.05);
    const double greenhouseFactor =
        inputs.atmosphereActive ? std::max(detail::sanitizeFiniteDouble(inputs.greenhouseBlanketingFactor, 1.0), 1.0)
                                : 1.0;
    const double clearSkyTransmittance =
        inputs.atmosphereActive
            ? std::clamp(detail::sanitizeFiniteDouble(inputs.surfaceSolarTransmittance, 1.0), 0.01, 1.0)
            : 1.0;
    const double cloudCover = inputs.atmosphereActive ? detail::sanitizeUnitDouble(inputs.cloudCoverFraction) : 0.0;
    const double bondAlbedo = std::clamp(detail::sanitizeFiniteDouble(inputs.surfaceBondAlbedo, 0.25), 0.02, 0.95);
    const double fluidDepthMeters = std::max(0.0, detail::sanitizeFiniteDouble(inputs.surfaceFluidDepthMeters));
    const double surfaceIceFraction = detail::sanitizeUnitDouble(inputs.surfaceIceCoverFraction);
    const double snowMassKilogramsPerSquareMeter =
        std::max(0.0, detail::sanitizeFiniteDouble(inputs.snowMassKilogramsPerSquareMeter));
    const double poreMoisture = detail::sanitizeUnitDouble(inputs.poreMoistureFraction);
    const double canopyCover = detail::sanitizeUnitDouble(inputs.canopyCoverFraction);
    const double silicateMelt = detail::sanitizeUnitDouble(inputs.surfaceSilicateMeltFraction);
    const double regionalFluidFraction = detail::sanitizeUnitDouble(inputs.regionalSurfaceFluidAreaFraction);
    const double moistureSupply =
        inputs.atmosphereActive ? detail::sanitizeUnitDouble(inputs.atmosphericMoistureSupplyFraction) : 0.0;
    const double eclipseVisibleFraction = detail::sanitizeUnitDouble(inputs.solarEclipseVisibleFraction);

    const double atmosphericColumnHeatCapacity = specificHeatAtmosphere * (pressurePascals / surfaceGravity);
    const double snowCoverWeight =
        evaluateSmoothStep(0.0, snowpackFullInsulationMassKilogramsPerSquareMeter, snowMassKilogramsPerSquareMeter);
    const double bareSubstrateInertia =
        drySubstrateThermalInertiaJoulesPerSquareMeterKelvinRootSecond +
        poreMoistureThermalInertiaGainJoulesPerSquareMeterKelvinRootSecond * poreMoisture;
    const double snowInsulatedInertia =
        bareSubstrateInertia +
        snowCoverWeight * (snowpackThermalInertiaJoulesPerSquareMeterKelvinRootSecond - bareSubstrateInertia);
    const double effectiveSubstrateInertia =
        snowInsulatedInertia +
        surfaceIceFraction * (consolidatedIceThermalInertiaJoulesPerSquareMeterKelvinRootSecond - snowInsulatedInertia);

    const double moltenAttenuation =
        (1.0 - evaluateSmoothStep(moltenThermalCycleAttenuationLowerKelvin, moltenThermalCycleAttenuationUpperKelvin,
                                  annualMeanKelvin)) *
        (1.0 - silicateMelt);
    const double referenceIrradiance =
        std::max(0.0, detail::sanitizeFiniteDouble(inputs.astronomy.referenceSolarIrradianceWattsPerSquareMeter));
    const double safeSunDistance = std::max(
        detail::sanitizeFiniteDouble(inputs.astronomy.sunDistanceMeters, simulation::astronomy::astronomicalUnitMeters),
        1.0);
    const double inverseDistanceRatio = simulation::astronomy::astronomicalUnitMeters / safeSunDistance;
    const double instantaneousIrradiance =
        referenceIrradiance * std::clamp(inverseDistanceRatio * inverseDistanceRatio, 0.0, 16.0);

    const double orbitalAngularFrequency =
        fullCircleRadians /
        std::max(detail::sanitizeFiniteDouble(inputs.orbitalPeriodSeconds, earthTropicalYearSeconds),
                 minimumOrbitalPeriodSeconds);
    const double diurnalAngularFrequency =
        fullCircleRadians /
        std::max(detail::sanitizeFiniteDouble(inputs.astronomy.solarDaySeconds, earthReferenceSolarDaySeconds),
                 minimumSolarDaySeconds);
    const double radiativeDerivative = 4.0 * referenceSurfaceThermalEmissivity *
                                       simulation::material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
                                       annualMeanKelvin * annualMeanKelvin * annualMeanKelvin;
    const double localFluidCoverage = evaluateSmoothStep(0.0, 0.5, fluidDepthMeters);

    const detail::SeasonalStageResult seasonal = detail::evaluateSeasonalThermalStage(detail::SeasonalStageParameters{
        .referenceIrradianceWattsPerSquareMeter = referenceIrradiance,
        .sineLatitude = sineLatitude,
        .cosineLatitude = cosineLatitude,
        .bondAlbedo = bondAlbedo,
        .cloudCover = cloudCover,
        .pressureActivation = pressureActivation,
        .radiativeDerivative = radiativeDerivative,
        .greenhouseFactor = greenhouseFactor,
        .moltenAttenuation = moltenAttenuation,
        .orbitalAngularFrequency = orbitalAngularFrequency,
        .atmosphericColumnHeatCapacity = atmosphericColumnHeatCapacity,
        .effectiveSubstrateInertia = effectiveSubstrateInertia,
        .fluidDepthMeters = fluidDepthMeters,
        .surfaceIceFraction = surfaceIceFraction,
        .silicateMelt = silicateMelt,
        .localFluidCoverage = localFluidCoverage,
        .regionalFluidFraction = regionalFluidFraction,
        .orbitalPhase =
            detail::resolveOrbitalPhaseFromDeclination(inputs.astronomy, declinationRadians, sineDeclination),
    });
    const double dailyMeanKelvin =
        std::max(minimumPhysicalTemperatureKelvin, annualMeanKelvin + seasonal.seasonalOffsetKelvin);

    const detail::DiurnalStageResult diurnal = detail::evaluateDiurnalThermalStage(detail::DiurnalStageParameters{
        .instantaneousIrradianceWattsPerSquareMeter = instantaneousIrradiance,
        .sineLatitude = sineLatitude,
        .cosineLatitude = cosineLatitude,
        .sineDeclination = sineDeclination,
        .cosineDeclination = cosineDeclination,
        .solarZenithCosine = solarZenithCosine,
        .localSolarHourAngleRadians = localSolarHourAngleRadians,
        .bondAlbedo = bondAlbedo,
        .clearSkyTransmittance = clearSkyTransmittance,
        .cloudCover = cloudCover,
        .pressurePascals = pressurePascals,
        .pressureActivation = pressureActivation,
        .radiativeDerivative = radiativeDerivative,
        .greenhouseFactor = greenhouseFactor,
        .moltenAttenuation = moltenAttenuation,
        .dailyMeanKelvin = dailyMeanKelvin,
        .diurnalAngularFrequency = diurnalAngularFrequency,
        .atmosphericColumnHeatCapacity = atmosphericColumnHeatCapacity,
        .effectiveSubstrateInertia = effectiveSubstrateInertia,
        .fluidDepthMeters = fluidDepthMeters,
        .surfaceIceFraction = surfaceIceFraction,
        .poreMoisture = poreMoisture,
        .canopyCover = canopyCover,
        .silicateMelt = silicateMelt,
        .localFluidCoverage = localFluidCoverage,
        .regionalFluidFraction = regionalFluidFraction,
        .eclipseVisibleFraction = eclipseVisibleFraction,
    });

    const double instantaneousKelvin = std::max(
        minimumPhysicalTemperatureKelvin, dailyMeanKelvin + diurnal.diurnalOffsetKelvin + diurnal.eclipseOffsetKelvin);
    const double precipitationSolidFraction =
        inputs.atmosphereActive
            ? (1.0 - evaluateSmoothStep(precipitationSnowfallTransitionLowerKelvin,
                                        precipitationSnowfallTransitionUpperKelvin, instantaneousKelvin))
            : 0.0;
    const double surfaceFrostPotential =
        (inputs.atmosphereActive && fluidDepthMeters < 0.05)
            ? ((1.0 - evaluateSmoothStep(surfaceFrostLowerTemperatureKelvin, surfaceFrostUpperTemperatureKelvin,
                                         instantaneousKelvin)) *
               std::clamp(std::max(poreMoisture, moistureSupply), 0.0, 1.0) * moltenAttenuation)
            : 0.0;
    const double lapseRate = std::max(0.0, detail::sanitizeFiniteDouble(inputs.environmentalLapseRateKelvinPerMeter));
    const double deepSalineWeight =
        evaluateSmoothStep(0.0, shallowSurfaceFluidDepthScaleMeters, fluidDepthMeters) * regionalFluidFraction;
    const double fluidFreezingPointKelvin =
        freshwaterFreezingTemperatureKelvin +
        deepSalineWeight * (salineFluidFreezingTemperatureKelvin - freshwaterFreezingTemperatureKelvin);
    const double seasonalSurfaceFluidFreezeFraction =
        (fluidDepthMeters > 0.0 && moltenAttenuation > 0.05)
            ? ((1.0 - evaluateSmoothStep(fluidFreezingPointKelvin - surfaceFluidFreezeFullDeltaKelvin,
                                         fluidFreezingPointKelvin + surfaceFluidFreezeOnsetMarginKelvin,
                                         dailyMeanKelvin)) *
               moltenAttenuation)
            : 0.0;
    const bool hasSurfaceCryosphere = snowMassKilogramsPerSquareMeter > 1.0e-4 || surfaceIceFraction > 1.0e-4;
    const double surfaceCryosphereMeltPotential =
        hasSurfaceCryosphere ? evaluateSmoothStep(freshwaterFreezingTemperatureKelvin,
                                                  surfaceCryosphereMeltFullTemperatureKelvin, instantaneousKelvin)
                             : 0.0;

    return SurfaceThermalCycleState{
        .annualMeanSurfaceTemperatureKelvin = annualMeanKelvin,
        .seasonalTemperatureOffsetKelvin = seasonal.seasonalOffsetKelvin,
        .diurnalTemperatureOffsetKelvin = diurnal.diurnalOffsetKelvin,
        .eclipseTemperatureOffsetKelvin = diurnal.eclipseOffsetKelvin,
        .dailyMeanSurfaceTemperatureKelvin = dailyMeanKelvin,
        .instantaneousSurfaceTemperatureKelvin = instantaneousKelvin,
        .diurnalTemperatureRangeKelvin = diurnal.diurnalRangeKelvin,
        .fluidSeasonalTemperatureOffsetKelvin = seasonal.fluidSeasonalOffsetKelvin,
        .fluidDiurnalTemperatureOffsetKelvin = diurnal.fluidDiurnalOffsetKelvin,
        .seasonalPhaseLagSeconds = seasonal.seasonalPhaseLagSeconds,
        .seasonalPhaseLagDays = seasonal.seasonalPhaseLagSeconds / earthReferenceSolarDaySeconds,
        .diurnalPhaseLagSeconds = diurnal.diurnalPhaseLagSeconds,
        .diurnalPhaseLagHours = diurnal.diurnalPhaseLagSeconds / 3'600.0,
        .localSolarElevationRadians = solarElevationRadians,
        .localSolarHourAngleRadians = localSolarHourAngleRadians,
        .solarDeclinationRadians = declinationRadians,
        .substrateThermalInertiaJoulesPerSquareMeterKelvinRootSecond = effectiveSubstrateInertia,
        .effectiveSeasonalHeatCapacityJoulesPerSquareMeterKelvin = seasonal.effectiveSeasonalHeatCapacity,
        .terrestrialThermalExposureFraction = 1.0 - regionalFluidFraction,
        .cloudCoverFraction = cloudCover,
        .precipitationSolidFraction = precipitationSolidFraction,
        .surfaceFrostPotential = surfaceFrostPotential,
        .seasonalFreezingElevationShiftMeters = lapseRate > 1.0e-6 ? (seasonal.seasonalOffsetKelvin / lapseRate) : 0.0,
        .seasonalSurfaceFluidFreezeFraction = seasonalSurfaceFluidFreezeFraction,
        .surfaceCryosphereMeltPotential = surfaceCryosphereMeltPotential,
        .seasonalCryosphereMoistureSupply = moistureSupply,
    };
}

} // namespace derivean::engine::surfaceThermalCycle
