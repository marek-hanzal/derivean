#include "surface-bolides/fn/InternalBolideForecastHelpers.hpp"

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/EvaluateAftermathHarmonics.hpp"
#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "crustal-impacts/fn/GenerateBolideImpactStream.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "surface-bolides/fn/ClassifyBolideMeteorite.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::engine::surfaceBolides::detail {

UpcomingBolideForecast buildForecastFromEvent(const BolideForecastQuery& query,
                                              const ExactBolideTimestamp& impactTimestamp,
                                              const simulation::crustalImpacts::PhysicalBolideImpactEvent& event,
                                              bool isMacroStreamEvent) {
    using namespace simulation::crustalImpacts;

    LocalImpactTargetProperties target = query.sampleTargetAtDirection
                                             ? query.sampleTargetAtDirection(event.impactDirectionUnit)
                                             : query.defaultTargetProperties;
    if (!(target.planetRadiusMeters > 0.0)) {
        target.planetRadiusMeters = query.planetRadiusMeters;
    }
    if (!(target.surfaceGravityMetersPerSecondSquared > 0.0)) {
        target.surfaceGravityMetersPerSecondSquared = query.surfaceGravityMetersPerSecondSquared;
    }
    if (!(target.escapeVelocityMetersPerSecond > 0.0)) {
        target.escapeVelocityMetersPerSecond = query.escapeVelocityMetersPerSecond;
    }

    const BolideImpactSurfaceResponse response = computeBolideImpactResponse(event, target);
    const double craterDiameterMeters =
        (!response.airburstOccurred && response.hitSolidCrust) ? response.finalRimDiameterMeters : 0.0;
    ImpactCraterRecord predictedCrater{};
    if (!response.airburstOccurred && response.hitSolidCrust && craterDiameterMeters > 0.0) {
        const auto dimensions =
            computeVolumeConservingCraterDimensions(craterDiameterMeters, target.surfaceGravityMetersPerSecondSquared);
        predictedCrater = ImpactCraterRecord{
            .centerDirectionX = static_cast<float>(event.impactDirectionUnit.coordinateX),
            .centerDirectionY = static_cast<float>(event.impactDirectionUnit.coordinateY),
            .centerDirectionZ = static_cast<float>(event.impactDirectionUnit.coordinateZ),
            .rimRadiusMeters = static_cast<float>(dimensions.rimRadiusMeters),
            .excavationDepthMeters = static_cast<float>(dimensions.excavationDepthMeters),
            .rimHeightMeters = static_cast<float>(dimensions.rimHeightMeters),
            .centralUpliftHeightMeters = static_cast<float>(dimensions.centralUpliftHeightMeters),
            .burialFillMeters = 0.0F,
            .degradationFraction = 0.0F,
            .complexityBlend = static_cast<float>(dimensions.complexityBlend),
            .impactAngleRadians = static_cast<float>(event.impactAngleRadians),
            .impactAzimuthRadians = static_cast<float>(event.impactAzimuthRadians),
            .hostCellIndex = 0U,
            .morphologySeed = computeImmutableBirthMorphologySeed(event.impactDirectionUnit, dimensions.rimRadiusMeters,
                                                                  event.impactAngleRadians, event.impactAzimuthRadians),
        };
    }

    const double rimRadiusMeters = std::max(static_cast<double>(predictedCrater.rimRadiusMeters), 4.0);
    core::Vector3Double safeLookoutDirectionUnit{};
    double recommendedLookoutYawRadians = 0.0;
    double recommendedLookoutPitchRadians = 0.25;
    computeBolideSafeLookoutFraming(event.impactDirectionUnit, event.impactAngleRadians, event.impactAzimuthRadians,
                                    rimRadiusMeters, query.planetRadiusMeters, safeLookoutDirectionUnit,
                                    recommendedLookoutYawRadians, recommendedLookoutPitchRadians);

    const auto geographic = simulation::sphere::computeGeographicCoordinatesDegrees(event.impactDirectionUnit);
    const double peakShockFloorTemperatureKelvin =
        computePeakShockCraterFloorTemperatureKelvin(event, response, target);
    const double projectileIronMassFraction =
        (query.speciesCatalog.metallicIronSpeciesKey != 0U &&
         event.projectileSpeciesKey == query.speciesCatalog.metallicIronSpeciesKey)
            ? std::clamp(query.speciesCatalog.metallicSpeciesIronMassFraction, 0.0, 1.0)
            : std::clamp(query.speciesCatalog.silicateSpeciesIronMassFraction, 0.0, 1.0);
    const bool isMetallicIron = projectileIronMassFraction >= 0.5;
    const double transientVolume =
        std::max(transientBowlVolumeGeometricFactor * response.transientCraterDiameterMeters *
                     response.transientCraterDiameterMeters * response.transientCraterDiameterMeters,
                 1.0);
    const bool brakedSubHypervelocity = !response.airburstOccurred && response.surfaceImpactSpeedMetersPerSecond <
                                                                          minimumCrateringSurfaceSpeedMetersPerSecond;
    const double meltFraction =
        (response.airburstOccurred || brakedSubHypervelocity ||
         (response.hitSolidCrust && !(response.finalRimDiameterMeters > 0.0)))
            ? 0.0
            : (response.hitSolidCrust ? std::clamp(response.impactMeltVolumeCubicMeters / transientVolume, 0.0, 1.0)
                                      : 1.0);

    const std::uint64_t canonicalSeed = canonicalizeBombardmentSeed(query.planetSeed);
    const std::uint64_t eventIdentifier =
        computeBolideEventIdentifier(canonicalSeed, impactTimestamp, event, isMacroStreamEvent);
    const BolideMeteoriteClass meteoriteClass = classifyBolideMeteorite(eventIdentifier, isMetallicIron);

    return UpcomingBolideForecast{
        .eventIdentifier = eventIdentifier,
        .impactTimestamp = impactTimestamp,
        .impactTimeSeconds = impactTimestamp.approximateTotalSeconds(),
        .impactDirectionUnit = event.impactDirectionUnit,
        .latitudeDegrees = geographic.latitudeDegrees,
        .longitudeDegrees = geographic.longitudeDegrees,
        .projectileDiameterMeters = response.projectileDiameterMeters,
        .projectileMassKilograms = event.projectileMassKilograms,
        .projectileDensityKilogramsPerCubicMeter = event.projectileDensityKilogramsPerCubicMeter,
        .projectileSpeciesKey = event.projectileSpeciesKey,
        .isMetallicIron = isMetallicIron,
        .meteoriteClass = meteoriteClass,
        .isMacroStreamEvent = isMacroStreamEvent,
        .impactSpeedMetersPerSecond = event.impactSpeedMetersPerSecond,
        .surfaceImpactSpeedMetersPerSecond = response.surfaceImpactSpeedMetersPerSecond,
        .impactAngleRadians = event.impactAngleRadians,
        .impactAzimuthRadians = event.impactAzimuthRadians,
        .kineticEnergyJoules = event.kineticEnergyJoules,
        .surfaceDeliveredKineticEnergyJoules = response.surfaceDeliveredKineticEnergyJoules,
        .predictedSeismicRadiatedEnergyJoules = response.seismicRadiatedEnergyJoules,
        .predictedShockThermalEnergyJoules = response.shockThermalEnergyJoules,
        .predictedAccretedVolumeCubicMeters = response.accretedVolumeCubicMeters,
        .predictedCrater = predictedCrater,
        .predictedPeakShockFloorTemperatureKelvin = peakShockFloorTemperatureKelvin,
        .predictedImpactMeltVolumeCubicMeters = response.impactMeltVolumeCubicMeters,
        .predictedMeltFraction = meltFraction,
        .safeLookoutDirectionUnit = safeLookoutDirectionUnit,
        .recommendedLookoutYawRadians = recommendedLookoutYawRadians,
        .recommendedLookoutPitchRadians = recommendedLookoutPitchRadians,
        .hitsSolidCrust = response.hitSolidCrust,
        .atmosphericEntryEvaluated = true,
        .airburstOccurred = response.airburstOccurred,
        .airburstAltitudeMeters = response.airburstAltitudeMeters,
        .atmosphericScaleHeightMeters =
            (std::isfinite(target.atmosphericScaleHeightMeters) && target.atmosphericScaleHeightMeters > 0.0)
                ? std::clamp(target.atmosphericScaleHeightMeters, 100.0, 250'000.0)
                : 8'400.0,
    };
}

} // namespace derivean::engine::surfaceBolides::detail
