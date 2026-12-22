#include "seismic-mechanics/fn/GenerateSeismicEvents.hpp"

#include "seismic-mechanics/constant/SeismicMechanicsConstants.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::seismicMechanics {
namespace {

[[nodiscard]] glm::dvec3 buildPerpendicularStrikeAxis(const glm::dvec3& normalUnit, double azimuthRadians) noexcept {
    const glm::dvec3 reference = std::abs(normalUnit.y) < 0.9 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{1.0, 0.0, 0.0};
    const glm::dvec3 tangentFirst = glm::normalize(glm::cross(reference, normalUnit));
    const glm::dvec3 tangentSecond = glm::cross(normalUnit, tangentFirst);
    return glm::normalize(tangentFirst * std::cos(azimuthRadians) + tangentSecond * std::sin(azimuthRadians));
}

} // namespace

double computeKanamoriMomentMagnitude(double seismicMomentNewtonMeters) noexcept {
    if (!(seismicMomentNewtonMeters > 1.0)) {
        return 0.0;
    }
    return kanamoriMagnitudeScaleFactor * (std::log10(seismicMomentNewtonMeters) - kanamoriMomentLogOffset);
}

double computeSeismicMomentFromMagnitude(double momentMagnitude) noexcept {
    return std::pow(10.0, kanamoriInverseMagnitudeScaleFactor * momentMagnitude + kanamoriMomentLogOffset);
}

double computeKostrovCellMomentRateNewtonMetersPerSecond(double shearModulusPascals, double cellAreaSquareMeters,
                                                         double seismogenicThicknessMeters,
                                                         double strainRateInvariantPerSecond,
                                                         double plasticDamage) noexcept {
    const double brittleCouplingFraction = 0.25 + 0.75 * std::clamp(plasticDamage, 0.0, 1.0);
    const double cellVolumeCubicMeters =
        std::max(cellAreaSquareMeters, 0.0) * std::max(seismogenicThicknessMeters, 0.0);
    return 2.0 * std::max(shearModulusPascals, 0.0) * cellVolumeCubicMeters *
           std::max(strainRateInvariantPerSecond, 0.0) * brittleCouplingFraction;
}

double computeTruncatedGutenbergRichterMeanMomentNewtonMeters(double minimumMomentMagnitude,
                                                              double minimumUniformTailProbability,
                                                              double gutenbergRichterSlopeValue) noexcept {
    const double safeSlopeValue = std::max(gutenbergRichterSlopeValue, 0.1);
    const double inverseBeta = kanamoriInverseMagnitudeScaleFactor / safeSlopeValue;
    const double safeTailProbability = std::clamp(minimumUniformTailProbability, 1.0e-12, 0.5);
    const double normalization = std::max(1.0 - safeTailProbability, 1.0e-12);
    const double minimumEventMoment = computeSeismicMomentFromMagnitude(minimumMomentMagnitude);
    double integralContribution = 0.0;
    if (std::abs(inverseBeta - 1.0) < 1.0e-9) {
        integralContribution = -std::log(safeTailProbability);
    } else {
        const double exponent = 1.0 - inverseBeta;
        integralContribution = (1.0 - std::pow(safeTailProbability, exponent)) / exponent;
    }
    return minimumEventMoment * (integralContribution / normalization);
}

SeismicWaveEvent buildSeismicWaveFromImpactSource(const ImpactSeismicSourceDescriptor& impactSource,
                                                  const LocalCrustalElasticProperties& elasticProperties,
                                                  double planetRadiusMeters,
                                                  double surfaceGravityMetersPerSecondSquared) noexcept {
    const glm::dvec3 epicenterUnit = glm::normalize(glm::dvec3{impactSource.impactDirectionUnit.coordinateX,
                                                               impactSource.impactDirectionUnit.coordinateY,
                                                               impactSource.impactDirectionUnit.coordinateZ});
    const double effectiveSurfaceKineticEnergyJoules =
        impactSource.airburstOccurred
            ? 0.0
            : (impactSource.atmosphericEntryEvaluated ? std::max(impactSource.surfaceDeliveredKineticEnergyJoules, 0.0)
                                                      : (impactSource.surfaceDeliveredKineticEnergyJoules > 0.0
                                                             ? impactSource.surfaceDeliveredKineticEnergyJoules
                                                             : std::max(impactSource.kineticEnergyJoules, 0.0)));
    const double radiatedEnergyJoules =
        impactSource.atmosphericEntryEvaluated
            ? std::max(impactSource.predictedSeismicRadiatedEnergyJoules, 0.0)
            : (impactSource.predictedSeismicRadiatedEnergyJoules > 0.0
                   ? impactSource.predictedSeismicRadiatedEnergyJoules
                   : (bolideSeismicEfficiencyFactor * std::max(effectiveSurfaceKineticEnergyJoules, 1.0)));
    const double seismicMomentNewtonMeters = seismicEnergyToMomentRatio * radiatedEnergyJoules;
    const double momentMagnitude = computeKanamoriMomentMagnitude(seismicMomentNewtonMeters);
    const double rimDiameterMeters = std::max(2.0 * impactSource.craterRimRadiusMeters, 6.0);
    const double sourceDurationSeconds = std::clamp(
        0.45 * std::sqrt(rimDiameterMeters / std::max(surfaceGravityMetersPerSecondSquared, 1.0)), 0.35, 2.5);
    const double dominantFrequencyHertz = std::clamp(2.6 / sourceDurationSeconds, 1.2, 6.5);
    const double hypocenterDepthMeters = std::max(3.0, 0.5 * impactSource.craterExcavationDepthMeters);

    return SeismicWaveEvent{
        .eventIdentifier = impactSource.eventIdentifier ^ 0xB011DE5E15A1CULL,
        .sourceKind = SeismicEventSourceKind::BolideImpact,
        .originTimestamp = impactSource.impactTimestamp,
        .epicenterDirectionUnit = epicenterUnit,
        .strikeAxisUnit = buildPerpendicularStrikeAxis(epicenterUnit, impactSource.impactAzimuthRadians),
        .planetRadiusMeters = std::max(planetRadiusMeters, 10'000.0),
        .hypocenterDepthMeters = hypocenterDepthMeters,
        .seismicMomentNewtonMeters = seismicMomentNewtonMeters,
        .momentMagnitude = momentMagnitude,
        .radiatedSeismicEnergyJoules = radiatedEnergyJoules,
        .primaryWaveSpeedMetersPerSecond = elasticProperties.primaryWaveSpeedMetersPerSecond,
        .shearWaveSpeedMetersPerSecond = elasticProperties.shearWaveSpeedMetersPerSecond,
        .rayleighWaveSpeedMetersPerSecond = elasticProperties.rayleighWaveSpeedMetersPerSecond,
        .crustDensityKilogramsPerCubicMeter = elasticProperties.densityKilogramsPerCubicMeter,
        .dominantFrequencyHertz = dominantFrequencyHertz,
        .sourceDurationSeconds = sourceDurationSeconds,
        .qualityFactorPrimary = defaultPrimaryWaveQualityFactor,
        .qualityFactorShear = defaultShearWaveQualityFactor,
        .qualityFactorRayleigh = defaultRayleighWaveQualityFactor,
        .coseismicVerticalOffsetMeters = 0.0,
        .faultLengthMeters = rimDiameterMeters,
        .faultWidthMeters = rimDiameterMeters,
        .maximumPropagationLifetimeSeconds = std::clamp(12.0 + 4.0 * std::max(momentMagnitude, 1.0), 12.0, 40.0),
    };
}

SeismicWaveEvent buildTectonicSeismicWaveEvent(std::uint64_t eventIdentifier,
                                               const liveSurfaceTime::ExactLiveSurfaceTimestamp& originTimestamp,
                                               const glm::dvec3& epicenterDirectionUnit,
                                               const glm::dvec3& strikeAxisUnit, double momentMagnitude,
                                               double hypocenterDepthMeters,
                                               const LocalCrustalElasticProperties& elasticProperties,
                                               double planetRadiusMeters) noexcept {
    const glm::dvec3 normalUnit = glm::normalize(epicenterDirectionUnit);
    const glm::dvec3 projectedStrike = strikeAxisUnit - glm::dot(strikeAxisUnit, normalUnit) * normalUnit;
    const glm::dvec3 safeStrike = glm::length(projectedStrike) > 1.0e-6 ? glm::normalize(projectedStrike)
                                                                        : buildPerpendicularStrikeAxis(normalUnit, 0.0);
    const double clampedMagnitude = std::clamp(momentMagnitude, 1.5, 8.8);
    const double seismicMomentNewtonMeters = computeSeismicMomentFromMagnitude(clampedMagnitude);
    const double radiatedEnergyJoules = seismicMomentNewtonMeters / seismicEnergyToMomentRatio;
    // Wells & Coppersmith (1994, BSSA 84, Table 2A, All slip types) empirical subsurface rupture length & width.
    const double faultLengthMeters =
        std::clamp(1000.0 * std::pow(10.0, -2.44 + 0.59 * clampedMagnitude), 30.0, 250'000.0);
    const double wellsCoppersmithWidthMeters = 1000.0 * std::pow(10.0, -1.01 + 0.32 * clampedMagnitude);
    const double faultWidthMeters =
        std::clamp(std::min(wellsCoppersmithWidthMeters, faultLengthMeters), 20.0, 25'000.0);
    const double averageSlipMeters =
        elasticProperties.shearModulusPascals > 1.0
            ? (seismicMomentNewtonMeters /
               std::max(elasticProperties.shearModulusPascals * faultLengthMeters * faultWidthMeters, 1.0))
            : 0.0;
    const double coseismicVerticalOffsetMeters = std::clamp(0.45 * averageSlipMeters, 0.0, 4.5);
    const double ruptureDurationSeconds = std::clamp(
        faultLengthMeters / std::max(0.78 * elasticProperties.shearWaveSpeedMetersPerSecond, 500.0), 0.5, 12.0);
    const double dominantFrequencyHertz = std::clamp(1.8 / std::sqrt(ruptureDurationSeconds), 0.55, 4.5);

    return SeismicWaveEvent{
        .eventIdentifier = eventIdentifier,
        .sourceKind = SeismicEventSourceKind::TectonicFaultRupture,
        .originTimestamp = originTimestamp,
        .epicenterDirectionUnit = normalUnit,
        .strikeAxisUnit = safeStrike,
        .planetRadiusMeters = std::max(planetRadiusMeters, 10'000.0),
        .hypocenterDepthMeters = std::clamp(hypocenterDepthMeters, 20.0, 35'000.0),
        .seismicMomentNewtonMeters = seismicMomentNewtonMeters,
        .momentMagnitude = clampedMagnitude,
        .radiatedSeismicEnergyJoules = radiatedEnergyJoules,
        .primaryWaveSpeedMetersPerSecond = elasticProperties.primaryWaveSpeedMetersPerSecond,
        .shearWaveSpeedMetersPerSecond = elasticProperties.shearWaveSpeedMetersPerSecond,
        .rayleighWaveSpeedMetersPerSecond = elasticProperties.rayleighWaveSpeedMetersPerSecond,
        .crustDensityKilogramsPerCubicMeter = elasticProperties.densityKilogramsPerCubicMeter,
        .dominantFrequencyHertz = dominantFrequencyHertz,
        .sourceDurationSeconds = ruptureDurationSeconds,
        .qualityFactorPrimary = defaultPrimaryWaveQualityFactor,
        .qualityFactorShear = defaultShearWaveQualityFactor,
        .qualityFactorRayleigh = defaultRayleighWaveQualityFactor,
        .coseismicVerticalOffsetMeters = coseismicVerticalOffsetMeters,
        .faultLengthMeters = faultLengthMeters,
        .faultWidthMeters = faultWidthMeters,
        .maximumPropagationLifetimeSeconds = std::clamp(14.0 + 4.5 * clampedMagnitude, 15.0, 55.0),
    };
}

} // namespace derivean::engine::seismicMechanics
