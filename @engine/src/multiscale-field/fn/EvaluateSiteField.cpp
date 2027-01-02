#include "multiscale-field/fn/EvaluateSiteField.hpp"

#include "multiscale-field/constant/MultiscaleFieldConstants.hpp"
#include "multiscale-field/fn/InternalMultiscaleFieldMath.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::multiscaleField {

SiteFieldSample evaluateSiteField(const PlanetaryTruthSample& planetaryTruthSample,
                                  const RegionalFieldSample& regionalFieldSample,
                                  const MesoFieldSample& mesoFieldSample, const core::Vector3Double& surfacePointMeters,
                                  std::uint64_t planetSeed) noexcept {
    const core::Vector3Double unitNormal =
        detail::resolveSurfaceUnitNormal(planetaryTruthSample.surfaceUnitNormal, surfacePointMeters);
    const double submergedAttenuation = detail::evaluateSubmergedAttenuation(planetaryTruthSample.waterDepthMeters);
    if (!(submergedAttenuation > 0.0)) {
        return SiteFieldSample{};
    }

    const detail::RotatedPotentialSample outcropOctave = detail::evaluateRotatedNonicPotential(
        surfacePointMeters, unitNormal, siteOutcropWavelengthMeters, planetSeed, siteOutcropOctaveSalt);
    const detail::RotatedPotentialSample detailOctave = detail::evaluateRotatedNonicPotential(
        surfacePointMeters, unitNormal, siteDetailWavelengthMeters, planetSeed, siteDetailOctaveSalt);
    const double siteScaleModulation =
        0.78 + 0.40 * detail::evaluateSmoothStep(-0.70, 0.70,
                                                 0.58 * outcropOctave.potentialValue +
                                                     0.42 * (regionalFieldSample.macroStructuralIntensity * 2.0 - 1.0));

    constexpr double siteLaplacianScale = 9.6;
    const double siteConvexity = 0.65 * (-outcropOctave.dimensionlessSurfaceLaplacian / siteLaplacianScale) +
                                 0.35 * (-detailOctave.dimensionlessSurfaceLaplacian / siteLaplacianScale);
    const double siteSlope = detail::evaluateSmoothStep(
        0.35, 2.15, 0.65 * outcropOctave.dimensionlessTangentSlope + 0.35 * detailOctave.dimensionlessTangentSlope);

    const double ridgeSpine = detail::sanitizeUnitScalar(mesoFieldSample.ridgeSpineFactor);
    const double midslope = detail::sanitizeUnitScalar(mesoFieldSample.midslopeGradientFactor);
    const double valleyFloor = detail::sanitizeUnitScalar(mesoFieldSample.valleyFloorWeight);
    const double plateauEscarpment = detail::sanitizeUnitScalar(mesoFieldSample.plateauEscarpmentWeight);
    const double drainageProximity = detail::sanitizeUnitScalar(mesoFieldSample.drainageChannelProximity);
    const double structuralIntensity = detail::sanitizeUnitScalar(regionalFieldSample.macroStructuralIntensity);

    const double localConvexKnoll = detail::evaluateSmoothStep(0.01, 0.32, siteConvexity);
    const double structuralExposureDriver = std::max({
        ridgeSpine,
        plateauEscarpment,
        0.65 * midslope * (0.40 + 0.60 * structuralIntensity),
        0.45 * structuralIntensity * localConvexKnoll,
    });
    const double outcropExposureWeight =
        std::clamp(structuralExposureDriver * (0.38 + 0.62 * std::max(localConvexKnoll, 0.70 * siteSlope)) *
                       (1.0 - 0.75 * valleyFloor) * siteScaleModulation * submergedAttenuation,
                   0.0, 1.0);

    const double rimSharpness =
        (1.0 - detail::evaluateSmoothStep(0.04, 0.34, std::abs(outcropOctave.potentialValue - 0.14))) *
        (0.45 + 0.55 * detail::evaluateSmoothStep(-0.08, 0.42, siteConvexity));
    const double escarpmentRimWeight =
        std::clamp(std::max(plateauEscarpment * (0.50 + 0.50 * rimSharpness),
                            0.65 * ridgeSpine * detail::evaluateSmoothStep(0.25, 0.85, siteSlope) * rimSharpness) *
                       submergedAttenuation,
                   0.0, 1.0);

    // Footslope talus/colluvial aprons concentrate at the lower transition from midslopes & escarpments into valleys.
    const double lowerTransitionZone = std::max(midslope, 0.85 * plateauEscarpment) *
                                       (0.35 + 0.65 * detail::evaluateSmoothStep(0.08, 0.62, valleyFloor));
    const double apronFanModulation =
        0.48 + 0.52 * detail::evaluateSmoothStep(-0.35, 0.45, detailOctave.potentialValue - 0.35 * siteConvexity);
    const double footslopeApronWeight = std::clamp(
        lowerTransitionZone * apronFanModulation * (1.0 - 0.70 * ridgeSpine) * submergedAttenuation, 0.0, 1.0);

    // Channel terrace benches flank active drainage corridors across gentle valley floors.
    const double channelMarginBand = detail::evaluateSmoothStep(0.18, 0.62, drainageProximity) *
                                     (1.0 - 0.55 * detail::evaluateSmoothStep(0.84, 0.99, drainageProximity));
    const double gentleTerraceFlat = 1.0 - detail::evaluateSmoothStep(0.45, 0.90, siteSlope);
    const double benchStepModulation =
        0.55 + 0.45 * detail::evaluateSmoothStep(-0.40, 0.40, outcropOctave.potentialValue);
    const double channelBenchWeight = std::clamp(
        std::max(channelMarginBand, 0.55 * valleyFloor * detail::evaluateSmoothStep(0.12, 0.55, drainageProximity)) *
            gentleTerraceFlat * benchStepModulation * submergedAttenuation,
        0.0, 1.0);

    // Coastal headland / promontory exposure strictly gated to the shoreline elevation and shallow water band.
    const double elevationAboveSeaLevelMeters =
        detail::sanitizeFiniteScalar(planetaryTruthSample.elevationAboveSeaLevelMeters, 0.0);
    const double waterDepthMeters = detail::sanitizeNonNegativeScalar(planetaryTruthSample.waterDepthMeters);
    const double shorelineElevationGate = detail::evaluateSmoothStep(-80.0, -5.0, elevationAboveSeaLevelMeters) *
                                          (1.0 - detail::evaluateSmoothStep(60.0, 210.0, elevationAboveSeaLevelMeters));
    const double shallowWaterGate = 1.0 - detail::evaluateSmoothStep(12.0, 65.0, waterDepthMeters);
    const double shorelineGate = shorelineElevationGate * shallowWaterGate;

    double coastalPromontoryWeight = 0.0;
    if (shorelineGate > 1.0e-5) {
        const detail::RotatedPotentialSample coastalOctave = detail::evaluateRotatedNonicPotential(
            surfacePointMeters, unitNormal, siteCoastalWavelengthMeters, planetSeed, siteCoastalOctaveSalt);
        const double headlandShape = detail::evaluateSmoothStep(
            -0.10, 0.52, 0.65 * coastalOctave.potentialValue + 0.35 * outcropOctave.potentialValue);
        coastalPromontoryWeight = std::clamp(shorelineGate * headlandShape, 0.0, 1.0);
    }

    return SiteFieldSample{
        .outcropExposureWeight = outcropExposureWeight,
        .escarpmentRimWeight = escarpmentRimWeight,
        .footslopeApronWeight = footslopeApronWeight,
        .channelBenchWeight = channelBenchWeight,
        .coastalPromontoryWeight = coastalPromontoryWeight,
    };
}

} // namespace derivean::engine::multiscaleField
