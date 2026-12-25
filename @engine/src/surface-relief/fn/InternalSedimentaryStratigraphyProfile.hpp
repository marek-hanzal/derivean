#pragma once

#include "surface-relief/fn/EvaluateFluvialCanyonAndTalusRelief.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::engine::surfaceExplorer::detail::fluvial {

// Lithology-derived sedimentary stratigraphy, drainage spacing, and structural confluence geometry
// (Seybold et al. 2017; Howard 1967; Stock & Montgomery 1999; docs/credits.md).
struct SedimentaryStratigraphyContext {
    double sedimentaryCoverThicknessMeters = 0.0;
    double lithifiedSedimentThicknessMeters = 0.0;
    double sedimentLithificationFraction = 0.0;
    double sandstoneShare = 0.0;
    double carbonateShare = 0.0;
    double shaleShare = 0.0;
    double sedimentaryStratigraphyWeight = 0.0;
    double trunkWavelengthMetersLocal = fluvialCanyon::trunkWavelengthMeters;
    double inverseTrunkWavelengthLocal = fluvialCanyon::inverseTrunkWavelength;
    double regionalDipAmplitudeMetersLocal = fluvialCanyon::regionalDipAmplitudeMeters;
    double confluenceCosine = fluvialCanyon::tributaryConfluenceCosine;
    double confluenceSine = fluvialCanyon::tributaryConfluenceSine;
};

struct StratigraphicBenchEvaluation {
    DualScalar elevationDeltaMeters{};
    DualScalar bedResistance{0.5, {0.0, 0.0}};
    double shaleTalusBoost = 0.0;
    double caprockExposureBoost = 0.0;
};

[[nodiscard]] inline SedimentaryStratigraphyContext buildSedimentaryStratigraphyContext(
    const SurfaceProcessPointSample& process, double regionalSlope, double brittleDamage, double aridClimate,
    double humidRatio) noexcept {
    using namespace fluvialCanyon;
    SedimentaryStratigraphyContext context{};
    const double coarseMeters = std::max(0.0, static_cast<double>(process.coarseSiliciclasticThicknessMeters));
    const double fineMeters = std::max(0.0, static_cast<double>(process.fineSiliciclasticThicknessMeters));
    const double carbonateMeters = std::max(0.0, static_cast<double>(process.carbonateThicknessMeters));
    const double coverMeters = coarseMeters + fineMeters + carbonateMeters;
    const double lithification = std::clamp<double>(process.sedimentLithificationFraction, 0.0, 1.0);
    context.sedimentaryCoverThicknessMeters = coverMeters;
    context.sedimentLithificationFraction = lithification;
    context.lithifiedSedimentThicknessMeters = coverMeters * lithification;
    if (coverMeters > 1.0e-3) {
        const double inverseCover = 1.0 / coverMeters;
        context.sandstoneShare = coarseMeters * inverseCover;
        context.shaleShare = fineMeters * inverseCover;
        context.carbonateShare = carbonateMeters * inverseCover;
    }
    const double coverWeight = smoothStep(25.0, 220.0, coverMeters);
    context.sedimentaryStratigraphyWeight = coverWeight * (0.25 + 0.75 * lithification);
    const double competentShare = std::clamp(context.sandstoneShare + context.carbonateShare, 0.0, 1.0);
    const double thickPlateau = smoothStep(80.0, 350.0, context.lithifiedSedimentThicknessMeters) * competentShare;
    const double weakShale = coverWeight * context.shaleShare * (1.0 - 0.50 * lithification);
    context.trunkWavelengthMetersLocal = std::clamp(
        trunkWavelengthMeters + (lithifiedPlateauTrunkWavelengthMeters - trunkWavelengthMeters) * thickPlateau -
            (trunkWavelengthMeters - weakShaleTrunkWavelengthMeters) * weakShale,
        weakShaleTrunkWavelengthMeters, lithifiedPlateauTrunkWavelengthMeters);
    context.inverseTrunkWavelengthLocal = 1.0 / context.trunkWavelengthMetersLocal;
    context.regionalDipAmplitudeMetersLocal =
        regionalDipAmplitudeMeters * (0.60 + 0.80 * brittleDamage + 10.0 * std::clamp(regionalSlope, 0.0, 0.06));
    // Climate-and-structure confluence angle: ~45 deg arid, ~72 deg humid (Seybold et al. 2017), ~82 deg trellis
    // (Howard 1967).
    const double climateDegrees = neutralTributaryConfluenceDegrees +
                                  (humidTributaryConfluenceDegrees - neutralTributaryConfluenceDegrees) * humidRatio -
                                  (neutralTributaryConfluenceDegrees - aridTributaryConfluenceDegrees) * aridClimate;
    const double trellisWeight = thickPlateau * (0.35 + 0.65 * smoothStep(0.10, 0.55, brittleDamage));
    const double confluenceRadians =
        std::clamp(climateDegrees + trellisWeight * (trellisTributaryConfluenceDegrees - climateDegrees),
                   aridTributaryConfluenceDegrees, trellisTributaryConfluenceDegrees) *
        (std::numbers::pi / 180.0);
    context.confluenceCosine = std::cos(confluenceRadians);
    context.confluenceSine = std::sin(confluenceRadians);
    return context;
}

[[nodiscard]] inline double hashStratigraphicLayerValue(std::int64_t layerIndex, std::uint64_t seed) noexcept {
    std::uint64_t mixed = (static_cast<std::uint64_t>(layerIndex) * 0x9E3779B97F4A7C15ULL) ^ seed;
    mixed = (mixed ^ (mixed >> 30U)) * 0xBF58476D1CE4E5B9ULL;
    mixed = (mixed ^ (mixed >> 27U)) * 0x94D049BB133111EBULL;
    mixed ^= mixed >> 31U;
    return static_cast<double>(mixed >> 11U) * (2.0 / 9007199254740992.0) - 1.0;
}

// Non-periodic globally C^2 1D quintic stratigraphic formation signal in [-1, 1] with exact analytical gradient.
[[nodiscard]] inline DualScalar evaluateQuinticStratigraphicLayerWave(DualScalar stratigraphicElevationMeters,
                                                                      double wavelengthMeters,
                                                                      std::uint64_t seed) noexcept {
    const double inverseWavelength = 1.0 / wavelengthMeters;
    const double scaled = stratigraphicElevationMeters.value * inverseWavelength;
    const double layerFloor = std::floor(scaled);
    const double localFraction = scaled - layerFloor;
    const auto baseLayer = static_cast<std::int64_t>(layerFloor);
    const double valueLower = hashStratigraphicLayerValue(baseLayer, seed);
    const double valueUpper = hashStratigraphicLayerValue(baseLayer + 1, seed);
    const double fade =
        localFraction * localFraction * localFraction * (localFraction * (localFraction * 6.0 - 15.0) + 10.0);
    const double fadeDerivative = 30.0 * localFraction * localFraction * (localFraction - 1.0) * (localFraction - 1.0);
    const double delta = valueUpper - valueLower;
    return {valueLower + fade * delta,
            (delta * fadeDerivative * inverseWavelength) * stratigraphicElevationMeters.gradientEastNorth};
}

// Asymmetric caprock-vs-shale shaping: sheer risers on resistant beds (x > 0), wide concave talus on shale (x < 0).
[[nodiscard]] inline DualScalar shapeDifferentialCaprockLayer(DualScalar layerWave) noexcept {
    const double value = layerWave.value;
    return {value + 0.18 * (value * value - (1.0 / 3.0)), (1.0 + 0.36 * value) * layerWave.gradientEastNorth};
}

// Grand Canyon / Colorado Plateau canyonlands depth cap (up to 820 m, capped by 0.72 * rawHead) with exact derivative.
[[nodiscard]] inline ScalarSlopePair evaluateCanyonlandsHeadCapDepth(
    double rawHeadMeters, double canyonDepthFactor, double aridClimate,
    const SedimentaryStratigraphyContext& stratigraphy) noexcept {
    using namespace fluvialCanyon;
    const double aridLithifiedGate =
        smoothStep(canyonlandsAridLowerGate, canyonlandsAridUpperGate, aridClimate) *
        smoothStep(canyonlandsLithifiedThicknessLowerMeters, canyonlandsLithifiedThicknessUpperMeters,
                   stratigraphy.lithifiedSedimentThicknessMeters);
    const ScalarSlopePair headRamp =
        aridLithifiedGate > 0.0
            ? smoothRampWithSlope(canyonlandsHeadLowerMeters, canyonlandsHeadUpperMeters, rawHeadMeters)
            : ScalarSlopePair{0.0, 0.0};
    const double weight = aridLithifiedGate * headRamp.value;
    const double weightSlope = aridLithifiedGate * headRamp.slope;
    const double depthScale =
        flatPlainIncisionDepthFraction + (1.0 - flatPlainIncisionDepthFraction) * canyonDepthFactor;
    const double ceilingSpan = canyonlandsMaximumTrunkIncisionDepthMeters - maximumTrunkIncisionDepthMeters;
    const DualScalar ceiling{(maximumTrunkIncisionDepthMeters + ceilingSpan * weight) * depthScale,
                             {(ceilingSpan * weightSlope) * depthScale, 0.0}};
    const double ratioSpan = canyonlandsMaximumHeadIncisionRatio - maximumHeadIncisionRatio;
    const double headRatio = maximumHeadIncisionRatio + ratioSpan * weight;
    const DualScalar capped = smoothCapPowerFour(
        {headRatio * rawHeadMeters, {headRatio + (ratioSpan * weightSlope) * rawHeadMeters, 0.0}}, ceiling);
    return {capped.value, capped.gradientEastNorth.x};
}

// Classic crystalline joint-bench baseline preserved for zero-sediment basement and Nyquist benchSnowAA compatibility.
[[nodiscard]] inline DualScalar evaluateStratigraphicCaprockBenchDelta(DualScalar combinedBench, DualScalar incised,
                                                                       DualScalar dipNoise, double baseLevel,
                                                                       bool hasNearbyWaterBaseLevel) noexcept {
    if (!(combinedBench.value > 0.0)) {
        return {};
    }
    const DualScalar fade = hasNearbyWaterBaseLevel
                                ? smoothStep(fluvialCanyon::benchBaseLevelLowerMeters,
                                             fluvialCanyon::benchBaseLevelUpperMeters, incised + (-baseLevel))
                                : DualScalar{1.0, {0.0, 0.0}};
    const DualScalar phase =
        fluvialCanyon::benchPhaseRadiansPerMeter * (incised + fluvialCanyon::regionalDipAmplitudeMeters * dipNoise);
    const double sine = std::sin(phase.value), cosine = std::cos(phase.value);
    const double sineSquared = sine * sine, cosineSquared = cosine * cosine;
    const double major = fluvialCanyon::majorBenchAmplitudeMeters, minor = fluvialCanyon::minorBenchAmplitudeMeters;
    return combinedBench * fade *
           DualScalar{major * (sine + fluvialCanyon::majorHarmonicWeight * 2.0 * sine * cosine) +
                          minor * (sine * (3.0 - 4.0 * sineSquared)),
                      (major * (cosine + fluvialCanyon::majorHarmonicWeight * 2.0 * (cosineSquared - sineSquared)) +
                       minor * (3.0 * cosine * (4.0 * cosineSquared - 3.0))) *
                          phase.gradientEastNorth};
}

// Non-uniform 3-scale (180 m, 62 m, 17 m) differential stratigraphy profile synchronized 1:1 with optical R(z_strat).
[[nodiscard]] inline StratigraphicBenchEvaluation evaluateDifferentialStratigraphyBench(
    DualScalar combinedBench, DualScalar incised, DualScalar dipNoise, double baseLevel, bool hasNearbyWaterBaseLevel,
    const SedimentaryStratigraphyContext& stratigraphy, std::uint64_t seed) noexcept {
    StratigraphicBenchEvaluation result{};
    const double sedimentaryWeight = stratigraphy.sedimentaryStratigraphyWeight;
    if (!(sedimentaryWeight > 1.0e-5)) {
        result.elevationDeltaMeters = evaluateStratigraphicCaprockBenchDelta(combinedBench, incised, dipNoise,
                                                                             baseLevel, hasNearbyWaterBaseLevel);
        return result;
    }

    const DualScalar stratigraphicElevation = incised + stratigraphy.regionalDipAmplitudeMetersLocal * dipNoise;
    const DualScalar supergroupWave = evaluateQuinticStratigraphicLayerWave(
        stratigraphicElevation, fluvialCanyon::supergroupStratigraphyWavelengthMeters,
        seed ^ fluvialCanyon::stratigraphySupergroupSeedSalt);
    const DualScalar majorFormationWave = evaluateQuinticStratigraphicLayerWave(
        stratigraphicElevation, fluvialCanyon::majorFormationStratigraphyWavelengthMeters,
        seed ^ fluvialCanyon::stratigraphyMajorSeedSalt);
    const DualScalar minorLedgeWave = evaluateQuinticStratigraphicLayerWave(
        stratigraphicElevation, fluvialCanyon::minorLedgeStratigraphyWavelengthMeters,
        seed ^ fluvialCanyon::stratigraphyMinorSeedSalt);
    const double compositionBias =
        0.22 * (stratigraphy.sandstoneShare + 0.90 * stratigraphy.carbonateShare - stratigraphy.shaleShare);
    const DualScalar rawResistance =
        (0.42 * supergroupWave + 0.34 * majorFormationWave + 0.16 * minorLedgeWave) + (0.50 + compositionBias);
    const DualScalar bedResistance = smoothStep(0.15, 0.85, rawResistance);
    result.bedResistance = sedimentaryWeight * bedResistance + 0.5 * (1.0 - sedimentaryWeight);
    if (!(combinedBench.value > 0.0)) {
        return result;
    }

    const DualScalar fade = hasNearbyWaterBaseLevel
                                ? smoothStep(fluvialCanyon::benchBaseLevelLowerMeters,
                                             fluvialCanyon::benchBaseLevelUpperMeters, incised + (-baseLevel))
                                : DualScalar{1.0, {0.0, 0.0}};
    const DualScalar sedimentaryDelta =
        combinedBench * fade *
        (fluvialCanyon::supergroupBenchAmplitudeMeters * shapeDifferentialCaprockLayer(supergroupWave) +
         fluvialCanyon::majorFormationBenchAmplitudeMeters * shapeDifferentialCaprockLayer(majorFormationWave) +
         fluvialCanyon::minorLedgeBenchAmplitudeMeters * minorLedgeWave);
    const DualScalar crystallineDelta = sedimentaryWeight < 1.0
                                            ? evaluateStratigraphicCaprockBenchDelta(combinedBench, incised, dipNoise,
                                                                                     baseLevel, hasNearbyWaterBaseLevel)
                                            : DualScalar{};
    result.elevationDeltaMeters = (1.0 - sedimentaryWeight) * crystallineDelta + sedimentaryWeight * sedimentaryDelta;
    const double benchActive = combinedBench.value * fade.value * sedimentaryWeight;
    result.shaleTalusBoost = benchActive * (1.0 - smoothStep(0.15, 0.38, bedResistance.value));
    result.caprockExposureBoost = benchActive * smoothStep(0.62, 0.85, bedResistance.value);
    return result;
}

} // namespace derivean::engine::surfaceExplorer::detail::fluvial
