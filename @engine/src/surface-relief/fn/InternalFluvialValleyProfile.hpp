#pragma once

#include "surface-relief/fn/EvaluateFluvialCanyonAndTalusRelief.hpp"
#include "surface-relief/fn/InternalSedimentaryStratigraphyProfile.hpp"

#include <cmath>
#include <cstdint>

namespace derivean::engine::surfaceExplorer::detail::fluvial {

// Symmetric two-tap along-flow smoothing filter for trunk channels: breaks closed isotropic loops into elongated
// meandering river corridors while collapsing C^2-smoothly to single-tap noise at divides and poles.
[[nodiscard]] inline DualScalar evaluateAlongFlowFilteredTrunkNoise(
    const WarpedSpatialPoint& warpedPoint, const WarpedSpatialPoint& flowTangent, double flowWeight,
    glm::dvec2 flowWeightGradient, std::uint64_t seed,
    double trunkWavelengthMetersLocal = fluvialCanyon::trunkWavelengthMeters,
    double inverseTrunkWavelengthLocal = fluvialCanyon::inverseTrunkWavelength) noexcept {
    const std::uint64_t trunkSeed = seed ^ fluvialCanyon::trunkSeedSalt;
    if (!(flowWeight > 0.0)) {
        return sampleQuinticNoise(warpedPoint, inverseTrunkWavelengthLocal, trunkSeed);
    }
    const double baseOffset = fluvialCanyon::trunkAlongFlowFilterRatio * trunkWavelengthMetersLocal;
    const double offsetScale = baseOffset * flowWeight;
    const glm::dvec2 offsetGradient = baseOffset * flowWeightGradient;
    const DualScalar positive = sampleQuinticNoise(
        offsetByTangent(warpedPoint, flowTangent, offsetScale, offsetGradient), inverseTrunkWavelengthLocal, trunkSeed);
    const DualScalar negative =
        sampleQuinticNoise(offsetByTangent(warpedPoint, flowTangent, -offsetScale, -offsetGradient),
                           inverseTrunkWavelengthLocal, trunkSeed);
    const DualScalar gain{0.5 + fluvialCanyon::trunkFilterVarianceGainDelta * flowWeight,
                          fluvialCanyon::trunkFilterVarianceGainDelta * flowWeightGradient};
    return gain * (positive + negative);
}

// Branchless 1D cross-section profile p(u) in [0, 1]: wide flat-floored humid floodplains (u < 0.42), focused narrow
// terraced arid plateau canyons (effective half-width 0.08 with dead-flat intact mesa rims), and strengthened
// parabolic glacial U-troughs (Harbor 1992; Whipple & Tucker 1999; docs/credits.md).
[[nodiscard]] inline DualScalar evaluateValleyProfile(DualScalar distance, DualScalar aridRatio, double humidRatio,
                                                      double glacialRatio,
                                                      double vegetatedShoulderRounding = 0.0) noexcept {
    if (distance.value >= (glacialRatio > 0.0 ? fluvialCanyon::glacialWidthExpansionFactor
                                              : fluvialCanyon::humidFloodplainBankUpperDistance)) {
        return {1.0, {0.0, 0.0}};
    }
    const double aridDistance = fluvialCanyon::aridCanyonWidthCompressionFactor * distance.value;
    // Distinct ~33 deg concave lower talus apron transitioning sharply into sheer upper caprock rim walls.
    const auto aridApron = smoothRampWithSlope(0.04, 0.42, aridDistance);
    const auto aridCliff = smoothRampWithSlope(0.44, 0.80, aridDistance);
    const double aridValue = 0.36 * aridApron.value * (0.42 + 0.58 * aridApron.value) + 0.64 * aridCliff.value;
    const double aridSlope = fluvialCanyon::aridCanyonWidthCompressionFactor *
                             (0.36 * (0.42 + 1.16 * aridApron.value) * aridApron.slope + 0.64 * aridCliff.slope);

    const auto humidBank = smoothRampWithSlope(fluvialCanyon::humidFloodplainFloorDistance,
                                               fluvialCanyon::humidFloodplainBankUpperDistance, distance.value);
    const auto neutralBank = smoothRampWithSlope(0.20, 0.90, distance.value);
    double mildValue = humidRatio * humidBank.value + (1.0 - humidRatio) * neutralBank.value;
    double mildSlope = humidRatio * humidBank.slope + (1.0 - humidRatio) * neutralBank.slope;
    if (vegetatedShoulderRounding > 0.0) {
        const double blend = 0.45 * vegetatedShoulderRounding;
        const double roundedValue = 1.0 - (1.0 - mildValue) * (1.0 - mildValue);
        const double roundedSlope = 2.0 * (1.0 - mildValue) * mildSlope;
        mildValue = (1.0 - blend) * mildValue + blend * roundedValue;
        mildSlope = (1.0 - blend) * mildSlope + blend * roundedSlope;
    }

    const double fluvialValue = aridRatio.value * aridValue + (1.0 - aridRatio.value) * mildValue;
    const glm::dvec2 fluvialGradient =
        (aridRatio.value * aridSlope + (1.0 - aridRatio.value) * mildSlope) * distance.gradientEastNorth +
        (aridValue - mildValue) * aridRatio.gradientEastNorth;
    if (!(glacialRatio > 0.0)) {
        return {fluvialValue, fluvialGradient};
    }
    const double scaled = distance.value * fluvialCanyon::inverseGlacialWidthExpansion;
    const double squared = scaled * scaled;
    // Broad flat U-trough floor transitioning steeply into glaciated walls (C^2 at s=0 and s=1).
    const double glacialValue = 0.18 * squared * (2.0 - squared) + 0.82 * squared * squared * (3.0 - 2.0 * squared);
    const double glacialSlope =
        (0.72 + 9.84 * squared) * (1.0 - squared) * scaled * fluvialCanyon::inverseGlacialWidthExpansion;
    return {(1.0 - glacialRatio) * fluvialValue + glacialRatio * glacialValue,
            (1.0 - glacialRatio) * fluvialGradient + (glacialRatio * glacialSlope) * distance.gradientEastNorth};
}

struct FluvialFlowMeanderFrame {
    WarpedSpatialPoint warpedPoint{};
    WarpedSpatialPoint flowTangent{};
    WarpedSpatialPoint crossTangent{};
    double flowWeight = 0.0;
    glm::dvec2 flowWeightGradient{0.0, 0.0};
};

// Pole-free 3D meander warp stretched smoothly along downhill flow (vanishing smoothly across divides and poles).
[[nodiscard]] inline FluvialFlowMeanderFrame buildFluvialFlowMeanderFrame(
    const SphericalTangentFrame& frame, const WarpedSpatialPoint& worldPoint, const QuinticLatticeBasis& warpBasis,
    DualScalar dipNoise, glm::dvec2 rawFlow,
    double trunkWavelengthMetersLocal = fluvialCanyon::trunkWavelengthMeters) noexcept {
    const DualScalar warpSecond = evaluateQuinticChannel(warpBasis, 4U, worldPoint);
    const DualScalar warpThird = 0.7071067811865475 * (dipNoise - warpSecond);
    const double flowSquared =
        (std::isfinite(rawFlow.x) && std::isfinite(rawFlow.y)) ? glm::dot(rawFlow, rawFlow) : 0.0;
    const double flowLength = std::sqrt(flowSquared);
    const double baseFlowWeight = smoothStep(0.025, 0.22, flowLength);
    const double flowWeight = baseFlowWeight * frame.polarDirectionGate;
    const glm::dvec2 flowWeightGradient{0.0, baseFlowWeight * frame.polarDirectionGateNorthSlope};
    const glm::dvec2 flowUnit = flowLength > 0.0 ? (rawFlow / flowLength) : glm::dvec2{0.0, 0.0};
    const WarpedSpatialPoint flowTangent = frame.tangentVector(flowUnit.x, flowUnit.y);
    const WarpedSpatialPoint crossTangent = frame.tangentVector(-flowUnit.y, flowUnit.x);
    const glm::dvec2 dipGradient = dipNoise.gradientEastNorth;
    const glm::dvec2 secondGradient = warpSecond.gradientEastNorth;
    const glm::dvec2 thirdGradient = warpThird.gradientEastNorth;
    const double warpScale = fluvialCanyon::domainWarpAmplitudeMeters;
    const double elongationMeters = fluvialCanyon::trunkFlowElongationRatio * trunkWavelengthMetersLocal;
    const double stretch = elongationMeters * flowWeight;
    const WarpedSpatialPoint warpedPoint = offsetByTangent(
        {worldPoint.value + warpScale * glm::dvec3{dipNoise.value, warpSecond.value, warpThird.value},
         worldPoint.eastDerivative + warpScale * glm::dvec3{dipGradient.x, secondGradient.x, thirdGradient.x},
         worldPoint.northDerivative + warpScale * glm::dvec3{dipGradient.y, secondGradient.y, thirdGradient.y}},
        flowTangent, warpSecond.value * stretch,
        secondGradient * stretch + (warpSecond.value * elongationMeters) * flowWeightGradient);
    return {warpedPoint, flowTangent, crossTangent, flowWeight, flowWeightGradient};
}

// Tier 2 climate/structure-rotated dendritic & trellis tributaries with glacial hanging-valley attenuation (0.55x).
[[nodiscard]] inline DualScalar evaluateTributaryValleyCoupling(
    const FluvialFlowMeanderFrame& meander, DualScalar trunkPotential, DualScalar trunkDistance,
    DualScalar trunkProfile, DualScalar aridRatio, double humidRatio, double glacialRatio, double tributaryRegimeGate,
    double confluenceCosine, double confluenceSine, std::uint64_t seed, DualScalar& sideDistanceOut,
    double vegetatedShoulderRounding = 0.0) noexcept {
    sideDistanceOut = {10.0, {0.0, 0.0}};
    if (!(trunkProfile.value > 0.0) || !(tributaryRegimeGate > 0.0) ||
        !(trunkDistance.value < fluvialCanyon::tributaryProximityFarDistance)) {
        return trunkProfile;
    }
    const double signSquared =
        trunkPotential.value * trunkPotential.value + fluvialCanyon::tributarySignSmoothingSquared;
    const double inverseRoot = 1.0 / std::sqrt(signSquared);
    const double sideSign = trunkPotential.value * inverseRoot;
    const double sideScale = fluvialCanyon::tributaryFlowElongationMeters * meander.flowWeight;
    const double sineScale = sideScale * confluenceSine;
    const WarpedSpatialPoint sidePoint = offsetByTangent(
        offsetByTangent(meander.warpedPoint, meander.flowTangent, sideScale * confluenceCosine,
                        (fluvialCanyon::tributaryFlowElongationMeters * confluenceCosine) * meander.flowWeightGradient),
        meander.crossTangent, sineScale * sideSign,
        (sineScale * fluvialCanyon::tributarySignSmoothingSquared * inverseRoot / signSquared) *
                trunkPotential.gradientEastNorth +
            (fluvialCanyon::tributaryFlowElongationMeters * confluenceSine * sideSign) * meander.flowWeightGradient);
    const DualScalar sideNoise = sampleQuinticNoise(sidePoint, fluvialCanyon::inverseTributaryWavelength,
                                                    seed ^ fluvialCanyon::tributarySeedSalt);
    sideDistanceOut =
        evaluateCrease(sideNoise, fluvialCanyon::tributaryCreaseFloor, fluvialCanyon::inverseTributaryHalfWidth);
    const DualScalar sideProfile =
        evaluateValleyProfile(sideDistanceOut, aridRatio, humidRatio, glacialRatio, vegetatedShoulderRounding);
    if (!(sideProfile.value < 1.0)) {
        return trunkProfile;
    }
    const DualScalar proximity = 1.0 - smoothStep(fluvialCanyon::tributaryProximityNearDistance,
                                                  fluvialCanyon::tributaryProximityFarDistance, trunkDistance);
    const double hangingValleyScale = 1.0 - (1.0 - fluvialCanyon::glacialHangingValleyTributaryRatio) * glacialRatio;
    return trunkProfile * (1.0 - (0.58 * hangingValleyScale * tributaryRegimeGate) * proximity * (1.0 - sideProfile));
}

struct StreamPowerActivitySample {
    double rawPower = 0.0;
    double powerSlope = 0.0;
    ScalarSlopePair activity{};
};

// Whipple & Tucker (1999) stream power E = K * Q^0.45 * S^0.85 via exact 1D head chain rule.
[[nodiscard]] inline StreamPowerActivitySample evaluateStreamPowerAndActivity(double headMeters, double regionalSlope,
                                                                              double streamPowerPrefactor) noexcept {
    const double slopeSquared = std::max(
        regionalSlope * regionalSlope + headMeters * headMeters * fluvialCanyon::inverseRegionalReachSquared, 1.0e-24);
    const double rawPower =
        streamPowerPrefactor * std::exp(0.5 * fluvialCanyon::streamPowerSlopeExponent *
                                        std::log(slopeSquared / fluvialCanyon::referenceSlopeGradientSquared));
    const double powerSlope = fluvialCanyon::streamPowerSlopeExponent * rawPower * headMeters *
                              fluvialCanyon::inverseRegionalReachSquared / slopeSquared;
    const auto powerGate = smoothRampWithSlope(0.0, 1.0, rawPower);
    const auto headGate = smoothRampWithSlope(fluvialCanyon::minimumHeadAboveBaseLevelMeters,
                                              fluvialCanyon::headActivationUpperMeters, headMeters);
    return {rawPower, powerSlope, multiplyPairs(headGate, {powerGate.value, powerGate.slope * powerSlope})};
}

struct AlluvialAggradationResult {
    DualScalar valleyFloorFlattening{};
    double appliedAggradationWeight = 0.0;
    DualScalar aggradationDelta{};
};

// Exact product-rule alluvial aggradation on humid flat valley floors applied BEFORE base-level head clamping and
// incision; restricts damping to positive local tectonic relief via C1 f(T) = T^2 / (T + R) (exact 0 for T <= 0).
[[nodiscard]] inline AlluvialAggradationResult evaluateAlluvialValleyFloorAggradation(
    DualScalar trunkDistance, ScalarSlopePair preAggradationActivity, glm::dvec2 unaggradedGradient,
    DualScalar localTectonic, DualScalar macroPlusBasin, double baseLevel, bool hasNearbyWaterBaseLevel,
    double solidMask, double channelActivation, double humid, double aridClimate, double glacial,
    double regionalSlope) noexcept {
    const double alluvialSlopeGate =
        1.0 - smoothStep(fluvialCanyon::valleyFloorAlluvialSlopeLowerGradient,
                         fluvialCanyon::valleyFloorAlluvialSlopeUpperGradient, regionalSlope);
    if (!(trunkDistance.value < fluvialCanyon::valleyFloorFlatteningOuterDistance) || !(humid > 0.0) ||
        !(alluvialSlopeGate > 0.0) || !(preAggradationActivity.value > 0.0)) {
        return {};
    }
    const DualScalar valleyFloorFlattening =
        (solidMask * channelActivation * humid * alluvialSlopeGate * (1.0 - 0.70 * glacial) *
         (1.0 - 0.85 * aridClimate)) *
        DualScalar{preAggradationActivity.value, preAggradationActivity.slope * unaggradedGradient} *
        (1.0 - smoothStep(fluvialCanyon::valleyFloorFlatteningInnerDistance,
                          fluvialCanyon::valleyFloorFlatteningOuterDistance, trunkDistance));
    DualScalar shoreSafety{1.0, {0.0, 0.0}};
    if (hasNearbyWaterBaseLevel) {
        const ScalarSlopePair shoreRamp = smoothRampWithSlope(fluvialCanyon::valleyFloorAggradationShoreLowerMeters,
                                                              fluvialCanyon::valleyFloorAggradationShoreUpperMeters,
                                                              macroPlusBasin.value - baseLevel);
        shoreSafety = {shoreRamp.value, shoreRamp.slope * macroPlusBasin.gradientEastNorth};
    }
    const DualScalar effectiveWeight =
        (fluvialCanyon::valleyFloorAggradationAttenuation * shoreSafety) * valleyFloorFlattening;
    if (!(effectiveWeight.value > 0.0) || !(localTectonic.value > 0.0)) {
        return {valleyFloorFlattening, 0.0, {}};
    }
    constexpr double reliefScaleMeters = fluvialCanyon::valleyFloorAggradationPositiveReliefScaleMeters;
    const double denominatorMeters = localTectonic.value + reliefScaleMeters;
    const double scaleRatio = reliefScaleMeters / denominatorMeters;
    const double positiveSlopeFactor = 1.0 - scaleRatio * scaleRatio;
    const DualScalar positiveLocalTectonic{(localTectonic.value * localTectonic.value) / denominatorMeters,
                                           positiveSlopeFactor * localTectonic.gradientEastNorth};
    const DualScalar aggradationDelta =
        DualScalar{-effectiveWeight.value, -effectiveWeight.gradientEastNorth} * positiveLocalTectonic;
    return {valleyFloorFlattening, effectiveWeight.value * positiveSlopeFactor, aggradationDelta};
}

} // namespace derivean::engine::surfaceExplorer::detail::fluvial
