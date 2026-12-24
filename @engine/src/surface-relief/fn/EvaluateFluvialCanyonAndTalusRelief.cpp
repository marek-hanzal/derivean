#include "surface-relief/fn/EvaluateFluvialCanyonAndTalusRelief.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::surfaceExplorer {
namespace {

using namespace detail::fluvial;
using namespace fluvialCanyon;

[[nodiscard]] float clampUnitFloat(double value) noexcept {
    return static_cast<float>(std::clamp(value, 0.0, 1.0));
}

} // namespace

FluvialCanyonSample evaluateFluvialCanyonAndTalusRelief(const FluvialCanyonQuery& query) noexcept {
    const glm::dvec2 gradient = query.preFluvialGradientEastNorth;
    const double temperature = query.surfaceTemperatureKelvin;
    if (!std::isfinite(query.preFluvialElevationMeters) || !std::isfinite(temperature) ||
        !std::isfinite(query.liquidMassFraction) || !std::isfinite(query.planetRadiusMeters) ||
        !(query.planetRadiusMeters > 0.0) || !(glm::dot(query.unitDirection, query.unitDirection) > 1.0e-12) ||
        !std::isfinite(gradient.x) || !std::isfinite(gradient.y) || temperature >= moltenTemperatureUpperKelvin ||
        query.liquidMassFraction >= moltenLiquidUpperFraction) {
        return {};
    }
    const double baseLevel = std::isfinite(query.waterSurfaceElevationMeters) ? query.waterSurfaceElevationMeters : 0.0;
    const double rawHead = query.preFluvialElevationMeters - baseLevel;
    const double localWallSlope = glm::length(gradient);
    const SurfaceProcessPointSample& process = query.processSample;
    const double regionalSlope = std::isfinite(process.macroSlopeMagnitude)
                                     ? std::max(0.0, static_cast<double>(process.macroSlopeMagnitude))
                                     : 0.0;
    const double discharge = std::max<double>(0.0, process.runoffDischargeCubicMetersPerSecond);
    const double precipitation = std::max<double>(0.0, process.grossPrecipitationMetersPerSecond);
    const bool fluvialActive = query.hasSurfaceHydrosphere && (discharge > 0.0 || precipitation > 0.0) &&
                               rawHead > minimumHeadAboveBaseLevelMeters;
    if ((query.hasNearbyWaterBaseLevel && rawHead <= 0.0) ||
        (!fluvialActive && !(localWallSlope > cliffTalusLowerSlope))) {
        return {};
    }
    const double solidMask =
        (1.0 - smoothStep(moltenTemperatureLowerKelvin, moltenTemperatureUpperKelvin, temperature)) *
        (1.0 - smoothStep(moltenLiquidLowerFraction, moltenLiquidUpperFraction, query.liquidMassFraction));
    if (!(solidMask > 0.0)) {
        return {};
    }

    const double felsic = std::clamp<double>(process.felsicSilicateFraction, 0.0, 1.0);
    const double damage = std::clamp<double>(process.brittleDamage, 0.0, 1.0), intact = 1.0 - 0.50 * damage;
    const double aridity = std::clamp<double>(process.budykoAridityIndex, 0.0, 100.0);
    const double glacier = std::clamp<double>(process.equilibriumGlacierFraction, 0.0, 1.0);
    const auto shore = query.hasNearbyWaterBaseLevel ? smoothRampWithSlope(0.0, subaerialShoreRampUpperMeters, rawHead)
                                                     : ScalarSlopePair{1.0, 0.0};
    const double cliffScale = smoothStep(cliffCaprockLowerSlope, cliffCaprockUpperSlope, localWallSlope) * intact;
    const DualScalar cliffBench{cliffScale * shore.value, (cliffScale * shore.slope) * gradient};
    const double macroTalus = shore.value * smoothStep(cliffTalusLowerSlope, cliffTalusPeakSlope, localWallSlope) *
                              (1.0 - 0.55 * smoothStep(cliffTalusCriticalSlope, cliffTalusSheerSlope, localWallSlope)) *
                              (0.45 + 0.55 * damage);
    if (!fluvialActive && !(cliffBench.value > 0.0)) {
        return {.talusApronWeight = clampUnitFloat(macroTalus * solidMask)};
    }

    const auto frame = buildSphericalTangentFrame(query.unitDirection, query.planetRadiusMeters);
    const glm::dvec3 worldMeters = frame.normalUnit * std::max(query.planetRadiusMeters, 10'000.0);
    const std::uint64_t seed = query.planetSeed != 0U ? query.planetSeed : defaultSeed;
    const WarpedSpatialPoint worldPoint{worldMeters, frame.eastUnit, frame.northUnit};
    const auto warpBasis = buildQuinticLatticeBasis(worldMeters, inverseDomainWarpWavelength, seed ^ warpSeedSalt);
    const DualScalar dipNoise = evaluateQuinticChannel(warpBasis, 0U, worldPoint);
    DualScalar clampedIncision{}, canyonBench{};
    double wallExposure = 0.0, riparianWetness = 0.0, alluvialFloor = 0.0, canyonTalus = 0.0;

    if (fluvialActive) {
        const double humid = 1.0 - smoothStep(humidValleyLowerAridity, humidValleyUpperAridity, aridity);
        const double glacial = smoothStep(glacialTroughLowerFraction, glacialTroughUpperFraction, glacier);
        const double aridClimate = smoothStep(aridCanyonLowerAridity, aridCanyonUpperAridity, aridity);
        const auto aridHead = smoothRampWithSlope(aridCanyonLowerHeadMeters, aridCanyonUpperHeadMeters, rawHead);
        const DualScalar aridRatio{aridClimate * aridHead.value, (aridClimate * aridHead.slope) * gradient};

        // Whipple & Tucker (1999) stream power E = K * Q^0.45 * S^0.85 via 1D head chain rule + head-limited depth.
        const double totalFlow = discharge + precipitation * (headwaterCatchmentAreaSquareMeters +
                                                              glacial * glacialCatchmentAreaSquareMeters);
        const double slopeSquared =
            std::max(regionalSlope * regionalSlope + rawHead * rawHead * inverseRegionalReachSquared, 1e-24);
        const double rawPower =
            (0.85 + 0.35 * felsic) * (1.0 + 0.65 * damage) *
            std::exp(streamPowerDischargeExponent * std::log(totalFlow / referenceDischargeCubicMetersPerSecond) +
                     0.5 * streamPowerSlopeExponent * std::log(slopeSquared / referenceSlopeGradientSquared));
        const double powerSlope =
            streamPowerSlopeExponent * rawPower * rawHead * inverseRegionalReachSquared / slopeSquared;
        const auto powerGate = smoothRampWithSlope(0.0, 1.0, rawPower);
        const auto headGate = smoothRampWithSlope(minimumHeadAboveBaseLevelMeters, headActivationUpperMeters, rawHead);
        const auto activity = multiplyPairs(headGate, {powerGate.value, powerGate.slope * powerSlope});
        const double saturation = rawPower + depthHalfSaturationStreamPower;
        const double slopeReliefFactor =
            smoothStep(reliefDepthLowerSlopeGradient, reliefDepthUpperSlopeGradient, regionalSlope);
        const double canyonDepthFactor = std::max(slopeReliefFactor, aridPlateauIncisionDepthWeight * aridClimate);
        const double reliefDepthCeilingMeters =
            maximumTrunkIncisionDepthMeters *
            (flatPlainIncisionDepthFraction + (1.0 - flatPlainIncisionDepthFraction) * canyonDepthFactor);
        const auto headCap = smoothCapPowerFourScalar({maximumHeadIncisionRatio * rawHead, maximumHeadIncisionRatio},
                                                      reliefDepthCeilingMeters);
        const auto depthHead =
            multiplyPairs(multiplyPairs(headCap, {rawPower / saturation, depthHalfSaturationStreamPower * powerSlope /
                                                                             (saturation * saturation)}),
                          activity);
        const DualScalar activeDepth{depthHead.value, depthHead.slope * gradient};

        // Pole-free 3D meander warp stretched smoothly along downhill flow (vanishing smoothly across divides & poles).
        const DualScalar warpSecond = evaluateQuinticChannel(warpBasis, 4U, worldPoint);
        const DualScalar warpThird = 0.7071067811865475 * (dipNoise - warpSecond);
        const glm::dvec2 rawFlow = query.useGradientFlowFallback ? -gradient : query.downhillFlowEastNorth;
        const double flowSquared =
            (std::isfinite(rawFlow.x) && std::isfinite(rawFlow.y)) ? glm::dot(rawFlow, rawFlow) : 0.0;
        const double flowLength = std::sqrt(flowSquared);
        const double baseFlowWeight = smoothStep(0.025, 0.22, flowLength);
        const double flowWeight = baseFlowWeight * frame.polarDirectionGate;
        const glm::dvec2 flowWeightGradient{0.0, baseFlowWeight * frame.polarDirectionGateNorthSlope};
        const glm::dvec2 flowUnit = flowLength > 0.0 ? (rawFlow / flowLength) : glm::dvec2{0.0, 0.0};
        const auto flowTangent = frame.tangentVector(flowUnit.x, flowUnit.y);
        const auto crossTangent = frame.tangentVector(-flowUnit.y, flowUnit.x);
        const auto dipGradient = dipNoise.gradientEastNorth, secondGradient = warpSecond.gradientEastNorth;
        const auto thirdGradient = warpThird.gradientEastNorth;
        const double warpScale = domainWarpAmplitudeMeters, stretch = trunkFlowElongationMeters * flowWeight;
        const auto warpedPoint = offsetByTangent(
            {worldPoint.value + warpScale * glm::dvec3{dipNoise.value, warpSecond.value, warpThird.value},
             worldPoint.eastDerivative + warpScale * glm::dvec3{dipGradient.x, secondGradient.x, thirdGradient.x},
             worldPoint.northDerivative + warpScale * glm::dvec3{dipGradient.y, secondGradient.y, thirdGradient.y}},
            flowTangent, warpSecond.value * stretch,
            secondGradient * stretch + (warpSecond.value * trunkFlowElongationMeters) * flowWeightGradient);

        // Tier 1 (trunk ~4,500 m) and Tier 2 (dendritic herringbone tributaries ~1,250 m graded into Tier 1 floor).
        const DualScalar trunkPotential = sampleQuinticNoise(warpedPoint, inverseTrunkWavelength, seed ^ trunkSeedSalt);
        const DualScalar trunkDistance = evaluateCrease(trunkPotential, trunkCreaseFloor, inverseTrunkHalfWidth);
        const DualScalar trunkProfile = evaluateValleyProfile(trunkDistance, aridRatio, humid, glacial);
        DualScalar sideDistance{10.0, {0.0, 0.0}}, profile = trunkProfile;
        if (trunkProfile.value > 0.0) {
            const double signSquared = trunkPotential.value * trunkPotential.value + tributarySignSmoothingSquared;
            const double inverseRoot = 1.0 / std::sqrt(signSquared), sideSign = trunkPotential.value * inverseRoot;
            const double sideScale = tributaryFlowElongationMeters * flowWeight,
                         sineScale = sideScale * tributaryConfluenceSine;
            const auto sidePoint = offsetByTangent(
                offsetByTangent(warpedPoint, flowTangent, sideScale * tributaryConfluenceCosine,
                                (tributaryFlowElongationMeters * tributaryConfluenceCosine) * flowWeightGradient),
                crossTangent, sineScale * sideSign,
                (sineScale * tributarySignSmoothingSquared * inverseRoot / signSquared) *
                        trunkPotential.gradientEastNorth +
                    (tributaryFlowElongationMeters * tributaryConfluenceSine * sideSign) * flowWeightGradient);
            const auto sideNoise = sampleQuinticNoise(sidePoint, inverseTributaryWavelength, seed ^ tributarySeedSalt);
            sideDistance = evaluateCrease(sideNoise, tributaryCreaseFloor, inverseTributaryHalfWidth);
            const DualScalar sideProfile = evaluateValleyProfile(sideDistance, aridRatio, humid, glacial);
            if (sideProfile.value < 1.0) {
                profile = trunkProfile *
                          (1.0 - (0.30 * (1.0 - smoothStep(0.65, 2.20, trunkDistance)) + 0.36) * (1.0 - sideProfile));
            }
        }

        // Tier 3 (hillslope gullies ~260 m) gated by Perron (2008) advective-vs-diffusive Peclet scaling.
        DualScalar rawIncision = profile.value < 1.0 ? activeDepth * (1.0 - profile) : DualScalar{};
        if (rawPower * (5.50 * profile.value * (1.0 - profile.value) + 3.50 * regionalSlope) >
                gullyPecletLowerThreshold &&
            profile.value > 0.0) {
            const auto peclet =
                DualScalar{rawPower, powerSlope * gradient} * (5.50 * profile * (1.0 - profile) + 3.50 * regionalSlope);
            const auto gullyActivity =
                (1.0 - 0.75 * glacial) * smoothStep(gullyPecletLowerThreshold, gullyPecletUpperThreshold, peclet);
            const auto gullyCap = smoothCapPowerFourScalar(
                {gullyMaximumRelativeDepth * depthHead.value, gullyMaximumRelativeDepth * depthHead.slope},
                gullyMaximumAbsoluteDepthMeters);
            const auto gullyNoise = sampleQuinticNoise(warpedPoint, inverseGullyWavelength, seed ^ gullySeedSalt);
            const auto gullyDistance = evaluateCrease(gullyNoise, gullyCreaseFloor, inverseGullyHalfWidth);
            rawIncision = rawIncision + profile * DualScalar{gullyCap.value, gullyCap.slope * gradient} *
                                            gullyActivity * (1.0 - smoothStep(0.05, 0.90, gullyDistance));
        }
        if (rawIncision.value > 0.0) {
            clampedIncision = smoothCapPowerFour(rawIncision, DualScalar{rawHead - baseLevelClearanceMeters, gradient});
            const double profileFraction = profile.value, depthMeters = depthHead.value;
            const double trunkValue = trunkDistance.value, sideValue = sideDistance.value;
            if (profileFraction > 0.08 && profileFraction < 0.98 && depthMeters > wallExposureDepthLowerMeters) {
                canyonBench = ((1.0 - 0.80 * glacial) * intact) * smoothStep(0.18, 0.36, profile) *
                              (1.0 - smoothStep(0.84, 0.98, profile)) *
                              smoothStep(canyonBenchDepthLowerMeters, canyonBenchDepthUpperMeters, activeDepth) *
                              (0.65 * aridRatio + 0.35);
                wallExposure = smoothStep(wallExposureDepthLowerMeters, wallExposureDepthUpperMeters, depthMeters) *
                               smoothStep(0.08, 0.22, profileFraction) *
                               (1.0 - smoothStep(0.84, 0.97, profileFraction)) *
                               smoothStep(wallExposureSlopeLowerGradient, wallExposureSlopeUpperGradient,
                                          glm::length(clampedIncision.gradientEastNorth)) *
                               (0.55 + 0.45 * aridRatio.value) * (1.0 - 0.35 * glacial);
            }
            if (trunkValue < 0.36 || sideValue < 0.28) {
                const double floorSlope = glm::length(gradient - clampedIncision.gradientEastNorth);
                const double thalweg =
                    std::max(1.0 - smoothStep(0.0, 0.32, trunkValue), 0.70 * (1.0 - smoothStep(0.0, 0.28, sideValue)));
                const double moisture = std::clamp(std::log1p(discharge / riparianReferenceDischarge) *
                                                       inverseLogarithmOnePlusRiparianReference,
                                                   0.0, 1.0);
                const double freeze = smoothStep(riparianFreezingLowerKelvin, riparianFreezingUpperKelvin, temperature);
                riparianWetness = activity.value * thalweg * std::clamp(0.65 * humid + 0.55 * moisture, 0.0, 1.0) *
                                  freeze * (1.0 - 0.80 * glacial) * (1.0 - smoothStep(0.25, 0.60, floorSlope));
                const double alluvialMask = std::max(1.0 - smoothStep(0.05, 0.36, trunkValue),
                                                     0.55 * (1.0 - smoothStep(0.04, 0.26, sideValue)));
                alluvialFloor = activity.value * alluvialMask * (0.30 + 0.70 * humid) * (1.0 - 0.55 * aridRatio.value) *
                                (1.0 - 0.65 * glacial) * (1.0 - smoothStep(0.08, 0.30, floorSlope));
            }
            canyonTalus = smoothStep(canyonTalusDepthLowerMeters, canyonTalusDepthUpperMeters, depthMeters) *
                          smoothStep(0.06, 0.16, trunkValue) * (1.0 - smoothStep(0.32, 0.52, trunkValue)) *
                          (0.55 + 0.45 * aridRatio.value) * (0.60 + 0.40 * damage) * (1.0 - 0.70 * glacial);
        }
    }

    // Process B: Dry & wet steep-slope stratigraphic caprock benches and Roering (1999) Coulomb talus scree.
    const DualScalar combinedBench = 1.0 - (1.0 - canyonBench) * (1.0 - cliffBench);
    const DualScalar incised = DualScalar{query.preFluvialElevationMeters, gradient} - clampedIncision;
    DualScalar benchDelta{};
    if (combinedBench.value > 0.0) {
        const auto fade = query.hasNearbyWaterBaseLevel
                              ? smoothStep(benchBaseLevelLowerMeters, benchBaseLevelUpperMeters, incised + (-baseLevel))
                              : DualScalar{1.0, {0.0, 0.0}};
        const DualScalar phase = benchPhaseRadiansPerMeter * (incised + regionalDipAmplitudeMeters * dipNoise);
        const double sine = std::sin(phase.value), cosine = std::cos(phase.value);
        const double sineSquared = sine * sine, cosineSquared = cosine * cosine;
        const double major = majorBenchAmplitudeMeters, minor = minorBenchAmplitudeMeters;
        benchDelta = combinedBench * fade *
                     DualScalar{major * (sine + majorHarmonicWeight * 2.0 * sine * cosine) +
                                    minor * (sine * (3.0 - 4.0 * sineSquared)),
                                (major * (cosine + majorHarmonicWeight * 2.0 * (cosineSquared - sineSquared)) +
                                 minor * (3.0 * cosine * (4.0 * cosineSquared - 3.0))) *
                                    phase.gradientEastNorth};
    }
    const DualScalar finalDelta = solidMask * (benchDelta - clampedIncision);
    return {.elevationDeltaMeters = finalDelta.value,
            .analyticalGradientEastNorth = finalDelta.gradientEastNorth,
            .canyonWallExposure = clampUnitFloat(std::max(wallExposure, 0.45 * cliffBench.value) * solidMask),
            .riparianWetnessBoost = clampUnitFloat(riparianWetness * solidMask),
            .alluvialFloorWeight = clampUnitFloat(alluvialFloor * solidMask),
            .talusApronWeight = clampUnitFloat((1.0 - (1.0 - canyonTalus) * (1.0 - macroTalus)) * solidMask)};
}

} // namespace derivean::engine::surfaceExplorer
