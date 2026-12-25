#include "surface-relief/fn/EvaluateFluvialCanyonAndTalusRelief.hpp"

#include "surface-relief/fn/InternalFluvialValleyProfile.hpp"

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
    const glm::dvec2 unaggradedGradient = query.preFluvialGradientEastNorth;
    const double temperature = query.surfaceTemperatureKelvin;
    if (!std::isfinite(query.preFluvialElevationMeters) || !std::isfinite(temperature) ||
        !std::isfinite(query.liquidMassFraction) || !std::isfinite(query.planetRadiusMeters) ||
        !std::isfinite(query.aggradableLocalTectonicMeters) ||
        !std::isfinite(query.aggradableLocalTectonicGradientEastNorth.x) ||
        !std::isfinite(query.aggradableLocalTectonicGradientEastNorth.y) || !(query.planetRadiusMeters > 0.0) ||
        !(glm::dot(query.unitDirection, query.unitDirection) > 1.0e-12) || !std::isfinite(unaggradedGradient.x) ||
        !std::isfinite(unaggradedGradient.y) || temperature >= moltenTemperatureUpperKelvin ||
        query.liquidMassFraction >= moltenLiquidUpperFraction) {
        return {};
    }
    const double baseLevel = std::isfinite(query.waterSurfaceElevationMeters) ? query.waterSurfaceElevationMeters : 0.0;
    const double unaggradedRawHead = query.preFluvialElevationMeters - baseLevel;
    const double unaggradedWallSlope = glm::length(unaggradedGradient);
    const SurfaceProcessPointSample& process = query.processSample;
    const double regionalSlope = std::isfinite(process.macroSlopeMagnitude)
                                     ? std::max(0.0, static_cast<double>(process.macroSlopeMagnitude))
                                     : 0.0;
    const double discharge = std::max<double>(0.0, process.runoffDischargeCubicMetersPerSecond);
    const double precipitation = std::max<double>(0.0, process.grossPrecipitationMetersPerSecond);
    const double drainageAreaRatio =
        std::isfinite(process.drainageAreaRatio) ? std::max(1.0, static_cast<double>(process.drainageAreaRatio)) : 1.0;
    const double channelActivation = std::max(
        {smoothStep(channelDrainageAreaRatioLower, channelDrainageAreaRatioUpper, drainageAreaRatio),
         smoothStep(channelDischargeLowerCubicMetersPerSecond, channelDischargeUpperCubicMetersPerSecond, discharge),
         channelSlopeActivationWeight *
             smoothStep(channelSlopeLowerGradient, channelSlopeUpperGradient, regionalSlope)});
    const bool fluvialActive = query.hasSurfaceHydrosphere && (discharge > 0.0 || precipitation > 0.0) &&
                               channelActivation > 0.0 && unaggradedRawHead > minimumHeadAboveBaseLevelMeters;
    if ((query.hasNearbyWaterBaseLevel && unaggradedRawHead <= 0.0) ||
        (!fluvialActive && !(unaggradedWallSlope > cliffTalusLowerSlope))) {
        return {};
    }
    const double solidMask =
        (1.0 - smoothStep(moltenTemperatureLowerKelvin, moltenTemperatureUpperKelvin, temperature)) *
        (1.0 - smoothStep(moltenLiquidLowerFraction, moltenLiquidUpperFraction, query.liquidMassFraction));
    if (!(solidMask > 0.0)) {
        return {};
    }

    const double felsic = std::clamp<double>(process.felsicSilicateFraction, 0.0, 1.0);
    const double damage = std::clamp<double>(process.brittleDamage, 0.0, 1.0);
    const double intact = 1.0 - 0.50 * damage;
    const double aridity = std::clamp<double>(process.budykoAridityIndex, 0.0, 100.0);
    const double glacier = std::clamp<double>(process.equilibriumGlacierFraction, 0.0, 1.0);
    DualScalar cliffBench{};
    double macroTalus = 0.0;
    if (!fluvialActive) {
        evaluateCliffBenchAndTalus(unaggradedRawHead, unaggradedGradient, query.hasNearbyWaterBaseLevel, intact, damage,
                                   cliffBench, macroTalus);
        if (!(cliffBench.value > 0.0)) {
            return {.talusApronWeight = clampUnitFloat(macroTalus * solidMask)};
        }
    }

    const auto frame = buildSphericalTangentFrame(query.unitDirection, query.planetRadiusMeters);
    const glm::dvec3 worldMeters = frame.normalUnit * std::max(query.planetRadiusMeters, 10'000.0);
    const std::uint64_t seed = query.planetSeed != 0U ? query.planetSeed : defaultSeed;
    const WarpedSpatialPoint worldPoint{worldMeters, frame.eastUnit, frame.northUnit};
    const auto warpBasis = buildQuinticLatticeBasis(worldMeters, inverseDomainWarpWavelength, seed ^ warpSeedSalt);
    const DualScalar dipNoise = evaluateQuinticChannel(warpBasis, 0U, worldPoint);
    DualScalar aggradedPreFluvial{query.preFluvialElevationMeters, unaggradedGradient};
    DualScalar aggradationDelta{}, clampedIncision{}, canyonBench{}, valleyFloorFlattening{};
    double appliedAggradationWeight = 0.0;
    double wallExposure = 0.0, riparianWetness = 0.0, alluvialFloor = 0.0, canyonTalus = 0.0;

    if (fluvialActive) {
        const double humid = 1.0 - smoothStep(humidValleyLowerAridity, humidValleyUpperAridity, aridity);
        const double glacial = smoothStep(glacialTroughLowerFraction, glacialTroughUpperFraction, glacier);
        const double aridClimate = smoothStep(aridCanyonLowerAridity, aridCanyonUpperAridity, aridity);
        const FluvialFlowMeanderFrame meander = buildFluvialFlowMeanderFrame(
            frame, worldPoint, warpBasis, dipNoise,
            query.useGradientFlowFallback ? -unaggradedGradient : query.downhillFlowEastNorth);
        const DualScalar trunkPotential = evaluateAlongFlowFilteredTrunkNoise(
            meander.warpedPoint, meander.flowTangent, meander.flowWeight, meander.flowWeightGradient, seed);
        const DualScalar trunkDistance = evaluateCrease(trunkPotential, trunkCreaseFloor, inverseTrunkHalfWidth);

        // Pre-incision alluvial aggradation runs before rawHead, headCap, clampedIncision, floorSlope, and benchDelta.
        const double totalFlow = discharge + precipitation * (headwaterCatchmentAreaSquareMeters +
                                                              glacial * glacialCatchmentAreaSquareMeters);
        const double streamPowerPrefactor =
            (0.85 + 0.35 * felsic) * (1.0 + 0.65 * damage) *
            std::exp(streamPowerDischargeExponent * std::log(totalFlow / referenceDischargeCubicMetersPerSecond));
        const StreamPowerActivitySample preAggradationPower =
            evaluateStreamPowerAndActivity(unaggradedRawHead, regionalSlope, streamPowerPrefactor);
        const DualScalar localTectonic{query.aggradableLocalTectonicMeters,
                                       query.aggradableLocalTectonicGradientEastNorth};
        const AlluvialAggradationResult aggradation = evaluateAlluvialValleyFloorAggradation(
            trunkDistance, preAggradationPower.activity, unaggradedGradient, localTectonic,
            aggradedPreFluvial - localTectonic, baseLevel, query.hasNearbyWaterBaseLevel, solidMask, channelActivation,
            humid, aridClimate, glacial, regionalSlope);
        valleyFloorFlattening = aggradation.valleyFloorFlattening;
        appliedAggradationWeight = aggradation.appliedAggradationWeight;
        aggradationDelta = aggradation.aggradationDelta;
        aggradedPreFluvial = aggradedPreFluvial + aggradationDelta;

        const double rawHead = aggradedPreFluvial.value - baseLevel;
        const glm::dvec2 gradient = aggradedPreFluvial.gradientEastNorth;
        evaluateCliffBenchAndTalus(rawHead, gradient, query.hasNearbyWaterBaseLevel, intact, damage, cliffBench,
                                   macroTalus);
        const StreamPowerActivitySample power =
            (aggradationDelta.value != 0.0)
                ? evaluateStreamPowerAndActivity(rawHead, regionalSlope, streamPowerPrefactor)
                : preAggradationPower;

        if (power.activity.value > 0.0) {
            const auto aridHead = smoothRampWithSlope(aridCanyonLowerHeadMeters, aridCanyonUpperHeadMeters, rawHead);
            const DualScalar aridRatio{aridClimate * aridHead.value, (aridClimate * aridHead.slope) * gradient};
            const double saturation = power.rawPower + depthHalfSaturationStreamPower;
            const double slopeReliefFactor =
                smoothStep(reliefDepthLowerSlopeGradient, reliefDepthUpperSlopeGradient, regionalSlope);
            const double canyonDepthFactor = std::max(slopeReliefFactor, aridPlateauIncisionDepthWeight * aridClimate);
            const double reliefDepthCeilingMeters =
                maximumTrunkIncisionDepthMeters *
                (flatPlainIncisionDepthFraction + (1.0 - flatPlainIncisionDepthFraction) * canyonDepthFactor);
            const auto headCap = smoothCapPowerFourScalar(
                {maximumHeadIncisionRatio * rawHead, maximumHeadIncisionRatio}, reliefDepthCeilingMeters);
            const auto rawDepthHead = multiplyPairs(
                multiplyPairs(headCap, {power.rawPower / saturation,
                                        depthHalfSaturationStreamPower * power.powerSlope / (saturation * saturation)}),
                power.activity);
            const ScalarSlopePair depthHead{channelActivation * rawDepthHead.value,
                                            channelActivation * rawDepthHead.slope};
            const DualScalar activeDepth{depthHead.value, depthHead.slope * gradient};

            const DualScalar trunkProfile = evaluateValleyProfile(trunkDistance, aridRatio, humid, glacial);
            const double tributaryRegimeGate = std::clamp(
                smoothStep(tributaryRegionalSlopeLowerGradient, tributaryRegionalSlopeUpperGradient, regionalSlope) +
                    tributaryAridActivationWeight * aridClimate,
                0.0, 1.0);
            DualScalar sideDistance{10.0, {0.0, 0.0}};
            const DualScalar profile =
                evaluateTributaryValleyCoupling(meander, trunkPotential, trunkDistance, trunkProfile, aridRatio, humid,
                                                glacial, tributaryRegimeGate, seed, sideDistance);

            // Tier 3 (hillslope gullies 320 m): regime-pure & fully differentiated across steep slopes / arid canyons.
            DualScalar rawIncision = profile.value < 1.0 ? activeDepth * (1.0 - profile) : DualScalar{};
            const double regionalGullyGate =
                smoothStep(gullyRegionalSlopeLowerGradient, gullyRegionalSlopeUpperGradient, regionalSlope);
            const DualScalar aridCanyonGullyGate =
                aridClimate * smoothStep(gullyAridCanyonDepthLowerMeters, gullyAridCanyonDepthUpperMeters, activeDepth);
            const DualScalar gullyRegimeGate = (1.0 - regionalGullyGate) * aridCanyonGullyGate + regionalGullyGate;
            if (activeDepth.value > gullyDepthLowerMeters && gullyRegimeGate.value > 0.0 && profile.value > 0.0 &&
                power.rawPower * (5.50 * profile.value * (1.0 - profile.value) + 3.50 * regionalSlope) >
                    gullyPecletLowerThreshold) {
                const auto peclet = DualScalar{power.rawPower, power.powerSlope * gradient} *
                                    (5.50 * profile * (1.0 - profile) + 3.50 * regionalSlope);
                const auto gullyActivity = (1.0 - 0.75 * glacial) * gullyRegimeGate *
                                           smoothStep(gullyDepthLowerMeters, gullyDepthUpperMeters, activeDepth) *
                                           smoothStep(gullyPecletLowerThreshold, gullyPecletUpperThreshold, peclet);
                const auto gullyCap = smoothCapPowerFourScalar(
                    {gullyMaximumRelativeDepth * depthHead.value, gullyMaximumRelativeDepth * depthHead.slope},
                    gullyMaximumAbsoluteDepthMeters);
                const auto gullyNoise =
                    sampleQuinticNoise(meander.warpedPoint, inverseGullyWavelength, seed ^ gullySeedSalt);
                const auto gullyDistance = evaluateCrease(gullyNoise, gullyCreaseFloor, inverseGullyHalfWidth);
                rawIncision = rawIncision + profile * DualScalar{gullyCap.value, gullyCap.slope * gradient} *
                                                gullyActivity * (1.0 - smoothStep(0.05, 0.90, gullyDistance));
            }

            if (rawIncision.value > 0.0) {
                clampedIncision =
                    smoothCapPowerFour(rawIncision, DualScalar{rawHead - baseLevelClearanceMeters, gradient});
                const double profileFraction = profile.value;
                const double depthMeters = depthHead.value;
                const double trunkValue = trunkDistance.value;
                const double sideValue = sideDistance.value;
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
                if (trunkValue < 0.52 || sideValue < 0.34) {
                    const double floorSlope = glm::length(gradient - clampedIncision.gradientEastNorth);
                    const double thalweg = std::max(1.0 - smoothStep(0.0, 0.44, trunkValue),
                                                    0.70 * (1.0 - smoothStep(0.0, 0.32, sideValue)));
                    const double moisture = std::clamp(std::log1p(discharge / riparianReferenceDischarge) *
                                                           inverseLogarithmOnePlusRiparianReference,
                                                       0.0, 1.0);
                    const double freeze =
                        smoothStep(riparianFreezingLowerKelvin, riparianFreezingUpperKelvin, temperature);
                    riparianWetness = channelActivation * power.activity.value * thalweg *
                                      std::clamp(0.65 * humid + 0.55 * moisture, 0.0, 1.0) * freeze *
                                      (1.0 - 0.80 * glacial) * (1.0 - smoothStep(0.25, 0.60, floorSlope));
                    const double alluvialMask = std::max(1.0 - smoothStep(0.18, 0.48, trunkValue),
                                                         0.55 * (1.0 - smoothStep(0.08, 0.30, sideValue)));
                    alluvialFloor = channelActivation * power.activity.value * alluvialMask * (0.30 + 0.70 * humid) *
                                    (1.0 - 0.55 * aridRatio.value) * (1.0 - 0.65 * glacial) *
                                    (1.0 - smoothStep(0.08, 0.30, floorSlope));
                }
                const double wallDistance = aridRatio.value * (aridCanyonWidthCompressionFactor * trunkValue) +
                                            (1.0 - aridRatio.value) * trunkValue;
                canyonTalus = smoothStep(canyonTalusDepthLowerMeters, canyonTalusDepthUpperMeters, depthMeters) *
                              smoothStep(0.06, 0.16, wallDistance) * (1.0 - smoothStep(0.32, 0.52, wallDistance)) *
                              (0.55 + 0.45 * aridRatio.value) * (0.60 + 0.40 * damage) * (1.0 - 0.70 * glacial);
            }
        }
    }

    // Process B: Dry & wet steep-slope stratigraphic caprock benches and Roering (1999) Coulomb talus scree.
    const DualScalar combinedBench = 1.0 - (1.0 - canyonBench) * (1.0 - cliffBench);
    const DualScalar incised = aggradedPreFluvial - clampedIncision;
    const DualScalar benchDelta = evaluateStratigraphicCaprockBenchDelta(combinedBench, incised, dipNoise, baseLevel,
                                                                         query.hasNearbyWaterBaseLevel);
    const DualScalar finalDelta = aggradationDelta + solidMask * (benchDelta - clampedIncision);
    return {.elevationDeltaMeters = finalDelta.value,
            .analyticalGradientEastNorth = finalDelta.gradientEastNorth,
            .stratigraphicBenchGradientEastNorth = solidMask * benchDelta.gradientEastNorth,
            .valleyFloorFlattening = valleyFloorFlattening.value,
            .valleyFloorFlatteningGradientEastNorth = valleyFloorFlattening.gradientEastNorth,
            .appliedAggradationWeight = appliedAggradationWeight,
            .canyonWallExposure = clampUnitFloat(std::max(wallExposure, 0.45 * cliffBench.value) * solidMask),
            .riparianWetnessBoost = clampUnitFloat(riparianWetness * solidMask),
            .alluvialFloorWeight = clampUnitFloat(alluvialFloor * solidMask),
            .talusApronWeight = clampUnitFloat((1.0 - (1.0 - canyonTalus) * (1.0 - macroTalus)) * solidMask)};
}

} // namespace derivean::engine::surfaceExplorer
