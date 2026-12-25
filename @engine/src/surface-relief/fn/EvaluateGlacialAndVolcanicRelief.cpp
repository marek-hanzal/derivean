#include "surface-relief/fn/EvaluateGlacialAndVolcanicRelief.hpp"

#include "surface-relief/fn/InternalFluvialValleyProfile.hpp"
#include "surface-relief/fn/InternalVolcanicEdificeRelief.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::engine::surfaceExplorer {
namespace {

using namespace detail::fluvial;
using namespace detail::glacialVolcanic;
using namespace glacialVolcanic;

[[nodiscard]] float clampUnitFloat(double value) noexcept {
    return static_cast<float>(std::clamp(value, 0.0, 1.0));
}

[[nodiscard]] DualScalar evaluateAlpineCirquesAretesAndHorns(const GlacialAndVolcanicReliefQuery& query,
                                                             const WarpedSpatialPoint& worldPoint, double radiusMeters,
                                                             double glacialMask, std::uint64_t seed,
                                                             double& cirqueWallWeightOut) noexcept {
    const double macroSlope =
        std::max<double>(query.processSample.macroSlopeMagnitude, query.processSample.topographicReliefSlope);
    const double thickenedCrustGate =
        smoothStep(28'000.0, 44'000.0, std::max<double>(0.0, query.processSample.crustalThicknessMeters));
    const double alpineReliefGate =
        std::max(smoothStep(cirqueAlpineSlopeLowerGradient, cirqueAlpineSlopeUpperGradient, macroSlope),
                 thickenedCrustGate * smoothStep(cirqueAlpineElevationLowerMeters, cirqueAlpineElevationUpperMeters,
                                                 query.macroBaseElevationMeters - query.waterSurfaceElevationMeters));
    const double gate = glacialMask * alpineReliefGate;
    if (!(gate > 0.0)) {
        return {};
    }

    const double lapseRate = query.environmentalLapseRateKelvinPerMeter > 1.0e-4
                                 ? query.environmentalLapseRateKelvinPerMeter
                                 : fallbackEnvironmentalLapseRateKelvinPerMeter;
    const double equilibriumLineElevationMeters =
        query.macroBaseElevationMeters +
        (query.surfaceTemperatureKelvin - equilibriumLineTemperatureKelvin) / lapseRate;
    const DualScalar heightRelativeToEquilibriumLine{query.preElevationMeters - equilibriumLineElevationMeters,
                                                     query.preGradientEastNorth};
    const DualScalar cirqueEquilibriumLineBand = smoothStep(-350.0, 150.0, heightRelativeToEquilibriumLine);
    if (!(cirqueEquilibriumLineBand.value > 0.0)) {
        return {};
    }

    const AlpineCirqueFieldAccumulation field = evaluateAlpineCirqueLatticeField(worldPoint, radiusMeters, seed);
    if (!(field.sumWeightFirst.value > 0.0)) {
        return {};
    }

    // Elementary symmetric polynomials e2 (2-cirque arête divide) and e3 (3-cirque triple-junction pyramidal horn).
    const DualScalar pairOverlap = 0.5 * (field.sumWeightFirst * field.sumWeightFirst - field.sumWeightSecond);
    const DualScalar tripleOverlap =
        (1.0 / 6.0) * (field.sumWeightFirst * field.sumWeightFirst * field.sumWeightFirst -
                       3.0 * field.sumWeightFirst * field.sumWeightSecond + 2.0 * field.sumWeightThird);
    const DualScalar areteMask = smoothStep(0.05, 0.40, pairOverlap);
    const DualScalar hornMask =
        smoothStep(0.015, 0.11, tripleOverlap) * smoothStep(40.0, 420.0, heightRelativeToEquilibriumLine);

    const double bowlDepth = cirqueBaseBowlDepthMeters + cirqueAdditionalBowlDepthMeters * glacialMask;
    const double areteLift = areteCrestBaseLiftMeters + areteCrestAdditionalLiftMeters * glacialMask;
    const double hornLift = pyramidalHornBaseProminenceMeters + pyramidalHornAdditionalProminenceMeters * glacialMask;
    const DualScalar cirqueExcavation =
        (-bowlDepth) * field.bowlSignal * (1.0 - 0.85 * areteMask) - cirqueTarnOverdeepeningMeters * field.tarnSignal;
    cirqueWallWeightOut = std::clamp(gate * cirqueEquilibriumLineBand.value *
                                         std::max({field.headwallSignal.value, areteMask.value, hornMask.value}),
                                     0.0, 1.0);
    return (gate * cirqueEquilibriumLineBand) * (cirqueExcavation + areteLift * areteMask + hornLift * hornMask);
}

[[nodiscard]] DualScalar evaluateDrownedFjordsAndMoraines(const GlacialAndVolcanicReliefQuery& query,
                                                          const SphericalTangentFrame& frame,
                                                          const WarpedSpatialPoint& worldPoint, std::uint64_t seed,
                                                          double& cirqueWallWeightInOut,
                                                          double& moraineWeightOut) noexcept {
    DualScalar totalDelta{};
    const double glacialDepthMeters = std::max<double>(0.0, query.processSample.glacialErosionDepthMeters);
    const double fjordGate = query.hasNearbyWater ? smoothStep(fjordGlacialErosionLowerMeters,
                                                               fjordGlacialErosionUpperMeters, glacialDepthMeters)
                                                  : 0.0;
    if (fjordGate > 0.0) {
        const DualScalar heightAboveWater{query.preElevationMeters - query.waterSurfaceElevationMeters,
                                          query.preGradientEastNorth};
        const DualScalar coastBand =
            smoothStep(-360.0, -70.0, heightAboveWater) * (1.0 - smoothStep(420.0, 950.0, heightAboveWater));
        if (coastBand.value > 0.0) {
            const auto warpBasis =
                buildQuinticLatticeBasis(worldPoint.value, fjordWarpInverseWavelengthMeters, seed ^ fjordWarpSeedSalt);
            const DualScalar warpPrimary = evaluateQuinticChannel(warpBasis, 0U, worldPoint);
            const glm::dvec2 rawFlow =
                std::hypot(query.processSample.downhillFlowEast, query.processSample.downhillFlowNorth) > 1.0e-4
                    ? glm::dvec2{query.processSample.downhillFlowEast, query.processSample.downhillFlowNorth}
                    : -glm::dvec2{query.processSample.topographicGradientEast,
                                  query.processSample.topographicGradientNorth};
            const FluvialFlowMeanderFrame meander = buildFluvialFlowMeanderFrame(
                frame, worldPoint, warpBasis, warpPrimary, rawFlow, fjordChannelWavelengthMeters);
            const DualScalar channelNoise = evaluateAlongFlowFilteredTrunkNoise(
                meander.warpedPoint, meander.flowTangent, meander.flowWeight, meander.flowWeightGradient,
                seed ^ fjordChannelSeedSalt, fjordChannelWavelengthMeters, fjordChannelInverseWavelengthMeters);
            const DualScalar distance =
                evaluateCrease(channelNoise, fjordChannelCreaseFloor, fjordChannelInverseHalfWidth);
            if (distance.value < 1.0) {
                const DualScalar squared = distance * distance;
                const DualScalar troughCarve =
                    1.0 - (0.20 * squared * (2.0 - squared) + 0.80 * squared * squared * (3.0 - 2.0 * squared));
                const double targetSubmergedDepth =
                    fjordBaseSubmergedDepthMeters + fjordAdditionalSubmergedDepthMeters * fjordGate;
                const DualScalar rawNeeded = heightAboveWater + targetSubmergedDepth;
                const double smoothRoot = std::sqrt(rawNeeded.value * rawNeeded.value + 144.0);
                const DualScalar positiveNeeded{0.5 * (rawNeeded.value + smoothRoot),
                                                (0.5 * (1.0 + rawNeeded.value / smoothRoot)) *
                                                    rawNeeded.gradientEastNorth};
                const DualScalar excavation =
                    smoothCapPowerFour(positiveNeeded, {targetSubmergedDepth + 240.0, {0.0, 0.0}});
                // Submerged terminal moraine sill (5-15 km offshore along shelf depths -290..-35 m).
                const DualScalar sillBand =
                    smoothStep(-290.0, -170.0, heightAboveWater) * (1.0 - smoothStep(-120.0, -35.0, heightAboveWater));
                const DualScalar sillLift = (fjordTerminalSillPeakHeightMeters * fjordGate) * sillBand * troughCarve;
                totalDelta = totalDelta + (fjordGate * coastBand) * (sillLift - excavation * troughCarve);
                const double wallMask =
                    smoothStep(0.35, 0.65, distance.value) * (1.0 - smoothStep(0.75, 0.98, distance.value));
                cirqueWallWeightInOut = std::max(cirqueWallWeightInOut, fjordGate * coastBand.value * wallMask);
            }
        }
    }

    const double moraineGate =
        smoothStep(moraineGlacialErosionLowerMeters, moraineGlacialErosionUpperMeters, glacialDepthMeters) *
        (1.0 - smoothStep(0.15, 0.40, std::clamp<double>(query.processSample.equilibriumGlacierFraction, 0.0, 1.0))) *
        (1.0 - smoothStep(moraineGentleSlopeLowerGradient, moraineGentleSlopeUpperGradient,
                          std::max<double>(0.0, query.processSample.macroSlopeMagnitude)));
    if (moraineGate > 0.0) {
        const DualScalar subaerial =
            query.hasNearbyWater ? smoothStep(0.0, 12.0,
                                              DualScalar{query.preElevationMeters - query.waterSurfaceElevationMeters,
                                                         query.preGradientEastNorth})
                                 : DualScalar{1.0, {0.0, 0.0}};
        const DualScalar coarse =
            sampleQuinticNoise(worldPoint, moraineCoarseInverseWavelengthMeters, seed ^ moraineCoarseSeedSalt);
        const DualScalar fine =
            sampleQuinticNoise(worldPoint, moraineFineInverseWavelengthMeters, seed ^ moraineFineSeedSalt);
        const double amplitude = moraineBaseHalfAmplitudeMeters +
                                 moraineAdditionalHalfAmplitudeMeters * smoothStep(20.0, 240.0, glacialDepthMeters);
        totalDelta = totalDelta + (moraineGate * amplitude) * subaerial * (0.68 * coarse + 0.32 * fine);
        moraineWeightOut = std::clamp(moraineGate * subaerial.value, 0.0, 1.0);
    }
    return totalDelta;
}

} // namespace

GlacialAndVolcanicReliefSample evaluateGlacialAndVolcanicRelief(const GlacialAndVolcanicReliefQuery& query) noexcept {
    if (!isGlacialOrVolcanicReliefPotentiallyActive(query.processSample) ||
        !std::isfinite(query.surfaceTemperatureKelvin) || !std::isfinite(query.liquidMassFraction) ||
        !std::isfinite(query.preElevationMeters) || !std::isfinite(query.planetRadiusMeters) ||
        !(query.planetRadiusMeters > 0.0) || !(glm::dot(query.unitDirection, query.unitDirection) > 1.0e-12) ||
        query.surfaceTemperatureKelvin >= moltenTemperatureUpperKelvin ||
        query.liquidMassFraction >= moltenLiquidUpperFraction) {
        return {};
    }
    const double solidMask =
        (1.0 - smoothStep(moltenTemperatureLowerKelvin, moltenTemperatureUpperKelvin, query.surfaceTemperatureKelvin)) *
        (1.0 - smoothStep(moltenLiquidLowerFraction, moltenLiquidUpperFraction, query.liquidMassFraction));
    if (!(solidMask > 0.0)) {
        return {};
    }

    const double radiusMeters = std::max(query.planetRadiusMeters, 10'000.0);
    const SphericalTangentFrame frame = buildSphericalTangentFrame(query.unitDirection, radiusMeters);
    const WarpedSpatialPoint worldPoint{frame.normalUnit * radiusMeters, frame.eastUnit, frame.northUnit};
    const std::uint64_t seed = query.planetSeed != 0U ? query.planetSeed : defaultSeed;
    const double glacialMask =
        std::max(std::clamp<double>(query.processSample.equilibriumGlacierFraction, 0.0, 1.0),
                 smoothStep(glacialErosionActivationLowerMeters, glacialErosionActivationUpperMeters,
                            std::max<double>(0.0, query.processSample.glacialErosionDepthMeters)));

    double cirqueWallWeight = 0.0, moraineWeight = 0.0, volcanicConeWeight = 0.0, volcanicCalderaWeight = 0.0;
    DualScalar totalDelta{};
    if (glacialMask > 0.0) {
        totalDelta = totalDelta + evaluateAlpineCirquesAretesAndHorns(query, worldPoint, radiusMeters, glacialMask,
                                                                      seed, cirqueWallWeight);
        totalDelta = totalDelta +
                     evaluateDrownedFjordsAndMoraines(query, frame, worldPoint, seed, cirqueWallWeight, moraineWeight);
    }
    if (query.processSample.maficVolcanicEdificeThicknessMeters > static_cast<float>(maficShieldThicknessLowerMeters) ||
        query.processSample.felsicVolcanicEdificeThicknessMeters > static_cast<float>(felsicConeThicknessLowerMeters)) {
        totalDelta = totalDelta + evaluateConstructiveVolcanicEdifices(query, worldPoint, radiusMeters, seed,
                                                                       volcanicConeWeight, volcanicCalderaWeight);
    }
    const DualScalar finalDelta = solidMask * totalDelta;
    const bool active =
        finalDelta.value != 0.0 || glm::dot(finalDelta.gradientEastNorth, finalDelta.gradientEastNorth) > 0.0 ||
        cirqueWallWeight > 0.0 || moraineWeight > 0.0 || volcanicConeWeight > 0.0 || volcanicCalderaWeight > 0.0;
    if (!active) {
        return {};
    }
    return {
        .elevationDeltaMeters = finalDelta.value,
        .analyticalGradientEastNorth = finalDelta.gradientEastNorth,
        .exposedBedrockBoost = clampUnitFloat(
            std::max({0.90 * cirqueWallWeight, 0.85 * volcanicCalderaWeight, 0.45 * volcanicConeWeight}) * solidMask),
        .glacialCirqueWallWeight = clampUnitFloat(cirqueWallWeight * solidMask),
        .glacialMoraineWeight = clampUnitFloat(moraineWeight * solidMask),
        .volcanicConeWeight = clampUnitFloat(volcanicConeWeight * solidMask),
        .volcanicCalderaWeight = clampUnitFloat(volcanicCalderaWeight * solidMask),
        .applied = true};
}

} // namespace derivean::engine::surfaceExplorer
