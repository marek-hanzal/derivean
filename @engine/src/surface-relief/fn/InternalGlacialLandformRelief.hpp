#pragma once

#include "surface-relief/fn/EvaluateGlacialAndVolcanicRelief.hpp"
#include "surface-relief/fn/InternalFluvialValleyProfile.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::engine::surfaceExplorer::detail::glacialVolcanic {

// Evaluates ELA-localized alpine glacial cirques, knife-edge arêtes, and triple-junction pyramidal horns
// (Brozovic et al. 1997; Barr & Spagnolo 2015; docs/credits.md).
[[nodiscard]] inline DualScalar evaluateAlpineCirquesAretesAndHorns(const GlacialAndVolcanicReliefQuery& query,
                                                                    const WarpedSpatialPoint& worldPoint,
                                                                    double radiusMeters, double glacialMask,
                                                                    std::uint64_t seed,
                                                                    double& cirqueWallWeightOut) noexcept {
    using namespace fluvial;
    namespace constants = surfaceExplorer::glacialVolcanic;
    const double macroSlope =
        std::max<double>(query.processSample.macroSlopeMagnitude, query.processSample.topographicReliefSlope);
    const double thickenedCrustGate =
        smoothStep(28'000.0, 44'000.0, std::max<double>(0.0, query.processSample.crustalThicknessMeters));
    const double alpineReliefGate = std::max(
        smoothStep(constants::cirqueAlpineSlopeLowerGradient, constants::cirqueAlpineSlopeUpperGradient, macroSlope),
        thickenedCrustGate * smoothStep(constants::cirqueAlpineElevationLowerMeters,
                                        constants::cirqueAlpineElevationUpperMeters,
                                        query.macroBaseElevationMeters - query.waterSurfaceElevationMeters));
    const double gate = glacialMask * alpineReliefGate;
    if (!(gate > 0.0)) {
        return {};
    }
    const double clampedWetDomain = std::clamp(query.wetDomainWeight, 0.0, 1.0);
    const DualScalar heightAboveWater{query.preElevationMeters - query.waterSurfaceElevationMeters,
                                      query.preGradientEastNorth};
    const DualScalar subaerialGate = clampedWetDomain > 0.0
                                         ? (1.0 - clampedWetDomain * (1.0 - smoothStep(-40.0, 20.0, heightAboveWater)))
                                         : DualScalar{1.0, {0.0, 0.0}};
    if (!(subaerialGate.value > 0.0)) {
        return {};
    }
    const double lapseRate = query.environmentalLapseRateKelvinPerMeter > 1.0e-4
                                 ? query.environmentalLapseRateKelvinPerMeter
                                 : constants::fallbackEnvironmentalLapseRateKelvinPerMeter;
    const double equilibriumLineElevationMeters =
        query.macroBaseElevationMeters +
        (query.surfaceTemperatureKelvin - constants::equilibriumLineTemperatureKelvin) / lapseRate;
    const DualScalar heightRelativeToEquilibriumLine{query.preElevationMeters - equilibriumLineElevationMeters,
                                                     query.preGradientEastNorth};
    const DualScalar upperAlpineZone = smoothStep(-350.0, 150.0, heightRelativeToEquilibriumLine);
    if (!(upperAlpineZone.value > 0.0)) {
        return {};
    }
    const DualScalar cirqueFloorBand = smoothStep(-260.0, 40.0, heightRelativeToEquilibriumLine) *
                                       (1.0 - smoothStep(260.0, 750.0, heightRelativeToEquilibriumLine));
    const AlpineCirqueFieldAccumulation field = evaluateAlpineCirqueLatticeField(worldPoint, radiusMeters, seed);
    if (!(field.sumWeightFirst.value > 0.0)) {
        return {};
    }
    const DualScalar pairOverlap = 0.5 * (field.sumWeightFirst * field.sumWeightFirst - field.sumWeightSecond);
    const DualScalar tripleOverlap =
        (1.0 / 6.0) * (field.sumWeightFirst * field.sumWeightFirst * field.sumWeightFirst -
                       3.0 * field.sumWeightFirst * field.sumWeightSecond + 2.0 * field.sumWeightThird);
    const DualScalar areteMask = smoothStep(0.05, 0.40, pairOverlap);
    const DualScalar hornMask =
        smoothStep(0.015, 0.11, tripleOverlap) * smoothStep(40.0, 420.0, heightRelativeToEquilibriumLine);
    const double bowlDepth =
        constants::cirqueBaseBowlDepthMeters + constants::cirqueAdditionalBowlDepthMeters * glacialMask;
    const double areteLift =
        constants::areteCrestBaseLiftMeters + constants::areteCrestAdditionalLiftMeters * glacialMask;
    const double hornLift =
        constants::pyramidalHornBaseProminenceMeters + constants::pyramidalHornAdditionalProminenceMeters * glacialMask;
    const DualScalar cirqueExcavation = cirqueFloorBand * ((-bowlDepth) * field.bowlSignal * (1.0 - 0.85 * areteMask) -
                                                           constants::cirqueTarnOverdeepeningMeters * field.tarnSignal);
    const DualScalar alpineLift = upperAlpineZone * (areteLift * areteMask + hornLift * hornMask);
    cirqueWallWeightOut =
        std::clamp(gate * subaerialGate.value *
                       std::max({cirqueFloorBand.value * field.headwallSignal.value,
                                 upperAlpineZone.value * areteMask.value, upperAlpineZone.value * hornMask.value}),
                   0.0, 1.0);
    return (gate * subaerialGate) * (cirqueExcavation + alpineLift);
}

// Evaluates drowned coastal glacial fjords with submerged terminal moraine sills and deglaciated hummocky moraines
// (MacGregor et al. 2000; Cuffey & Paterson 2010; docs/credits.md).
[[nodiscard]] inline DualScalar evaluateDrownedFjordsAndMoraines(const GlacialAndVolcanicReliefQuery& query,
                                                                 const fluvial::SphericalTangentFrame& frame,
                                                                 const WarpedSpatialPoint& worldPoint,
                                                                 std::uint64_t seed, double& cirqueWallWeightInOut,
                                                                 double& moraineWeightOut) noexcept {
    using namespace fluvial;
    namespace constants = surfaceExplorer::glacialVolcanic;
    DualScalar totalDelta{};
    const double glacialDepthMeters = std::max<double>(0.0, query.processSample.glacialErosionDepthMeters);
    const double fjordGate = smoothStep(0.02, 0.12, std::clamp(query.wetWeightSum, 0.0, 1.0)) *
                             smoothStep(constants::fjordGlacialErosionLowerMeters,
                                        constants::fjordGlacialErosionUpperMeters, glacialDepthMeters);
    if (fjordGate > 0.0) {
        const DualScalar heightAboveWater{query.preElevationMeters - query.waterSurfaceElevationMeters,
                                          query.preGradientEastNorth};
        const DualScalar coastBand =
            smoothStep(-360.0, -70.0, heightAboveWater) * (1.0 - smoothStep(420.0, 950.0, heightAboveWater));
        if (coastBand.value > 0.0) {
            const auto warpBasis = buildQuinticLatticeBasis(
                worldPoint.value, constants::fjordWarpInverseWavelengthMeters, seed ^ constants::fjordWarpSeedSalt);
            const DualScalar warpPrimary = evaluateQuinticChannel(warpBasis, 0U, worldPoint);
            const glm::dvec2 downhillFlow{query.processSample.downhillFlowEast, query.processSample.downhillFlowNorth};
            const glm::dvec2 fallbackSlopeFlow{-query.processSample.topographicGradientEast,
                                               -query.processSample.topographicGradientNorth};
            const double downhillWeight = smoothStep(0.01, 0.06, glm::length(downhillFlow));
            const glm::dvec2 rawFlow = downhillWeight * downhillFlow + (1.0 - downhillWeight) * fallbackSlopeFlow;
            const FluvialFlowMeanderFrame meander = buildFluvialFlowMeanderFrame(
                frame, worldPoint, warpBasis, warpPrimary, rawFlow, constants::fjordChannelWavelengthMeters);
            const DualScalar channelNoise = evaluateAlongFlowFilteredTrunkNoise(
                meander.warpedPoint, meander.flowTangent, meander.flowWeight, meander.flowWeightGradient,
                seed ^ constants::fjordChannelSeedSalt, constants::fjordChannelWavelengthMeters,
                constants::fjordChannelInverseWavelengthMeters);
            const DualScalar distance = evaluateCrease(channelNoise, constants::fjordChannelCreaseFloor,
                                                       constants::fjordChannelInverseHalfWidth);
            if (distance.value < 1.0) {
                const DualScalar squared = distance * distance;
                const DualScalar troughCarve =
                    1.0 - (0.20 * squared * (2.0 - squared) + 0.80 * squared * squared * (3.0 - 2.0 * squared));
                const double targetSubmergedDepth = constants::fjordBaseSubmergedDepthMeters +
                                                    constants::fjordAdditionalSubmergedDepthMeters * fjordGate;
                const DualScalar rawNeeded = heightAboveWater + targetSubmergedDepth;
                const double smoothRoot = std::sqrt(rawNeeded.value * rawNeeded.value + 144.0);
                const DualScalar positiveNeeded{0.5 * (rawNeeded.value + smoothRoot),
                                                (0.5 * (1.0 + rawNeeded.value / smoothRoot)) *
                                                    rawNeeded.gradientEastNorth};
                const DualScalar excavation =
                    smoothCapPowerFour(positiveNeeded, {targetSubmergedDepth + 240.0, {0.0, 0.0}});
                const DualScalar sillBand =
                    smoothStep(-290.0, -170.0, heightAboveWater) * (1.0 - smoothStep(-120.0, -35.0, heightAboveWater));
                const DualScalar sillLift =
                    (constants::fjordTerminalSillPeakHeightMeters * fjordGate) * sillBand * troughCarve;
                totalDelta = totalDelta + (fjordGate * coastBand) * (sillLift - excavation * troughCarve);
                const double wallMask =
                    smoothStep(0.35, 0.65, distance.value) * (1.0 - smoothStep(0.75, 0.98, distance.value));
                cirqueWallWeightInOut = std::max(cirqueWallWeightInOut, fjordGate * coastBand.value * wallMask);
            }
        }
    }
    const double moraineGate =
        smoothStep(constants::moraineGlacialErosionLowerMeters, constants::moraineGlacialErosionUpperMeters,
                   glacialDepthMeters) *
        (1.0 - smoothStep(0.15, 0.40, std::clamp<double>(query.processSample.equilibriumGlacierFraction, 0.0, 1.0))) *
        (1.0 - smoothStep(constants::moraineGentleSlopeLowerGradient, constants::moraineGentleSlopeUpperGradient,
                          std::max<double>(0.0, query.processSample.macroSlopeMagnitude)));
    if (moraineGate > 0.0) {
        const double clampedWetDomain = std::clamp(query.wetDomainWeight, 0.0, 1.0);
        const DualScalar heightAboveWater{query.preElevationMeters - query.waterSurfaceElevationMeters,
                                          query.preGradientEastNorth};
        const DualScalar subaerial = clampedWetDomain > 0.0
                                         ? (1.0 - clampedWetDomain * (1.0 - smoothStep(0.0, 12.0, heightAboveWater)))
                                         : DualScalar{1.0, {0.0, 0.0}};
        const DualScalar coarse = sampleQuinticNoise(worldPoint, constants::moraineCoarseInverseWavelengthMeters,
                                                     seed ^ constants::moraineCoarseSeedSalt);
        const DualScalar fine = sampleQuinticNoise(worldPoint, constants::moraineFineInverseWavelengthMeters,
                                                   seed ^ constants::moraineFineSeedSalt);
        const double amplitude =
            constants::moraineBaseHalfAmplitudeMeters +
            constants::moraineAdditionalHalfAmplitudeMeters * smoothStep(20.0, 240.0, glacialDepthMeters);
        totalDelta = totalDelta + (moraineGate * amplitude) * subaerial * (0.68 * coarse + 0.32 * fine);
        moraineWeightOut = std::clamp(moraineGate * subaerial.value, 0.0, 1.0);
    }
    return totalDelta;
}

} // namespace derivean::engine::surfaceExplorer::detail::glacialVolcanic
