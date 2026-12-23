#include "column-hydrosphere/fn/EvaluateDispersiveOceanWaveSurface.hpp"

#include "column-hydrosphere/constant/OceanWindWaveConstants.hpp"
#include "column-hydrosphere/fn/EvaluateJonswapSeaStateLaws.hpp"
#include "column-hydrosphere/fn/EvaluateWaveIceInteraction.hpp"
#include "column-hydrosphere/fn/OceanWaveSpectralBasis.hpp"
#include "math/fn/Smoothstep.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <hwy/contrib/math/math-inl.h>
#include <hwy/highway.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>

namespace derivean::simulation::columnHydrosphere {
namespace {

void accumulateWaveSuperpositionHighway(const float* phasesRadians, const float* amplitudesMeters,
                                        std::size_t componentCount, double& linearElevationMetersOut,
                                        double& hilbertConjugateMetersOut) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::ScalableTag<float> floatTag;
    const std::size_t laneCount = highway::Lanes(floatTag);
    auto linearAccumulator = highway::Zero(floatTag);
    auto hilbertAccumulator = highway::Zero(floatTag);
    std::size_t index = 0U;
    for (; index + laneCount <= componentCount; index += laneCount) {
        const auto phaseVector = highway::LoadU(floatTag, phasesRadians + index);
        const auto amplitudeVector = highway::LoadU(floatTag, amplitudesMeters + index);
        highway::Vec<decltype(floatTag)> sineVector{}, cosineVector{};
        highway::SinCos(floatTag, phaseVector, sineVector, cosineVector);
        linearAccumulator = highway::MulAdd(amplitudeVector, cosineVector, linearAccumulator);
        hilbertAccumulator = highway::MulAdd(amplitudeVector, sineVector, hilbertAccumulator);
    }
    double linearSum = static_cast<double>(highway::ReduceSum(floatTag, linearAccumulator));
    double hilbertSum = static_cast<double>(highway::ReduceSum(floatTag, hilbertAccumulator));
    for (; index < componentCount; ++index) {
        const double amplitude = static_cast<double>(amplitudesMeters[index]);
        const double phase = static_cast<double>(phasesRadians[index]);
        linearSum += amplitude * std::cos(phase);
        hilbertSum += amplitude * std::sin(phase);
    }
    linearElevationMetersOut = linearSum;
    hilbertConjugateMetersOut = hilbertSum;
}

} // namespace

DispersiveOceanWaveSample evaluateDispersiveOceanWaveSurface(const DispersiveOceanWaveQuery& query) noexcept {
    DispersiveOceanWaveSample result{};
    if (!std::isfinite(query.significantWaveHeightMeters) || !(query.significantWaveHeightMeters > 1.0e-4) ||
        !std::isfinite(query.peakWavePeriodSeconds) || !(query.peakWavePeriodSeconds > 0.1) ||
        !std::isfinite(query.localWaterDepthMeters) ||
        !(query.localWaterDepthMeters > minimumOceanWaveWaterDepthMeters) ||
        !std::isfinite(query.surfaceGravityMetersPerSecondSquared) ||
        !(query.surfaceGravityMetersPerSecondSquared > 0.0) || !std::isfinite(query.planetRadiusMeters) ||
        !(query.planetRadiusMeters > 0.0)) {
        return result;
    }

    const double gravity = query.surfaceGravityMetersPerSecondSquared;
    const double depthMeters = query.localWaterDepthMeters;
    const double shorelineDepthTaper = math::evaluateSmoothStep(minimumOceanWaveWaterDepthMeters, 0.35, depthMeters);
    const double effectiveFilterWidth = std::max(query.filterWidthMeters, 0.25);

    thread_local detail::PreparedOceanWaveFrameTable frameTable{};
    detail::ensurePreparedOceanWaveFrameTable(frameTable, query.planetSeed, gravity, query.planetRadiusMeters,
                                              query.elapsedSeconds);

    const double peakAngularFrequency =
        std::clamp((2.0 * std::numbers::pi) / query.peakWavePeriodSeconds,
                   0.45 * frameTable.minimumBandAngularFrequency, 2.2 * frameTable.maximumBandAngularFrequency);

    thread_local detail::PreparedJonswapBandCache jonswapCache{};
    detail::ensurePreparedJonswapBandCache(jonswapCache, frameTable, peakAngularFrequency, gravity,
                                           effectiveFilterWidth);

    const double targetDeepVarianceSquareMeters =
        (query.significantWaveHeightMeters * query.significantWaveHeightMeters) / 16.0;
    const bool applyIceAttenuation =
        std::isfinite(query.seaIceConcentrationFraction) && query.seaIceConcentrationFraction > 1.0e-4 &&
        std::isfinite(query.marginalIcePenetrationMeters) && query.marginalIcePenetrationMeters > 0.0;
    const bool applyFloeHeaveTransfer =
        std::isfinite(query.floatingFloeDiameterMeters) && query.floatingFloeDiameterMeters > 0.0;
    std::array<double, oceanWaveSpectralBandCount> bandEffectiveGain{};
    double shoaledVarianceSquareMeters = 0.0, energyWeightedLocalWavenumber = 0.0, energyWeightedStokesFactor = 0.0;
    for (std::size_t bandIndex = 0U; bandIndex < oceanWaveSpectralBandCount; ++bandIndex) {
        const double bandShare = jonswapCache.bandShare[bandIndex];
        if (!(bandShare > 1.0e-9)) {
            continue;
        }
        const double deepWavenumber = frameTable.bandDeepWavenumber[bandIndex];
        double localWavenumber = deepWavenumber, shoalingGain = 1.0, stokesFactor = 1.0;
        // For k * d >= 12, tanh(k * d) agrees with 1.0 to 10+ digits so deep-water asymptotes are exact.
        if (deepWavenumber * depthMeters < 12.0) {
            localWavenumber = solveFentonMcKeeWavenumberRadiansPerMeter(frameTable.bandAngularFrequency[bandIndex],
                                                                        depthMeters, gravity);
            evaluateShallowBandShoalingAndStokes(localWavenumber, depthMeters, shoalingGain, stokesFactor);
        }
        double effectiveGain = shoalingGain;
        if (applyIceAttenuation) {
            effectiveGain *= evaluateMeylanIceAmplitudeTransmission(
                frameTable.bandAngularFrequency[bandIndex], query.seaIceConcentrationFraction,
                query.seaIceThicknessMeters, query.marginalIcePenetrationMeters);
        }
        if (applyFloeHeaveTransfer) {
            effectiveGain *= evaluateSquireRigidFloeHeaveTransfer(localWavenumber, query.floatingFloeDiameterMeters);
        }
        bandEffectiveGain[bandIndex] = effectiveGain;
        const double shoaledBandVariance = targetDeepVarianceSquareMeters * bandShare * effectiveGain * effectiveGain;
        shoaledVarianceSquareMeters += shoaledBandVariance;
        energyWeightedLocalWavenumber += shoaledBandVariance * localWavenumber;
        energyWeightedStokesFactor += shoaledBandVariance * stokesFactor;
    }
    if (!(shoaledVarianceSquareMeters > 1.0e-12)) {
        return result;
    }

    const core::Vector3Double normalizedWindUnit = core::computeVectorLength(query.dominantWaveDirectionUnit) > 1.0e-6
                                                       ? core::normalizeVector(query.dominantWaveDirectionUnit)
                                                       : core::Vector3Double{1.0, 0.0, 0.0};
    const double surfaceWindDot = core::computeDotProduct(query.surfaceDirectionUnit, normalizedWindUnit);

    std::array<std::size_t, detail::icosahedralDirectionCount> activeDirectionIndices{};
    std::array<double, detail::icosahedralDirectionCount> activeDirectionNormalDots{};
    std::array<double, detail::icosahedralDirectionCount> activeDirectionWeights{};
    std::size_t activeDirectionCount = 0U;
    double totalDirectionWeight = 0.0;

    const auto appendActiveDirection = [&](std::size_t directionIndex, double signedNormalDot, double halfCosineSquared,
                                           double tangentWindowSquared) noexcept {
        const double weight = tangentWindowSquared * halfCosineSquared * halfCosineSquared;
        if (weight > 0.0) {
            activeDirectionIndices[activeDirectionCount] = directionIndex;
            activeDirectionNormalDots[activeDirectionCount] = signedNormalDot;
            activeDirectionWeights[activeDirectionCount] = weight;
            totalDirectionWeight += weight;
            ++activeDirectionCount;
        }
    };
    // Exploit the 6 antipodal pairs of the icosahedral basis (axis[2p + 1] == -axis[2p]) to halve dot products.
    for (std::size_t pairIndex = 0U; pairIndex < detail::icosahedralDirectionCount; pairIndex += 2U) {
        const core::Vector3Double& basisAxis = frameTable.inverseRotatedBasisAxes[pairIndex];
        const double normalDot = core::computeDotProduct(query.surfaceDirectionUnit, basisAxis);
        const double tangentLengthSquared = std::max(0.0, 1.0 - normalDot * normalDot);
        if (tangentLengthSquared <= 0.3025) {
            continue;
        }
        const double tangentLength = std::sqrt(tangentLengthSquared);
        const double tangentWindow = math::evaluateSmoothStep(0.55, 0.85, tangentLength);
        const double tangentWindowSquared = tangentWindow * tangentWindow;
        const double windAxisDot = core::computeDotProduct(normalizedWindUnit, basisAxis);
        const double windCosine = std::clamp((windAxisDot - normalDot * surfaceWindDot) / tangentLength, -1.0, 1.0);
        // Longuet-Higgins, Cartwright & Smith (1963) directional spreading cos^(2s)(theta / 2) with s = 2.
        appendActiveDirection(pairIndex, normalDot, 0.5 * (1.0 + windCosine), tangentWindowSquared);
        appendActiveDirection(pairIndex + 1U, -normalDot, 0.5 * (1.0 - windCosine), tangentWindowSquared);
    }
    if (!(totalDirectionWeight > 1.0e-12) || activeDirectionCount == 0U) {
        return result;
    }

    const double meanLocalWavenumber = energyWeightedLocalWavenumber / shoaledVarianceSquareMeters;
    const double meanStokesFactor = energyWeightedStokesFactor / shoaledVarianceSquareMeters;
    const double rawShoaledSignificantHeightMeters = 4.0 * std::sqrt(shoaledVarianceSquareMeters);
    const double breakingLimitMeters = evaluateMcCowanMicheBreakingHeightMeters(meanLocalWavenumber, depthMeters);
    const double breakingAmplitudeScale =
        (breakingLimitMeters > 0.0 && rawShoaledSignificantHeightMeters > breakingLimitMeters)
            ? (breakingLimitMeters / rawShoaledSignificantHeightMeters)
            : 1.0;
    const double effectiveSignificantHeightMeters =
        rawShoaledSignificantHeightMeters * breakingAmplitudeScale * shorelineDepthTaper;

    std::array<double, oceanWaveSpectralBandCount> bandAmplitudeMeters{};
    const double commonAmplitudeScale =
        std::sqrt(2.0 * targetDeepVarianceSquareMeters) * breakingAmplitudeScale * shorelineDepthTaper;
    for (std::size_t bandIndex = 0U; bandIndex < oceanWaveSpectralBandCount; ++bandIndex) {
        const double bandShare = jonswapCache.bandShare[bandIndex];
        bandAmplitudeMeters[bandIndex] =
            bandShare > 1.0e-9 ? (commonAmplitudeScale * std::sqrt(bandShare) * bandEffectiveGain[bandIndex]) : 0.0;
    }

    const double inverseTotalDirectionWeight = 1.0 / totalDirectionWeight;
    std::array<float, detail::oceanWaveComponentCount> componentPhasesRadians{}, componentAmplitudesMeters{};
    std::size_t componentCount = 0U;

    for (std::size_t activeSlot = 0U; activeSlot < activeDirectionCount; ++activeSlot) {
        const std::size_t directionIndex = activeDirectionIndices[activeSlot];
        const double directionRootShare = std::sqrt(activeDirectionWeights[activeSlot] * inverseTotalDirectionWeight);
        const double normalDot = activeDirectionNormalDots[activeSlot];
        const std::size_t directionOffset = directionIndex * oceanWaveSpectralBandCount;
        for (std::size_t bandIndex = 0U; bandIndex < oceanWaveSpectralBandCount; ++bandIndex) {
            const double amplitudeMeters = bandAmplitudeMeters[bandIndex] * directionRootShare;
            if (!(amplitudeMeters > 5.0e-4)) {
                continue;
            }
            const std::size_t flatIndex = directionOffset + bandIndex;
            const double rawPhase = frameTable.componentScaledRadius[flatIndex] * normalDot +
                                    frameTable.componentTimePhaseRadians[flatIndex];
            componentPhasesRadians[componentCount] = static_cast<float>(detail::reduceWavePhaseRadians(rawPhase));
            componentAmplitudesMeters[componentCount] = static_cast<float>(amplitudeMeters);
            ++componentCount;
        }
    }

    double linearElevationMeters = 0.0;
    double hilbertConjugateMeters = 0.0;
    accumulateWaveSuperpositionHighway(componentPhasesRadians.data(), componentAmplitudesMeters.data(), componentCount,
                                       linearElevationMeters, hilbertConjugateMeters);

    // Narrowband Stokes (1847) / Tayfun (1980) 2nd-order nonlinear crest sharpening with exact zero mean.
    const double boundedStokesSteepnessCoefficient =
        std::min(0.5 * meanLocalWavenumber * meanStokesFactor,
                 maximumStokesSecondHarmonicAmplitudeRatio / std::max(0.5 * effectiveSignificantHeightMeters, 0.15));
    const double stokesSecondOrderMeters =
        boundedStokesSteepnessCoefficient *
        (linearElevationMeters * linearElevationMeters - hilbertConjugateMeters * hilbertConjugateMeters);
    double elevationDeltaMeters = linearElevationMeters + stokesSecondOrderMeters;

    const double minimumTroughMeters = -0.45 * depthMeters;
    const double maximumCrestMeters = std::max(0.75 * breakingLimitMeters, 0.25);
    elevationDeltaMeters = std::clamp(elevationDeltaMeters, minimumTroughMeters, maximumCrestMeters);

    const double depthBreakingRatio =
        breakingLimitMeters > 1.0e-6 ? (rawShoaledSignificantHeightMeters / breakingLimitMeters) : 0.0;
    const double steepnessBreakingRatio = (meanLocalWavenumber * effectiveSignificantHeightMeters) /
                                          (std::numbers::pi * micheSteepnessBreakingCoefficient);
    const double onsetBreakingStrength = std::max(math::evaluateSmoothStep(0.65, 1.05, depthBreakingRatio),
                                                  math::evaluateSmoothStep(0.45, 0.90, steepnessBreakingRatio));
    const double crestAlignment = math::evaluateSmoothStep(
        0.18, 0.72, elevationDeltaMeters / std::max(0.35 * effectiveSignificantHeightMeters, 0.08));

    // Smoothly suppress liquid whitecap breaking on solid floating sea-ice floes while keeping open leads active.
    const double openSurfaceFactor =
        applyFloeHeaveTransfer ? (1.0 - math::evaluateSmoothStep(0.5, 4.0, query.floatingFloeDiameterMeters)) : 1.0;
    result.elevationDeltaMeters = elevationDeltaMeters;
    result.breakingFraction =
        std::clamp(onsetBreakingStrength * crestAlignment * shorelineDepthTaper * openSurfaceFactor, 0.0, 1.0);
    result.effectiveSignificantHeightMeters = effectiveSignificantHeightMeters;
    result.breakingHeightLimitMeters = breakingLimitMeters;
    return result;
}

} // namespace derivean::simulation::columnHydrosphere
