#pragma once

#include "column-hydrosphere/constant/OceanWindWaveConstants.hpp"
#include "column-hydrosphere/fn/EvaluateJonswapSeaStateLaws.hpp"
#include "column-hydrosphere/fn/EvaluateWaveIceInteraction.hpp"
#include "column-hydrosphere/fn/OceanWaveShallowTransferTable.hpp"
#include "column-hydrosphere/fn/OceanWaveSpectralSynthesis.hpp"
#include "column-hydrosphere/schema/DispersiveOceanWaveEvaluation.hpp"
#include "math/fn/Smoothstep.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>

namespace derivean::simulation::columnHydrosphere::detail {

struct PreparedJonswapQuadratureCache {
    bool initialized = false;
    double requestedPeakPeriodSeconds = 0.0;
    double surfaceGravityMetersPerSecondSquared = 0.0;
    double filterWidthMeters = 0.0;
    double rootSurfaceGravity = 0.0;
    double peakWavenumberRadiansPerMeter = 0.0;
    std::array<double, spectralQuadratureBandCount> bandAngularFrequency{};
    std::array<double, spectralQuadratureBandCount> filteredBandShare{};
    double deepSwellRootShare = 0.0;
    double deepChopRootShare = 0.0;
    double deepFilteredRootShare = 0.0;
    double deepMeanWavenumber = 0.0;
    double deepSteepnessBreakingLimitMeters = 0.0;
    PreparedShallowDepthTransferTable shallowTransferTable{};
};

struct OceanWaveSpectralTransferResult {
    bool valid = false;
    double rawShoaledSignificantHeightMeters = 0.0;
    double breakingLimitMeters = 0.0;
    double breakingAmplitudeScale = 1.0;
    double swellRootVarianceMeters = 0.0;
    double chopRootVarianceMeters = 0.0;
    double meanLocalWavenumber = 0.0;
    double meanStokesFactor = 1.0;
    double peakWavenumberRadiansPerMeter = 0.0;
    double rootSurfaceGravity = 0.0;
};

inline void ensurePreparedJonswapQuadratureCache(PreparedJonswapQuadratureCache& cache, double peakWavePeriodSeconds,
                                                 double surfaceGravityMetersPerSecondSquared,
                                                 double effectiveFilterWidthMeters) noexcept {
    if (cache.initialized && cache.requestedPeakPeriodSeconds == peakWavePeriodSeconds &&
        cache.surfaceGravityMetersPerSecondSquared == surfaceGravityMetersPerSecondSquared &&
        cache.filterWidthMeters == effectiveFilterWidthMeters) {
        return;
    }
    const SpectralQuadratureGeometry& geometry = getSpectralQuadratureGeometry();
    const double rootGravity = std::sqrt(surfaceGravityMetersPerSecondSquared);
    const double minimumBandAngularFrequency = rootGravity * std::sqrt(geometry.deepWavenumberRadiansPerMeter.front());
    const double maximumBandAngularFrequency = rootGravity * std::sqrt(geometry.deepWavenumberRadiansPerMeter.back());
    const double peakAngularFrequency =
        std::clamp((2.0 * std::numbers::pi) / peakWavePeriodSeconds, 0.45 * minimumBandAngularFrequency,
                   2.2 * maximumBandAngularFrequency);

    std::array<double, spectralQuadratureBandCount> unfilteredEnergy{};
    double totalUnfilteredEnergy = 0.0;
    for (std::size_t bandIndex = 0U; bandIndex < spectralQuadratureBandCount; ++bandIndex) {
        const double angularFrequency =
            std::sqrt(surfaceGravityMetersPerSecondSquared * geometry.deepWavenumberRadiansPerMeter[bandIndex]);
        cache.bandAngularFrequency[bandIndex] = angularFrequency;
        // Log-spaced wavelength integration weight: S(omega) * d(omega) = S(omega) * omega * d(ln omega).
        const double bandEnergy =
            evaluateJonswapSpectralShape(angularFrequency, peakAngularFrequency, jonswapPeakEnhancementGamma) *
            angularFrequency;
        unfilteredEnergy[bandIndex] = bandEnergy;
        totalUnfilteredEnergy += bandEnergy;
    }

    const double inverseTotal = totalUnfilteredEnergy > 1.0e-24 ? (1.0 / totalUnfilteredEnergy) : 0.0;
    double swellShareSum = 0.0;
    double chopShareSum = 0.0;
    double weightedWavenumberSum = 0.0;
    for (std::size_t bandIndex = 0U; bandIndex < spectralQuadratureBandCount; ++bandIndex) {
        const double wavelengthMeters = geometry.deepWavelengthMeters[bandIndex];
        const double nyquistAttenuation =
            1.0 -
            math::evaluateSmoothStep(0.28 * wavelengthMeters, 0.45 * wavelengthMeters, effectiveFilterWidthMeters);
        // Normalize against total unfiltered spectrum so coarse Nyquist filtering attenuates unresolved energy.
        const double filteredShare = unfilteredEnergy[bandIndex] * inverseTotal * nyquistAttenuation;
        cache.filteredBandShare[bandIndex] = filteredShare;
        swellShareSum += filteredShare * geometry.swellPartitionWeight[bandIndex];
        chopShareSum += filteredShare * geometry.chopPartitionWeight[bandIndex];
        weightedWavenumberSum += filteredShare * geometry.deepWavenumberRadiansPerMeter[bandIndex];
    }

    const double totalFilteredShare = swellShareSum + chopShareSum;
    cache.requestedPeakPeriodSeconds = peakWavePeriodSeconds;
    cache.surfaceGravityMetersPerSecondSquared = surfaceGravityMetersPerSecondSquared;
    cache.filterWidthMeters = effectiveFilterWidthMeters;
    cache.rootSurfaceGravity = rootGravity;
    cache.peakWavenumberRadiansPerMeter =
        (peakAngularFrequency * peakAngularFrequency) / surfaceGravityMetersPerSecondSquared;
    cache.deepSwellRootShare = std::sqrt(std::max(swellShareSum, 0.0));
    cache.deepChopRootShare = std::sqrt(std::max(chopShareSum, 0.0));
    cache.deepFilteredRootShare = std::sqrt(std::max(totalFilteredShare, 0.0));
    cache.deepMeanWavenumber = totalFilteredShare > 1.0e-18 ? (weightedWavenumberSum / totalFilteredShare) : 0.0;
    cache.deepSteepnessBreakingLimitMeters =
        cache.deepMeanWavenumber > 1.0e-12
            ? ((2.0 * std::numbers::pi * micheSteepnessBreakingCoefficient) / cache.deepMeanWavenumber)
            : 0.0;
    cache.shallowTransferTable.populatedKnots.fill(0U);
    cache.initialized = true;
}

[[nodiscard]] inline bool evaluateExactBandQuadratureSpectralTransfer(
    const PreparedJonswapQuadratureCache& quadratureCache, const DispersiveOceanWaveQuery& query,
    bool applyIceAttenuation, bool applyFloeHeaveTransfer, OceanWaveSpectralTransferResult& transferInOut) noexcept {
    const SpectralQuadratureGeometry& geometry = getSpectralQuadratureGeometry();
    const double gravity = query.surfaceGravityMetersPerSecondSquared;
    const double depthMeters = query.localWaterDepthMeters;
    const double targetDeepVarianceSquareMeters =
        (query.significantWaveHeightMeters * query.significantWaveHeightMeters) / 16.0;
    double swellVarianceSquareMeters = 0.0;
    double chopVarianceSquareMeters = 0.0;
    double energyWeightedLocalWavenumber = 0.0;
    double energyWeightedStokesFactor = 0.0;
    for (std::size_t bandIndex = 0U; bandIndex < spectralQuadratureBandCount; ++bandIndex) {
        const double bandShare = quadratureCache.filteredBandShare[bandIndex];
        if (!(bandShare > 1.0e-12)) {
            continue;
        }
        const double deepWavenumber = geometry.deepWavenumberRadiansPerMeter[bandIndex];
        const double angularFrequency = quadratureCache.bandAngularFrequency[bandIndex];
        double localWavenumber = deepWavenumber;
        double shoalingGain = 1.0;
        double stokesFactor = 1.0;
        if (deepWavenumber * depthMeters < 12.0) {
            localWavenumber = solveFentonMcKeeWavenumberRadiansPerMeter(angularFrequency, depthMeters, gravity);
            evaluateShallowBandShoalingAndStokes(localWavenumber, depthMeters, shoalingGain, stokesFactor);
        }
        double effectiveGain = shoalingGain;
        if (applyIceAttenuation) {
            effectiveGain *=
                evaluateMeylanIceAmplitudeTransmission(angularFrequency, query.seaIceConcentrationFraction,
                                                       query.seaIceThicknessMeters, query.marginalIcePenetrationMeters);
        }
        if (applyFloeHeaveTransfer) {
            effectiveGain *= evaluateSquireRigidFloeHeaveTransfer(localWavenumber, query.floatingFloeDiameterMeters);
        }
        const double bandVariance = targetDeepVarianceSquareMeters * bandShare * effectiveGain * effectiveGain;
        swellVarianceSquareMeters += bandVariance * geometry.swellPartitionWeight[bandIndex];
        chopVarianceSquareMeters += bandVariance * geometry.chopPartitionWeight[bandIndex];
        energyWeightedLocalWavenumber += bandVariance * localWavenumber;
        energyWeightedStokesFactor += bandVariance * stokesFactor;
    }
    const double totalVarianceSquareMeters = swellVarianceSquareMeters + chopVarianceSquareMeters;
    if (!(totalVarianceSquareMeters > 1.0e-12)) {
        return false;
    }
    transferInOut.meanLocalWavenumber = energyWeightedLocalWavenumber / totalVarianceSquareMeters;
    transferInOut.meanStokesFactor = energyWeightedStokesFactor / totalVarianceSquareMeters;
    transferInOut.rawShoaledSignificantHeightMeters = 4.0 * std::sqrt(totalVarianceSquareMeters);
    transferInOut.swellRootVarianceMeters = std::sqrt(std::max(swellVarianceSquareMeters, 0.0));
    transferInOut.chopRootVarianceMeters = std::sqrt(std::max(chopVarianceSquareMeters, 0.0));
    transferInOut.breakingLimitMeters =
        evaluateMcCowanMicheBreakingHeightMeters(transferInOut.meanLocalWavenumber, depthMeters);
    return true;
}

[[nodiscard]] inline OceanWaveSpectralTransferResult evaluateOceanWaveSpectralTransfer(
    PreparedJonswapQuadratureCache& quadratureCache, const DispersiveOceanWaveQuery& query,
    double effectiveFilterWidthMeters, bool applyIceAttenuation, bool applyFloeHeaveTransfer) noexcept {
    OceanWaveSpectralTransferResult transfer{};
    const double gravity = query.surfaceGravityMetersPerSecondSquared;
    const double depthMeters = query.localWaterDepthMeters;
    ensurePreparedJonswapQuadratureCache(quadratureCache, query.peakWavePeriodSeconds, gravity,
                                         effectiveFilterWidthMeters);

    // When swell is suppressed (chop-only dynamic corners, k >= oceanWaveCrossoverLowerWavenumber = 2*pi/36 m),
    // tanh(k * d) >= 0.999988 once k_lower * d >= 6.0 (d >= ~34.4 m vs 489 m), avoiding ~17,000 coastal tanh calls.
    const bool deepOpenWaterFastPath =
        !applyIceAttenuation && !applyFloeHeaveTransfer &&
        (query.suppressResolvedSwellScale ? (oceanWaveCrossoverLowerWavenumber * depthMeters >= 6.0)
                                          : (minimumSpectralDeepWavenumberRadiansPerMeter * depthMeters >= 12.0));
    transfer.peakWavenumberRadiansPerMeter = quadratureCache.peakWavenumberRadiansPerMeter;
    transfer.rootSurfaceGravity = quadratureCache.rootSurfaceGravity;

    if (deepOpenWaterFastPath) {
        if (!(quadratureCache.deepFilteredRootShare > 1.0e-6)) {
            return transfer;
        }
        const double rootDeepVarianceMeters = 0.25 * query.significantWaveHeightMeters;
        transfer.rawShoaledSignificantHeightMeters =
            query.significantWaveHeightMeters * quadratureCache.deepFilteredRootShare;
        transfer.swellRootVarianceMeters = rootDeepVarianceMeters * quadratureCache.deepSwellRootShare;
        transfer.chopRootVarianceMeters = rootDeepVarianceMeters * quadratureCache.deepChopRootShare;
        transfer.meanLocalWavenumber = quadratureCache.deepMeanWavenumber;
        transfer.breakingLimitMeters =
            std::min(mccowanDepthBreakingRatio * depthMeters, quadratureCache.deepSteepnessBreakingLimitMeters);
    } else if (!applyIceAttenuation && !applyFloeHeaveTransfer && depthMeters >= minimumShallowLookupDepthMeters &&
               depthMeters <= maximumShallowLookupDepthMeters) {
        const OceanWaveShallowTransferKnot interpolated = interpolateShallowTransferFromLookupTable(
            quadratureCache.shallowTransferTable, quadratureCache.filteredBandShare, depthMeters);
        const double totalShare = interpolated.swellShare + interpolated.chopShare;
        const double targetDeepVarianceSquareMeters =
            (query.significantWaveHeightMeters * query.significantWaveHeightMeters) / 16.0;
        const double totalVarianceSquareMeters = targetDeepVarianceSquareMeters * totalShare;
        if (!(totalVarianceSquareMeters > 1.0e-12)) {
            return transfer;
        }
        const double rootDeepVarianceMeters = 0.25 * query.significantWaveHeightMeters;
        transfer.meanLocalWavenumber = interpolated.wavenumberShare / totalShare;
        transfer.meanStokesFactor = interpolated.stokesShare / totalShare;
        transfer.rawShoaledSignificantHeightMeters =
            query.significantWaveHeightMeters * std::sqrt(std::max(totalShare, 0.0));
        transfer.swellRootVarianceMeters = rootDeepVarianceMeters * std::sqrt(std::max(interpolated.swellShare, 0.0));
        transfer.chopRootVarianceMeters = rootDeepVarianceMeters * std::sqrt(std::max(interpolated.chopShare, 0.0));
        transfer.breakingLimitMeters =
            std::max(0.0, std::min(mccowanDepthBreakingRatio * depthMeters, interpolated.steepnessBreakingLimitMeters));
    } else if (!evaluateExactBandQuadratureSpectralTransfer(quadratureCache, query, applyIceAttenuation,
                                                            applyFloeHeaveTransfer, transfer)) {
        return transfer;
    }

    transfer.breakingAmplitudeScale = (transfer.breakingLimitMeters > 0.0 &&
                                       transfer.rawShoaledSignificantHeightMeters > transfer.breakingLimitMeters)
                                          ? (transfer.breakingLimitMeters / transfer.rawShoaledSignificantHeightMeters)
                                          : 1.0;
    transfer.valid = true;
    return transfer;
}

} // namespace derivean::simulation::columnHydrosphere::detail
