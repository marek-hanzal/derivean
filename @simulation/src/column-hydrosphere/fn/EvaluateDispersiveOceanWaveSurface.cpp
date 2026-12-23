#include "column-hydrosphere/fn/EvaluateDispersiveOceanWaveSurface.hpp"

#include "column-hydrosphere/constant/OceanWindWaveConstants.hpp"
#include "column-hydrosphere/fn/OceanWaveSpectralQuadrature.hpp"
#include "column-hydrosphere/fn/OceanWaveSpectralSynthesis.hpp"
#include "column-hydrosphere/fn/OceanWaveStereographicCharts.hpp"
#include "math/fn/Smoothstep.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::columnHydrosphere {

DispersiveOceanWaveSample evaluateDispersiveOceanWaveSurface(const DispersiveOceanWaveQuery& query) noexcept {
    DispersiveOceanWaveSample result{};
    if (!std::isfinite(query.significantWaveHeightMeters) || !(query.significantWaveHeightMeters > 1.0e-4) ||
        !std::isfinite(query.peakWavePeriodSeconds) || !(query.peakWavePeriodSeconds > 0.1) ||
        !std::isfinite(query.localWaterDepthMeters) ||
        !(query.localWaterDepthMeters > minimumOceanWaveWaterDepthMeters) ||
        !std::isfinite(query.surfaceGravityMetersPerSecondSquared) ||
        !(query.surfaceGravityMetersPerSecondSquared > 0.0) || !std::isfinite(query.planetRadiusMeters) ||
        !(query.planetRadiusMeters > 0.0) || !std::isfinite(query.elapsedSeconds)) {
        return result;
    }

    const double depthMeters = query.localWaterDepthMeters;
    const double shorelineDepthTaper =
        depthMeters >= 0.35 ? 1.0 : math::evaluateSmoothStep(minimumOceanWaveWaterDepthMeters, 0.35, depthMeters);
    const double effectiveFilterWidth =
        (query.filterWidthMeters > 0.25 && std::isfinite(query.filterWidthMeters)) ? query.filterWidthMeters : 0.25;
    const bool applyIceAttenuation =
        (query.seaIceConcentrationFraction > 1.0e-4) && (query.marginalIcePenetrationMeters > 0.0) &&
        std::isfinite(query.seaIceConcentrationFraction) && std::isfinite(query.marginalIcePenetrationMeters);
    const bool applyFloeHeaveTransfer =
        (query.floatingFloeDiameterMeters > 0.0) && std::isfinite(query.floatingFloeDiameterMeters);

    thread_local detail::PreparedJonswapQuadratureCache quadratureCache{};
    const detail::OceanWaveSpectralTransferResult transfer = detail::evaluateOceanWaveSpectralTransfer(
        quadratureCache, query, effectiveFilterWidth, applyIceAttenuation, applyFloeHeaveTransfer);
    if (!transfer.valid) {
        return result;
    }

    const detail::OceanWaveCubeFaceEvaluationSet faceSet = detail::projectSpherePointToOceanWaveCubeFaces(
        query.surfaceDirectionUnit, query.dominantWaveDirectionUnit, query.planetRadiusMeters);
    if (faceSet.activeFaceCount == 0U) {
        return result;
    }

    const double amplitudeMultiplier = transfer.breakingAmplitudeScale * shorelineDepthTaper;
    const double effectiveSignificantHeightMeters = transfer.rawShoaledSignificantHeightMeters * amplitudeMultiplier;
    const double swellRootVarianceMeters = amplitudeMultiplier * transfer.swellRootVarianceMeters;
    const double chopRootVarianceMeters = amplitudeMultiplier * transfer.chopRootVarianceMeters;
    const double scaledElapsedTimeRootMeters = transfer.rootSurfaceGravity * query.elapsedSeconds;

    detail::OceanWaveThreadLocalWorkspace& workspace = detail::acquireThreadLocalOceanWaveWorkspace();
    const detail::OceanWaveTwoScaleAnalyticSample analyticSample = detail::evaluateTwoScaleDirectionalOceanWaveField(
        workspace, query.planetSeed, faceSet, transfer.peakWavenumberRadiansPerMeter, scaledElapsedTimeRootMeters,
        swellRootVarianceMeters > 1.0e-6, chopRootVarianceMeters > 1.0e-6);

    const double linearElevationMeters = swellRootVarianceMeters * analyticSample.swellElevationNormalized +
                                         chopRootVarianceMeters * analyticSample.chopElevationNormalized;
    const double hilbertConjugateMeters = swellRootVarianceMeters * analyticSample.swellHilbertNormalized +
                                          chopRootVarianceMeters * analyticSample.chopHilbertNormalized;

    // Narrowband Stokes (1847) / Tayfun (1980) 2nd-order nonlinear crest sharpening with exact zero mean.
    const double boundedStokesSteepnessCoefficient =
        std::min(0.5 * transfer.meanLocalWavenumber * transfer.meanStokesFactor,
                 maximumStokesSecondHarmonicAmplitudeRatio / std::max(0.5 * effectiveSignificantHeightMeters, 0.15));
    const double stokesSecondOrderMeters =
        boundedStokesSteepnessCoefficient *
        (linearElevationMeters * linearElevationMeters - hilbertConjugateMeters * hilbertConjugateMeters);
    double elevationDeltaMeters = linearElevationMeters + stokesSecondOrderMeters;

    const double minimumTroughMeters = -0.45 * depthMeters;
    const double maximumCrestMeters = std::max(0.75 * transfer.breakingLimitMeters, 0.25);
    elevationDeltaMeters = std::clamp(elevationDeltaMeters, minimumTroughMeters, maximumCrestMeters);

    const double depthBreakingRatio = transfer.breakingLimitMeters > 1.0e-6
                                          ? (transfer.rawShoaledSignificantHeightMeters / transfer.breakingLimitMeters)
                                          : 0.0;
    const double steepnessBreakingRatio = (transfer.meanLocalWavenumber * effectiveSignificantHeightMeters) /
                                          (std::numbers::pi * micheSteepnessBreakingCoefficient);
    double breakingFraction = 0.0;
    if (depthBreakingRatio > 0.65 || steepnessBreakingRatio > 0.45) {
        const double onsetBreakingStrength = std::max(math::evaluateSmoothStep(0.65, 1.05, depthBreakingRatio),
                                                      math::evaluateSmoothStep(0.45, 0.90, steepnessBreakingRatio));
        const double crestAlignment = math::evaluateSmoothStep(
            0.18, 0.72, elevationDeltaMeters / std::max(0.35 * effectiveSignificantHeightMeters, 0.08));
        // Smoothly suppress liquid whitecap breaking on solid floating sea-ice floes while keeping open leads active.
        const double openSurfaceFactor =
            applyFloeHeaveTransfer ? (1.0 - math::evaluateSmoothStep(0.5, 4.0, query.floatingFloeDiameterMeters)) : 1.0;
        breakingFraction =
            std::clamp(onsetBreakingStrength * crestAlignment * shorelineDepthTaper * openSurfaceFactor, 0.0, 1.0);
    }

    result.elevationDeltaMeters = elevationDeltaMeters;
    result.breakingFraction = breakingFraction;
    result.effectiveSignificantHeightMeters = effectiveSignificantHeightMeters;
    result.breakingHeightLimitMeters = transfer.breakingLimitMeters;
    return result;
}

} // namespace derivean::simulation::columnHydrosphere
