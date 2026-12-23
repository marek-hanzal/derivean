#include "column-hydrosphere/fn/EvaluateDispersiveOceanWaveSurface.hpp"

#include "column-hydrosphere/constant/OceanWindWaveConstants.hpp"
#include "column-hydrosphere/fn/OceanWaveSpectralSynthesis.hpp"
#include "column-hydrosphere/fn/PrepareDispersiveOceanWaveEvaluation.hpp"
#include "math/fn/Smoothstep.hpp"

#include <algorithm>
#include <numbers>

namespace derivean::simulation::columnHydrosphere {

DispersiveOceanWaveSample evaluateDispersiveOceanWaveSurface(const DispersiveOceanWaveQuery& query) noexcept {
    DispersiveOceanWaveSample result{};
    const detail::PreparedDispersiveOceanWaveState prepared = detail::prepareDispersiveOceanWaveState(query);
    if (!prepared.valid) {
        return result;
    }

    detail::OceanWaveThreadLocalWorkspace& workspace = detail::acquireThreadLocalOceanWaveWorkspace();
    const detail::OceanWaveTwoScaleAnalyticSample analyticSample = detail::evaluateTwoScaleDirectionalOceanWaveField(
        workspace, query.planetSeed, prepared.faceSet, prepared.transfer.peakWavenumberRadiansPerMeter,
        prepared.scaledElapsedTimeRootMeters, prepared.swellRootVarianceMeters > 1.0e-6,
        prepared.chopRootVarianceMeters > 1.0e-6);

    const double linearElevationMeters = prepared.swellRootVarianceMeters * analyticSample.swellElevationNormalized +
                                         prepared.chopRootVarianceMeters * analyticSample.chopElevationNormalized;
    const double hilbertConjugateMeters = prepared.swellRootVarianceMeters * analyticSample.swellHilbertNormalized +
                                          prepared.chopRootVarianceMeters * analyticSample.chopHilbertNormalized;

    const double stokesSecondOrderMeters =
        prepared.boundedStokesSteepnessCoefficient *
        (linearElevationMeters * linearElevationMeters - hilbertConjugateMeters * hilbertConjugateMeters);
    double elevationDeltaMeters = linearElevationMeters + stokesSecondOrderMeters;

    const double minimumTroughMeters = -0.45 * prepared.depthMeters;
    const double maximumCrestMeters = std::max(0.75 * prepared.transfer.breakingLimitMeters, 0.25);
    elevationDeltaMeters = std::clamp(elevationDeltaMeters, minimumTroughMeters, maximumCrestMeters);

    const double depthBreakingRatio =
        prepared.transfer.breakingLimitMeters > 1.0e-6
            ? (prepared.transfer.rawShoaledSignificantHeightMeters / prepared.transfer.breakingLimitMeters)
            : 0.0;
    const double steepnessBreakingRatio =
        (prepared.transfer.meanLocalWavenumber * prepared.effectiveSignificantHeightMeters) /
        (std::numbers::pi * micheSteepnessBreakingCoefficient);
    double breakingFraction = 0.0;
    if (depthBreakingRatio > 0.65 || steepnessBreakingRatio > 0.45) {
        const double onsetBreakingStrength = std::max(math::evaluateSmoothStep(0.65, 1.05, depthBreakingRatio),
                                                      math::evaluateSmoothStep(0.45, 0.90, steepnessBreakingRatio));
        const double crestAlignment = math::evaluateSmoothStep(
            0.18, 0.72, elevationDeltaMeters / std::max(0.35 * prepared.effectiveSignificantHeightMeters, 0.08));
        // Smoothly suppress liquid whitecap breaking on solid floating sea-ice floes while keeping open leads active.
        const double openSurfaceFactor =
            prepared.applyFloeHeaveTransfer
                ? (1.0 - math::evaluateSmoothStep(0.5, 4.0, query.floatingFloeDiameterMeters))
                : 1.0;
        breakingFraction = std::clamp(
            onsetBreakingStrength * crestAlignment * prepared.shorelineDepthTaper * openSurfaceFactor, 0.0, 1.0);
    }

    result.elevationDeltaMeters = elevationDeltaMeters;
    result.breakingFraction = breakingFraction;
    result.effectiveSignificantHeightMeters = prepared.effectiveSignificantHeightMeters;
    result.breakingHeightLimitMeters = prepared.transfer.breakingLimitMeters;
    return result;
}

} // namespace derivean::simulation::columnHydrosphere
