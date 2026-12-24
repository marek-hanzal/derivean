#include "column-hydrosphere/fn/EvaluateDispersiveOceanWaveSurface.hpp"

#include "column-hydrosphere/constant/OceanWindWaveConstants.hpp"
#include "column-hydrosphere/fn/OceanWaveSpectralSynthesis.hpp"
#include "column-hydrosphere/fn/OceanWaveSpectrumTileBuilder.hpp"
#include "column-hydrosphere/fn/PrepareDispersiveOceanWaveEvaluation.hpp"
#include "math/fn/Smoothstep.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::columnHydrosphere {
namespace {

// Pulls back stereographic (+u, +v) axes to an exact orthonormal world sphere-tangent basis at surfaceDirectionUnit.
void computeConformalStereographicTangentBasis(const detail::OceanWaveCubeFaceBasis& faceBasis,
                                               const core::Vector3Double& surfaceDirectionUnit,
                                               core::Vector3Double& horizontalTangentWorldOut,
                                               core::Vector3Double& verticalTangentWorldOut) noexcept {
    const double normalCosine = core::computeDotProduct(surfaceDirectionUnit, faceBasis.normalUnit);
    const double horizontalProjection = core::computeDotProduct(surfaceDirectionUnit, faceBasis.horizontalTangentUnit);
    const double verticalProjection = core::computeDotProduct(surfaceDirectionUnit, faceBasis.verticalTangentUnit);
    const double inverseDenominator = 1.0 / std::max(1.0 + normalCosine, 0.25);
    const core::Vector3Double combinedNormalAndPoint = core::addVectors(faceBasis.normalUnit, surfaceDirectionUnit);
    horizontalTangentWorldOut =
        core::subtractVectors(faceBasis.horizontalTangentUnit,
                              core::scaleVector(combinedNormalAndPoint, horizontalProjection * inverseDenominator));
    verticalTangentWorldOut =
        core::subtractVectors(faceBasis.verticalTangentUnit,
                              core::scaleVector(combinedNormalAndPoint, verticalProjection * inverseDenominator));
}

// Evaluates the 2D multi-directional wave propagation flux vector sum (k_hat * eta_k) [m] directly from the cached
// 64x64 analytic Hilbert-conjugate grids via finite differences normalized by each scale's exact RMS wavenumber.
[[nodiscard]] core::Vector3Double evaluateDirectionalWavePropagationFluxWorldMeters(
    detail::OceanWaveThreadLocalWorkspace& workspace, const DispersiveOceanWaveQuery& query,
    const detail::PreparedDispersiveOceanWaveState& prepared, double stokesSecondOrderMeters,
    double maximumFluxMagnitudeMeters) noexcept {
    const core::Vector3Double normalizedSurfaceDirection = core::normalizeVector(query.surfaceDirectionUnit);
    const bool sampleSwell = prepared.swellRootVarianceMeters > 1.0e-6;
    const bool sampleChop = prepared.chopRootVarianceMeters > 1.0e-6;
    const double swellRootMeanSquareWavenumber =
        sampleSwell
            ? detail::computeOceanWaveScaleRootMeanSquareWavenumber(0U, prepared.transfer.peakWavenumberRadiansPerMeter)
            : 0.0;
    const double chopRootMeanSquareWavenumber =
        sampleChop
            ? detail::computeOceanWaveScaleRootMeanSquareWavenumber(1U, prepared.transfer.peakWavenumberRadiansPerMeter)
            : 0.0;
    constexpr double swellProbeOffsetMeters =
        0.05 * (detail::oceanWavePatchLengthsMeters[0U] / static_cast<double>(detail::oceanWaveGridResolution));
    constexpr double chopProbeOffsetMeters =
        0.05 * (detail::oceanWavePatchLengthsMeters[1U] / static_cast<double>(detail::oceanWaveGridResolution));

    const auto sampleSingleFaceScale = [&](const detail::OceanWaveCubeFaceProjection& baseProjection,
                                           double offsetHorizontalMeters, double offsetVerticalMeters,
                                           bool evaluateSwell, bool evaluateChop) noexcept {
        detail::OceanWaveCubeFaceEvaluationSet singleFaceSet{};
        singleFaceSet.activeFaceCount = 1U;
        singleFaceSet.faces[0U] = baseProjection;
        singleFaceSet.faces[0U].blendWeight = 1.0;
        singleFaceSet.faces[0U].horizontalCoordinateMeters += offsetHorizontalMeters;
        singleFaceSet.faces[0U].verticalCoordinateMeters += offsetVerticalMeters;
        return detail::evaluateTwoScaleDirectionalOceanWaveField(
            workspace, query.planetSeed, singleFaceSet, prepared.transfer.peakWavenumberRadiansPerMeter,
            prepared.scaledElapsedTimeRootMeters, evaluateSwell, evaluateChop);
    };

    core::Vector3Double totalFluxWorldMeters{};
    for (std::size_t faceSlot = 0U; faceSlot < prepared.faceSet.activeFaceCount; ++faceSlot) {
        const detail::OceanWaveCubeFaceProjection& projection = prepared.faceSet.faces[faceSlot];
        double stereographicFluxHorizontalMeters = 0.0;
        double stereographicFluxVerticalMeters = 0.0;
        if (sampleSwell && swellRootMeanSquareWavenumber > 1.0e-9) {
            const double scaleFactor =
                prepared.swellRootVarianceMeters / (2.0 * swellProbeOffsetMeters * swellRootMeanSquareWavenumber);
            const double hilbertPlusHorizontal =
                sampleSingleFaceScale(projection, swellProbeOffsetMeters, 0.0, true, false).swellHilbertNormalized;
            const double hilbertMinusHorizontal =
                sampleSingleFaceScale(projection, -swellProbeOffsetMeters, 0.0, true, false).swellHilbertNormalized;
            const double hilbertPlusVertical =
                sampleSingleFaceScale(projection, 0.0, swellProbeOffsetMeters, true, false).swellHilbertNormalized;
            const double hilbertMinusVertical =
                sampleSingleFaceScale(projection, 0.0, -swellProbeOffsetMeters, true, false).swellHilbertNormalized;
            stereographicFluxHorizontalMeters += (hilbertPlusHorizontal - hilbertMinusHorizontal) * scaleFactor;
            stereographicFluxVerticalMeters += (hilbertPlusVertical - hilbertMinusVertical) * scaleFactor;
        }
        if (sampleChop && chopRootMeanSquareWavenumber > 1.0e-9) {
            const double scaleFactor =
                prepared.chopRootVarianceMeters / (2.0 * chopProbeOffsetMeters * chopRootMeanSquareWavenumber);
            const double hilbertPlusHorizontal =
                sampleSingleFaceScale(projection, chopProbeOffsetMeters, 0.0, false, true).chopHilbertNormalized;
            const double hilbertMinusHorizontal =
                sampleSingleFaceScale(projection, -chopProbeOffsetMeters, 0.0, false, true).chopHilbertNormalized;
            const double hilbertPlusVertical =
                sampleSingleFaceScale(projection, 0.0, chopProbeOffsetMeters, false, true).chopHilbertNormalized;
            const double hilbertMinusVertical =
                sampleSingleFaceScale(projection, 0.0, -chopProbeOffsetMeters, false, true).chopHilbertNormalized;
            stereographicFluxHorizontalMeters += (hilbertPlusHorizontal - hilbertMinusHorizontal) * scaleFactor;
            stereographicFluxVerticalMeters += (hilbertPlusVertical - hilbertMinusVertical) * scaleFactor;
        }
        core::Vector3Double faceHorizontalTangentWorld{};
        core::Vector3Double faceVerticalTangentWorld{};
        computeConformalStereographicTangentBasis(detail::oceanWaveCubeFaceBases[projection.faceIndex],
                                                  normalizedSurfaceDirection, faceHorizontalTangentWorld,
                                                  faceVerticalTangentWorld);
        const core::Vector3Double faceFluxWorld =
            core::addVectors(core::scaleVector(faceHorizontalTangentWorld, stereographicFluxHorizontalMeters),
                             core::scaleVector(faceVerticalTangentWorld, stereographicFluxVerticalMeters));
        totalFluxWorldMeters =
            core::addVectors(totalFluxWorldMeters, core::scaleVector(faceFluxWorld, projection.blendWeight));
    }

    if (std::isfinite(stokesSecondOrderMeters) && stokesSecondOrderMeters != 0.0) {
        const core::Vector3Double tangentWindUnit =
            detail::computeOrthogonalTangentWindUnit(normalizedSurfaceDirection, query.dominantWaveDirectionUnit);
        totalFluxWorldMeters =
            core::addVectors(totalFluxWorldMeters, core::scaleVector(tangentWindUnit, stokesSecondOrderMeters));
    }
    const double fluxMagnitudeSquared = core::computeDotProduct(totalFluxWorldMeters, totalFluxWorldMeters);
    if (!std::isfinite(fluxMagnitudeSquared)) {
        return {};
    }
    if (maximumFluxMagnitudeMeters > 0.0 &&
        fluxMagnitudeSquared > maximumFluxMagnitudeMeters * maximumFluxMagnitudeMeters) {
        totalFluxWorldMeters =
            core::scaleVector(totalFluxWorldMeters, maximumFluxMagnitudeMeters / std::sqrt(fluxMagnitudeSquared));
    }
    return totalFluxWorldMeters;
}

} // namespace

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
    if (query.computeDirectionalWaveFlux) {
        result.wavePropagationFluxWorldMeters = evaluateDirectionalWavePropagationFluxWorldMeters(
            workspace, query, prepared, stokesSecondOrderMeters, std::max(-minimumTroughMeters, maximumCrestMeters));
    }
    return result;
}

} // namespace derivean::simulation::columnHydrosphere
