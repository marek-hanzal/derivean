#pragma once

#include "column-hydrosphere/constant/OceanWindWaveConstants.hpp"
#include "column-hydrosphere/fn/OceanWaveSpectralQuadrature.hpp"
#include "column-hydrosphere/fn/OceanWaveStereographicCharts.hpp"
#include "column-hydrosphere/schema/DispersiveOceanWaveEvaluation.hpp"
#include "math/fn/Smoothstep.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::columnHydrosphere::detail {

struct PreparedDispersiveOceanWaveState {
    bool valid = false;
    bool applyIceAttenuation = false;
    bool applyFloeHeaveTransfer = false;
    double depthMeters = 0.0;
    double shorelineDepthTaper = 0.0;
    double effectiveSignificantHeightMeters = 0.0;
    double swellRootVarianceMeters = 0.0;
    double chopRootVarianceMeters = 0.0;
    double scaledElapsedTimeRootMeters = 0.0;
    double boundedStokesSteepnessCoefficient = 0.0;
    OceanWaveSpectralTransferResult transfer{};
    OceanWaveCubeFaceEvaluationSet faceSet{};
};

// Shared single-owner query validation, JONSWAP spectral transfer, stereographic cube-face projection, and bounded
// Stokes 2nd-order steepness preparation used by both pointwise CPU evaluation and 64x64 GPU wave tile export.
[[nodiscard]] inline PreparedDispersiveOceanWaveState prepareDispersiveOceanWaveState(
    const DispersiveOceanWaveQuery& query) noexcept {
    PreparedDispersiveOceanWaveState prepared{};
    if (!std::isfinite(query.significantWaveHeightMeters) || !(query.significantWaveHeightMeters > 1.0e-4) ||
        !std::isfinite(query.peakWavePeriodSeconds) || !(query.peakWavePeriodSeconds > 0.1) ||
        !std::isfinite(query.localWaterDepthMeters) ||
        !(query.localWaterDepthMeters > minimumOceanWaveWaterDepthMeters) ||
        !std::isfinite(query.surfaceGravityMetersPerSecondSquared) ||
        !(query.surfaceGravityMetersPerSecondSquared > 0.0) || !std::isfinite(query.planetRadiusMeters) ||
        !(query.planetRadiusMeters > 0.0) || !std::isfinite(query.elapsedSeconds)) {
        return prepared;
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

    thread_local PreparedJonswapQuadratureCache quadratureCache{};
    const OceanWaveSpectralTransferResult transfer = evaluateOceanWaveSpectralTransfer(
        quadratureCache, query, effectiveFilterWidth, applyIceAttenuation, applyFloeHeaveTransfer);
    if (!transfer.valid) {
        return prepared;
    }

    const OceanWaveCubeFaceEvaluationSet faceSet = projectSpherePointToOceanWaveCubeFaces(
        query.surfaceDirectionUnit, query.dominantWaveDirectionUnit, query.planetRadiusMeters);
    if (faceSet.activeFaceCount == 0U) {
        return prepared;
    }

    const double amplitudeMultiplier = transfer.breakingAmplitudeScale * shorelineDepthTaper;
    const double effectiveSignificantHeightMeters = transfer.rawShoaledSignificantHeightMeters * amplitudeMultiplier;
    const double swellRootVarianceMeters = amplitudeMultiplier * transfer.swellRootVarianceMeters;
    const double chopRootVarianceMeters = amplitudeMultiplier * transfer.chopRootVarianceMeters;
    // Narrowband Stokes (1847) / Tayfun (1980) 2nd-order nonlinear crest sharpening coefficient with exact zero mean.
    const double boundedStokesSteepnessCoefficient =
        std::min(0.5 * transfer.meanLocalWavenumber * transfer.meanStokesFactor,
                 maximumStokesSecondHarmonicAmplitudeRatio / std::max(0.5 * effectiveSignificantHeightMeters, 0.15));

    prepared.valid = true;
    prepared.applyIceAttenuation = applyIceAttenuation;
    prepared.applyFloeHeaveTransfer = applyFloeHeaveTransfer;
    prepared.depthMeters = depthMeters;
    prepared.shorelineDepthTaper = shorelineDepthTaper;
    prepared.effectiveSignificantHeightMeters = effectiveSignificantHeightMeters;
    prepared.swellRootVarianceMeters = swellRootVarianceMeters;
    prepared.chopRootVarianceMeters = chopRootVarianceMeters;
    // Exact linear Airy (1845) shallow-water dispersion slowing sqrt(tanh(k_p * d)): bit-exact 1.0 in deep water
    // (k_p * d >> 1) and converges to c = sqrt(g * d) in shallow water (k_p * d << 1).
    const double shallowDispersionFactor =
        std::sqrt(std::tanh(std::max(transfer.peakWavenumberRadiansPerMeter * depthMeters, 1.0e-4)));
    prepared.scaledElapsedTimeRootMeters = transfer.rootSurfaceGravity * shallowDispersionFactor * query.elapsedSeconds;
    prepared.boundedStokesSteepnessCoefficient = boundedStokesSteepnessCoefficient;
    prepared.transfer = transfer;
    prepared.faceSet = faceSet;
    return prepared;
}

} // namespace derivean::simulation::columnHydrosphere::detail
