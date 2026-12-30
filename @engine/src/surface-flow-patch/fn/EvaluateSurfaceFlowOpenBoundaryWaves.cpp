#include "surface-flow-patch/fn/EvaluateSurfaceFlowOpenBoundaryWaves.hpp"

#include "column-hydrosphere/fn/EvaluateDispersiveOceanWaveSurface.hpp"
#include "surface-flow-patch/fn/AdvanceSurfaceFlowMomentumOperators.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-relief/fn/DerivePlanetarySurfacePatternSeed.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceFlowPatch {
namespace {

constexpr double openBoundaryWaveSmoothRampDurationSeconds = 1.5;
constexpr double maximumBoundaryWaveTroughDepthFraction = 0.40;
constexpr double maximumBoundaryWaveCrestDepthFraction = 0.65;

} // namespace

void accumulatePatchOceanWaveForcingSample(
    const surfaceExplorer::OceanAndSeaIceSurfaceDecomposition& oceanDecomposition,
    PatchOceanWaveForcingState& accumulatorInOut, std::uint32_t& waveSampleCountInOut) noexcept {
    const double significantWaveHeightMeters = static_cast<double>(oceanDecomposition.oceanSignificantWaveHeightMeters);
    const double peakWavePeriodSeconds = static_cast<double>(oceanDecomposition.oceanPeakWavePeriodSeconds);
    if (!std::isfinite(significantWaveHeightMeters) || !(significantWaveHeightMeters > 1.0e-4) ||
        !std::isfinite(peakWavePeriodSeconds) || !(peakWavePeriodSeconds > 0.1)) {
        return;
    }
    accumulatorInOut.significantWaveHeightMeters += significantWaveHeightMeters;
    accumulatorInOut.peakWavePeriodSeconds += peakWavePeriodSeconds;
    const glm::dvec3 waveDirection{
        static_cast<double>(oceanDecomposition.oceanDominantWaveDirectionUnit.x),
        static_cast<double>(oceanDecomposition.oceanDominantWaveDirectionUnit.y),
        static_cast<double>(oceanDecomposition.oceanDominantWaveDirectionUnit.z),
    };
    if (std::isfinite(waveDirection.x) && std::isfinite(waveDirection.y) && std::isfinite(waveDirection.z)) {
        accumulatorInOut.dominantWaveDirectionUnit += waveDirection * significantWaveHeightMeters;
    }
    const double iceConcentration = static_cast<double>(oceanDecomposition.seaIceConcentrationFraction);
    const double iceThickness = static_cast<double>(oceanDecomposition.seaIceThicknessMeters);
    const double icePenetration = static_cast<double>(oceanDecomposition.marginalIcePenetrationMeters);
    if (std::isfinite(iceConcentration) && iceConcentration > 0.0) {
        accumulatorInOut.seaIceConcentrationFraction += iceConcentration;
    }
    if (std::isfinite(iceThickness) && iceThickness > 0.0) {
        accumulatorInOut.seaIceThicknessMeters += iceThickness;
    }
    if (std::isfinite(icePenetration) && icePenetration > 0.0) {
        accumulatorInOut.marginalIcePenetrationMeters += icePenetration;
    }
    ++waveSampleCountInOut;
}

void finalizePatchOceanWaveForcingState(PatchOceanWaveForcingState& stateInOut,
                                        std::uint32_t waveSampleCount) noexcept {
    if (waveSampleCount == 0U) {
        stateInOut = {};
        return;
    }
    const double inverseCount = 1.0 / static_cast<double>(waveSampleCount);
    stateInOut.significantWaveHeightMeters *= inverseCount;
    stateInOut.peakWavePeriodSeconds *= inverseCount;
    stateInOut.seaIceConcentrationFraction =
        std::clamp(stateInOut.seaIceConcentrationFraction * inverseCount, 0.0, 1.0);
    stateInOut.seaIceThicknessMeters = std::max(0.0, stateInOut.seaIceThicknessMeters * inverseCount);
    stateInOut.marginalIcePenetrationMeters = std::max(0.0, stateInOut.marginalIcePenetrationMeters * inverseCount);
    const double directionLength = glm::length(stateInOut.dominantWaveDirectionUnit);
    if (directionLength > 1.0e-12 && std::isfinite(directionLength)) {
        stateInOut.dominantWaveDirectionUnit /= directionLength;
    } else {
        stateInOut.dominantWaveDirectionUnit = glm::dvec3{0.0, 0.0, 0.0};
    }
    stateInOut.valid = std::isfinite(stateInOut.significantWaveHeightMeters) &&
                       stateInOut.significantWaveHeightMeters > 1.0e-4 &&
                       std::isfinite(stateInOut.peakWavePeriodSeconds) && stateInOut.peakWavePeriodSeconds > 0.1;
    if (!stateInOut.valid) {
        stateInOut = {};
    }
}

bool evaluateBoundedPatchOceanWaveCellSample(const LocalSurfaceFlowPatch& patch,
                                             const simulation::surfaceFlow::SurfaceFlowCellState& cell,
                                             std::size_t cellIndex, double elapsedSeconds,
                                             double& boundedElevationMetersOut,
                                             glm::dvec3& boundedWaveFluxWorldMetersOut) noexcept {
    boundedElevationMetersOut = 0.0;
    boundedWaveFluxWorldMetersOut = {0.0, 0.0, 0.0};
    if (patch.fluidKind != surfaceExplorer::SurfaceFlowFluidKind::Water || !patch.oceanWaveForcing.valid ||
        !std::isfinite(elapsedSeconds) || elapsedSeconds < 0.0 || cellIndex >= patch.cellDirectionsUnit.size() ||
        !(cell.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters) ||
        !(patch.planetRadiusMeters > 0.0) || !(cell.gravityMetersPerSecondSquared > 0.0)) {
        return false;
    }

    const glm::dvec3 surfaceDirectionUnit = patch.cellDirectionsUnit[cellIndex];
    const double submergedAbyssalDepthMeters = cellIndex < patch.cellSubmergedAbyssalDepthsMeters.size()
                                                   ? std::max(0.0, patch.cellSubmergedAbyssalDepthsMeters[cellIndex])
                                                   : 0.0;
    const double localTotalWaterDepthMeters = cell.mobileDepthMeters + submergedAbyssalDepthMeters;
    // 1.25 * cellSpacingMeters (2.5 m on 2 m grid) admits 12..25 m cross-sea wave components cleanly above Nyquist.
    const double resolvedGridFilterWidthMeters = std::max(1.25 * patch.cellSpacingMeters, 0.25);

    const simulation::columnHydrosphere::DispersiveOceanWaveSample waveSample =
        simulation::columnHydrosphere::evaluateDispersiveOceanWaveSurface(
            simulation::columnHydrosphere::DispersiveOceanWaveQuery{
                .surfaceDirectionUnit = {surfaceDirectionUnit.x, surfaceDirectionUnit.y, surfaceDirectionUnit.z},
                .planetRadiusMeters = patch.planetRadiusMeters,
                .surfaceGravityMetersPerSecondSquared = cell.gravityMetersPerSecondSquared,
                .localWaterDepthMeters = localTotalWaterDepthMeters,
                .significantWaveHeightMeters = patch.oceanWaveForcing.significantWaveHeightMeters,
                .peakWavePeriodSeconds = patch.oceanWaveForcing.peakWavePeriodSeconds,
                .dominantWaveDirectionUnit = {patch.oceanWaveForcing.dominantWaveDirectionUnit.x,
                                              patch.oceanWaveForcing.dominantWaveDirectionUnit.y,
                                              patch.oceanWaveForcing.dominantWaveDirectionUnit.z},
                .elapsedSeconds = elapsedSeconds,
                .planetSeed = surfaceExplorer::derivePlanetarySurfacePatternSeed(patch.planetSeed),
                .filterWidthMeters = resolvedGridFilterWidthMeters,
                .seaIceConcentrationFraction = patch.oceanWaveForcing.seaIceConcentrationFraction,
                .seaIceThicknessMeters = patch.oceanWaveForcing.seaIceThicknessMeters,
                .marginalIcePenetrationMeters = patch.oceanWaveForcing.marginalIcePenetrationMeters,
                .floatingFloeDiameterMeters = 0.0,
                .computeDirectionalWaveFlux = true,
            });
    if (!std::isfinite(waveSample.elevationDeltaMeters)) {
        return false;
    }

    boundedElevationMetersOut =
        std::clamp(waveSample.elevationDeltaMeters, -maximumBoundaryWaveTroughDepthFraction * cell.mobileDepthMeters,
                   maximumBoundaryWaveCrestDepthFraction * cell.mobileDepthMeters);
    glm::dvec3 boundedWaveFluxWorldMeters{
        waveSample.wavePropagationFluxWorldMeters.coordinateX,
        waveSample.wavePropagationFluxWorldMeters.coordinateY,
        waveSample.wavePropagationFluxWorldMeters.coordinateZ,
    };
    const double rawFluxMagnitudeMeters = glm::length(boundedWaveFluxWorldMeters);
    const double maximumFluxMagnitudeMeters =
        (waveSample.elevationDeltaMeters < 0.0 ? maximumBoundaryWaveTroughDepthFraction
                                               : maximumBoundaryWaveCrestDepthFraction) *
        cell.mobileDepthMeters;
    if (!std::isfinite(rawFluxMagnitudeMeters)) {
        boundedWaveFluxWorldMeters = glm::dvec3{0.0, 0.0, 0.0};
    } else if (rawFluxMagnitudeMeters > maximumFluxMagnitudeMeters && rawFluxMagnitudeMeters > 1.0e-12) {
        boundedWaveFluxWorldMeters *= (maximumFluxMagnitudeMeters / rawFluxMagnitudeMeters);
    }
    boundedWaveFluxWorldMetersOut = boundedWaveFluxWorldMeters;
    return true;
}

void evaluateOpenBoundaryOceanWaveCharacteristic(const LocalSurfaceFlowPatch& patch,
                                                 const simulation::surfaceFlow::SurfaceFlowCellState& cell,
                                                 std::size_t cellIndex, std::uint32_t row, std::uint32_t column,
                                                 std::uint8_t openSidesMask, double elapsedSeconds,
                                                 double waveCelerityMetersPerSecond, double& waveElevationMetersOut,
                                                 double& waveOutwardDischargeSquareMetersPerSecondOut) noexcept {
    waveElevationMetersOut = 0.0;
    waveOutwardDischargeSquareMetersPerSecondOut = 0.0;
    if (!patch.enableOpenBoundaryOceanWaves || !(elapsedSeconds > 0.0) || !(waveCelerityMetersPerSecond > 0.0) ||
        openSidesMask == 0U || !patch.sharedGraph || patch.gridSideCells < 2U) {
        return;
    }

    double boundedElevationMeters = 0.0;
    glm::dvec3 boundedWaveFluxWorldMeters{0.0, 0.0, 0.0};
    if (!evaluateBoundedPatchOceanWaveCellSample(patch, cell, cellIndex, elapsedSeconds, boundedElevationMeters,
                                                 boundedWaveFluxWorldMeters)) {
        return;
    }

    const double rampProgress = std::clamp(elapsedSeconds / openBoundaryWaveSmoothRampDurationSeconds, 0.0, 1.0);
    const double smoothRamp =
        patch.initializedWithAmbientOceanWaves ? 1.0 : (rampProgress * rampProgress * (3.0 - 2.0 * rampProgress));
    const double outwardFluxProjectionMeters = computeCellOpenBoundaryOutwardProjection(
        patch, row, column, openSidesMask, boundedWaveFluxWorldMeters * smoothRamp);
    waveElevationMetersOut = smoothRamp * boundedElevationMeters;
    waveOutwardDischargeSquareMetersPerSecondOut = waveCelerityMetersPerSecond * outwardFluxProjectionMeters;
}

} // namespace derivean::engine::surfaceFlowPatch
