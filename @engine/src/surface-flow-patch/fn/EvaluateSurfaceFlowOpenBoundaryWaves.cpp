#include "surface-flow-patch/fn/EvaluateSurfaceFlowOpenBoundaryWaves.hpp"

#include "column-hydrosphere/fn/EvaluateDispersiveOceanWaveSurface.hpp"
#include "surface-flow-patch/fn/AdvanceSurfaceFlowMomentumOperators.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceFlowPatch {
namespace {

constexpr double openBoundaryWaveSmoothRampDurationSeconds = 1.5;
constexpr double maximumBoundaryWaveTroughDepthFraction = 0.40;
constexpr double maximumBoundaryWaveCrestDepthFraction = 0.65;

[[nodiscard]] glm::dvec3 computeSphereTangentWaveDirectionUnit(glm::dvec3 surfaceDirectionUnit,
                                                               glm::dvec3 rawWaveDirectionUnit) noexcept {
    if (std::isfinite(rawWaveDirectionUnit.x) && std::isfinite(rawWaveDirectionUnit.y) &&
        std::isfinite(rawWaveDirectionUnit.z)) {
        const glm::dvec3 tangentWaveDirection =
            rawWaveDirectionUnit - surfaceDirectionUnit * glm::dot(rawWaveDirectionUnit, surfaceDirectionUnit);
        const double tangentLength = glm::length(tangentWaveDirection);
        if (tangentLength > 1.0e-12) {
            return tangentWaveDirection / tangentLength;
        }
    }
    const glm::dvec3 referenceAxis =
        std::abs(surfaceDirectionUnit.y) < 0.9 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{1.0, 0.0, 0.0};
    return glm::normalize(glm::cross(referenceAxis, surfaceDirectionUnit));
}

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

void evaluateOpenBoundaryOceanWaveCharacteristic(const LocalSurfaceFlowPatch& patch,
                                                 const simulation::surfaceFlow::SurfaceFlowCellState& cell,
                                                 std::size_t cellIndex, std::uint32_t row, std::uint32_t column,
                                                 std::uint8_t openSidesMask, double elapsedSeconds,
                                                 double waveCelerityMetersPerSecond, double& waveElevationMetersOut,
                                                 double& waveOutwardDischargeSquareMetersPerSecondOut) noexcept {
    waveElevationMetersOut = 0.0;
    waveOutwardDischargeSquareMetersPerSecondOut = 0.0;
    if (patch.fluidKind != surfaceExplorer::SurfaceFlowFluidKind::Water || !patch.enableOpenBoundaryOceanWaves ||
        !patch.oceanWaveForcing.valid || !(elapsedSeconds > 0.0) || !std::isfinite(elapsedSeconds) ||
        !(waveCelerityMetersPerSecond > 0.0) || openSidesMask == 0U || !patch.sharedGraph || patch.gridSideCells < 2U ||
        cellIndex >= patch.cellDirectionsUnit.size() ||
        !(cell.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters) ||
        !(patch.planetRadiusMeters > 0.0) || !(cell.gravityMetersPerSecondSquared > 0.0)) {
        return;
    }

    const double rampProgress = std::clamp(elapsedSeconds / openBoundaryWaveSmoothRampDurationSeconds, 0.0, 1.0);
    const double smoothRamp = rampProgress * rampProgress * (3.0 - 2.0 * rampProgress);
    const glm::dvec3 surfaceDirectionUnit = patch.cellDirectionsUnit[cellIndex];
    const double submergedAbyssalDepthMeters = cellIndex < patch.cellSubmergedAbyssalDepthsMeters.size()
                                                   ? std::max(0.0, patch.cellSubmergedAbyssalDepthsMeters[cellIndex])
                                                   : 0.0;
    const double localTotalWaterDepthMeters = cell.mobileDepthMeters + submergedAbyssalDepthMeters;
    const double resolvedGridFilterWidthMeters = std::max(2.0 * patch.cellSpacingMeters, 0.25);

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
                .planetSeed = surfaceExplorer::derivePlanetaryBasaltCrustSeed(patch.planetSeed),
                .filterWidthMeters = resolvedGridFilterWidthMeters,
                .seaIceConcentrationFraction = patch.oceanWaveForcing.seaIceConcentrationFraction,
                .seaIceThicknessMeters = patch.oceanWaveForcing.seaIceThicknessMeters,
                .marginalIcePenetrationMeters = patch.oceanWaveForcing.marginalIcePenetrationMeters,
                .floatingFloeDiameterMeters = 0.0,
            });
    if (!std::isfinite(waveSample.elevationDeltaMeters)) {
        return;
    }

    const double boundedWaveElevationMeters =
        smoothRamp * std::clamp(waveSample.elevationDeltaMeters,
                                -maximumBoundaryWaveTroughDepthFraction * cell.mobileDepthMeters,
                                maximumBoundaryWaveCrestDepthFraction * cell.mobileDepthMeters);
    const glm::dvec3 tangentWaveDirectionUnit =
        computeSphereTangentWaveDirectionUnit(surfaceDirectionUnit, patch.oceanWaveForcing.dominantWaveDirectionUnit);
    const double outwardDirectionProjection =
        computeCellOpenBoundaryOutwardProjection(patch, row, column, openSidesMask, tangentWaveDirectionUnit);
    waveElevationMetersOut = boundedWaveElevationMeters;
    waveOutwardDischargeSquareMetersPerSecondOut =
        waveCelerityMetersPerSecond * boundedWaveElevationMeters * outwardDirectionProjection;
}

} // namespace derivean::engine::surfaceFlowPatch
