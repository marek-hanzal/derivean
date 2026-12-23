#include "surface-relief/fn/EvaluateObstacleAwareWaterWaveOverlay.hpp"

#include "column-hydrosphere/fn/EvaluateDispersiveOceanWaveSurface.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::engine::surfaceExplorer {
namespace {

constexpr double obstacleAwareWaveRampDurationSeconds = 1.5;
constexpr double subgridChopResidualAmplitudeScale = 0.25;

[[nodiscard]] float bilinearSampleSnapshotFloatField(const std::vector<float>& field, std::size_t expectedCells,
                                                     std::size_t southWestIndex, std::size_t southEastIndex,
                                                     std::size_t northWestIndex, std::size_t northEastIndex,
                                                     double weightEast, double weightSouth,
                                                     float fallbackValue) noexcept {
    if (field.size() < expectedCells) {
        return fallbackValue;
    }
    const double weightSouthWest = (1.0 - weightEast) * (1.0 - weightSouth);
    const double weightSouthEast = weightEast * (1.0 - weightSouth);
    const double weightNorthWest = (1.0 - weightEast) * weightSouth;
    const double weightNorthEast = weightEast * weightSouth;
    return static_cast<float>(std::clamp(weightSouthWest * static_cast<double>(field[southWestIndex]) +
                                             weightSouthEast * static_cast<double>(field[southEastIndex]) +
                                             weightNorthWest * static_cast<double>(field[northWestIndex]) +
                                             weightNorthEast * static_cast<double>(field[northEastIndex]),
                                         0.0, 1.0));
}

} // namespace

void sampleLocalSurfaceFlowWaveExposureAndFoam(const LocalSurfaceFlowSnapshot& localFlow,
                                               glm::dvec3 surfaceDirectionUnit, float& waveExposureFractionOut,
                                               float& shallowWaterBreakingFoamFractionOut) noexcept {
    waveExposureFractionOut = 1.0f;
    shallowWaterBreakingFoamFractionOut = 0.0f;
    if (localFlow.gridSideCells < 2U || !(localFlow.cellSpacingMeters > 0.0) || !(localFlow.halfExtentMeters > 0.0)) {
        return;
    }
    const std::size_t expectedCells =
        static_cast<std::size_t>(localFlow.gridSideCells) * static_cast<std::size_t>(localFlow.gridSideCells);
    if (localFlow.waveExposureFraction.size() < expectedCells &&
        localFlow.breakingFoamFraction.size() < expectedCells) {
        return;
    }
    glm::dvec2 localMeters{};
    if (!projectDirectionOntoLocalFlowPatch(localFlow, surfaceDirectionUnit, localMeters)) {
        return;
    }
    const double side = static_cast<double>(localFlow.gridSideCells);
    const double continuousEast = std::clamp(
        (localMeters.x + localFlow.halfExtentMeters) / localFlow.cellSpacingMeters - 0.5, 0.0, side - 1.000001);
    const double continuousSouth = std::clamp(
        (localMeters.y + localFlow.halfExtentMeters) / localFlow.cellSpacingMeters - 0.5, 0.0, side - 1.000001);
    const std::size_t firstColumnIndex = static_cast<std::size_t>(continuousEast);
    const std::size_t firstRowIndex = static_cast<std::size_t>(continuousSouth);
    const std::size_t secondColumnIndex =
        std::min(firstColumnIndex + 1U, static_cast<std::size_t>(localFlow.gridSideCells - 1U));
    const std::size_t secondRowIndex =
        std::min(firstRowIndex + 1U, static_cast<std::size_t>(localFlow.gridSideCells - 1U));
    const std::size_t stride = localFlow.gridSideCells;
    const std::size_t southWestIndex = firstRowIndex * stride + firstColumnIndex;
    const std::size_t southEastIndex = firstRowIndex * stride + secondColumnIndex;
    const std::size_t northWestIndex = secondRowIndex * stride + firstColumnIndex;
    const std::size_t northEastIndex = secondRowIndex * stride + secondColumnIndex;
    const double weightEast = continuousEast - static_cast<double>(firstColumnIndex);
    const double weightSouth = continuousSouth - static_cast<double>(firstRowIndex);

    waveExposureFractionOut =
        bilinearSampleSnapshotFloatField(localFlow.waveExposureFraction, expectedCells, southWestIndex, southEastIndex,
                                         northWestIndex, northEastIndex, weightEast, weightSouth, 1.0f);
    shallowWaterBreakingFoamFractionOut =
        bilinearSampleSnapshotFloatField(localFlow.breakingFoamFraction, expectedCells, southWestIndex, southEastIndex,
                                         northWestIndex, northEastIndex, weightEast, weightSouth, 0.0f);
}

void evaluateObstacleAwareDynamicWaterWaveAndFoam(const LocalSurfaceFlowSnapshot& localFlow,
                                                  const OceanAndSeaIceSurfaceDecomposition& oceanState,
                                                  glm::dvec3 surfaceDirectionUnit, double flowBlendWeight,
                                                  double filterWidthMeters, double& elevationMetersInOut,
                                                  float* breakingFractionOut,
                                                  const float* preSampledWaveExposureFraction,
                                                  const float* preSampledBreakingFoamFraction) noexcept {
    if (breakingFractionOut != nullptr) {
        *breakingFractionOut = 0.0f;
    }
    if (localFlow.fluidKind != SurfaceFlowFluidKind::Water || !(flowBlendWeight > 1.0e-5)) {
        return;
    }

    float waveExposureFraction = 1.0f;
    float shallowWaterBreakingFoamFraction = 0.0f;
    if (localFlow.carriesObstacleAwareWaves) {
        if (preSampledWaveExposureFraction != nullptr && preSampledBreakingFoamFraction != nullptr) {
            waveExposureFraction = *preSampledWaveExposureFraction;
            shallowWaterBreakingFoamFraction = *preSampledBreakingFoamFraction;
        } else {
            sampleLocalSurfaceFlowWaveExposureAndFoam(localFlow, surfaceDirectionUnit, waveExposureFraction,
                                                      shallowWaterBreakingFoamFraction);
        }
    }

    const double openSurfaceFoamFactor =
        (oceanState.effectiveFloeDiameterMeters > 0.5f && std::isfinite(oceanState.effectiveFloeDiameterMeters))
            ? (1.0 - magmaCrustSmoothRamp(static_cast<double>(oceanState.effectiveFloeDiameterMeters), 0.5, 4.0))
            : 1.0;
    double combinedBreakingFoam =
        localFlow.carriesObstacleAwareWaves
            ? std::clamp(flowBlendWeight * static_cast<double>(shallowWaterBreakingFoamFraction) *
                             openSurfaceFoamFactor,
                         0.0, 1.0)
            : 0.0;

    const double dynamicWaterDepthMeters = std::max(0.0, elevationMetersInOut - oceanState.solidBedElevationMeters);
    if (oceanState.hasWater && oceanState.oceanSignificantWaveHeightMeters > 1.0e-4f &&
        oceanState.oceanPeakWavePeriodSeconds > 0.1f && dynamicWaterDepthMeters > 0.05) {
        double analyticAmplitudeScale = 1.0;
        if (localFlow.carriesObstacleAwareWaves) {
            const double clampedExposure = std::clamp(static_cast<double>(waveExposureFraction), 0.0, 1.0);
            if (!(clampedExposure > 1.0e-4) || !(localFlow.sessionElapsedSeconds > 0.0)) {
                analyticAmplitudeScale = 0.0;
            } else {
                const double significantWaveHeightMeters =
                    static_cast<double>(oceanState.oceanSignificantWaveHeightMeters);
                const double smoothTimeRamp =
                    magmaCrustSmoothRamp(localFlow.sessionElapsedSeconds, 0.0, obstacleAwareWaveRampDurationSeconds);
                const double shallowObstacleFade = magmaCrustSmoothRamp(dynamicWaterDepthMeters, 0.5, 3.0);
                const double shallowWaterWaveActivity =
                    magmaCrustSmoothRamp(localFlow.peakWaveHeightMeters, 0.05 * significantWaveHeightMeters,
                                         0.40 * significantWaveHeightMeters);
                const double resolvedSwellHandoffScale =
                    1.0 + shallowWaterWaveActivity * (subgridChopResidualAmplitudeScale * shallowObstacleFade - 1.0);
                analyticAmplitudeScale = clampedExposure * smoothTimeRamp * resolvedSwellHandoffScale;
            }
        }

        if (analyticAmplitudeScale > 1.0e-4) {
            const simulation::columnHydrosphere::DispersiveOceanWaveSample waveSample =
                simulation::columnHydrosphere::evaluateDispersiveOceanWaveSurface(
                    simulation::columnHydrosphere::DispersiveOceanWaveQuery{
                        .surfaceDirectionUnit = {surfaceDirectionUnit.x, surfaceDirectionUnit.y,
                                                 surfaceDirectionUnit.z},
                        .planetRadiusMeters = localFlow.planetRadiusMeters,
                        .surfaceGravityMetersPerSecondSquared =
                            static_cast<double>(oceanState.oceanSurfaceGravityMetersPerSecondSquared),
                        .localWaterDepthMeters = dynamicWaterDepthMeters,
                        .significantWaveHeightMeters = static_cast<double>(oceanState.oceanSignificantWaveHeightMeters),
                        .peakWavePeriodSeconds = static_cast<double>(oceanState.oceanPeakWavePeriodSeconds),
                        .dominantWaveDirectionUnit = {oceanState.oceanDominantWaveDirectionUnit.x,
                                                      oceanState.oceanDominantWaveDirectionUnit.y,
                                                      oceanState.oceanDominantWaveDirectionUnit.z},
                        .elapsedSeconds = localFlow.sessionElapsedSeconds,
                        .planetSeed = localFlow.worldCrustSeed,
                        .filterWidthMeters = filterWidthMeters,
                        .seaIceConcentrationFraction = static_cast<double>(oceanState.seaIceConcentrationFraction),
                        .seaIceThicknessMeters = static_cast<double>(oceanState.seaIceThicknessMeters),
                        .marginalIcePenetrationMeters = static_cast<double>(oceanState.marginalIcePenetrationMeters),
                        .floatingFloeDiameterMeters = static_cast<double>(oceanState.effectiveFloeDiameterMeters),
                    });
            elevationMetersInOut = std::max(oceanState.solidBedElevationMeters,
                                            elevationMetersInOut + flowBlendWeight * analyticAmplitudeScale *
                                                                       waveSample.elevationDeltaMeters);
            const double analyticBreakingFoam =
                std::clamp(flowBlendWeight * analyticAmplitudeScale * waveSample.breakingFraction, 0.0, 1.0);
            combinedBreakingFoam = std::max(combinedBreakingFoam, analyticBreakingFoam);
        }
    }

    if (breakingFractionOut != nullptr) {
        *breakingFractionOut = static_cast<float>(std::clamp(combinedBreakingFoam, 0.0, 1.0));
    }
}

} // namespace derivean::engine::surfaceExplorer
