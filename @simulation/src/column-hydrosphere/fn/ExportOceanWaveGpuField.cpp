#include "column-hydrosphere/fn/ExportOceanWaveGpuField.hpp"

#include "arithmetic/fn/EncodeHalfFloat.hpp"
#include "column-hydrosphere/constant/OceanWindWaveConstants.hpp"
#include "column-hydrosphere/fn/EvaluateWaveIceInteraction.hpp"
#include "column-hydrosphere/fn/OceanWaveFourierTransform.hpp"
#include "column-hydrosphere/fn/OceanWaveSpectralSynthesis.hpp"
#include "column-hydrosphere/fn/OceanWaveStereographicCharts.hpp"
#include "column-hydrosphere/fn/PrepareDispersiveOceanWaveEvaluation.hpp"
#include "math/fn/Smoothstep.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>

namespace derivean::simulation::columnHydrosphere {
namespace {

static_assert(OceanWaveGpuFieldSnapshot::gridResolution == detail::oceanWaveGridResolution);

[[nodiscard]] double packOceanWaveScaleTileHalfFloat(
    const detail::OceanWaveComplexGrid& analyticGrid, double patchLengthMeters, double rootVarianceMeters,
    std::array<std::uint16_t, OceanWaveGpuFieldSnapshot::gridResolution * OceanWaveGpuFieldSnapshot::gridResolution *
                                  4U>& tileHalfFloatRgbaOut) noexcept {
    constexpr std::size_t gridResolution = OceanWaveGpuFieldSnapshot::gridResolution;
    constexpr std::size_t gridMask = detail::oceanWaveGridMask;
    const double gridSpacingMeters = patchLengthMeters / static_cast<double>(gridResolution);
    const double inverseTwelveGridSpacing = 1.0 / (12.0 * gridSpacingMeters);

    const auto readNormalizedElevation = [&analyticGrid](std::size_t columnIndex,
                                                         std::size_t rowIndex) noexcept -> double {
        return static_cast<double>(analyticGrid[rowIndex * gridResolution + columnIndex].realPart);
    };

    double normalizedSlopeSquaredSum = 0.0;
    for (std::size_t rowIndex = 0U; rowIndex < gridResolution; ++rowIndex) {
        const std::size_t rowMinusTwo = (rowIndex + gridResolution - 2U) & gridMask;
        const std::size_t rowMinusOne = (rowIndex + gridResolution - 1U) & gridMask;
        const std::size_t rowPlusOne = (rowIndex + 1U) & gridMask;
        const std::size_t rowPlusTwo = (rowIndex + 2U) & gridMask;
        for (std::size_t columnIndex = 0U; columnIndex < gridResolution; ++columnIndex) {
            const std::size_t columnMinusTwo = (columnIndex + gridResolution - 2U) & gridMask;
            const std::size_t columnMinusOne = (columnIndex + gridResolution - 1U) & gridMask;
            const std::size_t columnPlusOne = (columnIndex + 1U) & gridMask;
            const std::size_t columnPlusTwo = (columnIndex + 2U) & gridMask;

            const std::size_t flatCellIndex = rowIndex * gridResolution + columnIndex;
            const detail::OceanWaveComplexSample& cellSample = analyticGrid[flatCellIndex];
            const double horizontalDerivativePerMeter = (-readNormalizedElevation(columnPlusTwo, rowIndex) +
                                                         8.0 * readNormalizedElevation(columnPlusOne, rowIndex) -
                                                         8.0 * readNormalizedElevation(columnMinusOne, rowIndex) +
                                                         readNormalizedElevation(columnMinusTwo, rowIndex)) *
                                                        inverseTwelveGridSpacing;
            const double verticalDerivativePerMeter = (-readNormalizedElevation(columnIndex, rowPlusTwo) +
                                                       8.0 * readNormalizedElevation(columnIndex, rowPlusOne) -
                                                       8.0 * readNormalizedElevation(columnIndex, rowMinusOne) +
                                                       readNormalizedElevation(columnIndex, rowMinusTwo)) *
                                                      inverseTwelveGridSpacing;

            normalizedSlopeSquaredSum += horizontalDerivativePerMeter * horizontalDerivativePerMeter +
                                         verticalDerivativePerMeter * verticalDerivativePerMeter;

            const std::size_t texelBaseIndex = flatCellIndex * 4U;
            tileHalfFloatRgbaOut[texelBaseIndex + 0U] = core::encodeSinglePrecisionToHalfBits(cellSample.realPart);
            tileHalfFloatRgbaOut[texelBaseIndex + 1U] = core::encodeSinglePrecisionToHalfBits(cellSample.imaginaryPart);
            tileHalfFloatRgbaOut[texelBaseIndex + 2U] =
                core::encodeSinglePrecisionToHalfBits(static_cast<float>(horizontalDerivativePerMeter));
            tileHalfFloatRgbaOut[texelBaseIndex + 3U] =
                core::encodeSinglePrecisionToHalfBits(static_cast<float>(verticalDerivativePerMeter));
        }
    }

    const double meanNormalizedSlopeSquared =
        normalizedSlopeSquaredSum / static_cast<double>(detail::oceanWaveGridCellCount);
    return rootVarianceMeters * rootVarianceMeters * meanNormalizedSlopeSquared;
}

[[nodiscard]] double computeSeaIceWaveDampingFactor(const DispersiveOceanWaveQuery& query, bool applyIceAttenuation,
                                                    bool applyFloeHeaveTransfer) noexcept {
    const double clampedIceConcentration = std::isfinite(query.seaIceConcentrationFraction)
                                               ? std::clamp(query.seaIceConcentrationFraction, 0.0, 1.0)
                                               : 0.0;
    const double packIceOpenness =
        1.0 - math::evaluateSmoothStep(packIceWindWaveDampingStartFraction, packIceWindFetchBlockingFraction,
                                       clampedIceConcentration);
    const double meylanPeakTransmission =
        applyIceAttenuation
            ? evaluateMeylanIceAmplitudeTransmission((2.0 * std::numbers::pi) / query.peakWavePeriodSeconds,
                                                     clampedIceConcentration, query.seaIceThicknessMeters,
                                                     query.marginalIcePenetrationMeters)
            : 1.0;
    const double floeOpenSurfaceFactor =
        applyFloeHeaveTransfer ? (1.0 - math::evaluateSmoothStep(0.5, 4.0, query.floatingFloeDiameterMeters)) : 1.0;
    return std::clamp(packIceOpenness * meylanPeakTransmission * floeOpenSurfaceFactor, 0.0, 1.0);
}

[[nodiscard]] double computeCapillaryRippleSlopeScale(double surfaceGravityMetersPerSecondSquared,
                                                      double effectiveSignificantHeightMeters,
                                                      double meanLocalWavenumberRadiansPerMeter,
                                                      double resolvedSlopeVariance,
                                                      double seaIceWaveDampingFactor) noexcept {
    if (!(effectiveSignificantHeightMeters > 1.0e-4) || !(seaIceWaveDampingFactor > 0.0)) {
        return 0.0;
    }
    const double calmWaveTaper = math::evaluateSmoothStep(1.0e-4, 0.05, effectiveSignificantHeightMeters);
    const double equivalentWindSpeedMetersPerSecond =
        std::min(std::sqrt(std::max(surfaceGravityMetersPerSecondSquared * effectiveSignificantHeightMeters /
                                        piersonMoskowitzDimensionlessSignificantHeight,
                                    0.0)),
                 maximumOceanWindSpeedMetersPerSecond);
    const double characteristicSteepness =
        std::clamp(meanLocalWavenumberRadiansPerMeter * effectiveSignificantHeightMeters, 0.0, 0.6);
    const double steepnessFactor = math::evaluateSmoothStep(0.005, 0.08, characteristicSteepness);
    // Cox & Munk (1954) clean-water mean-square slope variance (0.003 + 5.12e-3 * U_10) minus resolved two-scale tile
    // slope variance, modulated by sea-state steepness and damped to 0 under calm conditions or consolidated sea ice.
    const double coxMunkSlopeVariance =
        calmWaveTaper * (0.35 + 0.65 * steepnessFactor) * (0.003 + 0.00512 * equivalentWindSpeedMetersPerSecond);
    const double residualSlopeVariance =
        std::clamp(coxMunkSlopeVariance - resolvedSlopeVariance, 0.15 * coxMunkSlopeVariance * steepnessFactor,
                   coxMunkSlopeVariance);
    return std::clamp(std::sqrt(std::max(residualSlopeVariance, 0.0)) * seaIceWaveDampingFactor, 0.0, 0.30);
}

} // namespace

OceanWaveGpuFieldSnapshot exportOceanWaveGpuFieldSnapshot(const DispersiveOceanWaveQuery& query) noexcept {
    OceanWaveGpuFieldSnapshot snapshot{};
    const detail::PreparedDispersiveOceanWaveState prepared = detail::prepareDispersiveOceanWaveState(query);
    if (!prepared.valid || !(prepared.effectiveSignificantHeightMeters > 1.0e-4)) {
        return snapshot;
    }

    const bool includeSwellScale = prepared.swellRootVarianceMeters > 1.0e-6;
    const bool includeChopScale = prepared.chopRootVarianceMeters > 1.0e-6;
    if (!includeSwellScale && !includeChopScale) {
        return snapshot;
    }

    std::size_t dominantSlot = 0U;
    for (std::size_t faceSlot = 1U; faceSlot < prepared.faceSet.activeFaceCount; ++faceSlot) {
        if (prepared.faceSet.faces[faceSlot].blendWeight > prepared.faceSet.faces[dominantSlot].blendWeight) {
            dominantSlot = faceSlot;
        }
    }
    const detail::OceanWaveCubeFaceProjection& dominantProjection = prepared.faceSet.faces[dominantSlot];
    const std::uint8_t dominantFaceIndex = static_cast<std::uint8_t>(dominantProjection.faceIndex);

    detail::OceanWaveThreadLocalWorkspace& workspace = detail::acquireThreadLocalOceanWaveWorkspace();
    detail::OceanWaveTwoScaleBlendedGrids blendedGrids{};
    detail::synthesizeBlendedOceanWaveFaceGrids(
        workspace, query.planetSeed, dominantFaceIndex, dominantProjection.windAngleRadians,
        prepared.transfer.peakWavenumberRadiansPerMeter, prepared.scaledElapsedTimeRootMeters, includeSwellScale,
        includeChopScale, blendedGrids);
    if (!blendedGrids.scalePopulated[0U] && !blendedGrids.scalePopulated[1U]) {
        return snapshot;
    }

    const detail::OceanWaveCubeFaceBasis& faceBasis = detail::oceanWaveCubeFaceBases[dominantFaceIndex];
    const core::Vector3Double normalizedSurfaceDirection = core::normalizeVector(query.surfaceDirectionUnit);
    snapshot.active = true;
    snapshot.planetSeed = query.planetSeed;
    snapshot.dominantFaceIndex = dominantFaceIndex;
    snapshot.faceNormalWorldUnit = faceBasis.normalUnit;
    snapshot.faceHorizontalTangentWorldUnit = faceBasis.horizontalTangentUnit;
    snapshot.faceVerticalTangentWorldUnit = faceBasis.verticalTangentUnit;
    snapshot.dominantWindDirectionWorldUnit =
        detail::computeOrthogonalTangentWindUnit(normalizedSurfaceDirection, query.dominantWaveDirectionUnit);
    snapshot.stereographicScaledRadiusMeters =
        (2.0 * query.planetRadiusMeters) / detail::stereographicCubeFaceMeanScale;
    snapshot.swellPatchLengthMeters = detail::oceanWavePatchLengthsMeters[0U];
    snapshot.chopPatchLengthMeters = detail::oceanWavePatchLengthsMeters[1U];
    snapshot.swellRootVarianceMeters = blendedGrids.scalePopulated[0U] ? prepared.swellRootVarianceMeters : 0.0;
    snapshot.chopRootVarianceMeters = blendedGrids.scalePopulated[1U] ? prepared.chopRootVarianceMeters : 0.0;
    snapshot.boundedStokesSteepnessCoefficient = prepared.boundedStokesSteepnessCoefficient;
    snapshot.significantWaveHeightMeters = prepared.effectiveSignificantHeightMeters;
    snapshot.dominantWindAngleRadians = dominantProjection.windAngleRadians;
    snapshot.peakWavenumberRadiansPerMeter = prepared.transfer.peakWavenumberRadiansPerMeter;
    snapshot.elapsedSeconds = query.elapsedSeconds;

    if (blendedGrids.scalePopulated[0U]) {
        snapshot.swellSlopeVariance =
            packOceanWaveScaleTileHalfFloat(blendedGrids.spatialAnalyticGrids[0U], snapshot.swellPatchLengthMeters,
                                            snapshot.swellRootVarianceMeters, snapshot.swellTileHalfFloatRgba);
    }
    if (blendedGrids.scalePopulated[1U]) {
        snapshot.chopSlopeVariance =
            packOceanWaveScaleTileHalfFloat(blendedGrids.spatialAnalyticGrids[1U], snapshot.chopPatchLengthMeters,
                                            snapshot.chopRootVarianceMeters, snapshot.chopTileHalfFloatRgba);
    }

    snapshot.seaIceWaveDampingFactor =
        computeSeaIceWaveDampingFactor(query, prepared.applyIceAttenuation, prepared.applyFloeHeaveTransfer);
    snapshot.capillaryRippleSlopeScale = computeCapillaryRippleSlopeScale(
        query.surfaceGravityMetersPerSecondSquared, snapshot.significantWaveHeightMeters,
        prepared.transfer.meanLocalWavenumber, snapshot.swellSlopeVariance + snapshot.chopSlopeVariance,
        snapshot.seaIceWaveDampingFactor);
    return snapshot;
}

} // namespace derivean::simulation::columnHydrosphere
