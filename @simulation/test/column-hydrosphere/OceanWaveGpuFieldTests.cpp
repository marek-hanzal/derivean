#include "SimulationTestSupport.hpp"

#include "arithmetic/fn/EncodeHalfFloat.hpp"
#include "column-hydrosphere/fn/ExportOceanWaveGpuField.hpp"
#include "column-hydrosphere/fn/OceanWaveSpectralSynthesis.hpp"
#include "column-hydrosphere/fn/OceanWaveStereographicCharts.hpp"
#include "column-hydrosphere/fn/PrepareDispersiveOceanWaveEvaluation.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <vector>

namespace derivean::simulation::test {
namespace {

using namespace columnHydrosphere;

[[nodiscard]] bool isAllZeroTile(
    const std::array<std::uint16_t, OceanWaveGpuFieldSnapshot::gridResolution *
                                        OceanWaveGpuFieldSnapshot::gridResolution * 4U>& tile) noexcept {
    return std::ranges::all_of(tile, [](std::uint16_t bits) noexcept {
        return bits == 0U;
    });
}

[[nodiscard]] DispersiveOceanWaveQuery makeOpenOceanWaveQuery() noexcept {
    return DispersiveOceanWaveQuery{
        .surfaceDirectionUnit = {1.0, 0.0, 0.0},
        .planetRadiusMeters = 6.371e6,
        .surfaceGravityMetersPerSecondSquared = 9.80665,
        .localWaterDepthMeters = 4000.0,
        .significantWaveHeightMeters = 3.2,
        .peakWavePeriodSeconds = 8.5,
        .dominantWaveDirectionUnit = {0.0, 0.0, 1.0},
        .elapsedSeconds = 12.5,
        .planetSeed = 42U,
        .filterWidthMeters = 0.25,
    };
}

[[nodiscard]] bool checkZeroCalmAndInvalidInvariance() {
    bool passed = true;
    const DispersiveOceanWaveQuery baseQuery = makeOpenOceanWaveQuery();
    std::array<DispersiveOceanWaveQuery, 5U> invalidQueries{baseQuery, baseQuery, baseQuery, baseQuery, baseQuery};
    invalidQueries[0U].significantWaveHeightMeters = 0.0;
    invalidQueries[1U].significantWaveHeightMeters = 5.0e-5;
    invalidQueries[2U].localWaterDepthMeters = 0.02;
    invalidQueries[3U].peakWavePeriodSeconds = 0.05;
    invalidQueries[4U].surfaceGravityMetersPerSecondSquared = 0.0;

    for (std::size_t caseIndex = 0U; caseIndex < invalidQueries.size(); ++caseIndex) {
        const OceanWaveGpuFieldSnapshot snapshot = exportOceanWaveGpuFieldSnapshot(invalidQueries[caseIndex]);
        const bool casePassed = !snapshot.active && snapshot.swellRootVarianceMeters == 0.0 &&
                                snapshot.chopRootVarianceMeters == 0.0 && snapshot.swellSlopeVariance == 0.0 &&
                                snapshot.chopSlopeVariance == 0.0 && snapshot.capillaryRippleSlopeScale == 0.0 &&
                                isAllZeroTile(snapshot.swellTileHalfFloatRgba) &&
                                isAllZeroTile(snapshot.chopTileHalfFloatRgba);
        if (!casePassed) {
            std::fprintf(stderr, "[FAIL] OceanWaveGpuFieldTests: invalid/calm case %zu produced active or non-zero\n",
                         caseIndex);
            passed = false;
        }
    }
    return passed;
}

[[nodiscard]] bool checkZeroMeanUnitVarianceAndSlopeStatistics() {
    const DispersiveOceanWaveQuery query = makeOpenOceanWaveQuery();
    const OceanWaveGpuFieldSnapshot snapshot = exportOceanWaveGpuFieldSnapshot(query);
    if (!snapshot.active || snapshot.dominantFaceIndex != 0U || snapshot.planetSeed != 42U ||
        !(snapshot.swellRootVarianceMeters > 0.1) || !(snapshot.chopRootVarianceMeters > 0.01) ||
        !(snapshot.boundedStokesSteepnessCoefficient > 0.0) || !(snapshot.significantWaveHeightMeters > 2.0) ||
        snapshot.seaIceWaveDampingFactor != 1.0 || !(snapshot.capillaryRippleSlopeScale > 0.02) ||
        !(snapshot.capillaryRippleSlopeScale < 0.30)) {
        std::fprintf(stderr, "[FAIL] OceanWaveGpuFieldTests: active open-ocean metadata out of bounds\n");
        return false;
    }

    const double expectedScaledRadius = (2.0 * query.planetRadiusMeters) / detail::stereographicCubeFaceMeanScale;
    if (std::abs(snapshot.stereographicScaledRadiusMeters - expectedScaledRadius) > 1.0e-6) {
        std::fprintf(stderr, "[FAIL] OceanWaveGpuFieldTests: stereographicScaledRadiusMeters mismatch\n");
        return false;
    }

    bool passed = true;
    const auto verifyNormalizedTileStatistics =
        [&](const char* scaleLabel,
            const std::array<std::uint16_t, OceanWaveGpuFieldSnapshot::gridResolution *
                                                OceanWaveGpuFieldSnapshot::gridResolution * 4U>& tile) {
            constexpr std::size_t cellCount =
                OceanWaveGpuFieldSnapshot::gridResolution * OceanWaveGpuFieldSnapshot::gridResolution;
            double realSum = 0.0;
            double realSquaredSum = 0.0;
            double imaginarySum = 0.0;
            double imaginarySquaredSum = 0.0;
            for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                const float realValue = core::decodeHalfBitsToSinglePrecision(tile[cellIndex * 4U + 0U]);
                const float imaginaryValue = core::decodeHalfBitsToSinglePrecision(tile[cellIndex * 4U + 1U]);
                const float horizontalSlope = core::decodeHalfBitsToSinglePrecision(tile[cellIndex * 4U + 2U]);
                const float verticalSlope = core::decodeHalfBitsToSinglePrecision(tile[cellIndex * 4U + 3U]);
                if (!std::isfinite(realValue) || !std::isfinite(imaginaryValue) || !std::isfinite(horizontalSlope) ||
                    !std::isfinite(verticalSlope)) {
                    std::fprintf(stderr, "[FAIL] OceanWaveGpuFieldTests: non-finite %s texel at cell %zu\n", scaleLabel,
                                 cellIndex);
                    passed = false;
                    return;
                }
                realSum += static_cast<double>(realValue);
                realSquaredSum += static_cast<double>(realValue) * static_cast<double>(realValue);
                imaginarySum += static_cast<double>(imaginaryValue);
                imaginarySquaredSum += static_cast<double>(imaginaryValue) * static_cast<double>(imaginaryValue);
            }
            const double countDouble = static_cast<double>(cellCount);
            const double realMean = realSum / countDouble;
            const double imaginaryMean = imaginarySum / countDouble;
            const double realVariance = (realSquaredSum / countDouble) - realMean * realMean;
            const double imaginaryVariance = (imaginarySquaredSum / countDouble) - imaginaryMean * imaginaryMean;
            if (std::abs(realMean) > 1.0e-2 || std::abs(imaginaryMean) > 1.0e-2 || realVariance < 0.90 ||
                realVariance > 1.05 || imaginaryVariance < 0.90 || imaginaryVariance > 1.05) {
                std::fprintf(stderr, "[FAIL] OceanWaveGpuFieldTests: %s stats mean=(%.4f, %.4f) var=(%.4f, %.4f)\n",
                             scaleLabel, realMean, imaginaryMean, realVariance, imaginaryVariance);
                passed = false;
            }
        };

    verifyNormalizedTileStatistics("swell", snapshot.swellTileHalfFloatRgba);
    verifyNormalizedTileStatistics("chop", snapshot.chopTileHalfFloatRgba);

    if (!(snapshot.swellSlopeVariance > 1.0e-5 && snapshot.swellSlopeVariance < 0.25) ||
        !(snapshot.chopSlopeVariance > 1.0e-5 && snapshot.chopSlopeVariance < 0.50)) {
        std::fprintf(stderr, "[FAIL] OceanWaveGpuFieldTests: slope variances out of bounds (swell=%.6f chop=%.6f)\n",
                     snapshot.swellSlopeVariance, snapshot.chopSlopeVariance);
        passed = false;
    }

    // Consolidated pack ice and rigid floating sea-ice floes must strictly zero capillary slope and damping factor.
    DispersiveOceanWaveQuery packIceQuery = query;
    packIceQuery.seaIceConcentrationFraction = 0.95;
    packIceQuery.seaIceThicknessMeters = 1.5;
    packIceQuery.marginalIcePenetrationMeters = 5.0e3;
    const OceanWaveGpuFieldSnapshot packIceSnapshot = exportOceanWaveGpuFieldSnapshot(packIceQuery);
    if (packIceSnapshot.active &&
        (packIceSnapshot.seaIceWaveDampingFactor != 0.0 || packIceSnapshot.capillaryRippleSlopeScale != 0.0)) {
        std::fprintf(stderr, "[FAIL] OceanWaveGpuFieldTests: pack ice failed to zero damping/capillary scale\n");
        passed = false;
    }

    DispersiveOceanWaveQuery rigidFloeQuery = query;
    rigidFloeQuery.floatingFloeDiameterMeters = 16.0;
    const OceanWaveGpuFieldSnapshot rigidFloeSnapshot = exportOceanWaveGpuFieldSnapshot(rigidFloeQuery);
    if (rigidFloeSnapshot.active &&
        (rigidFloeSnapshot.seaIceWaveDampingFactor != 0.0 || rigidFloeSnapshot.capillaryRippleSlopeScale != 0.0)) {
        std::fprintf(stderr, "[FAIL] OceanWaveGpuFieldTests: rigid floe failed to zero damping/capillary scale\n");
        passed = false;
    }
    return passed;
}

[[nodiscard]] bool checkDerivativesMatchPointwiseOceanWaveField() {
    const DispersiveOceanWaveQuery query = makeOpenOceanWaveQuery();
    const OceanWaveGpuFieldSnapshot snapshot = exportOceanWaveGpuFieldSnapshot(query);
    const detail::PreparedDispersiveOceanWaveState prepared = detail::prepareDispersiveOceanWaveState(query);
    if (!snapshot.active || !prepared.valid || prepared.faceSet.activeFaceCount != 1U) {
        std::fprintf(stderr, "[FAIL] OceanWaveGpuFieldTests: derivative check setup failed\n");
        return false;
    }

    detail::OceanWaveThreadLocalWorkspace& workspace = detail::acquireThreadLocalOceanWaveWorkspace();
    const detail::OceanWaveCubeFaceProjection baseProjection = prepared.faceSet.faces[0U];

    const auto sampleFieldAtStereographicCoordinates =
        [&](double horizontalMeters, double verticalMeters,
            bool isSwell) noexcept -> detail::OceanWaveTwoScaleAnalyticSample {
        detail::OceanWaveCubeFaceEvaluationSet singleFaceSet{};
        singleFaceSet.activeFaceCount = 1U;
        singleFaceSet.faces[0U] = baseProjection;
        singleFaceSet.faces[0U].blendWeight = 1.0;
        singleFaceSet.faces[0U].horizontalCoordinateMeters = horizontalMeters;
        singleFaceSet.faces[0U].verticalCoordinateMeters = verticalMeters;
        return detail::evaluateTwoScaleDirectionalOceanWaveField(
            workspace, query.planetSeed, singleFaceSet, prepared.transfer.peakWavenumberRadiansPerMeter,
            prepared.scaledElapsedTimeRootMeters, isSwell, !isSwell);
    };

    bool passed = true;
    constexpr std::size_t resolution = OceanWaveGpuFieldSnapshot::gridResolution;
    const auto verifyScaleDerivatives = [&](const char* scaleLabel,
                                            const std::array<std::uint16_t, resolution * resolution * 4U>& tile,
                                            double patchLengthMeters, bool isSwell) {
        const double gridSpacingMeters = patchLengthMeters / static_cast<double>(resolution);
        double maximumElevationError = 0.0;
        double maximumHilbertError = 0.0;
        double maximumFourthOrderHorizontalError = 0.0;
        double maximumFourthOrderVerticalError = 0.0;
        double maximumCentralDifferenceError = 0.0;

        for (std::size_t rowIndex = 0U; rowIndex < resolution; rowIndex += 4U) {
            for (std::size_t columnIndex = 0U; columnIndex < resolution; columnIndex += 4U) {
                const double coordinateHorizontal = static_cast<double>(columnIndex) * gridSpacingMeters;
                const double coordinateVertical = static_cast<double>(rowIndex) * gridSpacingMeters;
                const auto sampleAtNode =
                    sampleFieldAtStereographicCoordinates(coordinateHorizontal, coordinateVertical, isSwell);
                const auto readElevation = [isSwell](const detail::OceanWaveTwoScaleAnalyticSample& sample) noexcept {
                    return isSwell ? sample.swellElevationNormalized : sample.chopElevationNormalized;
                };
                const auto readHilbert = [isSwell](const detail::OceanWaveTwoScaleAnalyticSample& sample) noexcept {
                    return isSwell ? sample.swellHilbertNormalized : sample.chopHilbertNormalized;
                };

                const double elevationPlusOneU = readElevation(sampleFieldAtStereographicCoordinates(
                    coordinateHorizontal + gridSpacingMeters, coordinateVertical, isSwell));
                const double elevationMinusOneU = readElevation(sampleFieldAtStereographicCoordinates(
                    coordinateHorizontal - gridSpacingMeters, coordinateVertical, isSwell));
                const double elevationPlusTwoU = readElevation(sampleFieldAtStereographicCoordinates(
                    coordinateHorizontal + 2.0 * gridSpacingMeters, coordinateVertical, isSwell));
                const double elevationMinusTwoU = readElevation(sampleFieldAtStereographicCoordinates(
                    coordinateHorizontal - 2.0 * gridSpacingMeters, coordinateVertical, isSwell));

                const double elevationPlusOneV = readElevation(sampleFieldAtStereographicCoordinates(
                    coordinateHorizontal, coordinateVertical + gridSpacingMeters, isSwell));
                const double elevationMinusOneV = readElevation(sampleFieldAtStereographicCoordinates(
                    coordinateHorizontal, coordinateVertical - gridSpacingMeters, isSwell));
                const double elevationPlusTwoV = readElevation(sampleFieldAtStereographicCoordinates(
                    coordinateHorizontal, coordinateVertical + 2.0 * gridSpacingMeters, isSwell));
                const double elevationMinusTwoV = readElevation(sampleFieldAtStereographicCoordinates(
                    coordinateHorizontal, coordinateVertical - 2.0 * gridSpacingMeters, isSwell));

                const double expectedHorizontalDerivative =
                    (-elevationPlusTwoU + 8.0 * elevationPlusOneU - 8.0 * elevationMinusOneU + elevationMinusTwoU) /
                    (12.0 * gridSpacingMeters);
                const double expectedVerticalDerivative =
                    (-elevationPlusTwoV + 8.0 * elevationPlusOneV - 8.0 * elevationMinusOneV + elevationMinusTwoV) /
                    (12.0 * gridSpacingMeters);

                // Independent fine central difference of the continuous field at a small offset (0.01 * spacing).
                const double probeDeltaMeters = 0.01 * gridSpacingMeters;
                const double centralHorizontalDerivative =
                    (readElevation(sampleFieldAtStereographicCoordinates(coordinateHorizontal + probeDeltaMeters,
                                                                         coordinateVertical, isSwell)) -
                     readElevation(sampleFieldAtStereographicCoordinates(coordinateHorizontal - probeDeltaMeters,
                                                                         coordinateVertical, isSwell))) /
                    (2.0 * probeDeltaMeters);

                const std::size_t texelBase = (rowIndex * resolution + columnIndex) * 4U;
                const double decodedElevation =
                    static_cast<double>(core::decodeHalfBitsToSinglePrecision(tile[texelBase + 0U]));
                const double decodedHilbert =
                    static_cast<double>(core::decodeHalfBitsToSinglePrecision(tile[texelBase + 1U]));
                const double decodedHorizontalDerivative =
                    static_cast<double>(core::decodeHalfBitsToSinglePrecision(tile[texelBase + 2U]));
                const double decodedVerticalDerivative =
                    static_cast<double>(core::decodeHalfBitsToSinglePrecision(tile[texelBase + 3U]));

                maximumElevationError =
                    std::max(maximumElevationError, std::abs(decodedElevation - readElevation(sampleAtNode)));
                maximumHilbertError =
                    std::max(maximumHilbertError, std::abs(decodedHilbert - readHilbert(sampleAtNode)));
                maximumFourthOrderHorizontalError =
                    std::max(maximumFourthOrderHorizontalError,
                             std::abs(decodedHorizontalDerivative - expectedHorizontalDerivative));
                maximumFourthOrderVerticalError = std::max(
                    maximumFourthOrderVerticalError, std::abs(decodedVerticalDerivative - expectedVerticalDerivative));
                maximumCentralDifferenceError = std::max(
                    maximumCentralDifferenceError, std::abs(decodedHorizontalDerivative - centralHorizontalDerivative));
            }
        }

        const double fourthOrderTolerance = isSwell ? 5.0e-4 : 3.0e-3;
        const double centralDifferenceTolerance = isSwell ? 2.5e-2 : 2.5e-1;
        if (maximumElevationError > 5.0e-3 || maximumHilbertError > 5.0e-3 ||
            maximumFourthOrderHorizontalError > fourthOrderTolerance ||
            maximumFourthOrderVerticalError > fourthOrderTolerance ||
            maximumCentralDifferenceError > centralDifferenceTolerance) {
            std::fprintf(stderr,
                         "[FAIL] OceanWaveGpuFieldTests: %s mismatch elev=%.5f hilb=%.5f d4=(%.5f, %.5f) "
                         "central=%.5f\n",
                         scaleLabel, maximumElevationError, maximumHilbertError, maximumFourthOrderHorizontalError,
                         maximumFourthOrderVerticalError, maximumCentralDifferenceError);
            passed = false;
        }
    };

    verifyScaleDerivatives("swell", snapshot.swellTileHalfFloatRgba, snapshot.swellPatchLengthMeters, true);
    verifyScaleDerivatives("chop", snapshot.chopTileHalfFloatRgba, snapshot.chopPatchLengthMeters, false);
    return passed;
}

[[nodiscard]] bool checkBitwiseDeterminismAcrossThreads() {
    const DispersiveOceanWaveQuery query = makeOpenOceanWaveQuery();
    const OceanWaveGpuFieldSnapshot reference = exportOceanWaveGpuFieldSnapshot(query);
    const OceanWaveGpuFieldSnapshot repeated = exportOceanWaveGpuFieldSnapshot(query);
    const auto snapshotsEqual = [](const OceanWaveGpuFieldSnapshot& first,
                                   const OceanWaveGpuFieldSnapshot& second) noexcept {
        return first.active == second.active && first.planetSeed == second.planetSeed &&
               first.dominantFaceIndex == second.dominantFaceIndex &&
               first.stereographicScaledRadiusMeters == second.stereographicScaledRadiusMeters &&
               first.swellRootVarianceMeters == second.swellRootVarianceMeters &&
               first.chopRootVarianceMeters == second.chopRootVarianceMeters &&
               first.boundedStokesSteepnessCoefficient == second.boundedStokesSteepnessCoefficient &&
               first.significantWaveHeightMeters == second.significantWaveHeightMeters &&
               first.capillaryRippleSlopeScale == second.capillaryRippleSlopeScale &&
               first.swellSlopeVariance == second.swellSlopeVariance &&
               first.chopSlopeVariance == second.chopSlopeVariance &&
               first.seaIceWaveDampingFactor == second.seaIceWaveDampingFactor &&
               first.swellTileHalfFloatRgba == second.swellTileHalfFloatRgba &&
               first.chopTileHalfFloatRgba == second.chopTileHalfFloatRgba;
    };

    if (!snapshotsEqual(reference, repeated)) {
        std::fprintf(stderr, "[FAIL] OceanWaveGpuFieldTests: repeated export is not bitwise identical\n");
        return false;
    }

    constexpr std::size_t workerJobCount = 8U;
    std::vector<OceanWaveGpuFieldSnapshot> parallelSnapshots(workerJobCount);
    core::WorkQueue workerQueue(4U);
    workerQueue.runBatch(workerJobCount, [&](std::size_t jobIndex) {
        parallelSnapshots[jobIndex] = exportOceanWaveGpuFieldSnapshot(query);
    });
    for (std::size_t jobIndex = 0U; jobIndex < workerJobCount; ++jobIndex) {
        if (!snapshotsEqual(reference, parallelSnapshots[jobIndex])) {
            std::fprintf(stderr, "[FAIL] OceanWaveGpuFieldTests: parallel worker %zu differed from reference\n",
                         jobIndex);
            return false;
        }
    }
    return true;
}

} // namespace

int runOceanWaveGpuFieldCoreTests() {
    bool passed = true;
    passed &= checkZeroCalmAndInvalidInvariance();
    passed &= checkZeroMeanUnitVarianceAndSlopeStatistics();
    passed &= checkDerivativesMatchPointwiseOceanWaveField();
    passed &= checkBitwiseDeterminismAcrossThreads();
    return passed ? 0 : 1;
}

} // namespace derivean::simulation::test
