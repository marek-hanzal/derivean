#include "SimulationTestSupport.hpp"
#include "crustal-surface/RealPlanetTectonicPlatesTests.hpp"

#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <optional>
#include <thread>
#include <vector>

namespace derivean::simulation::test {

int runSeed42TectonicDiagnosticBenchmark() {
    const std::size_t threadCount =
        std::min<std::size_t>(8U, std::max<std::size_t>(4U, std::thread::hardware_concurrency()));
    core::WorkQueue workQueue{threadCount};
    int failures = 0;

    // Spot-check timestep convergence on L=3/L=5 over 40 Myr: 40 x 1.0 Myr vs 160 x 0.25 Myr.
    std::vector<float> coarseElevation;
    std::vector<float> coarseUpperCrust;
    std::vector<float> fineElevation;
    std::vector<float> fineUpperCrust;
    const auto coarseTimestepMetrics =
        evolveSeed42RealPlanet(3U, 40U, false, false, workQueue, failures, 1.0, &coarseElevation, &coarseUpperCrust);
    const auto fineTimestepMetrics =
        evolveSeed42RealPlanet(3U, 160U, false, false, workQueue, failures, 0.25, &fineElevation, &fineUpperCrust);
    if (coarseTimestepMetrics && fineTimestepMetrics && coarseElevation.size() == fineElevation.size() &&
        !coarseElevation.empty()) {
        double meanCoarse = 0.0;
        double meanFine = 0.0;
        double squaredDifferenceSum = 0.0;
        std::size_t arcIntersection = 0U;
        std::size_t arcUnion = 0U;
        for (std::size_t cellIndex = 0U; cellIndex < coarseElevation.size(); ++cellIndex) {
            const double coarseValue = static_cast<double>(coarseElevation[cellIndex]);
            const double fineValue = static_cast<double>(fineElevation[cellIndex]);
            meanCoarse += coarseValue;
            meanFine += fineValue;
            squaredDifferenceSum += (coarseValue - fineValue) * (coarseValue - fineValue);
            const bool coarseArc = coarseUpperCrust[cellIndex] > 1.0F;
            const bool fineArc = fineUpperCrust[cellIndex] > 1.0F;
            if (coarseArc && fineArc) {
                ++arcIntersection;
            }
            if (coarseArc || fineArc) {
                ++arcUnion;
            }
        }
        const double inverseCellCount = 1.0 / static_cast<double>(coarseElevation.size());
        meanCoarse *= inverseCellCount;
        meanFine *= inverseCellCount;
        double covariance = 0.0;
        double varianceCoarse = 0.0;
        double varianceFine = 0.0;
        for (std::size_t cellIndex = 0U; cellIndex < coarseElevation.size(); ++cellIndex) {
            const double deltaCoarse = static_cast<double>(coarseElevation[cellIndex]) - meanCoarse;
            const double deltaFine = static_cast<double>(fineElevation[cellIndex]) - meanFine;
            covariance += deltaCoarse * deltaFine;
            varianceCoarse += deltaCoarse * deltaCoarse;
            varianceFine += deltaFine * deltaFine;
        }
        const double elevationCorrelation = (varianceCoarse > 0.0 && varianceFine > 0.0)
                                                ? (covariance / std::sqrt(varianceCoarse * varianceFine))
                                                : 0.0;
        const double elevationRootMeanSquareDifferenceMeters = std::sqrt(squaredDifferenceSum * inverseCellCount);
        const double arcIntersectionOverUnion =
            arcUnion > 0U ? (static_cast<double>(arcIntersection) / static_cast<double>(arcUnion)) : 1.0;
        const std::optional<double> subductedMassRatio =
            coarseTimestepMetrics->cumulativeSubductedCrustMassKilograms > 0.0
                ? std::optional<double>{fineTimestepMetrics->cumulativeSubductedCrustMassKilograms /
                                        coarseTimestepMetrics->cumulativeSubductedCrustMassKilograms}
                : std::nullopt;
        const std::optional<double> arcMassRatio =
            coarseTimestepMetrics->cumulativeArcEmplacedCrustMassKilograms > 0.0
                ? std::optional<double>{fineTimestepMetrics->cumulativeArcEmplacedCrustMassKilograms /
                                        coarseTimestepMetrics->cumulativeArcEmplacedCrustMassKilograms}
                : std::nullopt;
        char subductedRatioBuffer[32]{};
        char arcRatioBuffer[32]{};
        if (subductedMassRatio.has_value()) {
            std::snprintf(subductedRatioBuffer, sizeof(subductedRatioBuffer), "%.3f", *subductedMassRatio);
        } else {
            std::snprintf(subductedRatioBuffer, sizeof(subductedRatioBuffer), "N/A");
        }
        if (arcMassRatio.has_value()) {
            std::snprintf(arcRatioBuffer, sizeof(arcRatioBuffer), "%.3f", *arcMassRatio);
        } else {
            std::snprintf(arcRatioBuffer, sizeof(arcRatioBuffer), "N/A");
        }
        std::printf("[dt-convergence L=3/L=5 @ %.2f Myr vs %.2f Myr (1.0 Myr vs 0.25 Myr)] elevCorr=%.4f "
                    "elevRMS=%.1f m | arcIoU=%.3f | subM(1Myr=%.2e, 0.25Myr=%.2e, ratio=%s) | "
                    "arcM(1Myr=%.2e, 0.25Myr=%.2e, ratio=%s)\n",
                    coarseTimestepMetrics->finalElapsedAgeMillionYears,
                    fineTimestepMetrics->finalElapsedAgeMillionYears, elevationCorrelation,
                    elevationRootMeanSquareDifferenceMeters, arcIntersectionOverUnion,
                    coarseTimestepMetrics->cumulativeSubductedCrustMassKilograms,
                    fineTimestepMetrics->cumulativeSubductedCrustMassKilograms, subductedRatioBuffer,
                    coarseTimestepMetrics->cumulativeArcEmplacedCrustMassKilograms,
                    fineTimestepMetrics->cumulativeArcEmplacedCrustMassKilograms, arcRatioBuffer);
        std::fflush(stdout);
    }

    ContinentCohortTrackingSession cohortSession{};
    const auto fullScaleMetrics =
        evolveSeed42RealPlanet(5U, 50U, true, true, workQueue, failures, 1.0, nullptr, nullptr, &cohortSession);
    requireSimulationCondition(failures, fullScaleMetrics.has_value(),
                               "Default Seed 42 L=5/L=7 50 Myr evolution succeeds");
    if (!fullScaleMetrics) {
        return failures;
    }

    requireSimulationCondition(
        failures,
        cohortSession.cohortsTagged && cohortSession.observerIndependenceChecked &&
            cohortSession.cohortsOffMatchesCohortsOnBitwise && cohortSession.maximumResidualRelativeError < 1.0e-12,
        "Seed 42 L=5/L=7 21->35->50 Myr cohort accounting preserves < 1e-12 disjoint mass balance and bitwise "
        "cohorts OFF == cohorts ON observer independence");

    char fullCratonBuffer[64]{};
    char fullSeamBuffer[64]{};
    formatOptionalMetricSummary("craton", fullScaleMetrics->cratonInteriorCellCount,
                                fullScaleMetrics->cratonInteriorMeanStrainRatePerSecond, "%.2e", fullCratonBuffer);
    formatSeamRoughnessSummary(fullScaleMetrics->continentalCrossParentEdgeCount,
                               fullScaleMetrics->continentalSameParentEdgeCount,
                               fullScaleMetrics->continentalParentSeamRoughnessRatio, fullSeamBuffer);
    std::printf(
        "[Seed 42 L=5/L=7 Summary @ %.2f Myr] spdMax=%.2f cm/yr mean=%.2f p95=%.2f p99=%.2f "
        "area>18=%.2f%% | hyps(p10/p25/p50/p75/p90/max=%+.0f/%+.0f/%+.0f/%+.0f/%+.0f/%+.0f m) | "
        "maxKeel_km=%.2f meanKeel_km=%.3f activeCratonCells=%zu | %s %s | step1PentagonRingJump=%.1f m | 1T==8T:%d\n",
        fullScaleMetrics->finalElapsedAgeMillionYears, fullScaleMetrics->maximumPlateSpeedCentimetersPerYear,
        fullScaleMetrics->meanPlateSpeedCentimetersPerYear, fullScaleMetrics->percentile95PlateSpeedCentimetersPerYear,
        fullScaleMetrics->percentile99PlateSpeedCentimetersPerYear,
        100.0 * fullScaleMetrics->plateSpeedExceeding18AreaFraction, fullScaleMetrics->elevationPercentile10Meters,
        fullScaleMetrics->elevationPercentile25Meters, fullScaleMetrics->elevationPercentile50Meters,
        fullScaleMetrics->elevationPercentile75Meters, fullScaleMetrics->elevationPercentile90Meters,
        fullScaleMetrics->maximumElevationMeters, fullScaleMetrics->maximumDepletedKeelKilometers,
        fullScaleMetrics->meanDepletedKeelKilometers, fullScaleMetrics->activeCratonKeelCellCount, fullCratonBuffer,
        fullSeamBuffer, fullScaleMetrics->stepOnePentagonRingJumpMeters,
        fullScaleMetrics->singleMatchesEightThreadBitwise ? 1 : 0);
    std::fflush(stdout);

    requireSimulationCondition(
        failures, fullScaleMetrics->longToShortHarmonicPowerRatio > 2.5,
        "Seed 42 L=5/L=7 @ 50 Myr long-wavelength SH power (l=1..4) exceeds 2.5x short-wavelength (l=6..10)");
    requireSimulationCondition(
        failures,
        fullScaleMetrics->platenessMetric >= 0.45 && fullScaleMetrics->rigidInteriorAreaFraction >= 0.25 &&
            fullScaleMetrics->meanPlateSpeedCentimetersPerYear >= 1.0 &&
            fullScaleMetrics->maximumPlateSpeedCentimetersPerYear >= 1.0 &&
            fullScaleMetrics->maximumPlateSpeedCentimetersPerYear <= 18.0,
        "Seed 42 L=5/L=7 @ 50 Myr achieves mobile plates (plateness >= 0.45, rigidArea >= 0.25, vMean >= 1.0 cm/yr, "
        "vMax 1-18 cm/yr)");
    requireSimulationCondition(
        failures,
        fullScaleMetrics->elevationSpanMeters >= 2500.0 && fullScaleMetrics->maximumElevationMeters > 1000.0 &&
            fullScaleMetrics->cumulativeArcEmplacedCrustMassKilograms > 1.0e17 &&
            fullScaleMetrics->maximumUpperCrustThicknessMeters > 0.0 &&
            fullScaleMetrics->felsicContinentAreaFraction < 0.85,
        "Seed 42 L=5/L=7 @ 50 Myr builds planetary relief and nascent differentiated felsic arcs");
    requireSimulationCondition(
        failures,
        fullScaleMetrics->maximumSpeciesMassRelativeError < 1.0e-13 &&
            fullScaleMetrics->maximumEnergyBalanceRelativeError < 1.0e-10 &&
            fullScaleMetrics->stepOnePentagonRingJumpMeters < 2000.0 &&
            fullScaleMetrics->totalNonPositivePreconditionerEventCount == 0U &&
            fullScaleMetrics->singleMatchesEightThreadBitwise,
        "Seed 42 L=5/L=7 preserves <1e-13 mass conservation, <1e-10 energy balance, smooth Step-1 pentagons, "
        "nonPos == 0, and 1T == 8T bitwise determinism");
    return failures;
}

} // namespace derivean::simulation::test
