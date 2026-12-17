#include "SimulationTestSupport.hpp"
#include "crustal-surface/RealPlanetTectonicPlatesTests.hpp"

#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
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
        const double subductedMassRatio = coarseTimestepMetrics->cumulativeSubductedCrustMassKilograms > 0.0
                                              ? (fineTimestepMetrics->cumulativeSubductedCrustMassKilograms /
                                                 coarseTimestepMetrics->cumulativeSubductedCrustMassKilograms)
                                              : 0.0;
        std::printf("[dt-convergence L=3/L=5 40 Myr: 1.0 Myr vs 0.25 Myr] elevCorr=%.4f elevRMS=%.1f m | arcIoU=%.3f | "
                    "subM(1Myr=%.2e, 0.25Myr=%.2e, ratio=%.3f) | arcM(1Myr=%.2e, 0.25Myr=%.2e)\n",
                    elevationCorrelation, elevationRootMeanSquareDifferenceMeters, arcIntersectionOverUnion,
                    coarseTimestepMetrics->cumulativeSubductedCrustMassKilograms,
                    fineTimestepMetrics->cumulativeSubductedCrustMassKilograms, subductedMassRatio,
                    coarseTimestepMetrics->cumulativeArcEmplacedCrustMassKilograms,
                    fineTimestepMetrics->cumulativeArcEmplacedCrustMassKilograms);
        std::fflush(stdout);
    }

    const auto fullScaleMetrics = evolveSeed42RealPlanet(5U, 50U, true, true, workQueue, failures);
    requireSimulationCondition(failures, fullScaleMetrics.has_value(),
                               "Default Seed 42 L=5/L=7 50 Myr evolution succeeds");
    if (!fullScaleMetrics) {
        return failures;
    }

    std::printf("[Seed 42 L=5/L=7 Summary] step1PentagonRingJump=%.1f m | 1T==8T:%d\n",
                fullScaleMetrics->stepOnePentagonRingJumpMeters,
                fullScaleMetrics->singleMatchesEightThreadBitwise ? 1 : 0);
    std::fflush(stdout);

    requireSimulationCondition(
        failures, fullScaleMetrics->longToShortHarmonicPowerRatio > 2.5,
        "Seed 42 L=5/L=7 @ 50 Myr long-wavelength SH power (l=1..4) exceeds 2.5x short-wavelength (l=6..10)");
    requireSimulationCondition(
        failures,
        fullScaleMetrics->platenessMetric >= 0.45 && fullScaleMetrics->rigidInteriorAreaFraction >= 0.25 &&
            fullScaleMetrics->maximumPlateSpeedCentimetersPerYear >= 1.0 &&
            fullScaleMetrics->maximumPlateSpeedCentimetersPerYear <= 18.0,
        "Seed 42 L=5/L=7 @ 50 Myr achieves mobile plates (plateness >= 0.45, rigidArea >= 0.25, speed 1-18 cm/yr)");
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
            fullScaleMetrics->singleMatchesEightThreadBitwise,
        "Seed 42 L=5/L=7 preserves <1e-13 mass conservation, <1e-10 energy balance, smooth Step-1 pentagons, and "
        "1T == 8T bitwise determinism");
    return failures;
}

} // namespace derivean::simulation::test
