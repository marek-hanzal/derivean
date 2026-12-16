#include "SimulationTestSupport.hpp"
#include "crustal-surface/RealPlanetTectonicPlatesTests.hpp"

#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cstdio>
#include <thread>

namespace derivean::simulation::test {

int runSeed42TectonicDiagnosticBenchmark() {
    const std::size_t threadCount =
        std::min<std::size_t>(8U, std::max<std::size_t>(4U, std::thread::hardware_concurrency()));
    core::WorkQueue workQueue{threadCount};
    int failures = 0;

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
        fullScaleMetrics->platenessMetric >= 0.65 && fullScaleMetrics->rigidInteriorAreaFraction >= 0.45 &&
            fullScaleMetrics->maximumPlateSpeedCentimetersPerYear >= 1.0 &&
            fullScaleMetrics->maximumPlateSpeedCentimetersPerYear <= 15.0,
        "Seed 42 L=5/L=7 @ 50 Myr achieves plateness >= 0.65, rigidArea >= 0.45, and maxSpeed in 1-15 cm/yr");
    requireSimulationCondition(
        failures,
        fullScaleMetrics->elevationSpanMeters >= 6500.0 && fullScaleMetrics->maximumElevationMeters > 3000.0 &&
            fullScaleMetrics->minimumElevationMeters < -2500.0 &&
            fullScaleMetrics->felsicContinentAreaFraction > 0.05 &&
            fullScaleMetrics->felsicContinentAreaFraction < 0.85,
        "Seed 42 L=5/L=7 @ 50 Myr builds >= 6,500 m planetary relief (> +3,000 m peaks, < -2,500 m basins) and "
        "differentiated felsic continents");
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
