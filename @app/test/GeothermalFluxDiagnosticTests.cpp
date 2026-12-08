#include "GeothermalFluxDiagnosticTests.hpp"

#include "gpu/fn/BuildGpuPlanetBuffers.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/diagnostics/fn/ComputePlanetDiagnostics.hpp"
#include "planet/fn/ComputeGpuPlanetDiagnostics.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "threading/service/NativeThreadPool.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdio>
#include <span>

namespace derivean::application::test {

bool verifyGeothermalFluxMaximum(const engine::world::SimulationWorldState& liveWorld) {
    using namespace derivean::simulation;
    const auto& configuration = liveWorld.planetConfiguration;
    const auto& liveFlux = liveWorld.currentPlanetState.basalGeothermalFluxWattsPerSquareMeter;
    if (liveFlux.size() != liveWorld.planetGrid.totalCellCount || liveFlux.empty() ||
        liveWorld.latestPlanetDiagnostics.completedStepCount != 1U) {
        std::fprintf(stderr, "[test-fast] FAILED (#162 first live geothermal readback missing)\n");
        return false;
    }

    const auto [minimumLiveFlux, maximumLiveFlux] = std::minmax_element(liveFlux.begin(), liveFlux.end());
    const double reportedLiveMaximum = liveWorld.latestPlanetDiagnostics.maximumBasalGeothermalFluxWattsPerSquareMeter;
    std::printf(
        "[test-fast] #162 first GPU geothermal step (W/m^2): min=%.6f max=%.6f reported=%.6f\n",
        *minimumLiveFlux, *maximumLiveFlux, reportedLiveMaximum
    );
    bool passed = *maximumLiveFlux < 0.0 && reportedLiveMaximum == *maximumLiveFlux;

    const auto grid = sphere::buildVoronoiSphereGrid(5000.0, configuration.planetRadiusMeters, 0U);
    auto state = planet::initializePlanetState(grid, configuration);
    auto gpuCells = engine::gpu::buildGpuPlanetInitialCellStates(state);
    engine::threading::NativeThreadPool workers{engine::threading::ThreadQualityOfService::EfficiencyCore, 3U};
    const auto reportReadback = [&](std::span<const engine::gpu::GpuPlanetCellState> cells) {
        return render::simulation::computeGpuPlanetDiagnostics(
            grid, configuration, cells, {}, state.initialTotalFluidMassKilograms,
            state.initialTotalThermalEnergyJoules, state.initialTotalMantleEnergyJoules, state.elapsedSimulationClock,
            state.completedStepCount, 0.0, &workers
        ).maximumBasalGeothermalFluxWattsPerSquareMeter;
    };

    struct FluxCase {
        const char* name;
        float commonFluxWattsPerSquareMeter;
        float finalFluxWattsPerSquareMeter;
    };
    constexpr std::array cases{
        FluxCase{"negative", -6.0f, -2.0f},
        FluxCase{"mixed", -6.0f, 4.0f},
        FluxCase{"zero", 0.0f, 0.0f},
    };
    for (const auto& testCase : cases) {
        auto& seededFlux = state.basalGeothermalFluxWattsPerSquareMeter;
        std::fill(seededFlux.begin(), seededFlux.end(), testCase.commonFluxWattsPerSquareMeter);
        seededFlux.back() = testCase.finalFluxWattsPerSquareMeter;
        for (std::size_t cellIndex = 0U; cellIndex < gpuCells.size(); ++cellIndex) {
            gpuCells[cellIndex].basalGeothermalFluxWattsPerSquareMeter = static_cast<float>(seededFlux[cellIndex]);
        }

        const double expectedMaximum = *std::max_element(seededFlux.begin(), seededFlux.end());
        const double cpuMaximum =
            planet::computePlanetDiagnostics(grid, configuration, state).maximumBasalGeothermalFluxWattsPerSquareMeter;
        const double gpuMaximum = reportReadback(gpuCells);
        const double singleCellMaximum = reportReadback(std::span{gpuCells}.first(1U));
        std::printf(
            "[test-fast] #162 geothermal %s (W/m^2): expected=%.3f seeded=%.3f readback=%.3f first cell=%.3f\n",
            testCase.name, expectedMaximum, cpuMaximum, gpuMaximum, singleCellMaximum
        );
        passed &= cpuMaximum == expectedMaximum && gpuMaximum == expectedMaximum && singleCellMaximum == seededFlux.front();
    }

    const auto emptyCpuSummary = planet::computePlanetDiagnostics({}, configuration, {});
    if (!passed || emptyCpuSummary.maximumBasalGeothermalFluxWattsPerSquareMeter != 0.0 || reportReadback({}) != 0.0) {
        std::fprintf(stderr, "[test-fast] FAILED (#162 signed basal geothermal maximum)\n");
        return false;
    }
    return true;
}

} // namespace derivean::application::test
