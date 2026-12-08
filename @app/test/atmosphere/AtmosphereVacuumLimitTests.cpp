#include "atmosphere/fixture/AtmosphereTestFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuPlanetAtmosphereCellState.hpp"
#include "gpu/type/GpuPlanetCellState.hpp"
#include "gpu/type/GpuPlanetMantleLayerState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>

namespace derivean::application::test::atmosphere {

namespace {

bool verifyVacuumParityCase(
    const render::device::GraphicsDevice& graphicsDevice,
    const char* caseLabel,
    const AtmosphereWorldOptions& disabledOptions,
    int liveStepCount,
    double preservedDynamicTopographyMeters,
    bool requirePositiveRadiogenicEnergy
) {
    AtmosphereWorldOptions zeroMassOptions = disabledOptions;
    zeroMassOptions.enablePlanetaryAtmosphere = true;
    zeroMassOptions.atmosphereConfiguration.initialReferenceSurfacePressurePascals = 0.0;

    engine::world::SimulationWorldState disabledWorld = createAtmosphereContractWorld(disabledOptions);
    engine::world::SimulationWorldState zeroMassWorld = createAtmosphereContractWorld(zeroMassOptions);

    if (preservedDynamicTopographyMeters != 0.0) {
        const std::size_t cellCount = disabledWorld.planetGrid.totalCellCount;
        disabledWorld.initialPlanetState.dynamicTopographyMeters.assign(cellCount, preservedDynamicTopographyMeters);
        disabledWorld.currentPlanetState.dynamicTopographyMeters.assign(cellCount, preservedDynamicTopographyMeters);
        zeroMassWorld.initialPlanetState.dynamicTopographyMeters.assign(cellCount, preservedDynamicTopographyMeters);
        zeroMassWorld.currentPlanetState.dynamicTopographyMeters.assign(cellCount, preservedDynamicTopographyMeters);
    }

    render::simulation::GpuSimulationEngine disabledEngine;
    render::simulation::GpuSimulationEngine zeroMassEngine;
    if (!disabledEngine.initialize(graphicsDevice, disabledWorld) ||
        !zeroMassEngine.initialize(graphicsDevice, zeroMassWorld)) {
        disabledEngine.shutdown();
        zeroMassEngine.shutdown();
        return false;
    }

    bool evolved = true;
    if (liveStepCount > 0) {
        evolved =
            advanceLiveGpuStepsAndSync(graphicsDevice, disabledEngine, disabledWorld, liveStepCount, 1.0 / 60.0) &&
            advanceLiveGpuStepsAndSync(graphicsDevice, zeroMassEngine, zeroMassWorld, liveStepCount, 1.0 / 60.0);
    }
    evolved = evolved &&
        advanceRadiativeTimeJumpsAndSync(graphicsDevice, disabledEngine, disabledWorld, 1, 10.0 * julianYearSeconds) &&
        advanceRadiativeTimeJumpsAndSync(graphicsDevice, zeroMassEngine, zeroMassWorld, 1, 10.0 * julianYearSeconds);

    std::vector<engine::gpu::GpuPlanetCellState> disabledCells;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> disabledMantle;
    std::vector<engine::gpu::GpuPlanetAtmosphereCellState> disabledAtmosphere;
    std::vector<engine::gpu::GpuPlanetCellState> zeroMassCells;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> zeroMassMantle;
    std::vector<engine::gpu::GpuPlanetAtmosphereCellState> zeroMassAtmosphere;
    const bool downloaded = evolved &&
        disabledEngine.downloadActivePlanetAndMantleStates(disabledCells, disabledMantle) &&
        disabledEngine.downloadActivePlanetAtmosphereStates(disabledAtmosphere) &&
        zeroMassEngine.downloadActivePlanetAndMantleStates(zeroMassCells, zeroMassMantle) &&
        zeroMassEngine.downloadActivePlanetAtmosphereStates(zeroMassAtmosphere);

    disabledEngine.shutdown();
    zeroMassEngine.shutdown();
    if (!downloaded || disabledCells.empty() || disabledAtmosphere.size() != disabledCells.size()) {
        std::fprintf(stderr, "[test-atmosphere] FAILED (%s): GPU execution or readback failed\n", caseLabel);
        return false;
    }

    const bool cellsBitIdentical =
        std::memcmp(
            disabledCells.data(),
            zeroMassCells.data(),
            disabledCells.size() * sizeof(engine::gpu::GpuPlanetCellState)
        ) == 0;
    const bool mantleBitIdentical =
        std::memcmp(
            disabledMantle.data(),
            zeroMassMantle.data(),
            disabledMantle.size() * sizeof(engine::gpu::GpuPlanetMantleLayerState)
        ) == 0;

    double maximumAtmosphereMagnitude = 0.0;
    for (const auto& cell : zeroMassAtmosphere) {
        maximumAtmosphereMagnitude = std::max(
            maximumAtmosphereMagnitude,
            std::abs(static_cast<double>(cell.lowerLayerMassKilogramsPerSquareMeterHigh))
        );
        maximumAtmosphereMagnitude = std::max(
            maximumAtmosphereMagnitude,
            std::abs(static_cast<double>(cell.upperLayerMassKilogramsPerSquareMeterHigh))
        );
        maximumAtmosphereMagnitude = std::max(
            maximumAtmosphereMagnitude,
            std::abs(static_cast<double>(cell.lowerLayerEnthalpyJoulesPerSquareMeterHigh))
        );
        maximumAtmosphereMagnitude = std::max(
            maximumAtmosphereMagnitude,
            std::abs(static_cast<double>(cell.upperLayerEnthalpyJoulesPerSquareMeterHigh))
        );
        maximumAtmosphereMagnitude = std::max(
            maximumAtmosphereMagnitude,
            std::abs(static_cast<double>(cell.cumulativeTopOfAtmosphereRadiatedJoulesPerSquareMeterHigh))
        );
        maximumAtmosphereMagnitude = std::max(
            maximumAtmosphereMagnitude,
            std::abs(static_cast<double>(cell.cumulativeTopOfAtmosphereAbsorbedSolarJoulesPerSquareMeterHigh))
        );
    }

    double maximumTopographyErrorMeters = 0.0;
    if (preservedDynamicTopographyMeters != 0.0) {
        for (std::size_t cellIndex = 0U; cellIndex < zeroMassMantle.size(); ++cellIndex) {
            maximumTopographyErrorMeters = std::max(
                maximumTopographyErrorMeters,
                std::abs(static_cast<double>(disabledMantle[cellIndex].dynamicTopographyMeters) - preservedDynamicTopographyMeters)
            );
            maximumTopographyErrorMeters = std::max(
                maximumTopographyErrorMeters,
                std::abs(static_cast<double>(zeroMassMantle[cellIndex].dynamicTopographyMeters) - preservedDynamicTopographyMeters)
            );
        }
    }

    const auto& disabledDiagnostics = disabledWorld.latestPlanetDiagnostics;
    const auto& zeroMassDiagnostics = zeroMassWorld.latestPlanetDiagnostics;
    const double radiatedScale = std::max(1.0, std::abs(disabledDiagnostics.totalRadiatedEnergyJoules));
    const bool diagnosticsMatch =
        std::abs(disabledDiagnostics.meanTemperatureKelvin - zeroMassDiagnostics.meanTemperatureKelvin) < 1.0e-12 &&
        std::abs(disabledDiagnostics.totalRadiatedEnergyJoules - zeroMassDiagnostics.totalRadiatedEnergyJoules) <=
            1.0e-12 * radiatedScale &&
        std::abs(zeroMassDiagnostics.relativeEnergyBudgetDrift) < 1.0e-9 &&
        zeroMassDiagnostics.totalAtmosphereMassKilograms == 0.0 &&
        (!requirePositiveRadiogenicEnergy || zeroMassDiagnostics.totalRadiogenicEnergyJoules > 0.0);

    if (!cellsBitIdentical ||
        !mantleBitIdentical ||
        maximumAtmosphereMagnitude > 0.0 ||
        maximumTopographyErrorMeters > 1.0e-4 ||
        !diagnosticsMatch) {
        std::fprintf(
            stderr,
            "[test-atmosphere] FAILED (%s): cellsBitExact=%d mantleBitExact=%d "
            "maximumAtmosphereMagnitude=%.3e topographyError=%.3e drift=%.3e\n",
            caseLabel,
            cellsBitIdentical ? 1 : 0,
            mantleBitIdentical ? 1 : 0,
            maximumAtmosphereMagnitude,
            maximumTopographyErrorMeters,
            zeroMassDiagnostics.relativeEnergyBudgetDrift
        );
        return false;
    }

    std::printf(
        "[test-atmosphere] %s: toggleOff==zeroMass bitExact=1 meanTemperature=%.2f K drift=%+.2e\n",
        caseLabel,
        zeroMassDiagnostics.meanTemperatureKelvin,
        zeroMassDiagnostics.relativeEnergyBudgetDrift
    );
    return true;
}

} // namespace

bool verifyAtmosphereVacuumLimit(const render::device::GraphicsDevice& graphicsDevice) {
    AtmosphereWorldOptions fullPhysicsOptions{};
    fullPhysicsOptions.randomSeed = 3831ULL;
    fullPhysicsOptions.enablePlanetaryAtmosphere = false;
    fullPhysicsOptions.enableRadiativeCoolingToSpace = true;
    fullPhysicsOptions.enableSolarInsolation = true;
    fullPhysicsOptions.enableInteriorGeothermalHeat = true;
    fullPhysicsOptions.enableRadiogenicDecay = true;
    fullPhysicsOptions.enableMantleConvectionAndPlumes = true;
    fullPhysicsOptions.enableDifferentiationAndIsostasy = true;
    fullPhysicsOptions.initialMeanTemperatureKelvin = 2250.0;
    fullPhysicsOptions.referenceFluidDepthMeters = 2000.0;
    if (!verifyVacuumParityCase(graphicsDevice, "vacuum limit full physics (+10y)", fullPhysicsOptions, 30, 0.0, false)) {
        return false;
    }

    AtmosphereWorldOptions radiogenicOnlyOptions{};
    radiogenicOnlyOptions.randomSeed = 3832ULL;
    radiogenicOnlyOptions.enablePlanetaryAtmosphere = false;
    radiogenicOnlyOptions.enableRadiativeCoolingToSpace = false;
    radiogenicOnlyOptions.enableSolarInsolation = false;
    radiogenicOnlyOptions.enableInteriorGeothermalHeat = false;
    radiogenicOnlyOptions.enableRadiogenicDecay = true;
    radiogenicOnlyOptions.enableMantleConvectionAndPlumes = false;
    radiogenicOnlyOptions.enableDifferentiationAndIsostasy = false;
    radiogenicOnlyOptions.initialMeanTemperatureKelvin = 2250.0;
    radiogenicOnlyOptions.referenceFluidDepthMeters = 2000.0;
    return verifyVacuumParityCase(
        graphicsDevice,
        "vacuum limit radiogenic-only preserved dynamicTopography (+10y)",
        radiogenicOnlyOptions,
        0,
        100.0,
        true
    );
}

} // namespace derivean::application::test::atmosphere
