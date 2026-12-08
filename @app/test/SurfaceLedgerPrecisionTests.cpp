#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "runner/fn/StepDesktopGpuFrame.hpp"
#include "surface/ledger/fn/ReadSurfaceDomainLedger.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "math/type/Vector3Double.hpp"
#include "GpuContractTests.hpp"

#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"

#include <cstring>
#include <limits>

namespace derivean::application::test {
namespace {

using SurfaceLedger = std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>;

double measureFinestDomainHeatChange(
    const std::vector<engine::gpu::GpuSurfaceCellState>& before,
    const std::vector<engine::gpu::GpuSurfaceCellState>& after
) noexcept {
    constexpr double spacing = engine::gpu::gpuSurfaceDomainSpacingMeters.front();
    double heatChange = 0.0;
    for (std::size_t cellIndex = 0; cellIndex < engine::gpu::gpuSurfaceCellsPerDomain; ++cellIndex) {
        const auto& original = before[cellIndex];
        const auto& changed = after[cellIndex];
        heatChange += (static_cast<double>(changed.depthTemperatureProduct) - original.depthTemperatureProduct +
                       (static_cast<double>(changed.depthTemperatureProductLow) - original.depthTemperatureProductLow)) *
            spacing * spacing;
    }
    return heatChange;
}

} // namespace

bool verifySurfaceLedgerPrecision(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace engine;
    namespace material = simulation::material;
    auto worldState = world::createInitialSimulationWorld(42ULL);
    auto& configuration = worldState.planetConfiguration;
    configuration.primaryFluidMaterial = material::MaterialIdentifier::Water;
    configuration.referenceFluidDepthMeters = 4.0;
    configuration.initialMeanTemperatureKelvin = 290.0;
    configuration.initialTemperatureAnomalyKelvin = 0.0;
    configuration.initialWaveAmplitudeMeters = 0.0;
    worldState.initialPlanetState = simulation::planet::initializePlanetState(worldState.planetGrid, configuration);
    worldState.currentPlanetState = worldState.initialPlanetState;
    worldState.isSimulationPaused = true;
    world::switchActiveViewMode(worldState, camera::ViewMode::SurfaceVoxels);
    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }

    constexpr float initialColumnDepthMeters = 4.0f;
    constexpr float initialTemperatureKelvin = 290.0f;
    const double initialHeat = initialColumnDepthMeters *
        material::computeSpecificEnthalpyEquivalentKelvin(initialTemperatureKelvin, material::MaterialIdentifier::Water);
    const float waterSlot = static_cast<float>(material::computeGpuMaterialTableIndex(material::MaterialIdentifier::Water));
    gpu::GpuSurfaceCellState stillWater{};
    stillWater.fluidDepthMeters = initialColumnDepthMeters;
    stillWater.temperatureKelvin = initialTemperatureKelvin;
    stillWater.depthTemperatureProduct = static_cast<float>(initialHeat);
    stillWater.depthTemperatureProductLow = static_cast<float>(initialHeat - stillWater.depthTemperatureProduct);
    stillWater.gpuMaterialIndex = waterSlot;
    stillWater.thermodynamicMaterialIndex = waterSlot;
    stillWater.thermalColumnDepthMeters = initialColumnDepthMeters;
    std::vector<gpu::GpuSurfaceCellState> before(gpu::gpuSurfaceTotalCellCount, stillWater);
    std::vector<gpu::GpuSurfaceCellState> after;
    if (!simulationEngine.uploadSurfaceStatesBlocking(before) || !simulationEngine.uploadSurfaceBoundaryLedgerBlocking({})) {
        return false;
    }

    const auto homeDirection = worldState.surfaceAnchor.anchorDirection;
    const auto heatSurface = [&](double radiusMeters, float temperatureKelvin, SurfaceLedger& result) {
        voxel::SurfaceLocalModification edit{};
        edit.centerUnitDirection = homeDirection;
        edit.radiusMeters = radiusMeters;
        edit.overrideTemperatureKelvin = temperatureKelvin;
        return simulationEngine.applyLocalSurfaceModification(worldState, edit) &&
            simulationEngine.downloadActiveSurfaceStates(after) && simulationEngine.downloadSurfaceBoundaryLedger(result);
    };

    SurfaceLedger afterLargeEdit{};
    if (!heatSurface(8.0, 350.0f, afterLargeEdit)) {
        return false;
    }
    const double largePhysicalChange = measureFinestDomainHeatChange(before, after);
    const double largeLedgerHeat = readSurfaceBoundaryEnthalpyKelvinCubicMeters(afterLargeEdit.front());
    const float largeHeatHighPart = afterLargeEdit.front().cumulativeBoundaryEnthalpyKelvinCubicMetersHigh;
    const double largeHeatFloatSpacing =
        std::nextafter(largeHeatHighPart, std::numeric_limits<float>::infinity()) - largeHeatHighPart;
    // The first edit covers thousands of cells and uses an FP32 workgroup reduction before the ledger add.
    if (!(largePhysicalChange > 40'000.0) || std::abs(largePhysicalChange - largeLedgerHeat) > 0.02 ||
        afterLargeEdit.front().accountingEventCount != 1.0f) {
        std::fprintf(stderr, "[test-gpu] #227 large edit: cells %.9f, ledger %.9f K m³\n", largePhysicalChange, largeLedgerHeat);
        return false;
    }

    before.swap(after);
    SurfaceLedger previousLedger = afterLargeEdit;
    const auto checkSmallEdit = [&](float temperatureKelvin, float expectedEventCount, bool isWarming) {
        SurfaceLedger nextLedger{};
        // At the anchor this radius covers only the four central D0 cells.
        if (!heatSurface(0.095, temperatureKelvin, nextLedger)) {
            return false;
        }
        const double physicalChange = measureFinestDomainHeatChange(before, after);
        const double ledgerChange = readSurfaceBoundaryEnthalpyKelvinCubicMeters(nextLedger.front()) -
            readSurfaceBoundaryEnthalpyKelvinCubicMeters(previousLedger.front());
        const bool passed = std::abs(physicalChange) > 0.0001 && std::abs(physicalChange) < 0.5 * largeHeatFloatSpacing &&
            (physicalChange > 0.0) == isWarming &&
            std::abs(physicalChange - ledgerChange) < 1.0e-8 &&
            nextLedger.front().accountingEventCount == expectedEventCount;
        std::fprintf(
            passed ? stdout : stderr,
            "[test-gpu] #227 edit %.0f: %s | cells %+.9f, ledger %+.9f, previous FP32 spacing %.9f K m³\n",
            expectedEventCount, passed ? "PASS" : "FAIL", physicalChange, ledgerChange, largeHeatFloatSpacing
        );
        before.swap(after);
        previousLedger = nextLedger;
        return passed;
    };
    if (!checkSmallEdit(350.001f, 2.0f, true)) {
        return false;
    }

    const SurfaceLedger saved = previousLedger;
    const auto land = [&](const simulation::math::Vector3Double& direction) {
        world::switchActiveViewMode(worldState, camera::ViewMode::OrbitalGlobe);
        world::landAtPlanetDirection(worldState, direction);
        simulationEngine.preparePendingSurfaceTransition(worldState);
        for (unsigned frame = 0; frame < 400U && simulationEngine.isSurfaceTransitionInProgress(); ++frame) {
            stepEngineDesktopOrder(graphicsDevice, simulationEngine, worldState, 0.016);
        }
        return !simulationEngine.isSurfaceTransitionInProgress() && worldState.activeViewMode == camera::ViewMode::SurfaceVoxels;
    };
    const simulation::math::Vector3Double distantDirection{
        -homeDirection.coordinateX, -homeDirection.coordinateY, -homeDirection.coordinateZ
    };
    // A paused detour and warm return exercise the production surface and ledger cache copy/restore.
    if (!land(distantDirection) || !land(homeDirection) || !simulationEngine.downloadSurfaceBoundaryLedger(previousLedger) ||
        std::memcmp(&saved, &previousLedger, sizeof(saved)) != 0 ||
        !simulationEngine.downloadActiveSurfaceStates(after) ||
        std::memcmp(before.data(), after.data(), before.size() * sizeof(before.front())) != 0) {
        std::fprintf(stderr, "[test-gpu] #227 surface columns or ledger changed across a paused warm return\n");
        return false;
    }
    if (!checkSmallEdit(350.0f, 3.0f, false)) {
        return false;
    }

    // At 2^16 the FP32 spacing doubles. Place the ledger one representable step below
    // that boundary and exercise the real modification reduction with five sub-ULP transfers.
    constexpr float precisionBoundary = 65'536.0f;
    float testTemperatureKelvin = 350.0f;
    float expectedEventCount = 3.0f;
    for (const float transferSign : {1.0f, -1.0f}) {
        previousLedger.front().cumulativeBoundaryEnthalpyKelvinCubicMetersHigh =
            transferSign * std::nextafter(precisionBoundary, 0.0f);
        previousLedger.front().cumulativeBoundaryEnthalpyKelvinCubicMetersLow = 0.0f;
        if (!simulationEngine.uploadSurfaceBoundaryLedgerBlocking(previousLedger)) {
            return false;
        }
        for (unsigned edit = 0; edit < 5U; ++edit) {
            testTemperatureKelvin += 0.004f * transferSign;
            expectedEventCount += 1.0f;
            if (!checkSmallEdit(testTemperatureKelvin, expectedEventCount, transferSign > 0.0f)) {
                return false;
            }
        }
        const double finalHeat = readSurfaceBoundaryEnthalpyKelvinCubicMeters(previousLedger.front());
        std::printf("[test-gpu] #227 increased FP32 spacing: final ledger %+.9f K m³\n", finalHeat);
        if (transferSign * finalHeat <= precisionBoundary) {
            return false;
        }
    }
    return true;
}

} // namespace derivean::application::test
