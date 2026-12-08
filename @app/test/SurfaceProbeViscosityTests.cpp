#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/inspection/fn/BuildFrameDiagnosticReport.hpp"
#include "GpuContractTests.hpp"

#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "voxel/type/SurfaceLocalModification.hpp"

#include <SDL3/SDL_gpu.h>

namespace derivean::application::test {

bool verifySurfaceProbeViscosity(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace engine;
    namespace material = simulation::material;
    using material::MaterialIdentifier;

    constexpr float waterTemperatureKelvin = 298.15f;
    constexpr float meltTemperatureKelvin = 2200.0f;
    constexpr double layerDepthMeters = 4.0;
    auto worldState = world::createInitialSimulationWorld(42ULL);
    auto& configuration = worldState.planetConfiguration;
    configuration.primaryFluidMaterial = MaterialIdentifier::Water;
    configuration.initialMeanTemperatureKelvin = waterTemperatureKelvin;
    configuration.initialTemperatureAnomalyKelvin = 0.0;
    configuration.initialWaveAmplitudeMeters = 0.0;
    worldState.initialPlanetState = simulation::planet::initializePlanetState(worldState.planetGrid, configuration);
    worldState.currentPlanetState = worldState.initialPlanetState;
    world::switchActiveViewMode(worldState, camera::ViewMode::SurfaceVoxels);
    worldState.isSimulationPaused = true;

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }
    const auto& originFootProbe = worldState.latestSurfaceProbeResult;
    if (originFootProbe.patchValidFlag < 0.5f || originFootProbe.hasCrosshairRaySample ||
        originFootProbe.hitViscosityPascalSeconds != 0.0f) {
        std::fprintf(stderr, "[test-gpu] FAILED (#224 origin foot probe exposed crosshair viscosity)\n");
        return false;
    }

    const auto materialSlot = [](MaterialIdentifier identifier) {
        return static_cast<float>(material::computeGpuMaterialTableIndex(identifier));
    };
    const auto makeColumn = [&](MaterialIdentifier visibleMaterial, MaterialIdentifier thermodynamicMaterial,
                                float temperatureKelvin, float solidFraction) {
        gpu::GpuSurfaceCellState column{};
        column.fluidDepthMeters = static_cast<float>(layerDepthMeters);
        column.temperatureKelvin = temperatureKelvin;
        column.depthTemperatureProduct = static_cast<float>(layerDepthMeters *
            material::computeSpecificEnthalpyEquivalentKelvin(temperatureKelvin, thermodynamicMaterial));
        column.solidFraction = solidFraction;
        column.gpuMaterialIndex = materialSlot(visibleMaterial);
        column.thermodynamicMaterialIndex = materialSlot(thermodynamicMaterial);
        return column;
    };
    std::vector<gpu::GpuSurfaceCellState> surfaceStates(gpu::gpuSurfaceTotalCellCount);
    auto waterColumn = makeColumn(MaterialIdentifier::Water, MaterialIdentifier::Water, waterTemperatureKelvin, 0.0f);
    for (std::uint32_t domain = 0; domain < gpu::gpuSurfaceDomainCount; ++domain) {
        waterColumn.bedrockElevationMeters = gpu::gpuSurfaceDomainReferenceDepthMeters[domain] - waterColumn.fluidDepthMeters;
        std::fill_n(surfaceStates.begin() + flatSurfaceIndex(domain, 0, 0), gpu::gpuSurfaceCellsPerDomain, waterColumn);
    }
    if (!simulationEngine.uploadSurfaceStatesBlocking(surfaceStates)) {
        return false;
    }

    const auto moltenMagma = material::makeMoltenMaterial(MaterialIdentifier::SilicateMagma);
    voxel::SurfaceLocalModification modification{};
    modification.centerUnitDirection = worldState.surfaceAnchor.anchorDirection;
    modification.radiusMeters = 3.0;
    modification.overrideTemperatureKelvin = meltTemperatureKelvin;
    modification.overrideGpuMaterialIndex = materialSlot(moltenMagma);
    if (!simulationEngine.applyLocalSurfaceModification(worldState, modification)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#224 local magma edit)\n");
        return false;
    }

    const auto verifyInspection = [&](const char* description, float eastMeters, MaterialIdentifier expectedMaterial,
                                      double expectedTemperatureKelvin, double expectedSolidFraction,
                                      double expectedViscosityPascalSeconds) {
        worldState.cameraState.surfacePositionMeters = {eastMeters, 20.0f, 0.0f};
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commandBuffer == nullptr) {
            std::fprintf(stderr, "[test-gpu] FAILED (#224 acquire probe): %s\n", SDL_GetError());
            return false;
        }
        simulationEngine.dispatchFrameSimulation(
            commandBuffer, worldState, 0.0, worldState.cameraState.surfacePositionMeters, {0.0f, -1.0f, 0.0f}, false
        );
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        if (fence == nullptr) {
            std::fprintf(stderr, "[test-gpu] FAILED (#224 submit probe): %s\n", SDL_GetError());
            return false;
        }
        simulationEngine.trackSubmittedFence(fence, false);
        simulationEngine.pollCompletedReadbacks(worldState, true);

        const auto& probe = worldState.latestSurfaceProbeResult;
        const auto report = world::buildFrameDiagnosticReport(worldState, probe, 1.0f, 0.5f, 0.5f, 0.0);
        const auto& sample = report.inspectedVoxelColumn;
        const bool passed = probe.hitFoundFlag > 0.5f && probe.hitDomainIndex == 0.0f && sample.hasValidHit &&
            sample.materialIdentifier == expectedMaterial && std::abs(sample.localEastMeters - eastMeters) < 0.001 &&
            std::abs(sample.temperatureKelvin - expectedTemperatureKelvin) < 0.001 &&
            std::abs(sample.solidFraction - expectedSolidFraction) < 1.0e-5 &&
            std::abs(sample.viscosityPascalSeconds / expectedViscosityPascalSeconds - 1.0) < 1.0e-4;
        std::printf(
            "[test-gpu] #224 %s %s: hit=%.0f domain=%.0f E=%.2f m material=%u T=%.3f K solid=%.4f "
            "viscosity=%.9g Pa*s (expected %.9g)\n",
            description, passed ? "PASS" : "FAIL", probe.hitFoundFlag, probe.hitDomainIndex, sample.localEastMeters,
            static_cast<unsigned>(sample.materialIdentifier), sample.temperatureKelvin, sample.solidFraction,
            sample.viscosityPascalSeconds, expectedViscosityPascalSeconds
        );
        return passed;
    };

    // Pátek et al. (2009), Table 8, and Giordano et al. (2008), dry pyrolite parameters credited in docs/credits.md.
    const bool waterPassed = verifyInspection("water", 6.0625f, MaterialIdentifier::Water, waterTemperatureKelvin,
                                             0.0, 889.996774e-6);
    const bool magmaPassed = verifyInspection("local magma", 0.0625f, moltenMagma, meltTemperatureKelvin,
                                              0.0, 0.0251773773);

    // Controlled probe input: preserve a distinct visible slot and a mobile thermodynamic parent.
    // At 1645 K and 30% solids, dry pyrolite with the Einstein–Roscoe factor (Roscoe, 1952) gives 5.99006 Pa*s.
    // The visible basalt's melt family would give 29.26896 Pa*s, so the lockup cap cannot hide a bad slot.
    constexpr float mushTemperatureKelvin = 1645.0f;
    constexpr float mushSolidFraction = 0.30f;
    auto mushColumn = makeColumn(MaterialIdentifier::Basalt, moltenMagma, mushTemperatureKelvin, mushSolidFraction);
    mushColumn.bedrockElevationMeters = gpu::gpuSurfaceDomainReferenceDepthMeters[0] - mushColumn.fluidDepthMeters;
    constexpr auto centerIndex = gpu::gpuSurfaceDomainHalfDimension;
    surfaceStates[flatSurfaceIndex(0, centerIndex, centerIndex)] = mushColumn;
    if (!simulationEngine.uploadSurfaceStatesBlocking(surfaceStates)) {
        return false;
    }
    const bool mushPassed = verifyInspection("visible solid basalt, silicate magma parent", 0.0625f, MaterialIdentifier::Basalt,
                                            mushTemperatureKelvin, mushSolidFraction, 5.99006073);
    return waterPassed && magmaPassed && mushPassed;
}

} // namespace derivean::application::test
