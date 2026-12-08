// The same seeded mantle and crust compare compositional separation, conservation, and emergent isostatic relief (281 lines).
#include "interior/differentiation/DifferentiationChecks.hpp"

#include "interior/fixture/InteriorWarpFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "material/type/MaterialIdentifier.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/transition/fn/MoveSurfaceCameraAndReanchor.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application::test::interior::differentiation {

// 8. Slice 4.3 (#95): GPU 3-layer separation, Peridotite->Basalt->Granite differentiation,
//    crust age vs resurfacing, Airy + thermal isostatic topography (+100y / +2000y),
//    multi-kyr mountains/basins propagating identically into landed D0-D3 surface voxels,
//    and same-seed Exp A vs A+B vs A+B+Isostasy toggle verification.
bool verifyCrustDifferentiation(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation;

    engine::world::SimulationWorldState gpuWorld = engine::world::createInitialSimulationWorld(42ULL);

    render::simulation::GpuSimulationEngine gpuEngine;
    if (!gpuEngine.initialize(graphicsDevice, gpuWorld)) {
        return false;
    }

    // Jump +100y on GPU and verify Slice 4.3 conservation and physical invariants.
    advancePlanetOnlyWarpYears(graphicsDevice, gpuEngine, gpuWorld, 100.0);
    if (!gpuEngine.syncCurrentPlanetStateBlocking(gpuWorld)) {
        gpuEngine.shutdown();
        return false;
    }
    const auto diag100y = gpuWorld.latestPlanetDiagnostics;
    const double relief100y = diag100y.maximumBedrockElevationMeters - diag100y.minimumBedrockElevationMeters;

    // Advance to +2000y on GPU to verify emergent Granite proto-highlands, Basalt shields, and km-scale relief.
    advancePlanetOnlyWarpYears(graphicsDevice, gpuEngine, gpuWorld, 1900.0);
    if (!gpuEngine.syncCurrentPlanetStateBlocking(gpuWorld)) {
        gpuEngine.shutdown();
        return false;
    }
    const auto diag2000y = gpuWorld.latestPlanetDiagnostics;
    const double relief2000y = diag2000y.maximumBedrockElevationMeters - diag2000y.minimumBedrockElevationMeters;

    std::uint32_t highlandCell = 0U;
    std::uint32_t basinCell = 0U;
    std::uint32_t graniteCell = UINT32_MAX;
    std::uint32_t basaltCell = UINT32_MAX;
    double maxBedrockVal = -1.0e30;
    double minBedrockVal = 1.0e30;
    std::size_t basaltCount = 0U;
    std::size_t graniteCount = 0U;
    std::size_t distinctLithCount = 0U;
    double minAsthVis = 1.0e9;
    double maxAsthVis = -1.0e9;
    for (std::uint32_t i = 0U; i < gpuWorld.planetGrid.totalCellCount; ++i) {
        const double b = gpuWorld.currentPlanetState.bedrockElevationMeters[i];
        if (b > maxBedrockVal) {
            maxBedrockVal = b;
            highlandCell = i;
        }
        if (b < minBedrockVal) {
            minBedrockVal = b;
            basinCell = i;
        }
        if (gpuWorld.currentPlanetState.cellMaterialIdentifiers[i] == material::MaterialIdentifier::Basalt) {
            ++basaltCount;
            if (basaltCell == UINT32_MAX && gpuWorld.currentPlanetState.solidFraction[i] >= 0.999) {
                basaltCell = i;
            }
        } else if (gpuWorld.currentPlanetState.cellMaterialIdentifiers[i] == material::MaterialIdentifier::Granite) {
            ++graniteCount;
            if (graniteCell == UINT32_MAX && gpuWorld.currentPlanetState.solidFraction[i] >= 0.999) {
                graniteCell = i;
            }
        }
        if (gpuWorld.currentPlanetState.lithosphereThicknessMeters[i] >
            gpuWorld.currentPlanetState.chemicalCrustThicknessMeters[i] + 10.0) {
            ++distinctLithCount;
        }
        minAsthVis = std::min(minAsthVis, gpuWorld.currentPlanetState.asthenosphereLog10ViscosityPascalSeconds[i]);
        maxAsthVis = std::max(maxAsthVis, gpuWorld.currentPlanetState.asthenosphereLog10ViscosityPascalSeconds[i]);
    }

    // Land on the emergent Airy highland/basin AND differentiated Granite/Basalt cells:
    // verify D0-D3 centers, GPU crosshair probe, and post-reanchor shifted/stepped D0 all preserve exact lithology (#95 Finding 1).
    const auto landAndInspectCell = [&](
        std::uint32_t targetCell,
        double& outBedrock,
        std::uint32_t outDomainSlots[4],
        std::uint32_t& outProbeSlot,
        std::uint32_t& outPostShiftSlot
    ) -> bool {
        const auto dir = gpuWorld.planetGrid.cellDirections[targetCell];
        engine::world::switchActiveViewMode(gpuWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(gpuWorld, dir);
        gpuEngine.preparePendingSurfaceTransition(gpuWorld);
        std::vector<engine::gpu::GpuSurfaceCellState> states;
        if (!gpuEngine.downloadActiveSurfaceStates(states)) {
            return false;
        }
        outBedrock = static_cast<double>(states[flatSurfaceIndex(0U, 256U, 256U)].bedrockElevationMeters);
        for (std::uint32_t d = 0U; d < 4U; ++d) {
            outDomainSlots[d] = static_cast<std::uint32_t>(
                std::lround(states[flatSurfaceIndex(d, 256U, 256U)].gpuMaterialIndex)
            );
        }
        // Run GPU crosshair probe + 8 m walking reanchor shift + live step and confirm lithology stays intact.
        const float probeAlt = static_cast<float>(outBedrock + 200.0);
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            gpuEngine.dispatchFrameSimulation(
                cmd, gpuWorld, 1.0 / 60.0, glm::vec3{0.0f, probeAlt, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
            );
            SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(cmd);
            gpuEngine.trackSubmittedFence(fence, false);
            gpuEngine.pollCompletedReadbacks(gpuWorld, true);
        }
        outProbeSlot = static_cast<std::uint32_t>(std::lround(gpuEngine.latestProbeResult().gpuMaterialIndex));

        engine::world::moveSurfaceCameraAndReanchor(gpuWorld, 16.0f, 0.0f, 0.0f);
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            gpuEngine.dispatchFrameSimulation(
                cmd, gpuWorld, 1.0 / 60.0, glm::vec3{0.0f, probeAlt, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
            );
            SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(cmd);
            gpuEngine.trackSubmittedFence(fence, false);
            gpuEngine.pollCompletedReadbacks(gpuWorld, true);
        }
        if (!gpuEngine.downloadActiveSurfaceStates(states)) {
            return false;
        }
        outPostShiftSlot = static_cast<std::uint32_t>(
            std::lround(states[flatSurfaceIndex(0U, 256U, 256U)].gpuMaterialIndex)
        );
        return true;
    };
    double highlandD0Bedrock = 0.0;
    double basinD0Bedrock = 0.0;
    double graniteD0Bedrock = 0.0;
    double basaltD0Bedrock = 0.0;
    std::uint32_t tmpSlots[4]{}, graniteSlots[4]{}, basaltSlots[4]{};
    std::uint32_t tmpProbe = 0U, tmpShift = 0U;
    std::uint32_t graniteProbe = 0U, graniteShift = 0U;
    std::uint32_t basaltProbe = 0U, basaltShift = 0U;
    const bool landedOk =
        landAndInspectCell(highlandCell, highlandD0Bedrock, tmpSlots, tmpProbe, tmpShift) &&
        landAndInspectCell(basinCell, basinD0Bedrock, tmpSlots, tmpProbe, tmpShift) &&
        (graniteCell != UINT32_MAX) &&
        landAndInspectCell(graniteCell, graniteD0Bedrock, graniteSlots, graniteProbe, graniteShift) &&
        (basaltCell != UINT32_MAX) &&
        landAndInspectCell(basaltCell, basaltD0Bedrock, basaltSlots, basaltProbe, basaltShift);
    gpuEngine.shutdown();

    const std::uint32_t expectedGraniteSlot =
        material::computeGpuMaterialTableIndex(material::MaterialIdentifier::Granite);
    const std::uint32_t expectedBasaltSlot =
        material::computeGpuMaterialTableIndex(material::MaterialIdentifier::Basalt);
    const bool lithologyPreservedOnLanding =
        landedOk &&
        (graniteSlots[0] == expectedGraniteSlot && graniteSlots[1] == expectedGraniteSlot &&
         graniteSlots[2] == expectedGraniteSlot && graniteSlots[3] == expectedGraniteSlot &&
         graniteProbe == expectedGraniteSlot && graniteShift == expectedGraniteSlot) &&
        (basaltSlots[0] == expectedBasaltSlot && basaltSlots[1] == expectedBasaltSlot &&
         basaltSlots[2] == expectedBasaltSlot && basaltSlots[3] == expectedBasaltSlot &&
         basaltProbe == expectedBasaltSlot && basaltShift == expectedBasaltSlot);

    // Same-seed A/B toggle check on Metal GPU (#95 Finding 3): Exp A+B (isostasy OFF) must remain flat (0 m)
    // in BOTH planetary state AND landed local D0-D3 bedrock!
    engine::world::SimulationWorldState abWorld = engine::world::createInitialSimulationWorld(42ULL);
    planet::applyPlanetPhysicsToggles(abWorld.planetConfiguration, planet::PlanetPhysicsToggles{true, true, false, false});
    abWorld.initialPlanetState = planet::initializePlanetState(abWorld.planetGrid, abWorld.planetConfiguration);
    abWorld.currentPlanetState = abWorld.initialPlanetState;
    render::simulation::GpuSimulationEngine abEngine;
    if (!abEngine.initialize(graphicsDevice, abWorld)) {
        return false;
    }
    advancePlanetOnlyWarpYears(graphicsDevice, abEngine, abWorld, 100.0);
    if (!abEngine.syncCurrentPlanetStateBlocking(abWorld)) {
        abEngine.shutdown();
        return false;
    }
    const double abRelief =
        abWorld.latestPlanetDiagnostics.maximumBedrockElevationMeters -
        abWorld.latestPlanetDiagnostics.minimumBedrockElevationMeters;
    engine::world::switchActiveViewMode(abWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(abWorld, abWorld.planetGrid.cellDirections[13032U % abWorld.planetGrid.totalCellCount]);
    abEngine.preparePendingSurfaceTransition(abWorld);
    std::vector<engine::gpu::GpuSurfaceCellState> abSurfaceStates;
    const bool abDownloaded = abEngine.downloadActiveSurfaceStates(abSurfaceStates);
    double abSurfaceMaxAbsBedrock = 0.0;
    if (abDownloaded) {
        for (std::uint32_t d = 0U; d < 4U; ++d) {
            for (std::uint32_t n = 0U; n < 512U; n += 16U) {
                for (std::uint32_t e = 0U; e < 512U; e += 16U) {
                    abSurfaceMaxAbsBedrock = std::max(
                        abSurfaceMaxAbsBedrock,
                        std::abs(static_cast<double>(abSurfaceStates[flatSurfaceIndex(d, e, n)].bedrockElevationMeters))
                    );
                }
            }
        }
    }
    abEngine.shutdown();

    // Same-seed Exp A (cooling only, plumes & isostasy OFF) check on GPU: zero plumes and zero bedrock relief.
    engine::world::SimulationWorldState expAWorld = engine::world::createInitialSimulationWorld(42ULL);
    planet::applyPlanetPhysicsToggles(expAWorld.planetConfiguration, planet::PlanetPhysicsToggles{true, false, false, false});
    expAWorld.initialPlanetState = planet::initializePlanetState(expAWorld.planetGrid, expAWorld.planetConfiguration);
    expAWorld.currentPlanetState = expAWorld.initialPlanetState;
    render::simulation::GpuSimulationEngine expAEngine;
    if (!expAEngine.initialize(graphicsDevice, expAWorld)) {
        return false;
    }
    advancePlanetOnlyWarpYears(graphicsDevice, expAEngine, expAWorld, 100.0);
    const bool expASynced = expAEngine.syncCurrentPlanetStateBlocking(expAWorld);
    expAEngine.shutdown();
    const double expARelief =
        expAWorld.latestPlanetDiagnostics.maximumBedrockElevationMeters -
        expAWorld.latestPlanetDiagnostics.minimumBedrockElevationMeters;
    const bool expAFrozenAndFlat =
        expASynced &&
        (expAWorld.latestPlanetDiagnostics.maximumTemperatureKelvin < 400.0) &&
        (expARelief < 1.0e-5);

    const bool slice43GpuPassed =
        lithologyPreservedOnLanding &&
        abDownloaded &&
        expAFrozenAndFlat &&
        (relief100y > 900.0) &&
        (relief2000y > 1800.0) &&
        (diag100y.maximumChemicalCrustThicknessMeters <= 35000.01) &&
        (diag2000y.maximumChemicalCrustThicknessMeters > 4000.0) &&
        (diag2000y.maximumChemicalCrustThicknessMeters <= 35000.01) &&
        (diag2000y.maximumCrustFelsicFraction >= 0.70) &&
        (basaltCount >= 1U && graniteCount >= 1U) &&
        (distinctLithCount > gpuWorld.planetGrid.totalCellCount / 4U) &&
        (minAsthVis >= 18.0 && maxAsthVis <= 25.0 && (maxAsthVis - minAsthVis) > 0.5) &&
        ((highlandD0Bedrock - basinD0Bedrock) > 1500.0) &&
        (abRelief < 1.0e-5) &&
        (abSurfaceMaxAbsBedrock < 1.0e-5) &&
        (std::abs(diag100y.relativeCrustMantleMassDrift) < 1.0e-6) &&
        (std::abs(diag2000y.relativeCrustMantleMassDrift) < 1.0e-6) &&
        (std::abs(diag100y.relativeEnergyBudgetDrift) < 1.0e-9) &&
        (std::abs(diag2000y.relativeEnergyBudgetDrift) < 1.0e-9);

    std::printf(
        "[test-gpu] #95 Slice 4.3 GPU (+100y/+2000y): relief=%.1f/%.1f m | maxChem=%.1f m fMax=%.3f | "
        "D0(high=%.1f vs basin=%.1f m) | landLith(G=%u/%u/%u/%u p=%u s=%u B=%u/%u/%u/%u p=%u s=%u) | basalt=%zu granite=%zu | ExpA(maxT=%.1f r=%.4f) A+B(p=%.4f s=%.4f m) | massDrift=%.2e drift=%.2e\n",
        relief100y, relief2000y, diag2000y.maximumChemicalCrustThicknessMeters, diag2000y.maximumCrustFelsicFraction,
        highlandD0Bedrock, basinD0Bedrock,
        graniteSlots[0], graniteSlots[1], graniteSlots[2], graniteSlots[3], graniteProbe, graniteShift,
        basaltSlots[0], basaltSlots[1], basaltSlots[2], basaltSlots[3], basaltProbe, basaltShift,
        basaltCount, graniteCount,
        expAWorld.latestPlanetDiagnostics.maximumTemperatureKelvin, expARelief,
        abRelief, abSurfaceMaxAbsBedrock,
        diag2000y.relativeCrustMantleMassDrift, diag2000y.relativeEnergyBudgetDrift
    );
    if (!slice43GpuPassed) {
        std::fprintf(stderr, "[test-gpu] FAILED (#95 Slice 4.3 GPU contract)\n");
        return false;
    }
    return true;
}

} // namespace derivean::application::test::interior::differentiation
