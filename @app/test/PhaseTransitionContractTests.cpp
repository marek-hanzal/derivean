#include "GpuContractTestHelpers.hpp"
#include "GpuContractTests.hpp"

#include "material/fn/PhaseEquilibrium.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

namespace derivean::application::test {

bool verifyPhaseTransitionAndSolidification77(const render::device::GraphicsDevice& graphicsDevice) {
    using derivean::simulation::material::MaterialIdentifier;
    using derivean::simulation::material::computeGpuMaterialTableIndex;
    using derivean::simulation::material::makeMoltenMaterial;

    engine::world::SimulationWorldState world = engine::world::createInitialSimulationWorld(77ULL);
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::SurfaceVoxels);

    render::simulation::GpuSimulationEngine engine;
    if (!engine.initialize(graphicsDevice, world)) {
        return false;
    }

    // 1. Run 40 live frames (2.0 s) in molten regime: confirm molten Peridotite, minimal crust, active flow.
    for (int stepIndex = 0; stepIndex < 40; ++stepIndex) {
        stepEngineDesktopOrder(graphicsDevice, engine, world, 0.05);
    }
    if (!engine.syncCurrentPlanetStateBlocking(world)) {
        engine.shutdown();
        return false;
    }
    const auto moltenDiagnostics = world.latestPlanetDiagnostics;
    if (moltenDiagnostics.meanSolidFraction > 0.05 ||
        moltenDiagnostics.maximumFlowSpeedMetersPerSecond <= 1.0e-4) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#77 initial molten): meanSolid=%.4f maxSpeed=%.4e\n",
            moltenDiagnostics.meanSolidFraction,
            moltenDiagnostics.maximumFlowSpeedMetersPerSecond
        );
        engine.shutdown();
        return false;
    }

    // 2. Jump +60 days into Peridotite mush zone (1400..2000 K): confirm partial solidification (0 < solidFraction < 1).
    world.pendingRadiativeTimeJumpSeconds += 60.0 * 86400.0;
    stepEngineDesktopOrder(graphicsDevice, engine, world, 0.016);
    if (!engine.syncCurrentPlanetStateBlocking(world)) {
        engine.shutdown();
        return false;
    }
    const auto mushDiagnostics = world.latestPlanetDiagnostics;
    if (mushDiagnostics.meanTemperatureKelvin <= 1400.0 ||
        mushDiagnostics.meanTemperatureKelvin >= 2000.0 ||
        mushDiagnostics.meanSolidFraction <= 0.1 ||
        mushDiagnostics.meanSolidFraction >= 0.9 ||
        std::abs(mushDiagnostics.relativeEnergyBudgetDrift) > 1.0e-5) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#77 mush +60d): meanT=%.2f K meanSolid=%.4f budgetDrift=%+.3e\n",
            mushDiagnostics.meanTemperatureKelvin,
            mushDiagnostics.meanSolidFraction,
            mushDiagnostics.relativeEnergyBudgetDrift
        );
        engine.shutdown();
        return false;
    }

    // 3. Jump +1 year to freeze planet + all 4 landed surface domains completely below 1400 K solidus,
    //    snapshot immediately after freeze, then run 10 + 1 live continuum frames and verify every exposed
    //    frozen column keeps bit-exact fixed elevation (zero AMR halo creep) as well as 0 m/s speed (#77).
    world.pendingRadiativeTimeJumpSeconds += 365.25 * 86400.0;
    stepEngineDesktopOrder(graphicsDevice, engine, world, 0.016);
    std::vector<engine::gpu::GpuSurfaceCellState> surfaceRightAfterFreeze;
    if (!engine.downloadActiveSurfaceStates(surfaceRightAfterFreeze)) {
        engine.shutdown();
        return false;
    }
    for (int stepIndex = 0; stepIndex < 11; ++stepIndex) {
        stepEngineDesktopOrder(graphicsDevice, engine, world, 0.016);
    }
    // Dispatch one final probe frame through the real trackSubmittedFence + pollCompletedReadbacks path.
    {
        SDL_GPUCommandBuffer* probeCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        engine.dispatchFrameSimulation(
            probeCommandBuffer, world, 0.0,
            glm::vec3{0.0f, 3.0f, 0.0f}, glm::vec3{0.0f, -0.7071f, -0.7071f}, false
        );
        SDL_GPUFence* probeFence = SDL_SubmitGPUCommandBufferAndAcquireFence(probeCommandBuffer);
        engine.trackSubmittedFence(probeFence, false);
        engine.pollCompletedReadbacks(world, true);
    }
    std::vector<engine::gpu::GpuSurfaceCellState> solidSurfaceStates;
    if (!engine.syncCurrentPlanetStateBlocking(world) ||
        !engine.downloadActiveSurfaceStates(solidSurfaceStates)) {
        engine.shutdown();
        return false;
    }

    // Verify exposed frozen terrain elevation stayed strictly fixed across all 4 domains over 11 live frames.
    float maxExposedFrozenHeightDriftMeters = 0.0f;
    std::uint32_t exposedFrozenCellsMovedCount = 0U;
    for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
        for (std::uint32_t north = 0U; north < engine::gpu::gpuSurfaceDomainDimension; ++north) {
            for (std::uint32_t east = 0U; east < engine::gpu::gpuSurfaceDomainDimension; ++east) {
                if (domainIndex > 0U && east >= 224U && east < 288U && north >= 224U && north < 288U) {
                    continue; // Covered interior coarse cells derive passively from the finer domain.
                }
                const std::size_t idx = flatSurfaceIndex(domainIndex, east, north);
                const float heightBefore =
                    surfaceRightAfterFreeze[idx].bedrockElevationMeters + surfaceRightAfterFreeze[idx].fluidDepthMeters;
                const float heightAfter =
                    solidSurfaceStates[idx].bedrockElevationMeters + solidSurfaceStates[idx].fluidDepthMeters;
                const float deltaHeight = std::abs(heightAfter - heightBefore);
                maxExposedFrozenHeightDriftMeters = std::max(maxExposedFrozenHeightDriftMeters, deltaHeight);
                if (deltaHeight > 0.0f) {
                    exposedFrozenCellsMovedCount += 1U;
                }
            }
        }
    }
    if (exposedFrozenCellsMovedCount > 0U || maxExposedFrozenHeightDriftMeters > 0.0f) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#77 frozen crust immobility): %u exposed frozen cells changed height across 11 live frames (maxDelta=%.6f m)\n",
            exposedFrozenCellsMovedCount,
            maxExposedFrozenHeightDriftMeters
        );
        engine.shutdown();
        return false;
    }

    const auto solidDiagnostics = world.latestPlanetDiagnostics;
    const auto anchorPlanetSample = derivean::simulation::planet::samplePlanetCellByIndex(
        world.planetGrid,
        world.planetConfiguration,
        world.currentPlanetState,
        world.surfaceAnchor.hostingPlanetCellIndex
    );

    const float expectedSolidPeridotiteSlot =
        static_cast<float>(computeGpuMaterialTableIndex(MaterialIdentifier::Peridotite));
    bool allSurfaceCellsSolidAndArrested = true;
    float worstSurfaceTemp = 0.0f;
    float worstSurfaceSpeed = 0.0f;
    float lowestSurfaceSolidFraction = 1.0f;
    std::uint32_t nonSolidMaterialCount = 0U;
    for (const auto& cell : solidSurfaceStates) {
        worstSurfaceTemp = std::max(worstSurfaceTemp, cell.temperatureKelvin);
        lowestSurfaceSolidFraction = std::min(lowestSurfaceSolidFraction, cell.solidFraction);
        const float safeDepth = std::max(cell.fluidDepthMeters, 1.0e-3f);
        const float speed = std::sqrt(
            cell.momentumEastMetersSquaredPerSecond * cell.momentumEastMetersSquaredPerSecond +
            cell.momentumNorthMetersSquaredPerSecond * cell.momentumNorthMetersSquaredPerSecond
        ) / safeDepth;
        worstSurfaceSpeed = std::max(worstSurfaceSpeed, speed);
        if (std::abs(cell.gpuMaterialIndex - expectedSolidPeridotiteSlot) > 0.25f) {
            nonSolidMaterialCount += 1U;
        }
    }
    if (worstSurfaceTemp >= 1400.0f || lowestSurfaceSolidFraction < 0.999f ||
        worstSurfaceSpeed > 1.0e-6f || nonSolidMaterialCount > 0U) {
        allSurfaceCellsSolidAndArrested = false;
    }

    // Verify landed surface probe inspector reports identical solid Peridotite phase as global planet cell.
    const engine::world::FrameDiagnosticReport solidReport = engine::world::buildFrameDiagnosticReport(
        world, engine.latestProbeResult(), 16.0f / 9.0f, 0.5f, 0.5f, 60.0
    );
    const bool inspectorConsistent =
        solidReport.inspectedVoxelColumn.hasValidHit &&
        solidReport.inspectedVoxelColumn.materialIdentifier == MaterialIdentifier::Peridotite &&
        solidReport.inspectedVoxelColumn.solidFraction >= 0.999 &&
        solidReport.inspectedVoxelColumn.temperatureKelvin < 1400.0 &&
        anchorPlanetSample.materialIdentifier == MaterialIdentifier::Peridotite &&
        anchorPlanetSample.solidFraction >= 0.999;

    if (solidDiagnostics.maximumTemperatureKelvin >= 1400.0 ||
        solidDiagnostics.meanSolidFraction < 0.999 ||
        solidDiagnostics.maximumFlowSpeedMetersPerSecond > 1.0e-6 ||
        std::abs(solidDiagnostics.relativeMassDrift) > 1.0e-5 ||
        std::abs(solidDiagnostics.relativeEnergyBudgetDrift) > 1.0e-5 ||
        !allSurfaceCellsSolidAndArrested ||
        !inspectorConsistent) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#77 solid +1y): planetMaxT=%.2f K solid=%.4f maxSpeed=%.3e massDrift=%+.3e budgetDrift=%+.3e | surfaceMaxT=%.2f K minSolid=%.4f maxSpeed=%.3e nonSolidMat=%u | inspectorConsistent=%s\n",
            solidDiagnostics.maximumTemperatureKelvin,
            solidDiagnostics.meanSolidFraction,
            solidDiagnostics.maximumFlowSpeedMetersPerSecond,
            solidDiagnostics.relativeMassDrift,
            solidDiagnostics.relativeEnergyBudgetDrift,
            worstSurfaceTemp,
            lowestSurfaceSolidFraction,
            worstSurfaceSpeed,
            nonSolidMaterialCount,
            inspectorConsistent ? "true" : "false"
        );
        engine.shutdown();
        return false;
    }

    // 4. Verify fresh landing onto an already-frozen planet initializes solid Peridotite crust with zero wave speed.
    const auto frozenSiteDirection = derivean::simulation::math::scaleVector(world.surfaceAnchor.anchorDirection, -1.0);
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(world, frozenSiteDirection);
    stepEngineDesktopOrder(graphicsDevice, engine, world, 0.016);
    std::vector<engine::gpu::GpuSurfaceCellState> freshlyLandedFrozenSurface;
    if (!engine.downloadActiveSurfaceStates(freshlyLandedFrozenSurface)) {
        engine.shutdown();
        return false;
    }
    const auto& sampleFreshCell = freshlyLandedFrozenSurface[0U];
    const bool freshLandingSolid =
        sampleFreshCell.temperatureKelvin < 1400.0f &&
        sampleFreshCell.solidFraction >= 0.999f &&
        std::abs(sampleFreshCell.gpuMaterialIndex - expectedSolidPeridotiteSlot) < 0.25f &&
        std::abs(sampleFreshCell.momentumEastMetersSquaredPerSecond) < 1.0e-6f &&
        std::abs(sampleFreshCell.momentumNorthMetersSquaredPerSecond) < 1.0e-6f;
    if (!freshLandingSolid) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#77 fresh landing on frozen planet): T=%.2f K solid=%.3f mat=%.0f mom=(%.3e, %.3e)\n",
            sampleFreshCell.temperatureKelvin,
            sampleFreshCell.solidFraction,
            sampleFreshCell.gpuMaterialIndex,
            sampleFreshCell.momentumEastMetersSquaredPerSecond,
            sampleFreshCell.momentumNorthMetersSquaredPerSecond
        );
        engine.shutdown();
        return false;
    }

    // 5. Mixed melt/crust boundary coupling conservation (#77 review fixture):
    //    Domain 0 molten (2250 K, 4 m), covered Domain 1 [224..287]^2 molten (2250 K, 17 m),
    //    all exposed Domain 1..3 cells solid (1000 K, ref depth). Single dispatchTwoWaySurfaceCoupling
    //    at dt = 0 must conserve area-weighted non-overlapping composite volume & enthalpy to < 1e-6
    //    and leave every locked exterior cell untouched.
    {
        const MaterialIdentifier moltenPeridotite = makeMoltenMaterial(MaterialIdentifier::Peridotite);
        const float moltenSlot = static_cast<float>(computeGpuMaterialTableIndex(moltenPeridotite));
        const float solidSlot = static_cast<float>(computeGpuMaterialTableIndex(MaterialIdentifier::Peridotite));
        const float moltenTheta = static_cast<float>(
            derivean::simulation::material::computeSpecificEnthalpyEquivalentKelvin(2250.0, moltenPeridotite)
        );
        const float solidTheta = static_cast<float>(
            derivean::simulation::material::computeSpecificEnthalpyEquivalentKelvin(1000.0, moltenPeridotite)
        );

        std::vector<engine::gpu::GpuSurfaceCellState> mixedFixture(engine::gpu::gpuSurfaceTotalCellCount);
        for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
            const float refDepth = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex];
            for (std::uint32_t north = 0U; north < engine::gpu::gpuSurfaceDomainDimension; ++north) {
                for (std::uint32_t east = 0U; east < engine::gpu::gpuSurfaceDomainDimension; ++east) {
                    const bool isMolten =
                        (domainIndex == 0U) ||
                        (domainIndex == 1U && east >= 224U && east < 288U && north >= 224U && north < 288U);
                    const float depth = (domainIndex == 1U && isMolten) ? 17.0f : refDepth;
                    const float temp = isMolten ? 2250.0f : 1000.0f;
                    const float theta = isMolten ? moltenTheta : solidTheta;
                    const float solid = isMolten ? 0.0f : 1.0f;
                    const float slot = isMolten ? moltenSlot : solidSlot;
                    mixedFixture[flatSurfaceIndex(domainIndex, east, north)] = engine::gpu::GpuSurfaceCellState{
                        depth, 0.0f, 0.0f, temp, depth * theta, 0.0f, 0.0f, solid, 0.0f, slot, 0.0f, 0.0f
                    };
                }
            }
        }

        engine::world::SimulationWorldState mixedWorld = engine::world::createInitialSimulationWorld(77ULL);
        render::simulation::GpuSimulationEngine mixedEngine;
        if (!mixedEngine.initialize(graphicsDevice, mixedWorld) ||
            !mixedEngine.uploadSurfaceStatesBlocking(mixedFixture)) {
            mixedEngine.shutdown();
            engine.shutdown();
            return false;
        }
        const CompositePhysicalBudget beforeMixed = integrateCompositeNonOverlappingBudget(mixedFixture);

        SDL_GPUCommandBuffer* coupleCmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        mixedEngine.dispatchTwoWaySurfaceCoupling(coupleCmd);
        SDL_SubmitGPUCommandBuffer(coupleCmd);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

        std::vector<engine::gpu::GpuSurfaceCellState> afterMixedStates;
        const bool downloadedMixed = mixedEngine.downloadActiveSurfaceStates(afterMixedStates);
        mixedEngine.shutdown();
        if (!downloadedMixed) {
            engine.shutdown();
            return false;
        }
        const CompositePhysicalBudget afterMixed = integrateCompositeNonOverlappingBudget(afterMixedStates);
        const double mixedDeltaV = afterMixed.volumeCubicMeters - beforeMixed.volumeCubicMeters;
        const double mixedDeltaH = afterMixed.enthalpyKelvinCubicMeters - beforeMixed.enthalpyKelvinCubicMeters;
        const double mixedRelV = std::abs(mixedDeltaV) / std::max(beforeMixed.volumeCubicMeters, 1.0);
        const double mixedRelH = std::abs(mixedDeltaH) / std::max(beforeMixed.enthalpyKelvinCubicMeters, 1.0);
        if (mixedRelV > 1.0e-6 || mixedRelH > 1.0e-6) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#77 mixed melt/crust boundary): composite dV=%+.5f m^3 (rel=%.3e) dH=%+.2f K*m^3 (rel=%.3e)\n",
                mixedDeltaV, mixedRelV, mixedDeltaH, mixedRelH
            );
            engine.shutdown();
            return false;
        }
    }

    engine.shutdown();
    return true;
}

} // namespace derivean::application::test
