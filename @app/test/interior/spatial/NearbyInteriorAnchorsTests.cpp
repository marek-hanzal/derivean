#include "interior/spatial/SpatialChecks.hpp"

#include "interior/fixture/InteriorWarpFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "interior/geothermal/fn/ComputeGeothermalProperties.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/inspection/fn/SampleContinuousPlanet.hpp"
#include "math/type/Vector3Double.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/time/fn/OrbitalTimeWarp.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application::test::interior::spatial {

// 9. Regression (#93 follow-up review): Two surface anchors 4 m on opposite sides of a steep SCVT
//    hotspot Voronoi boundary (seed 42, +100y orbital warp on Metal) must receive continuously
//    interpolated geothermal heat flux rather than a discontinuous cell-to-cell cliff.
bool verifyNearbyInteriorAnchors(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation;

    engine::world::SimulationWorldState evolvedWorld = engine::world::createInitialSimulationWorld(42ULL);
    evolvedWorld.isSimulationPaused = true;
    engine::world::switchActiveViewMode(evolvedWorld, engine::camera::ViewMode::OrbitalGlobe);
    {
        render::simulation::GpuSimulationEngine evoEngine;
        if (!evoEngine.initialize(graphicsDevice, evolvedWorld)) {
            return false;
        }
        engine::world::queueOrbitalTimeWarpDuration(evolvedWorld, 100.0 * interiorJulianYearSeconds);
        while (engine::world::remainingOrbitalTimeJumpSeconds(evolvedWorld) > 1.0e-6) {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            evoEngine.dispatchOrbitalTimeWarpBudget(cmd, evolvedWorld, 8U);
            SDL_SubmitGPUCommandBuffer(cmd);
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        const bool synced = evoEngine.syncCurrentPlanetStateBlocking(evolvedWorld);
        evoEngine.shutdown();
        if (!synced) {
            return false;
        }
    }

    // Locate the Voronoi edge with the largest cell-to-cell geothermal flux contrast on the +100y globe.
    const auto& grid = evolvedWorld.planetGrid;
    const auto& st = evolvedWorld.currentPlanetState;
    const auto& intCfg = evolvedWorld.planetConfiguration.interiorConfiguration;
    std::uint32_t steepCell0 = 0U;
    std::uint32_t steepCell1 = 0U;
    double maxRawFluxContrast = 0.0;
    for (const auto& edge : grid.edges) {
        const double q0 = st.basalGeothermalFluxWattsPerSquareMeter[edge.firstCellIndex];
        const double q1 = st.basalGeothermalFluxWattsPerSquareMeter[edge.secondCellIndex];
        const double contrast = std::abs(q0 - q1);
        if (contrast > maxRawFluxContrast && q0 > 1.0e3 && q1 > 1.0e3) {
            maxRawFluxContrast = contrast;
            steepCell0 = edge.firstCellIndex;
            steepCell1 = edge.secondCellIndex;
        }
    }

    const math::Vector3Double dir0 = grid.cellDirections[steepCell0];
    const math::Vector3Double dir1 = grid.cellDirections[steepCell1];
    const math::Vector3Double midpointDir = math::normalizeVector(math::addVectors(dir0, dir1));
    const math::Vector3Double axisDir = math::normalizeVector(math::subtractVectors(dir1, dir0));
    const double offsetRadians = 4.0 / evolvedWorld.planetConfiguration.planetRadiusMeters;
    const math::Vector3Double side0Dir =
        math::normalizeVector(math::subtractVectors(midpointDir, math::scaleVector(axisDir, offsetRadians)));
    const math::Vector3Double side1Dir =
        math::normalizeVector(math::addVectors(midpointDir, math::scaleVector(axisDir, offsetRadians)));
    const std::uint32_t loc0 = sphere::locateVoronoiCell(grid, side0Dir);
    const std::uint32_t loc1 = sphere::locateVoronoiCell(grid, side1Dir);

    const auto sample0 = planet::samplePlanetContinuousAtDirection(grid, evolvedWorld.planetConfiguration, st, side0Dir);
    const auto sample1 = planet::samplePlanetContinuousAtDirection(grid, evolvedWorld.planetConfiguration, st, side1Dir);
    const double contFlux0 = simulation::interior::computeInstantaneousGeothermalFluxWattsPerSquareMeter(
        intCfg,
        intCfg.initialMantlePotentialTemperatureKelvin + sample0.mantleTemperatureDeltaKelvin,
        sample0.temperatureKelvin,
        sample0.crustThicknessMeters
    );
    const double contFlux1 = simulation::interior::computeInstantaneousGeothermalFluxWattsPerSquareMeter(
        intCfg,
        intCfg.initialMantlePotentialTemperatureKelvin + sample1.mantleTemperatureDeltaKelvin,
        sample1.temperatureKelvin,
        sample1.crustThicknessMeters
    );

    auto measureIsolatedLocalGeothermalGain = [&](const math::Vector3Double& anchorDir, double& outGainK) -> bool {
        engine::world::SimulationWorldState localWorld = engine::world::createInitialSimulationWorld(42ULL);
        localWorld.planetConfiguration = evolvedWorld.planetConfiguration;
        localWorld.planetConfiguration.enableRadiativeCoolingToSpace = false;
        localWorld.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
        localWorld.planetConfiguration.interiorConfiguration.enableRadiogenicDecay = false;
        localWorld.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        localWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        localWorld.initialPlanetState = evolvedWorld.currentPlanetState;
        localWorld.currentPlanetState = evolvedWorld.currentPlanetState;
        localWorld.elapsedSimulationSeconds = evolvedWorld.elapsedSimulationSeconds;
        localWorld.surfaceAnchor = engine::voxel::buildSurfaceAnchorAtDirection(localWorld.planetGrid, anchorDir);
        localWorld.isSimulationPaused = true;
        engine::world::switchActiveViewMode(localWorld, engine::camera::ViewMode::SurfaceVoxels);

        render::simulation::GpuSimulationEngine localEngine;
        if (!localEngine.initialize(graphicsDevice, localWorld)) {
            return false;
        }
        std::vector<engine::gpu::GpuSurfaceCellState> beforeStates;
        if (!localEngine.downloadActiveSurfaceStates(beforeStates)) {
            localEngine.shutdown();
            return false;
        }
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            localEngine.dispatchRadiativeTimeJump(cmd, localWorld, 1.0 / 60.0);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        std::vector<engine::gpu::GpuSurfaceCellState> afterStates;
        const bool ok = localEngine.downloadActiveSurfaceStates(afterStates);
        localEngine.shutdown();
        if (!ok) {
            return false;
        }
        const auto& b = beforeStates[flatSurfaceIndex(0U, 256U, 256U)];
        const auto& a = afterStates[flatSurfaceIndex(0U, 256U, 256U)];
        const double beforeTheta =
            (static_cast<double>(b.depthTemperatureProduct) + static_cast<double>(b.depthTemperatureProductLow)) /
            std::max(static_cast<double>(b.fluidDepthMeters), 1.0e-3);
        const double afterTheta =
            (static_cast<double>(a.depthTemperatureProduct) + static_cast<double>(a.depthTemperatureProductLow)) /
            std::max(static_cast<double>(a.fluidDepthMeters), 1.0e-3);
        outGainK = afterTheta - beforeTheta;
        return true;
    };

    double gain0K = 0.0;
    double gain1K = 0.0;
    if (!measureIsolatedLocalGeothermalGain(side0Dir, gain0K) ||
        !measureIsolatedLocalGeothermalGain(side1Dir, gain1K)) {
        return false;
    }
    const double relGainDiff =
        std::abs(gain0K - gain1K) / std::max(std::max(std::abs(gain0K), std::abs(gain1K)), 1.0e-15);

    std::printf(
        "[test-gpu] #93 follow-up ±4m boundary continuity (cells %u/%u, rawDiff=%.1f W/m^2): contFlux=%.1f vs %.1f W/m^2 (diff=%.2f W/m^2) | local 1/60s gain=%.4e vs %.4e K (rel=%.3e)\n",
        steepCell0, steepCell1, maxRawFluxContrast, contFlux0, contFlux1, std::abs(contFlux0 - contFlux1),
        gain0K, gain1K, relGainDiff
    );
    if (loc0 != steepCell0 || loc1 != steepCell1 ||
        maxRawFluxContrast < 5000.0 ||
        std::abs(contFlux0 - contFlux1) > 100.0 ||
        gain0K <= 0.0 || gain1K <= 0.0 ||
        relGainDiff > 5.0e-3) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#93 follow-up ±4m continuity): loc=%u/%u exp=%u/%u rawDiff=%.1f contDiff=%.2f gain=%.4e/%.4e rel=%.3e\n",
            loc0, loc1, steepCell0, steepCell1, maxRawFluxContrast, std::abs(contFlux0 - contFlux1),
            gain0K, gain1K, relGainDiff
        );
        return false;
    }
    return true;
}

} // namespace derivean::application::test::interior::spatial
