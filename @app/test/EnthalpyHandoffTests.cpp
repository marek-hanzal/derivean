// Cohesive GPU contracts for enthalpy transport, resistance heating, handoff, and parent-shift phase equilibrium (588 lines).
#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "GpuContractTests.hpp"
#include "SurfaceDragHeatingTests.hpp"

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/inspection/fn/SampleContinuousPlanet.hpp"
#include "math/type/Vector3Double.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetState.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

namespace derivean::application::test {

bool verifyEnthalpyHandoffAcrossPhaseBoundaries78(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation;

    if (!verifySurfaceDragHeating(graphicsDevice) || !verifySurfaceEnthalpyTransport(graphicsDevice)) {
        return false;
    }

    auto checkDomainEnthalpyMatchesAnchor = [&](
        const char* label,
        const sphere::VoronoiSphereGrid& grid,
        const planet::PlanetConfiguration& config,
        const planet::PlanetState& state,
        const math::Vector3Double& unitDirection,
        double expectedSolidFractionOrNegative
    ) -> bool {
        const auto location = sphere::locateDelaunayBarycentric(grid, unitDirection);
        double baryDepth = 0.0;
        double baryDepthEnthalpy = 0.0;
        for (int corner = 0; corner < 3; ++corner) {
            const std::uint32_t cell = location.vertexCellIndices[corner];
            const double weight = location.barycentricWeights[corner];
            baryDepth += weight * state.fluidDepthMeters[cell];
            baryDepthEnthalpy += weight * state.depthTemperatureProduct[cell];
        }
        const double initMinimumEnthalpy =
            material::computeSpecificEnthalpyEquivalentKelvin(config.minimumTemperatureKelvin, config.primaryFluidMaterial);
        const double effectiveFloorTemp =
            config.enableRadiativeCoolingToSpace
                ? std::min(config.minimumTemperatureKelvin, config.spaceBackgroundTemperatureKelvin)
                : config.minimumTemperatureKelvin;
        const double effectiveFloorEnthalpy =
            material::computeSpecificEnthalpyEquivalentKelvin(effectiveFloorTemp, config.primaryFluidMaterial);
        const double maximumEnthalpy =
            material::computeSpecificEnthalpyEquivalentKelvin(config.maximumTemperatureKelvin, config.primaryFluidMaterial);
        const double expectedAnchorEnthalpy = baryDepthEnthalpy / std::max(baryDepth, 1.0e-6);
        const double expectedCellMinEnthalpy =
            (expectedAnchorEnthalpy >= initMinimumEnthalpy) ? initMinimumEnthalpy : effectiveFloorEnthalpy;
        const double expectedCellMinTemp =
            (expectedAnchorEnthalpy >= initMinimumEnthalpy) ? config.minimumTemperatureKelvin : effectiveFloorTemp;

        const auto anchor = engine::voxel::buildSurfaceAnchorAtDirection(grid, unitDirection);
        engine::world::SimulationWorldState probeWorld{};
        probeWorld.planetConfiguration = config;
        probeWorld.planetGrid = grid;
        probeWorld.initialPlanetState = state;
        probeWorld.currentPlanetState = state;
        probeWorld.surfaceAnchor = anchor;
        probeWorld.elapsedSimulationSeconds = state.elapsedTimeSeconds;
        render::simulation::GpuSimulationEngine initEngine;
        if (!initEngine.initialize(graphicsDevice, probeWorld)) {
            std::fprintf(stderr, "[test-gpu] FAILED (#78 %s): GpuSimulationEngine::initialize failed\n", label);
            return false;
        }
        std::vector<engine::gpu::GpuSurfaceCellState> domains;
        const bool downloaded = initEngine.downloadActiveSurfaceStates(domains);
        initEngine.shutdown();
        if (!downloaded || domains.size() != engine::gpu::gpuSurfaceTotalCellCount) {
            std::fprintf(stderr, "[test-gpu] FAILED (#78 %s): downloadActiveSurfaceStates failed\n", label);
            return false;
        }

        for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
            const std::size_t domainStart = static_cast<std::size_t>(domainIndex) * engine::gpu::gpuSurfaceCellsPerDomain;
            double depthSum = 0.0;
            double enthalpySum = 0.0;
            double solidDepthSum = 0.0;
            for (std::size_t offset = 0U; offset < engine::gpu::gpuSurfaceCellsPerDomain; ++offset) {
                const auto& cell = domains[domainStart + offset];
                const double depth = static_cast<double>(cell.fluidDepthMeters);
                const double cellTheta =
                    (static_cast<double>(cell.depthTemperatureProduct) + static_cast<double>(cell.depthTemperatureProductLow)) /
                    std::max(depth, 1.0e-9);
                if (cellTheta < expectedCellMinEnthalpy - 1.0e-2 || cellTheta > maximumEnthalpy + 1.0e-2 ||
                    static_cast<double>(cell.temperatureKelvin) < expectedCellMinTemp - 1.0e-2 ||
                    static_cast<double>(cell.temperatureKelvin) > config.maximumTemperatureKelvin + 1.0e-2) {
                    std::fprintf(
                        stderr,
                        "[test-gpu] FAILED (#78 %s domain %u): cellTheta=%.4f T=%.4f out of bounds (theta=[%.4f, %.4f], T=[%.4f, %.4f])\n",
                        label, domainIndex, cellTheta, cell.temperatureKelvin,
                        expectedCellMinEnthalpy, maximumEnthalpy,
                        expectedCellMinTemp, config.maximumTemperatureKelvin
                    );
                    return false;
                }
                depthSum += depth;
                enthalpySum += static_cast<double>(cell.depthTemperatureProduct) + static_cast<double>(cell.depthTemperatureProductLow);
                solidDepthSum += depth * static_cast<double>(cell.solidFraction);
            }
            const double domainMeanEnthalpy = enthalpySum / std::max(depthSum, 1.0e-9);
            const double domainMeanSolid = solidDepthSum / std::max(depthSum, 1.0e-9);
            if (std::abs(domainMeanEnthalpy - expectedAnchorEnthalpy) > 5.0e-3 ||
                (expectedSolidFractionOrNegative >= 0.0 &&
                 std::abs(domainMeanSolid - expectedSolidFractionOrNegative) > 1.0e-3)) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#78 %s domain %u): meanTheta=%.6f (expected %.6f) meanSolid=%.5f (expected %.5f)\n",
                    label, domainIndex, domainMeanEnthalpy, expectedAnchorEnthalpy,
                    domainMeanSolid, expectedSolidFractionOrNegative
                );
                return false;
            }
        }
        return true;
    };

    // Helper to evolve any planet configuration strictly on the production GPU radiative jump path.
    auto runGpuRadiativeJump = [&](engine::world::SimulationWorldState& targetWorld, double jumpSeconds) -> bool {
        render::simulation::GpuSimulationEngine jumpEngine;
        if (!jumpEngine.initialize(graphicsDevice, targetWorld)) {
            return false;
        }
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        jumpEngine.dispatchRadiativeTimeJump(cmd, targetWorld, jumpSeconds);
        SDL_SubmitGPUCommandBuffer(cmd);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        const bool synced = jumpEngine.syncCurrentPlanetStateBlocking(targetWorld);
        jumpEngine.shutdown();
        return synced;
    };

    // 1. Peridotite straddling liquidus after 25-day GPU jump (exact #78 reproduction direction).
    {
        engine::world::SimulationWorldState peridotiteWorld = engine::world::createInitialSimulationWorld(42ULL);
        peridotiteWorld.planetConfiguration.targetCellSpacingKilometers = 440.0;
        peridotiteWorld.planetConfiguration.lloydRelaxationIterations = 16U;
        peridotiteWorld.planetConfiguration.referenceFluidDepthMeters = 2000.0;
        peridotiteWorld.planetGrid = sphere::buildVoronoiSphereGrid(
            peridotiteWorld.planetConfiguration.targetCellSpacingKilometers,
            peridotiteWorld.planetConfiguration.planetRadiusMeters,
            peridotiteWorld.planetConfiguration.lloydRelaxationIterations
        );
        peridotiteWorld.initialPlanetState =
            planet::initializePlanetState(peridotiteWorld.planetGrid, peridotiteWorld.planetConfiguration);
        peridotiteWorld.currentPlanetState = peridotiteWorld.initialPlanetState;
        if (!runGpuRadiativeJump(peridotiteWorld, 25.0 * 86400.0)) {
            return false;
        }

        const math::Vector3Double liquidusStraddleDir =
            math::normalizeVector(math::Vector3Double{0.939567207043, -0.178218272954, -0.292321245611});
        if (!checkDomainEnthalpyMatchesAnchor(
                "peridotite-liquidus",
                peridotiteWorld.planetGrid,
                peridotiteWorld.planetConfiguration,
                peridotiteWorld.currentPlanetState,
                liquidusStraddleDir,
                -1.0
            )) {
            return false;
        }
    }

    // 2. Isothermal Water freezing plateau at 273.15 K across multiple distinct melt fractions on GPU.
    {
        const double testJumpDays[3] = {8600.0, 14966.05754, 21300.0};
        for (double jumpDays : testJumpDays) {
            engine::world::SimulationWorldState waterWorld = engine::world::createInitialSimulationWorld(42ULL);
            waterWorld.planetConfiguration.targetCellSpacingKilometers = 440.0;
            waterWorld.planetConfiguration.lloydRelaxationIterations = 16U;
            waterWorld.planetConfiguration.referenceFluidDepthMeters = 2000.0;
            waterWorld.planetConfiguration.primaryFluidMaterial = material::MaterialIdentifier::Water;
            waterWorld.planetConfiguration.initialMeanTemperatureKelvin = 280.0;
            waterWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
            waterWorld.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
            waterWorld.planetGrid = sphere::buildVoronoiSphereGrid(
                waterWorld.planetConfiguration.targetCellSpacingKilometers,
                waterWorld.planetConfiguration.planetRadiusMeters,
                waterWorld.planetConfiguration.lloydRelaxationIterations
            );
            waterWorld.initialPlanetState =
                planet::initializePlanetState(waterWorld.planetGrid, waterWorld.planetConfiguration);
            waterWorld.currentPlanetState = waterWorld.initialPlanetState;
            if (!runGpuRadiativeJump(waterWorld, jumpDays * 86400.0)) {
                return false;
            }
            const math::Vector3Double probeDir = math::normalizeVector(math::Vector3Double{0.5, 0.5, 0.70710678});
            const double expectedSolid = planet::samplePlanetContinuousAtDirection(
                waterWorld.planetGrid, waterWorld.planetConfiguration, waterWorld.currentPlanetState, probeDir
            ).solidFraction;
            if (!checkDomainEnthalpyMatchesAnchor(
                    "water-isothermal-plateau",
                    waterWorld.planetGrid,
                    waterWorld.planetConfiguration,
                    waterWorld.currentPlanetState,
                    probeDir,
                    expectedSolid
                )) {
                return false;
            }
        }
    }

    // 3. Bounded-clamping regression (#78 review): hot cap (3800 K -> 3200 K), near-cap (3190 K),
    //    and cold near-floor (50 K) with full non-zero thermal anomaly amplitude (250 K).
    {
        planet::PlanetConfiguration baseConfig{};
        baseConfig.randomSeed = 42ULL;
        baseConfig.targetCellSpacingKilometers = 440.0;
        baseConfig.lloydRelaxationIterations = 16U;
        baseConfig.referenceFluidDepthMeters = 2000.0;
        const auto grid = sphere::buildVoronoiSphereGrid(
            baseConfig.targetCellSpacingKilometers, baseConfig.planetRadiusMeters, baseConfig.lloydRelaxationIterations
        );
        const math::Vector3Double antipodeDir = math::normalizeVector(math::Vector3Double{-0.6, 0.3, -0.74});

        const struct {
            const char* label;
            double initialMeanKelvin;
        } boundCases[] = {
            {"hot-cap-3800K", 3800.0},
            {"near-cap-3190K", 3190.0},
            {"near-floor-50K", 50.0},
        };
        for (const auto& boundCase : boundCases) {
            planet::PlanetConfiguration boundedConfig = baseConfig;
            boundedConfig.initialMeanTemperatureKelvin = boundCase.initialMeanKelvin;
            boundedConfig.initialTemperatureAnomalyKelvin = 250.0;
            const auto state = planet::initializePlanetState(grid, boundedConfig);
            if (!checkDomainEnthalpyMatchesAnchor(boundCase.label, grid, boundedConfig, state, antipodeDir, -1.0)) {
                return false;
            }
        }

        // 3b. Lower bound inside the Peridotite two-phase interval (#78 review):
        //     minimumTemperatureKelvin = 1800 K, initialMean = 1400 K, anomaly = 280 K.
        //     Every landed cell must honor T >= 1800 K (theta >= 2022.2222 K) and match anchor enthalpy.
        {
            planet::PlanetConfiguration mushFloorConfig = baseConfig;
            mushFloorConfig.minimumTemperatureKelvin = 1800.0;
            mushFloorConfig.initialMeanTemperatureKelvin = 1400.0;
            mushFloorConfig.initialTemperatureAnomalyKelvin = 280.0;
            const auto state = planet::initializePlanetState(grid, mushFloorConfig);
            if (!checkDomainEnthalpyMatchesAnchor("mush-floor-1800K", grid, mushFloorConfig, state, antipodeDir, -1.0)) {
                return false;
            }
        }
    }

    // 4. GPU fresh landing + 128 m shift fallback on half-frozen isothermal Water preserves latent enthalpy.
    {
        engine::world::SimulationWorldState waterWorld = engine::world::createInitialSimulationWorld(42ULL);
        waterWorld.planetConfiguration.primaryFluidMaterial = material::MaterialIdentifier::Water;
        waterWorld.planetConfiguration.initialMeanTemperatureKelvin = 280.0;
        waterWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        waterWorld.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        waterWorld.initialPlanetState = planet::initializePlanetState(waterWorld.planetGrid, waterWorld.planetConfiguration);
        waterWorld.currentPlanetState = waterWorld.initialPlanetState;
        if (!runGpuRadiativeJump(waterWorld, 14966.05754 * 86400.0)) {
            return false;
        }
        waterWorld.initialPlanetState = waterWorld.currentPlanetState;
        const auto shiftedAnchor = engine::voxel::advanceSurfaceAnchorByLocalMeters(
            waterWorld.planetGrid, waterWorld.surfaceAnchor, 128.0, 0.0
        );
        const auto expectedAnchorSample = planet::samplePlanetContinuousAtDirection(
            waterWorld.planetGrid, waterWorld.planetConfiguration, waterWorld.currentPlanetState, shiftedAnchor.anchorDirection
        );
        const double expectedTheta = expectedAnchorSample.specificEnthalpyEquivalentKelvin;
        const double expectedSolid = expectedAnchorSample.solidFraction;

        render::simulation::GpuSimulationEngine waterEngine;
        if (!waterEngine.initialize(graphicsDevice, waterWorld)) {
            return false;
        }
        waterWorld.isSimulationPaused = true;
        engine::world::switchActiveViewMode(waterWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(waterWorld, shiftedAnchor.anchorDirection);
        waterEngine.preparePendingSurfaceTransition(waterWorld);

        std::vector<engine::gpu::GpuSurfaceCellState> shiftedStates;
        const bool downloaded = waterEngine.downloadActiveSurfaceStates(shiftedStates);
        waterEngine.shutdown();
        if (!downloaded) {
            return false;
        }
        const auto& exposedEdgeCell = shiftedStates[flatSurfaceIndex(3U, 511U, 256U)];
        const double edgeTheta =
            static_cast<double>(exposedEdgeCell.depthTemperatureProduct) / std::max(static_cast<double>(exposedEdgeCell.fluidDepthMeters), 1.0e-3);
        if (std::abs(edgeTheta - expectedTheta) > 0.05 ||
            std::abs(static_cast<double>(exposedEdgeCell.solidFraction) - expectedSolid) > 0.01) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#78 GPU shift fallback): edgeTheta=%.4f (expected %.4f) edgeSolid=%.4f (expected %.4f)\n",
                edgeTheta, expectedTheta, exposedEdgeCell.solidFraction, expectedSolid
            );
            return false;
        }
    }

    // 5. Parent-domain shift across a Peridotite solid/liquid boundary (#78 review):
    //    Domain 1 cols 0..307 = solid 1200 K / 15 m, cols 308..511 = molten 2250 K / 17 m;
    //    shift 80 m east -> Domain 0 cell (32, 256) straddles cols 307/308 (wE = 0.5625) and must reconstruct
    //    conserved column-enthalpy theta = 2020.34884 K with exact equilibrated (T, solidFraction, gpuMaterialIndex = 83).
    {
        engine::world::SimulationWorldState shiftWorld = engine::world::createInitialSimulationWorld(42ULL);
        shiftWorld.isSimulationPaused = true;
        render::simulation::GpuSimulationEngine shiftEngine;
        if (!shiftEngine.initialize(graphicsDevice, shiftWorld)) {
            return false;
        }

        std::vector<engine::gpu::GpuSurfaceCellState> states;
        if (!shiftEngine.downloadActiveSurfaceStates(states)) {
            shiftEngine.shutdown();
            return false;
        }
        const auto solidEq = material::equilibratePhaseFromEnthalpy(
            material::computeSpecificEnthalpyEquivalentKelvin(1200.0, material::MaterialIdentifier::Peridotite),
            material::MaterialIdentifier::Peridotite
        );
        const auto moltenEq = material::equilibratePhaseFromEnthalpy(
            material::computeSpecificEnthalpyEquivalentKelvin(2250.0, material::MaterialIdentifier::Peridotite),
            material::MaterialIdentifier::Peridotite
        );
        const float solidTheta = static_cast<float>(
            material::computeSpecificEnthalpyEquivalentKelvin(1200.0, material::MaterialIdentifier::Peridotite)
        );
        const float moltenTheta = static_cast<float>(
            material::computeSpecificEnthalpyEquivalentKelvin(2250.0, material::MaterialIdentifier::Peridotite)
        );
        const float solidMatSlot = static_cast<float>(material::computeGpuMaterialTableIndex(solidEq.effectiveMaterialIdentifier));
        const float moltenMatSlot = static_cast<float>(material::computeGpuMaterialTableIndex(moltenEq.effectiveMaterialIdentifier));

        for (std::uint32_t north = 0U; north < engine::gpu::gpuSurfaceDomainDimension; ++north) {
            for (std::uint32_t east = 0U; east < engine::gpu::gpuSurfaceDomainDimension; ++east) {
                auto& cell = states[flatSurfaceIndex(1U, east, north)];
                const bool isSolidHalf = (east <= 307U);
                const float depth = isSolidHalf ? 15.0f : 17.0f;
                const float theta = isSolidHalf ? solidTheta : moltenTheta;
                const auto& eq = isSolidHalf ? solidEq : moltenEq;
                cell.fluidDepthMeters = depth;
                cell.momentumEastMetersSquaredPerSecond = 0.0f;
                cell.momentumNorthMetersSquaredPerSecond = 0.0f;
                cell.temperatureKelvin = static_cast<float>(eq.temperatureKelvin);
                cell.depthTemperatureProduct = depth * theta;
                cell.solidFraction = static_cast<float>(eq.solidFraction);
                cell.gpuMaterialIndex = isSolidHalf ? solidMatSlot : moltenMatSlot;
            }
        }
        if (!shiftEngine.uploadSurfaceStatesBlocking(states)) {
            shiftEngine.shutdown();
            return false;
        }

        const auto east80Anchor = engine::voxel::advanceSurfaceAnchorByLocalMeters(
            shiftWorld.planetGrid, shiftWorld.surfaceAnchor, 80.0, 0.0
        );
        engine::world::switchActiveViewMode(shiftWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(shiftWorld, east80Anchor.anchorDirection);
        shiftEngine.preparePendingSurfaceTransition(shiftWorld);

        std::vector<engine::gpu::GpuSurfaceCellState> shiftedStates;
        const bool downloaded = shiftEngine.downloadActiveSurfaceStates(shiftedStates);
        shiftEngine.shutdown();
        if (!downloaded) {
            return false;
        }

        const double expectedParentDepth = 0.4375 * 15.0 + 0.5625 * 17.0;
        const double expectedParentTheta =
            (0.4375 * 15.0 * static_cast<double>(solidTheta) + 0.5625 * 17.0 * static_cast<double>(moltenTheta)) /
            expectedParentDepth;
        const auto expectedEq =
            material::equilibratePhaseFromEnthalpy(expectedParentTheta, material::MaterialIdentifier::Peridotite);
        const std::uint32_t expectedMatSlot =
            material::computeGpuMaterialTableIndex(expectedEq.effectiveMaterialIdentifier);

        const auto& cell32 = shiftedStates[flatSurfaceIndex(0U, 32U, 256U)];
        const double actualTheta =
            static_cast<double>(cell32.depthTemperatureProduct) / std::max(static_cast<double>(cell32.fluidDepthMeters), 1.0e-3);
        const std::uint32_t actualMatSlot = static_cast<std::uint32_t>(std::lround(cell32.gpuMaterialIndex));
        if (std::abs(actualTheta - expectedParentTheta) > 0.05 ||
            std::abs(static_cast<double>(cell32.temperatureKelvin) - expectedEq.temperatureKelvin) > 0.05 ||
            std::abs(static_cast<double>(cell32.solidFraction) - expectedEq.solidFraction) > 1.0e-3 ||
            actualMatSlot != expectedMatSlot) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#78 parent-shift phase boundary): theta=%.5f (exp %.5f) T=%.3f (exp %.3f) solid=%.5f (exp %.5f) mat=%u (exp %u)\n",
                actualTheta, expectedParentTheta,
                cell32.temperatureKelvin, expectedEq.temperatureKelvin,
                cell32.solidFraction, expectedEq.solidFraction,
                actualMatSlot, expectedMatSlot
            );
            return false;
        }
    }

    // 6. Configured hot-world shift regression (#78 review):
    //    maximumTemperatureKelvin = 3800 K, initialMeanTemperatureKelvin = 3600 K, zero thermal anomalies.
    //    Pause at 0 s, land at unvisited antipode, then land 80 m east: newly exposed Domain 0 cell (32, 256)
    //    must preserve the parent's full theta = 3933.3333 K and T = 3600 K (not clipped at 3400 K).
    {
        engine::world::SimulationWorldState hotWorld = engine::world::createInitialSimulationWorld(42ULL);
        hotWorld.planetConfiguration.maximumTemperatureKelvin = 3800.0;
        hotWorld.planetConfiguration.initialMeanTemperatureKelvin = 3600.0;
        hotWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        hotWorld.initialPlanetState = planet::initializePlanetState(hotWorld.planetGrid, hotWorld.planetConfiguration);
        hotWorld.currentPlanetState = hotWorld.initialPlanetState;
        hotWorld.isSimulationPaused = true;

        render::simulation::GpuSimulationEngine hotEngine;
        if (!hotEngine.initialize(graphicsDevice, hotWorld)) {
            return false;
        }

        const auto antipodeDirection = math::scaleVector(hotWorld.surfaceAnchor.anchorDirection, -1.0);
        engine::world::switchActiveViewMode(hotWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(hotWorld, antipodeDirection);
        hotEngine.preparePendingSurfaceTransition(hotWorld);

        const auto east80Anchor = engine::voxel::advanceSurfaceAnchorByLocalMeters(
            hotWorld.planetGrid, hotWorld.surfaceAnchor, 80.0, 0.0
        );
        engine::world::switchActiveViewMode(hotWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(hotWorld, east80Anchor.anchorDirection);
        hotEngine.preparePendingSurfaceTransition(hotWorld);

        std::vector<engine::gpu::GpuSurfaceCellState> hotShiftedStates;
        const bool downloaded = hotEngine.downloadActiveSurfaceStates(hotShiftedStates);
        hotEngine.shutdown();
        if (!downloaded) {
            return false;
        }

        const double expectedHotTheta =
            material::computeSpecificEnthalpyEquivalentKelvin(3600.0, hotWorld.planetConfiguration.primaryFluidMaterial);
        const auto& cell32 = hotShiftedStates[flatSurfaceIndex(0U, 32U, 256U)];
        const double actualTheta =
            static_cast<double>(cell32.depthTemperatureProduct) / std::max(static_cast<double>(cell32.fluidDepthMeters), 1.0e-3);
        if (std::abs(actualTheta - expectedHotTheta) > 0.05 ||
            std::abs(static_cast<double>(cell32.temperatureKelvin) - 3600.0) > 0.05) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#78 configured hot-world 3600K shift): theta=%.4f (exp %.4f) T=%.3f (exp 3600.0)\n",
                actualTheta, expectedHotTheta, cell32.temperatureKelvin
            );
            return false;
        }
    }

    // 7. Radiative cooling below initialization minimumTemperatureKelvin + fresh landing (#78 review):
    //    Seed 42 Peridotite, minimumTemperatureKelvin = 1800 K, initialMean = 1400 K, anomaly = 280 K, solar disabled.
    //    Jump 25 days in orbital view (planet cools to ~1698 K / theta ~1863.8 K), then land at the unvisited antipode
    //    while paused: every landed domain must match the synced planetary enthalpy directly (NOT lifted back to 1800 K),
    //    and a subsequent live 16 ms step must keep the cooled enthalpy intact.
    {
        engine::world::SimulationWorldState cooledWorld = engine::world::createInitialSimulationWorld(42ULL);
        cooledWorld.planetConfiguration.minimumTemperatureKelvin = 1800.0;
        cooledWorld.planetConfiguration.initialMeanTemperatureKelvin = 1400.0;
        cooledWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 280.0;
        cooledWorld.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
        cooledWorld.initialPlanetState =
            planet::initializePlanetState(cooledWorld.planetGrid, cooledWorld.planetConfiguration);
        cooledWorld.currentPlanetState = cooledWorld.initialPlanetState;
        cooledWorld.isSimulationPaused = true;

        render::simulation::GpuSimulationEngine cooledEngine;
        if (!cooledEngine.initialize(graphicsDevice, cooledWorld)) {
            return false;
        }

        engine::world::switchActiveViewMode(cooledWorld, engine::camera::ViewMode::OrbitalGlobe);
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            cooledWorld.pendingRadiativeTimeJumpSeconds = 25.0 * 86400.0;
            cooledEngine.dispatchFrameSimulation(
                cmd, cooledWorld, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
            );
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }

        const auto antipodeDirection = math::scaleVector(cooledWorld.surfaceAnchor.anchorDirection, -1.0);
        engine::world::landAtPlanetDirection(cooledWorld, antipodeDirection);
        cooledEngine.preparePendingSurfaceTransition(cooledWorld);

        const auto syncedSample = planet::samplePlanetContinuousAtDirection(
            cooledWorld.planetGrid,
            cooledWorld.planetConfiguration,
            cooledWorld.currentPlanetState,
            antipodeDirection
        );

        std::vector<engine::gpu::GpuSurfaceCellState> landedStates;
        const bool downloaded = cooledEngine.downloadActiveSurfaceStates(landedStates);
        if (!downloaded || syncedSample.temperatureKelvin >= 1750.0) {
            cooledEngine.shutdown();
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#78 post-jump landing setup): downloaded=%d syncedT=%.3f K\n",
                downloaded ? 1 : 0, syncedSample.temperatureKelvin
            );
            return false;
        }

        for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
            const std::size_t domainStart = static_cast<std::size_t>(domainIndex) * engine::gpu::gpuSurfaceCellsPerDomain;
            double depthSum = 0.0;
            double enthalpySum = 0.0;
            for (std::size_t offset = 0U; offset < engine::gpu::gpuSurfaceCellsPerDomain; ++offset) {
                const auto& cell = landedStates[domainStart + offset];
                depthSum += static_cast<double>(cell.fluidDepthMeters);
                enthalpySum += static_cast<double>(cell.depthTemperatureProduct) + static_cast<double>(cell.depthTemperatureProductLow);
            }
            const double domainMeanTheta = enthalpySum / std::max(depthSum, 1.0e-9);
            if (std::abs(domainMeanTheta - syncedSample.specificEnthalpyEquivalentKelvin) > 0.05) {
                cooledEngine.shutdown();
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#78 post-jump landing domain %u): domainTheta=%.4f K (synced planet %.4f K, T=%.3f K)\n",
                    domainIndex, domainMeanTheta, syncedSample.specificEnthalpyEquivalentKelvin, syncedSample.temperatureKelvin
                );
                return false;
            }
        }

        // Verify one live 16 ms step after landing does not lift cooled enthalpy back up to 1800 K.
        cooledWorld.isSimulationPaused = false;
        {
            const double dt = engine::world::consumeFrameSimulationDeltaSeconds(cooledWorld, 0.016);
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            cooledEngine.dispatchFrameSimulation(
                cmd, cooledWorld, dt, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
            );
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        std::vector<engine::gpu::GpuSurfaceCellState> postStepStates;
        const bool downloadedPostStep = cooledEngine.downloadActiveSurfaceStates(postStepStates);
        cooledEngine.shutdown();
        if (!downloadedPostStep) {
            return false;
        }
        double d0DepthSum = 0.0;
        double d0EnthalpySum = 0.0;
        for (std::size_t offset = 0U; offset < engine::gpu::gpuSurfaceCellsPerDomain; ++offset) {
            const auto& cell = postStepStates[offset];
            d0DepthSum += static_cast<double>(cell.fluidDepthMeters);
            d0EnthalpySum += static_cast<double>(cell.depthTemperatureProduct) + static_cast<double>(cell.depthTemperatureProductLow);
        }
        const double postStepMeanTheta = d0EnthalpySum / std::max(d0DepthSum, 1.0e-9);
        if (std::abs(postStepMeanTheta - syncedSample.specificEnthalpyEquivalentKelvin) > 0.25) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#78 post-jump live step lifted floor): postStepTheta=%.4f K (synced %.4f K)\n",
                postStepMeanTheta, syncedSample.specificEnthalpyEquivalentKelvin
            );
            return false;
        }
    }

    return true;
}

} // namespace derivean::application::test
