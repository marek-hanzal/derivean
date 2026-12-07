// Cohesive GPU contract tests for #80 (continuous solar), #83 (ice-albedo + orbital warp determinism),
// #84 (synchronous surface radiation), #85 (physical thermal column depth), #86 (48-bit surface radiation),
// #128 (D3D12/SFU small-angle short-arc live solar flux accuracy), and #132 (split geological clock live 1x & replay) (1372 lines).
#include "GpuContractTestHelpers.hpp"
#include "GpuContractTests.hpp"
#include "LiveSimulationSchedulerTests.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"

#include "material/fn/BlackbodyRadiation.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <numbers>
#include <vector>

namespace derivean::application::test {

namespace {

bool verifyContinuousSolarArcGpu80(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation;
    auto buildSolarWorld = []() {
        engine::world::SimulationWorldState w = engine::world::createInitialSimulationWorld(79ULL);
        w.planetConfiguration.primaryFluidMaterial = material::MaterialIdentifier::Water;
        w.planetConfiguration.referenceFluidDepthMeters = 50.0;
        w.planetConfiguration.initialMeanTemperatureKelvin = 280.0;
        w.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        w.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        w.planetConfiguration.astronomyConfiguration.axialObliquityRadians = 0.0;
        w.planetConfiguration.astronomyConfiguration.initialEpochAgeSeconds =
            w.planetConfiguration.astronomyConfiguration.solarMainSequenceAgeSeconds;
        w.initialPlanetState = planet::initializePlanetState(w.planetGrid, w.planetConfiguration);
        w.currentPlanetState = w.initialPlanetState;
        w.isSimulationPaused = true;
        return w;
    };

    engine::world::SimulationWorldState world300 = buildSolarWorld();
    engine::world::SimulationWorldState world301 = buildSolarWorld();
    const auto astro0 = astronomy::evaluatePlanetaryAstronomy(world300.planetConfiguration.astronomyConfiguration, 0.0);
    const std::uint32_t antisolarCell = engine::voxel::buildSurfaceAnchorAtDirection(
        world300.planetGrid,
        math::Vector3Double{
            -astro0.sunDirectionUnit.coordinateX,
            -astro0.sunDirectionUnit.coordinateY,
            -astro0.sunDirectionUnit.coordinateZ,
        }
    ).hostingPlanetCellIndex;

    render::simulation::GpuSimulationEngine eng300, eng301;
    if (!eng300.initialize(graphicsDevice, world300) || !eng301.initialize(graphicsDevice, world301)) {
        eng300.shutdown();
        eng301.shutdown();
        return false;
    }
    {
        SDL_GPUCommandBuffer* cmd300 = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        eng300.dispatchRadiativeTimeJump(cmd300, world300, 300.0);
        SDL_SubmitGPUCommandBuffer(cmd300);

        SDL_GPUCommandBuffer* cmd301 = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        eng301.dispatchRadiativeTimeJump(cmd301, world301, 301.0);
        SDL_SubmitGPUCommandBuffer(cmd301);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }
    const bool syncedShort =
        eng300.syncCurrentPlanetStateBlocking(world300) &&
        eng301.syncCurrentPlanetStateBlocking(world301);
    eng300.shutdown();
    eng301.shutdown();
    if (!syncedShort) {
        return false;
    }

    const double initialDarkTheta =
        world300.initialPlanetState.depthTemperatureProduct[antisolarCell] /
        std::max(world300.initialPlanetState.fluidDepthMeters[antisolarCell], 1.0e-3);
    const double darkTheta300 =
        world300.currentPlanetState.depthTemperatureProduct[antisolarCell] /
        std::max(world300.currentPlanetState.fluidDepthMeters[antisolarCell], 1.0e-3);
    const double darkTheta301 =
        world301.currentPlanetState.depthTemperatureProduct[antisolarCell] /
        std::max(world301.currentPlanetState.fluidDepthMeters[antisolarCell], 1.0e-3);
    if (darkTheta300 >= initialDarkTheta || darkTheta301 >= darkTheta300 ||
        std::abs(darkTheta301 - darkTheta300) > 1.0e-4) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#80 GPU dark-side 300s/301s continuity): init=%.9f dark300=%.9f dark301=%.9f\n",
            initialDarkTheta, darkTheta300, darkTheta301
        );
        return false;
    }

    // Compare GPU 1 x +1d vs 288 x 300 s across all 40,962 planet cells (#80).
    engine::world::SimulationWorldState daySingle = buildSolarWorld();
    engine::world::SimulationWorldState dayChunked = buildSolarWorld();
    render::simulation::GpuSimulationEngine engDay, engChunked;
    if (!engDay.initialize(graphicsDevice, daySingle) || !engChunked.initialize(graphicsDevice, dayChunked)) {
        engDay.shutdown();
        engChunked.shutdown();
        return false;
    }
    {
        SDL_GPUCommandBuffer* cmdDay = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        engDay.dispatchRadiativeTimeJump(cmdDay, daySingle, 86400.0);
        SDL_SubmitGPUCommandBuffer(cmdDay);
    }
    for (int batch = 0; batch < 12; ++batch) {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        for (int s = 0; s < 24; ++s) {
            engChunked.dispatchRadiativeTimeJump(cmd, dayChunked, 300.0);
        }
        SDL_SubmitGPUCommandBuffer(cmd);
    }
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    const bool syncedDay =
        engDay.syncCurrentPlanetStateBlocking(daySingle) &&
        engChunked.syncCurrentPlanetStateBlocking(dayChunked);
    engDay.shutdown();
    engChunked.shutdown();
    if (!syncedDay) {
        return false;
    }
    double maxDayDiffK = 0.0;
    for (std::uint32_t i = 0U; i < daySingle.planetGrid.totalCellCount; ++i) {
        maxDayDiffK = std::max(
            maxDayDiffK,
            std::abs(daySingle.currentPlanetState.temperatureKelvin[i] -
                     dayChunked.currentPlanetState.temperatureKelvin[i])
        );
    }
    if (maxDayDiffK > 0.05) {
        std::fprintf(stderr, "[test-gpu] FAILED (#80 GPU 1x+1d vs 288x300s): maxDiff=%.6f K\n", maxDayDiffK);
        return false;
    }

    // Compare live surface short-arc insolation against independent 64-point FP64 integration away from noon (60 deg W),
    // near terminator (89.99 deg W), at high refresh rates (120 Hz / 240 Hz), and with Earth obliquity (#80, #128).
    struct ShortArcCase {
        double westLongitudeDegrees;
        double frameDeltaSeconds;
        double axialObliquityRadians;
        const char* label;
    };
    const ShortArcCase shortArcCases[] = {
        {60.0, 1.0 / 60.0, 0.0, "60Hz 60.00W"},
        {89.99, 1.0 / 60.0, 0.0, "60Hz 89.99W"},
        {60.0, 1.0 / 120.0, 0.0, "120Hz 60.00W"},
        {60.0, 1.0 / 240.0, 0.0, "240Hz 60.00W"},
        {60.0, 1.0 / 60.0, 23.4393 * (3.14159265358979323846 / 180.0), "60Hz 60.00W obliquity"},
    };
    const auto waterProps = material::getMaterialProperties(material::MaterialIdentifier::Water);
    const double waterAlbedo = material::computeSurfaceSolarAlbedo(waterProps);
    const double volHeatCap =
        waterProps.referenceDensityKilogramsPerCubicMeter * waterProps.specificHeatCapacityJoulesPerKilogramKelvin;
    const double outgoing280 = material::computeRadiativeHeatFluxWattsPerSquareMeter(
        waterProps.thermalEmissivity, 280.0, 2.7255
    );
    for (const ShortArcCase& shortArcCase : shortArcCases) {
        engine::world::SimulationWorldState surfWorld = buildSolarWorld();
        surfWorld.planetConfiguration.randomSeed = 42ULL;
        surfWorld.planetConfiguration.astronomyConfiguration.axialObliquityRadians = shortArcCase.axialObliquityRadians;
        const double longitudeRadians = shortArcCase.westLongitudeDegrees * (3.14159265358979323846 / 180.0);
        const math::Vector3Double anchorDirection{std::cos(longitudeRadians), 0.0, std::sin(longitudeRadians)};
        surfWorld.surfaceAnchor = engine::voxel::buildSurfaceAnchorAtDirection(surfWorld.planetGrid, anchorDirection);
        surfWorld.isSimulationPaused = false;

        render::simulation::GpuSimulationEngine surfaceEngine;
        if (!surfaceEngine.initialize(graphicsDevice, surfWorld)) {
            return false;
        }
        {
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            const double consumedDeltaSeconds =
                engine::world::consumeFrameSimulationDeltaSeconds(surfWorld, shortArcCase.frameDeltaSeconds);
            surfaceEngine.dispatchFrameSimulation(
                commandBuffer,
                surfWorld,
                consumedDeltaSeconds,
                glm::vec3{0.0f, 2.0f, 0.0f},
                glm::vec3{0.0f, -1.0f, 0.0f},
                false
            );
            SDL_SubmitGPUCommandBuffer(commandBuffer);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        std::vector<engine::gpu::GpuSurfaceCellState> states;
        const bool downloaded = surfaceEngine.downloadActiveSurfaceStates(states);
        surfaceEngine.shutdown();
        if (!downloaded) {
            return false;
        }
        const auto& centerCell = states[flatSurfaceIndex(0U, 256U, 256U)];
        const double netRadiatedTheta =
            (static_cast<double>(centerCell.cumulativeRadiatedDepthTemperature) +
             static_cast<double>(centerCell.cumulativeRadiatedDepthTemperatureLow)) /
            std::max(static_cast<double>(centerCell.fluidDepthMeters), 1.0e-3);
        const double netGainFluxWattsPerSquareMeter =
            (-netRadiatedTheta) * volHeatCap * 50.0 / shortArcCase.frameDeltaSeconds;
        const double impliedAbsorbedShortwaveWattsPerSquareMeter = netGainFluxWattsPerSquareMeter + outgoing280;

        // Independent midpoint integration of instantaneous Sun geometry over [0, frameDeltaSeconds] (zero shared GPU arc solver).
        constexpr int referenceSampleCount = 64;
        const double referenceSampleDeltaSeconds =
            shortArcCase.frameDeltaSeconds / static_cast<double>(referenceSampleCount);
        double referenceIncidentFluxSum = 0.0;
        for (int sampleIndex = 0; sampleIndex < referenceSampleCount; ++sampleIndex) {
            const double sampleTimeSeconds = (static_cast<double>(sampleIndex) + 0.5) * referenceSampleDeltaSeconds;
            const auto sampleAstronomy = astronomy::evaluatePlanetaryAstronomy(
                surfWorld.planetConfiguration.astronomyConfiguration,
                sampleTimeSeconds
            );
            const double cosineZenith = std::max(
                0.0,
                math::computeDotProduct(surfWorld.surfaceAnchor.anchorDirection, sampleAstronomy.sunDirectionUnit)
            );
            referenceIncidentFluxSum += sampleAstronomy.solarConstantWattsPerSquareMeter * cosineZenith;
        }
        const double referenceIncidentFlux = referenceIncidentFluxSum / static_cast<double>(referenceSampleCount);
        const double referenceAbsorbedFlux = (1.0 - waterAlbedo) * referenceIncidentFlux;
        const double absoluteError = std::abs(impliedAbsorbedShortwaveWattsPerSquareMeter - referenceAbsorbedFlux);
        const double relativeError = absoluteError / std::max(referenceAbsorbedFlux, 1.0);
        std::printf(
            "[test-gpu] #80/#128 live surface arc (%s): gpu=%.6f W/m^2 ref=%.6f W/m^2 (absErr=%.6f relErr=%.6f)\n",
            shortArcCase.label,
            impliedAbsorbedShortwaveWattsPerSquareMeter,
            referenceAbsorbedFlux,
            absoluteError,
            relativeError
        );
        if (absoluteError > 0.5 || (referenceAbsorbedFlux > 10.0 && relativeError > 1.0e-3)) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#80/#128 GPU live surface arc %s): gpu=%.6f W/m^2 ref=%.6f W/m^2 (absErr=%.6f relErr=%.6f)\n",
                shortArcCase.label,
                impliedAbsorbedShortwaveWattsPerSquareMeter,
                referenceAbsorbedFlux,
                absoluteError,
                relativeError
            );
            return false;
        }
    }
    return true;
}

bool verifyIceAlbedoAndOrbitalWarpDeterminism83(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation;
    auto buildWaterWorld = [](double obliquityRad) {
        engine::world::SimulationWorldState w = engine::world::createInitialSimulationWorld(79ULL);
        w.planetConfiguration.primaryFluidMaterial = material::MaterialIdentifier::Water;
        w.planetConfiguration.referenceFluidDepthMeters = 50.0;
        w.planetConfiguration.initialMeanTemperatureKelvin = 278.0;
        w.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        w.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        w.planetConfiguration.astronomyConfiguration.axialObliquityRadians = obliquityRad;
        w.planetConfiguration.astronomyConfiguration.initialEpochAgeSeconds =
            w.planetConfiguration.astronomyConfiguration.solarMainSequenceAgeSeconds;
        w.initialPlanetState = planet::initializePlanetState(w.planetGrid, w.planetConfiguration);
        w.currentPlanetState = w.initialPlanetState;
        w.isSimulationPaused = true;
        return w;
    };

    const double yearSec = 365.25 * 86400.0;

    // 1. Zero-obliquity Water world: 1 x +10y vs 10 x +1y must agree across all 40,962 cells (#83).
    engine::world::SimulationWorldState oneJumpWorld = buildWaterWorld(0.0);
    engine::world::SimulationWorldState tenJumpWorld = buildWaterWorld(0.0);
    render::simulation::GpuSimulationEngine oneEngine, tenEngine;
    if (!oneEngine.initialize(graphicsDevice, oneJumpWorld) ||
        !tenEngine.initialize(graphicsDevice, tenJumpWorld)) {
        oneEngine.shutdown();
        tenEngine.shutdown();
        return false;
    }
    {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        oneEngine.dispatchRadiativeTimeJump(cmd, oneJumpWorld, 10.0 * yearSec);
        SDL_SubmitGPUCommandBuffer(cmd);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }
    for (int y = 0; y < 10; ++y) {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        tenEngine.dispatchRadiativeTimeJump(cmd, tenJumpWorld, yearSec);
        SDL_SubmitGPUCommandBuffer(cmd);
    }
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    const bool synced =
        oneEngine.syncCurrentPlanetStateBlocking(oneJumpWorld) &&
        tenEngine.syncCurrentPlanetStateBlocking(tenJumpWorld);
    oneEngine.shutdown();
    tenEngine.shutdown();
    if (!synced) {
        return false;
    }

    double maxCellDiffK = 0.0;
    for (std::uint32_t i = 0U; i < oneJumpWorld.planetGrid.totalCellCount; ++i) {
        maxCellDiffK = std::max(
            maxCellDiffK,
            std::abs(oneJumpWorld.currentPlanetState.temperatureKelvin[i] -
                     tenJumpWorld.currentPlanetState.temperatureKelvin[i])
        );
    }
    if (maxCellDiffK > 1.0e-3 ||
        std::abs(oneJumpWorld.latestPlanetDiagnostics.meanTemperatureKelvin -
                 tenJumpWorld.latestPlanetDiagnostics.meanTemperatureKelvin) > 1.0e-3) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#83 GPU 1x10y vs 10x1y): maxCellDiff=%.6f K mean1=%.4f mean10=%.4f\n",
            maxCellDiffK,
            oneJumpWorld.latestPlanetDiagnostics.meanTemperatureKelvin,
            tenJumpWorld.latestPlanetDiagnostics.meanTemperatureKelvin
        );
        return false;
    }

    // 2. Visible Orbital Time-Warp multi-frame determinism (2 steps/frame vs 8 steps/frame on tilted 23.44 deg orbit):
    //    Both must end bit-identically and match a fresh landing afterward!
    engine::world::SimulationWorldState warpFast = buildWaterWorld(0.40909280422232897);
    engine::world::SimulationWorldState warpSlow = buildWaterWorld(0.40909280422232897);
    engine::world::queueOrbitalTimeWarpDuration(warpFast, yearSec);
    engine::world::queueOrbitalTimeWarpDuration(warpSlow, yearSec);

    render::simulation::GpuSimulationEngine fastEngine, slowEngine;
    if (!fastEngine.initialize(graphicsDevice, warpFast) || !slowEngine.initialize(graphicsDevice, warpSlow)) {
        fastEngine.shutdown();
        slowEngine.shutdown();
        return false;
    }
    while (warpFast.pendingOrbitalWarpSeconds > 1.0e-6) {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        fastEngine.dispatchOrbitalTimeWarpBudget(cmd, warpFast, 1.0 / 60.0, 8U);
        SDL_SubmitGPUCommandBuffer(cmd);
    }
    while (warpSlow.pendingOrbitalWarpSeconds > 1.0e-6) {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        slowEngine.dispatchOrbitalTimeWarpBudget(cmd, warpSlow, 1.0 / 60.0, 2U);
        SDL_SubmitGPUCommandBuffer(cmd);
    }
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    const bool warpSynced =
        fastEngine.syncCurrentPlanetStateBlocking(warpFast) &&
        slowEngine.syncCurrentPlanetStateBlocking(warpSlow);
    fastEngine.shutdown();
    slowEngine.shutdown();
    if (!warpSynced || warpFast.orbitalMacroEpoch == 0ULL) {
        return false;
    }
    double maxWarpDiffK = 0.0;
    for (std::uint32_t i = 0U; i < warpFast.planetGrid.totalCellCount; ++i) {
        maxWarpDiffK = std::max(
            maxWarpDiffK,
            std::abs(warpFast.currentPlanetState.temperatureKelvin[i] -
                     warpSlow.currentPlanetState.temperatureKelvin[i])
        );
    }
    if (maxWarpDiffK > 1.0e-5) {
        std::fprintf(stderr, "[test-gpu] FAILED (orbital time-warp determinism): maxDiff=%.6e K\n", maxWarpDiffK);
        return false;
    }

    // 3. GPU exact lockup-threshold equality + immediate melting (#83 review):
    //    Starting exactly at theta == enthalpyLockup (60% solid Ice) at sunlit equator must unlock at t = 0+
    //    so 1 x 3 h matches 2 x 1.5 h and uses liquid Water albedo rather than staying locked on Ice albedo.
    {
        const auto waterProps = material::getMaterialProperties(material::MaterialIdentifier::Water);
        const double enthalpyLockup =
            material::computeLockupSpecificEnthalpyEquivalentKelvin(material::MaterialIdentifier::Water);
        const float iceSlot = static_cast<float>(material::computeGpuMaterialTableIndex(material::MaterialIdentifier::Ice));
        const float waterThermoSlot =
            static_cast<float>(material::computeGpuMaterialTableIndex(material::MaterialIdentifier::Water));

        auto runGpuLockupStep = [&](int splitCount, double& outFinalTheta, float& outSolidFraction) -> bool {
            engine::world::SimulationWorldState w = buildWaterWorld(0.0);
            w.surfaceAnchor = engine::voxel::buildSurfaceAnchorAtDirection(w.planetGrid, math::Vector3Double{1.0, 0.0, 0.0});
            render::simulation::GpuSimulationEngine eng;
            if (!eng.initialize(graphicsDevice, w)) {
                return false;
            }
            std::vector<engine::gpu::GpuSurfaceCellState> initStates;
            if (!eng.downloadActiveSurfaceStates(initStates)) {
                eng.shutdown();
                return false;
            }
            for (auto& cell : initStates) {
                const double exactH = static_cast<double>(cell.fluidDepthMeters) * enthalpyLockup;
                cell.depthTemperatureProduct = static_cast<float>(exactH);
                cell.depthTemperatureProductLow = static_cast<float>(exactH - static_cast<double>(cell.depthTemperatureProduct));
                cell.temperatureKelvin = static_cast<float>(waterProps.solidusTemperatureKelvin);
                cell.solidFraction = static_cast<float>(material::rheologicalLockupSolidFraction);
                cell.gpuMaterialIndex = iceSlot;
                cell.thermodynamicMaterialIndex = waterThermoSlot;
                cell.thermalColumnDepthMeters = 50.0f;
            }
            if (!eng.uploadSurfaceStatesBlocking(initStates)) {
                eng.shutdown();
                return false;
            }
            const double stepSec = (3.0 * 3600.0) / static_cast<double>(splitCount);
            for (int k = 0; k < splitCount; ++k) {
                SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                eng.dispatchRadiativeTimeJump(cmd, w, stepSec);
                SDL_SubmitGPUCommandBuffer(cmd);
            }
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            std::vector<engine::gpu::GpuSurfaceCellState> finalStates;
            const bool ok = eng.downloadActiveSurfaceStates(finalStates);
            eng.shutdown();
            if (!ok) {
                return false;
            }
            const auto& c = finalStates[flatSurfaceIndex(0U, 256U, 256U)];
            outFinalTheta =
                (static_cast<double>(c.depthTemperatureProduct) + static_cast<double>(c.depthTemperatureProductLow)) /
                std::max(static_cast<double>(c.fluidDepthMeters), 1.0e-3);
            outSolidFraction = c.solidFraction;
            return true;
        };

        double thetaSingle = 0.0, thetaSplit = 0.0;
        float solidSingle = 1.0f, solidSplit = 1.0f;
        if (!runGpuLockupStep(1, thetaSingle, solidSingle) || !runGpuLockupStep(2, thetaSplit, solidSplit)) {
            return false;
        }
        const double singleGain = thetaSingle - enthalpyLockup;
        if (std::abs(thetaSingle - thetaSplit) > 1.0e-3 || singleGain < 0.02 || solidSingle >= 0.60f) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#83 GPU lockup-equality melt): single=%.6f (gain=%.6f solid=%.4f) split=%.6f\n",
                thetaSingle, singleGain, solidSingle, thetaSplit
            );
            return false;
        }
    }
    return true;
}

bool verifyNoDeferredSurfaceRadiationShift84(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation;
    auto buildSiteWorld = []() {
        engine::world::SimulationWorldState w = engine::world::createInitialSimulationWorld(42ULL);
        w.planetConfiguration.primaryFluidMaterial = material::MaterialIdentifier::Water;
        w.planetConfiguration.referenceFluidDepthMeters = 4.0;
        w.planetConfiguration.initialMeanTemperatureKelvin = 278.0;
        w.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        w.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        w.planetConfiguration.astronomyConfiguration.axialObliquityRadians = 0.0;
        w.initialPlanetState = planet::initializePlanetState(w.planetGrid, w.planetConfiguration);
        w.currentPlanetState = w.initialPlanetState;
        w.surfaceAnchor = engine::voxel::buildSurfaceAnchorAtDirection(w.planetGrid, math::Vector3Double{1.0, 0.0, 0.0});
        return w;
    };

    // Exact #84 reproduction: 124 frames (1.984 s) + jump 1d + 1 frame (0.016 s) vs 125 frames (2.0 s) + jump 1d.
    // Both reach t = 86,402 s and must agree in net radiative exchange (zero shifted daytime heating).
    engine::world::SimulationWorldState controlWorld = buildSiteWorld();
    engine::world::SimulationWorldState splitWorld = buildSiteWorld();
    render::simulation::GpuSimulationEngine controlEngine, splitEngine;
    if (!controlEngine.initialize(graphicsDevice, controlWorld) ||
        !splitEngine.initialize(graphicsDevice, splitWorld)) {
        controlEngine.shutdown();
        splitEngine.shutdown();
        return false;
    }

    auto runFrames = [&](render::simulation::GpuSimulationEngine& eng, engine::world::SimulationWorldState& w, int count) {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        for (int i = 0; i < count; ++i) {
            const double dt = engine::world::consumeFrameSimulationDeltaSeconds(w, 0.016);
            eng.dispatchFrameSimulation(cmd, w, dt, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false);
        }
        SDL_SubmitGPUCommandBuffer(cmd);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    };

    runFrames(controlEngine, controlWorld, 125);
    controlWorld.isSimulationPaused = true;
    {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        controlWorld.pendingRadiativeTimeJumpSeconds = 86400.0;
        controlEngine.dispatchFrameSimulation(cmd, controlWorld, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false);
        SDL_SubmitGPUCommandBuffer(cmd);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }

    runFrames(splitEngine, splitWorld, 124);
    splitWorld.isSimulationPaused = true;
    {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        splitWorld.pendingRadiativeTimeJumpSeconds = 86400.0;
        splitEngine.dispatchFrameSimulation(cmd, splitWorld, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false);
        SDL_SubmitGPUCommandBuffer(cmd);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }
    splitWorld.isSimulationPaused = false;
    runFrames(splitEngine, splitWorld, 1);

    std::vector<engine::gpu::GpuSurfaceCellState> ctrlStates, splitStates;
    const bool ok =
        controlEngine.downloadActiveSurfaceStates(ctrlStates) &&
        splitEngine.downloadActiveSurfaceStates(splitStates);
    controlEngine.shutdown();
    splitEngine.shutdown();
    if (!ok) {
        return false;
    }

    const auto& cCell = ctrlStates[flatSurfaceIndex(0U, 256U, 256U)];
    const auto& sCell = splitStates[flatSurfaceIndex(0U, 256U, 256U)];
    const double ctrlRad =
        static_cast<double>(cCell.cumulativeRadiatedDepthTemperature) + static_cast<double>(cCell.cumulativeRadiatedDepthTemperatureLow);
    const double splitRad =
        static_cast<double>(sCell.cumulativeRadiatedDepthTemperature) + static_cast<double>(sCell.cumulativeRadiatedDepthTemperatureLow);
    if (std::abs(ctrlRad - splitRad) > 0.02) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#84 pre-jump pending radiation): ctrlRad=%.6f splitRad=%.6f\n",
            ctrlRad, splitRad
        );
        return false;
    }
    return true;
}

bool verifyPhysicalThermalColumnDepthAcrossDomains85(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation;
    engine::world::SimulationWorldState world = engine::world::createInitialSimulationWorld(79ULL);
    world.planetConfiguration.primaryFluidMaterial = material::MaterialIdentifier::Water;
    world.planetConfiguration.referenceFluidDepthMeters = 50.0;
    world.planetConfiguration.initialMeanTemperatureKelvin = 278.0;
    world.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
    world.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
    world.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
    world.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat = false;
    world.planetConfiguration.interiorConfiguration.enableRadiogenicDecay = false;
    world.initialPlanetState = planet::initializePlanetState(world.planetGrid, world.planetConfiguration);
    world.currentPlanetState = world.initialPlanetState;
    world.surfaceAnchor = engine::voxel::buildSurfaceAnchorAtDirection(world.planetGrid, math::Vector3Double{1.0, 0.0, 0.0});
    world.isSimulationPaused = true;

    render::simulation::GpuSimulationEngine engine;
    if (!engine.initialize(graphicsDevice, world)) {
        return false;
    }
    const double yearSec = 365.25 * 86400.0;
    for (int y = 0; y < 2; ++y) {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        world.pendingRadiativeTimeJumpSeconds = yearSec;
        engine.dispatchFrameSimulation(cmd, world, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false);
        SDL_SubmitGPUCommandBuffer(cmd);
    }
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    if (!engine.syncCurrentPlanetStateBlocking(world)) {
        engine.shutdown();
        return false;
    }
    std::vector<engine::gpu::GpuSurfaceCellState> states;
    const bool downloaded = engine.downloadActiveSurfaceStates(states);
    engine.shutdown();
    if (!downloaded) {
        return false;
    }

    const auto planetSample = planet::samplePlanetContinuousAtDirection(
        world.planetGrid, world.planetConfiguration, world.currentPlanetState, world.surfaceAnchor.anchorDirection
    );
    const double planetTheta = planetSample.specificEnthalpyEquivalentKelvin;
    for (std::uint32_t d = 0U; d < engine::gpu::gpuSurfaceDomainCount; ++d) {
        const auto& cell = states[flatSurfaceIndex(d, 256U, 256U)];
        const double cellTheta =
            (static_cast<double>(cell.depthTemperatureProduct) + static_cast<double>(cell.depthTemperatureProductLow)) /
            std::max(static_cast<double>(cell.fluidDepthMeters), 1.0e-3);
        if (std::abs(cellTheta - planetTheta) > 0.05 ||
            std::abs(static_cast<double>(cell.solidFraction) - planetSample.solidFraction) > 1.0e-3) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#85 domain %u vs 50 m planet): cellTheta=%.4f (planet %.4f) solid=%.4f (planet %.4f)\n",
                d, cellTheta, planetTheta, cell.solidFraction, planetSample.solidFraction
            );
            return false;
        }
    }
    return true;
}

bool verifyDoubleSingleSurfaceRadiationPrecision86(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation;
    const double testTemps[2] = {1200.0, 2250.0};

    for (double startTemp : testTemps) {
        engine::world::SimulationWorldState world = engine::world::createInitialSimulationWorld(42ULL);
        world.planetConfiguration.referenceFluidDepthMeters = 2000.0;
        world.planetConfiguration.initialMeanTemperatureKelvin = startTemp;
        world.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        world.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        world.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
        world.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat = false;
        world.planetConfiguration.interiorConfiguration.enableRadiogenicDecay = false;
        world.initialPlanetState = planet::initializePlanetState(world.planetGrid, world.planetConfiguration);
        world.currentPlanetState = world.initialPlanetState;

        const auto props = material::getMaterialProperties(world.planetConfiguration.primaryFluidMaterial);
        const double initialTheta =
            material::computeSpecificEnthalpyEquivalentKelvin(startTemp, world.planetConfiguration.primaryFluidMaterial);
        const auto initialEquilibrium =
            material::equilibratePhaseFromEnthalpy(initialTheta, world.planetConfiguration.primaryFluidMaterial);
        const auto opticalProperties = material::getMaterialProperties(initialEquilibrium.effectiveMaterialIdentifier);
        const double analyticFluxWattsPerSquareMeter =
            material::computeRadiativeHeatFluxWattsPerSquareMeter(opticalProperties.thermalEmissivity, startTemp, 2.7255);
        const double fp64ExpectedDeltaTheta =
            (analyticFluxWattsPerSquareMeter * 12.0) /
            (props.referenceDensityKilogramsPerCubicMeter *
             props.specificHeatCapacityJoulesPerKilogramKelvin *
             2000.0);

        render::simulation::GpuSimulationEngine engine;
        if (!engine.initialize(graphicsDevice, world)) {
            return false;
        }
        std::vector<engine::gpu::GpuSurfaceCellState> initialStates;
        if (!engine.downloadActiveSurfaceStates(initialStates)) {
            engine.shutdown();
            return false;
        }
        const auto initialComposite = integrateCompositeNonOverlappingBudget(initialStates);

        for (int batch = 0; batch < 10; ++batch) {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            for (int f = 0; f < 60; ++f) {
                const double dt = engine::world::consumeFrameSimulationDeltaSeconds(world, 0.020);
                engine.dispatchFrameSimulation(cmd, world, dt, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false);
            }
            SDL_SubmitGPUCommandBuffer(cmd);
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

        std::vector<engine::gpu::GpuSurfaceCellState> finalStates;
        std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> finalLedger{};
        const bool downloaded =
            engine.downloadActiveSurfaceStates(finalStates) &&
            engine.downloadSurfaceBoundaryLedger(finalLedger);
        engine.shutdown();
        if (!downloaded) {
            return false;
        }
        const auto initialBudgets = integrateSurfaceBudgets(initialStates);
        const auto finalBudgets = integrateSurfaceBudgets(finalStates);
        const auto finalComposite = integrateCompositeNonOverlappingBudget(finalStates);

        if (!verifyLedgerMatchesIntegratedChange("#86 600x20ms live surface radiation", initialBudgets, finalBudgets, finalLedger)) {
            return false;
        }

        // 1. On locked solid crust (zero wave volume oscillation across AMR boundaries), every domain's
        //    live enthalpy drop and radiated ledger must match FP64 to < 0.2% (#86).
        if (startTemp < 1300.0) {
            for (std::uint32_t d = 0U; d < engine::gpu::gpuSurfaceDomainCount; ++d) {
                const double domainRadiatedDeltaTheta =
                    finalBudgets.radiatedEnthalpyKelvinCubicMeters[d] / std::max(finalBudgets.volumeCubicMeters[d], 1.0e-3);
                const double radRelErr =
                    std::abs(domainRadiatedDeltaTheta - fp64ExpectedDeltaTheta) / std::max(fp64ExpectedDeltaTheta, 1.0e-12);
                const double domainFinalTheta =
                    finalBudgets.enthalpyKelvinCubicMeters[d] / std::max(finalBudgets.volumeCubicMeters[d], 1.0e-3);
                const double domainEnthalpyDeltaTheta = initialTheta - domainFinalTheta;
                const double enthalpyRelErr =
                    std::abs(domainEnthalpyDeltaTheta - fp64ExpectedDeltaTheta) / std::max(fp64ExpectedDeltaTheta, 1.0e-12);
                if (radRelErr > 0.002 || enthalpyRelErr > 0.002) {
                    std::fprintf(
                        stderr,
                        "[test-gpu] FAILED (#86 T=%.0f K domain %u solid live): thetaDrop=%.9f radDrop=%.9f fp64=%.9f\n",
                        startTemp, d, domainEnthalpyDeltaTheta, domainRadiatedDeltaTheta, fp64ExpectedDeltaTheta
                    );
                    return false;
                }
            }
        }

        // 2. Non-overlapping composite radiated energy / composite volume and total energy closure (#86).
        const double compositeRadiatedDeltaTheta =
            finalComposite.radiatedEnthalpyKelvinCubicMeters / std::max(finalComposite.volumeCubicMeters, 1.0e-3);
        const double compositeRelErr =
            std::abs(compositeRadiatedDeltaTheta - fp64ExpectedDeltaTheta) / std::max(fp64ExpectedDeltaTheta, 1.0e-12);
        const double compositeClosureRelErr =
            std::abs(initialComposite.enthalpyKelvinCubicMeters -
                     finalComposite.enthalpyKelvinCubicMeters -
                     finalComposite.radiatedEnthalpyKelvinCubicMeters) /
            std::max(std::abs(initialComposite.enthalpyKelvinCubicMeters), 1.0);
        if (compositeRelErr > 0.002 || compositeClosureRelErr > 1.0e-5) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#86 T=%.0f K composite): radDeltaTheta=%.9f fp64=%.9f relErr=%.5f closureErr=%.3e\n",
                startTemp, compositeRadiatedDeltaTheta, fp64ExpectedDeltaTheta, compositeRelErr, compositeClosureRelErr
            );
            return false;
        }

        // 3. Direct 600 x 20 ms pure radiative accumulation on stationary molten/solid columns (zero wave depth noise):
        //    proves 48-bit double-single enthalpy + radiated precision matches FP64 to < 0.1% across all 4 domains (#86).
        engine::world::SimulationWorldState pureRadWorld = engine::world::createInitialSimulationWorld(42ULL);
        pureRadWorld.planetConfiguration.referenceFluidDepthMeters = 2000.0;
        pureRadWorld.planetConfiguration.initialMeanTemperatureKelvin = startTemp;
        pureRadWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        pureRadWorld.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        pureRadWorld.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
        pureRadWorld.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat = false;
        pureRadWorld.planetConfiguration.interiorConfiguration.enableRadiogenicDecay = false;
        pureRadWorld.initialPlanetState = planet::initializePlanetState(pureRadWorld.planetGrid, pureRadWorld.planetConfiguration);
        pureRadWorld.currentPlanetState = pureRadWorld.initialPlanetState;
        pureRadWorld.isSimulationPaused = true;

        render::simulation::GpuSimulationEngine pureRadEngine;
        if (!pureRadEngine.initialize(graphicsDevice, pureRadWorld)) {
            return false;
        }
        for (int batch = 0; batch < 10; ++batch) {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            for (int f = 0; f < 60; ++f) {
                pureRadEngine.dispatchRadiativeTimeJump(cmd, pureRadWorld, 0.020);
            }
            SDL_SubmitGPUCommandBuffer(cmd);
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        std::vector<engine::gpu::GpuSurfaceCellState> pureRadStates;
        const bool downloadedPure = pureRadEngine.downloadActiveSurfaceStates(pureRadStates);
        pureRadEngine.shutdown();
        if (!downloadedPure) {
            return false;
        }
        const auto pureBudgets = integrateSurfaceBudgets(pureRadStates);
        for (std::uint32_t d = 0U; d < engine::gpu::gpuSurfaceDomainCount; ++d) {
            const double pureThetaDrop =
                initialTheta - (pureBudgets.enthalpyKelvinCubicMeters[d] / std::max(pureBudgets.volumeCubicMeters[d], 1.0e-3));
            const double pureRadDrop =
                pureBudgets.radiatedEnthalpyKelvinCubicMeters[d] / std::max(pureBudgets.volumeCubicMeters[d], 1.0e-3);
            const double thetaErr = std::abs(pureThetaDrop - fp64ExpectedDeltaTheta) / std::max(fp64ExpectedDeltaTheta, 1.0e-12);
            const double radErr = std::abs(pureRadDrop - fp64ExpectedDeltaTheta) / std::max(fp64ExpectedDeltaTheta, 1.0e-12);
            if (thetaErr > 0.001 || radErr > 0.001) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#86 T=%.0f K domain %u pure 600x20ms): thetaDrop=%.9f radDrop=%.9f fp64=%.9f\n",
                    startTemp, d, pureThetaDrop, pureRadDrop, fp64ExpectedDeltaTheta
                );
                return false;
            }
        }
    }

    // 4. Paused walking reanchor parent-to-child 48-bit enthalpy inheritance (#86 review):
    //    After a 2 s radiative jump on uniform 1200 K solid Peridotite and a paused 4 m east reanchor,
    //    newly exposed D0 cell (511, 256) must retain nonzero low enthalpy and match parent D1 and
    //    retained D0 cell (479, 256) to < 1e-6 K.
    {
        engine::world::SimulationWorldState shiftWorld = engine::world::createInitialSimulationWorld(42ULL);
        shiftWorld.planetConfiguration.referenceFluidDepthMeters = 2000.0;
        shiftWorld.planetConfiguration.initialMeanTemperatureKelvin = 1200.0;
        shiftWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        shiftWorld.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        shiftWorld.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
        shiftWorld.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat = false;
        shiftWorld.planetConfiguration.interiorConfiguration.enableRadiogenicDecay = false;
        shiftWorld.initialPlanetState = planet::initializePlanetState(shiftWorld.planetGrid, shiftWorld.planetConfiguration);
        shiftWorld.currentPlanetState = shiftWorld.initialPlanetState;
        shiftWorld.isSimulationPaused = true;

        render::simulation::GpuSimulationEngine shiftEngine;
        if (!shiftEngine.initialize(graphicsDevice, shiftWorld)) {
            return false;
        }
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            shiftEngine.dispatchRadiativeTimeJump(cmd, shiftWorld, 2.0);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        std::vector<engine::gpu::GpuSurfaceCellState> beforeStates;
        if (!shiftEngine.downloadActiveSurfaceStates(beforeStates)) {
            shiftEngine.shutdown();
            return false;
        }
        const auto& parentD1Before = beforeStates[flatSurfaceIndex(1U, 288U, 256U)];
        const double parentTheta =
            (static_cast<double>(parentD1Before.depthTemperatureProduct) +
             static_cast<double>(parentD1Before.depthTemperatureProductLow)) /
            std::max(static_cast<double>(parentD1Before.fluidDepthMeters), 1.0e-3);

        engine::world::moveSurfaceCameraAndReanchor(shiftWorld, 4.0f, 0.0f, 0.0f);
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            shiftEngine.dispatchFrameSimulation(cmd, shiftWorld, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        std::vector<engine::gpu::GpuSurfaceCellState> afterStates;
        const bool ok = shiftEngine.downloadActiveSurfaceStates(afterStates);
        shiftEngine.shutdown();
        if (!ok) {
            return false;
        }
        const auto& retainedD0 = afterStates[flatSurfaceIndex(0U, 479U, 256U)];
        const auto& exposedD0 = afterStates[flatSurfaceIndex(0U, 511U, 256U)];
        const double retainedTheta =
            (static_cast<double>(retainedD0.depthTemperatureProduct) +
             static_cast<double>(retainedD0.depthTemperatureProductLow)) /
            std::max(static_cast<double>(retainedD0.fluidDepthMeters), 1.0e-3);
        const double exposedTheta =
            (static_cast<double>(exposedD0.depthTemperatureProduct) +
             static_cast<double>(exposedD0.depthTemperatureProductLow)) /
            std::max(static_cast<double>(exposedD0.fluidDepthMeters), 1.0e-3);
        if (std::abs(exposedTheta - parentTheta) > 1.0e-6 ||
            std::abs(exposedTheta - retainedTheta) > 1.0e-6 ||
            exposedD0.depthTemperatureProductLow == 0.0f) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#86 paused shift 48-bit inheritance): parent=%.12f retained=%.12f exposed=%.12f exposedLo=%.9e\n",
                parentTheta, retainedTheta, exposedTheta, exposedD0.depthTemperatureProductLow
            );
            return false;
        }
    }

    // 5. Paused walking reanchor exposing Domain 3 outer edge from planet fallback (#86 review):
    //    After 7 x 4 m east walks + 2 s radiative jump + 1 more 4 m east walk on uniform 1200 K solid
    //    Peridotite, newly exposed D3 (511, 256) must retain nonzero low enthalpy and match retained
    //    D3 (510, 256) and synced planet to < 1e-6 K.
    {
        engine::world::SimulationWorldState d3World = engine::world::createInitialSimulationWorld(42ULL);
        d3World.planetConfiguration.referenceFluidDepthMeters = 2000.0;
        d3World.planetConfiguration.initialMeanTemperatureKelvin = 1200.0;
        d3World.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        d3World.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        d3World.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
        d3World.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat = false;
        d3World.initialPlanetState = planet::initializePlanetState(d3World.planetGrid, d3World.planetConfiguration);
        d3World.currentPlanetState = d3World.initialPlanetState;
        d3World.isSimulationPaused = true;

        render::simulation::GpuSimulationEngine d3Engine;
        if (!d3Engine.initialize(graphicsDevice, d3World)) {
            return false;
        }
        for (int step = 0; step < 7; ++step) {
            engine::world::moveSurfaceCameraAndReanchor(d3World, 4.0f, 0.0f, 0.0f);
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            d3Engine.dispatchFrameSimulation(cmd, d3World, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false);
            SDL_SubmitGPUCommandBuffer(cmd);
        }
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            d3Engine.dispatchRadiativeTimeJump(cmd, d3World, 2.0);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        engine::world::moveSurfaceCameraAndReanchor(d3World, 4.0f, 0.0f, 0.0f);
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            d3Engine.dispatchFrameSimulation(cmd, d3World, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        std::vector<engine::gpu::GpuSurfaceCellState> d3States;
        const bool ok = d3Engine.downloadActiveSurfaceStates(d3States);
        d3Engine.shutdown();
        if (!ok) {
            return false;
        }
        const auto planetSample = planet::samplePlanetContinuousAtDirection(
            d3World.planetGrid, d3World.planetConfiguration, d3World.currentPlanetState, d3World.surfaceAnchor.anchorDirection
        );
        const auto& retainedD3 = d3States[flatSurfaceIndex(3U, 510U, 256U)];
        const auto& exposedD3 = d3States[flatSurfaceIndex(3U, 511U, 256U)];
        const double retainedTheta =
            (static_cast<double>(retainedD3.depthTemperatureProduct) +
             static_cast<double>(retainedD3.depthTemperatureProductLow)) /
            std::max(static_cast<double>(retainedD3.fluidDepthMeters), 1.0e-3);
        const double exposedTheta =
            (static_cast<double>(exposedD3.depthTemperatureProduct) +
             static_cast<double>(exposedD3.depthTemperatureProductLow)) /
            std::max(static_cast<double>(exposedD3.fluidDepthMeters), 1.0e-3);
        if (std::abs(exposedTheta - planetSample.specificEnthalpyEquivalentKelvin) > 1.0e-6 ||
            std::abs(exposedTheta - retainedTheta) > 1.0e-6 ||
            exposedD3.depthTemperatureProductLow == 0.0f) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#86 D3 fallback 48-bit inheritance): planet=%.12f retained=%.12f exposed=%.12f exposedLo=%.9e\n",
                planetSample.specificEnthalpyEquivalentKelvin, retainedTheta, exposedTheta, exposedD3.depthTemperatureProductLow
            );
            return false;
        }
    }
    return true;
}

bool verifyGeologicalClockLiveResumeAndReplay132(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation;
    constexpr double kCanonicalJulianYearSeconds = 365.25 * 86400.0;
    constexpr double kCanonicalMicroStepSeconds = engine::world::kCanonicalMicroStepSeconds;
    constexpr double kTwoPiRadians = 2.0 * std::numbers::pi;

    auto wrapSignedAngleRadians = [&](double angleRadians) noexcept {
        double wrapped = std::remainder(angleRadians, kTwoPiRadians);
        if (wrapped <= -std::numbers::pi) {
            wrapped += kTwoPiRadians;
        } else if (wrapped > std::numbers::pi) {
            wrapped -= kTwoPiRadians;
        }
        return wrapped;
    };

    auto buildGeologicalClockWorld = []() {
        engine::world::SimulationWorldState worldState = engine::world::createInitialSimulationWorld(132ULL);
        worldState.planetConfiguration.primaryFluidMaterial = material::MaterialIdentifier::Water;
        worldState.planetConfiguration.referenceFluidDepthMeters = 50.0;
        worldState.planetConfiguration.initialMeanTemperatureKelvin = 285.0;
        worldState.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        worldState.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        worldState.planetConfiguration.astronomyConfiguration.enableSolarInsolation = true;
        worldState.planetConfiguration.enableRadiativeCoolingToSpace = true;
        worldState.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat = false;
        worldState.planetConfiguration.interiorConfiguration.enableRadiogenicDecay = false;
        worldState.initialPlanetState =
            planet::initializePlanetState(worldState.planetGrid, worldState.planetConfiguration);
        worldState.currentPlanetState = worldState.initialPlanetState;
        return worldState;
    };

    // Part 1: 60 canonical 1/60 s live desktop ticks after t = 0, 1 My, 9 My (>= 2^48 s), and 4.5 Gyr.
    // Verifies exact 1.0000 s clock advance, GPU planet readback & diagnostics clock stamps, monotonic
    // westward solar azimuth progression, and GPU shortwave insolation response at every epoch (#132).
    struct GeologicalEpochProbe {
        const char* label;
        double epochSeconds;
    };
    const std::array<GeologicalEpochProbe, 4> epochProbes = {{
        {"0y", 0.0},
        {"1My", 1.0e6 * kCanonicalJulianYearSeconds},
        {"9My", 9.0e6 * kCanonicalJulianYearSeconds},
        {"4.5Gyr", 4.5e9 * kCanonicalJulianYearSeconds},
    }};

    for (const GeologicalEpochProbe& epochProbe : epochProbes) {
        engine::world::SimulationWorldState worldState = buildGeologicalClockWorld();
        engine::world::setWorldSimulationClockSeconds(worldState, epochProbe.epochSeconds, 0.0);
        worldState.initialPlanetState.elapsedSimulationClock = engine::world::readWorldSimulationClock(worldState);
        worldState.initialPlanetState.elapsedTimeSeconds = worldState.elapsedSimulationSeconds;
        worldState.currentPlanetState.elapsedSimulationClock = worldState.initialPlanetState.elapsedSimulationClock;
        worldState.currentPlanetState.elapsedTimeSeconds = worldState.elapsedSimulationSeconds;

        // Place the surface anchor 60 degrees west of the subsolar meridian at this epoch so the site is
        // in mid-morning sunlight where solar zenith angle changes smoothly on every 1/60 s tick.
        const time::SimulationClock startClock = engine::world::readWorldSimulationClock(worldState);
        const auto startAstronomy = astronomy::evaluatePlanetaryAstronomy(
            worldState.planetConfiguration.astronomyConfiguration, startClock
        );
        const double anchorWestAngleRadians = startAstronomy.wrappedSubsolarWestAngleRadians + (std::numbers::pi / 3.0);
        const math::Vector3Double sunlitAnchorDirection = math::normalizeVector(math::Vector3Double{
            std::cos(anchorWestAngleRadians),
            0.0,
            std::sin(anchorWestAngleRadians),
        });
        worldState.surfaceAnchor = engine::voxel::buildSurfaceAnchorAtDirection(
            worldState.planetGrid, sunlitAnchorDirection
        );

        render::simulation::GpuSimulationEngine simulationEngine;
        if (!simulationEngine.initialize(graphicsDevice, worldState)) {
            return false;
        }

        auto previousAstronomy = startAstronomy;
        double accumulatedAzimuthSweepRadians = 0.0;
        bool allTicksMonotonic = true;
        double firstTickGpuShortwaveFluxWattsPerSquareMeter = 0.0;
        const std::uint32_t morningCellIndex = worldState.surfaceAnchor.hostingPlanetCellIndex;

        auto dispatchLiveTickRange = [&](int beginTickIndex, int endTickIndex) -> bool {
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            if (commandBuffer == nullptr) {
                return false;
            }
            for (int tickIndex = beginTickIndex; tickIndex < endTickIndex; ++tickIndex) {
                const time::SimulationClock tickBeforeClock = engine::world::readWorldSimulationClock(worldState);
                engine::world::advanceWorldSimulationClock(worldState, kCanonicalMicroStepSeconds);
                worldState.completedSimulationSteps += 1ULL;
                const time::SimulationClock tickAfterClock = engine::world::readWorldSimulationClock(worldState);
                const double tickAdvanceSeconds =
                    time::computeSimulationClockDifferenceSeconds(tickAfterClock, tickBeforeClock);
                if (std::abs(tickAdvanceSeconds - kCanonicalMicroStepSeconds) > 1.0e-13) {
                    allTicksMonotonic = false;
                }
                const auto tickAstronomy = astronomy::evaluatePlanetaryAstronomy(
                    worldState.planetConfiguration.astronomyConfiguration, tickAfterClock
                );
                const double previousAzimuthRadians = std::atan2(
                    previousAstronomy.sunDirectionUnit.coordinateZ,
                    previousAstronomy.sunDirectionUnit.coordinateX
                );
                const double currentAzimuthRadians = std::atan2(
                    tickAstronomy.sunDirectionUnit.coordinateZ,
                    tickAstronomy.sunDirectionUnit.coordinateX
                );
                const double azimuthStepRadians =
                    wrapSignedAngleRadians(currentAzimuthRadians - previousAzimuthRadians);
                if (azimuthStepRadians <= 0.0) {
                    allTicksMonotonic = false;
                }
                accumulatedAzimuthSweepRadians += azimuthStepRadians;
                previousAstronomy = tickAstronomy;

                simulationEngine.dispatchFrameSimulation(
                    commandBuffer,
                    worldState,
                    kCanonicalMicroStepSeconds,
                    glm::vec3{0.0f, 2.0f, 0.0f},
                    glm::vec3{0.0f, -1.0f, 0.0f},
                    false
                );
            }
            SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
            simulationEngine.trackSubmittedFence(fence, false, &worldState);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            simulationEngine.pollCompletedReadbacks(worldState, true);
            return true;
        };

        if (!dispatchLiveTickRange(0, 1) || !simulationEngine.syncCurrentPlanetStateBlocking(worldState)) {
            simulationEngine.shutdown();
            return false;
        }
        firstTickGpuShortwaveFluxWattsPerSquareMeter =
            worldState.currentPlanetState.incomingShortwaveFluxWattsPerSquareMeter[morningCellIndex];

        if (!dispatchLiveTickRange(1, 60) || !simulationEngine.syncCurrentPlanetStateBlocking(worldState)) {
            simulationEngine.shutdown();
            return false;
        }
        const double finalTickGpuShortwaveFluxWattsPerSquareMeter =
            worldState.currentPlanetState.incomingShortwaveFluxWattsPerSquareMeter[morningCellIndex];
        simulationEngine.shutdown();

        const double worldDeltaSeconds = time::computeSimulationClockDifferenceSeconds(
            engine::world::readWorldSimulationClock(worldState), startClock
        );
        const double planetReadbackDeltaSeconds = time::computeSimulationClockDifferenceSeconds(
            worldState.currentPlanetState.elapsedSimulationClock, startClock
        );
        const double diagnosticsDeltaSeconds = time::computeSimulationClockDifferenceSeconds(
            worldState.latestPlanetDiagnostics.elapsedSimulationClock, startClock
        );
        const auto expectedOneSecondArc = astronomy::computeSolarIntervalArcParameters(
            worldState.planetConfiguration.astronomyConfiguration, startClock, 1.0
        );
        const double azimuthRelativeError =
            std::abs(accumulatedAzimuthSweepRadians - expectedOneSecondArc.totalDeltaHourAngleRadians) /
            expectedOneSecondArc.totalDeltaHourAngleRadians;
        const double planetSunAngularErrorRadians = std::acos(std::clamp(
            math::computeDotProduct(
                worldState.latestPlanetDiagnostics.sunDirectionUnit,
                previousAstronomy.sunDirectionUnit
            ),
            -1.0,
            1.0
        ));
        const double gpuShortwaveFluxDeltaWattsPerSquareMeter =
            finalTickGpuShortwaveFluxWattsPerSquareMeter - firstTickGpuShortwaveFluxWattsPerSquareMeter;

        std::printf(
            "[test-gpu] #132 live 60x(1/60s) @ %s: worldDt=%.9f s gpuReadbackDt=%.9f s diagDt=%.9f s azimuthSweep=%.6e rad (relErr=%.2e) gpuShortwaveDelta=%+.5f W/m^2 sunErr=%.2e rad\n",
            epochProbe.label,
            worldDeltaSeconds,
            planetReadbackDeltaSeconds,
            diagnosticsDeltaSeconds,
            accumulatedAzimuthSweepRadians,
            azimuthRelativeError,
            gpuShortwaveFluxDeltaWattsPerSquareMeter,
            planetSunAngularErrorRadians
        );

        if (!allTicksMonotonic ||
            std::abs(worldDeltaSeconds - 1.0) > 1.0e-12 ||
            std::abs(planetReadbackDeltaSeconds - 1.0) > 1.0e-12 ||
            std::abs(diagnosticsDeltaSeconds - 1.0) > 1.0e-12 ||
            azimuthRelativeError > 1.0e-5 ||
            gpuShortwaveFluxDeltaWattsPerSquareMeter <= 0.0 ||
            planetSunAngularErrorRadians > 1.0e-12) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#132 live 60x(1/60s) @ %s): monotonic=%d worldDt=%.12f readbackDt=%.12f diagDt=%.12f azRelErr=%.3e swDelta=%.6f sunErr=%.3e\n",
                epochProbe.label,
                allTicksMonotonic ? 1 : 0,
                worldDeltaSeconds,
                planetReadbackDeltaSeconds,
                diagnosticsDeltaSeconds,
                azimuthRelativeError,
                gpuShortwaveFluxDeltaWattsPerSquareMeter,
                planetSunAngularErrorRadians
            );
            return false;
        }
    }

    // Part 2: Real GPU orbital geological warp past 9 My -> return to 1x -> same-backend Path B evicted
    // surface replay bit-exactness (0/1,048,576 differing surface cells & 0 differing ledger bytes) + rollback check (#132).
    {
        constexpr double kNineMegayearsSeconds = 9.0e6 * kCanonicalJulianYearSeconds;
        constexpr double kOneKiloyearSeconds = 1000.0 * kCanonicalJulianYearSeconds;
        const math::Vector3Double siteADirection = math::normalizeVector(math::Vector3Double{0.82, 0.25, 0.51});
        const std::array<math::Vector3Double, 4> evictionSiteDirections = {
            math::normalizeVector(math::Vector3Double{-0.90, 0.10, 0.42}),
            math::normalizeVector(math::Vector3Double{0.10, 0.85, -0.52}),
            math::normalizeVector(math::Vector3Double{0.15, -0.82, 0.55}),
            math::normalizeVector(math::Vector3Double{-0.25, -0.20, -0.95}),
        };

        auto prepareWarpedWorldAtSiteA = [&](
            engine::world::SimulationWorldState& worldState,
            render::simulation::GpuSimulationEngine& simulationEngine
        ) -> bool {
            worldState = buildGeologicalClockWorld();
            engine::world::setWorldSimulationClockSeconds(worldState, kNineMegayearsSeconds, 0.0);
            worldState.initialPlanetState.elapsedSimulationClock = engine::world::readWorldSimulationClock(worldState);
            worldState.initialPlanetState.elapsedTimeSeconds = worldState.elapsedSimulationSeconds;
            worldState.currentPlanetState.elapsedSimulationClock = worldState.initialPlanetState.elapsedSimulationClock;
            worldState.currentPlanetState.elapsedTimeSeconds = worldState.elapsedSimulationSeconds;
            worldState.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
            if (!simulationEngine.initialize(graphicsDevice, worldState)) {
                return false;
            }
            // Execute a real +1 ky GPU orbital geological warp step past 9 My, then return explicitly to live 1x.
            engine::world::queueOrbitalTimeWarpDuration(worldState, kOneKiloyearSeconds);
            {
                SDL_GPUCommandBuffer* warpCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                if (warpCommandBuffer == nullptr) {
                    return false;
                }
                const std::uint32_t executedWarpSteps =
                    simulationEngine.dispatchOrbitalTimeWarpBudget(warpCommandBuffer, worldState, kCanonicalMicroStepSeconds, 32U);
                SDL_GPUFence* warpFence = SDL_SubmitGPUCommandBufferAndAcquireFence(warpCommandBuffer);
                simulationEngine.trackSubmittedFence(warpFence, false, &worldState);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
                simulationEngine.pollCompletedReadbacks(worldState, true);
                if (executedWarpSteps != 1U) {
                    return false;
                }
            }
            engine::world::setOrbitalWarpRate(worldState, 0.0);
            engine::world::landAtPlanetDirection(worldState, siteADirection);
            simulationEngine.preparePendingSurfaceTransition(worldState);
            return worldState.activeViewMode == engine::camera::ViewMode::SurfaceVoxels &&
                   !worldState.pendingSurfaceTransition.isReplayInProgress;
        };

        auto runLiveTicksBatch = [&](
            engine::world::SimulationWorldState& worldState,
            render::simulation::GpuSimulationEngine& simulationEngine,
            int tickCount
        ) -> bool {
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            if (commandBuffer == nullptr) {
                return false;
            }
            for (int tickIndex = 0; tickIndex < tickCount; ++tickIndex) {
                engine::world::advanceWorldSimulationClock(worldState, kCanonicalMicroStepSeconds);
                worldState.completedSimulationSteps += 1ULL;
                simulationEngine.dispatchFrameSimulation(
                    commandBuffer,
                    worldState,
                    kCanonicalMicroStepSeconds,
                    glm::vec3{0.0f, 2.0f, 0.0f},
                    glm::vec3{0.0f, -1.0f, 0.0f},
                    false
                );
            }
            SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
            simulationEngine.trackSubmittedFence(fence, false, &worldState);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            simulationEngine.pollCompletedReadbacks(worldState, true);
            return true;
        };

        engine::world::SimulationWorldState controlWorld{};
        engine::world::SimulationWorldState replayWorld{};
        render::simulation::GpuSimulationEngine controlEngine;
        render::simulation::GpuSimulationEngine replayEngine;
        if (!prepareWarpedWorldAtSiteA(controlWorld, controlEngine) ||
            !prepareWarpedWorldAtSiteA(replayWorld, replayEngine)) {
            controlEngine.shutdown();
            replayEngine.shutdown();
            return false;
        }
        const time::SimulationClock postWarpClock = engine::world::readWorldSimulationClock(controlWorld);

        // Control stays on Site A for 120 canonical 1/60 s ticks (2.0 s).
        if (!runLiveTicksBatch(controlWorld, controlEngine, 60) ||
            !runLiveTicksBatch(controlWorld, controlEngine, 60)) {
            controlEngine.shutdown();
            replayEngine.shutdown();
            return false;
        }

        // Replay runs 60 ticks on Site A, visits 4 distant sites to evict Site A from the 4-slot hot RAM LRU
        // cache, runs 60 ticks while away, then returns to Site A to trigger full Path B GPU replay.
        if (!runLiveTicksBatch(replayWorld, replayEngine, 60)) {
            controlEngine.shutdown();
            replayEngine.shutdown();
            return false;
        }
        for (const math::Vector3Double& evictionDirection : evictionSiteDirections) {
            engine::world::landAtPlanetDirection(replayWorld, evictionDirection);
            replayEngine.preparePendingSurfaceTransition(replayWorld);
        }
        if (!runLiveTicksBatch(replayWorld, replayEngine, 60)) {
            controlEngine.shutdown();
            replayEngine.shutdown();
            return false;
        }

        replayWorld.isSimulationPaused = true;
        engine::world::landAtPlanetDirection(replayWorld, siteADirection);
        replayEngine.preparePendingSurfaceTransition(replayWorld);
        int replayFrameBudgetGuard = 0;
        while ((replayWorld.pendingSurfaceTransition.isReplayInProgress ||
                replayWorld.activeViewMode != engine::camera::ViewMode::SurfaceVoxels) &&
               replayFrameBudgetGuard < 200) {
            SDL_GPUCommandBuffer* replayCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            if (replayCommandBuffer == nullptr) {
                controlEngine.shutdown();
                replayEngine.shutdown();
                return false;
            }
            replayEngine.dispatchFrameSimulation(
                replayCommandBuffer,
                replayWorld,
                0.0,
                glm::vec3{0.0f, 2.0f, 0.0f},
                glm::vec3{0.0f, -1.0f, 0.0f},
                false
            );
            SDL_GPUFence* replayFence = SDL_SubmitGPUCommandBufferAndAcquireFence(replayCommandBuffer);
            replayEngine.trackSubmittedFence(replayFence, false, &replayWorld);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            replayEngine.pollCompletedReadbacks(replayWorld, true);
            replayEngine.preparePendingSurfaceTransition(replayWorld);
            ++replayFrameBudgetGuard;
        }

        std::vector<engine::gpu::GpuSurfaceCellState> controlSurfaceStates;
        std::vector<engine::gpu::GpuSurfaceCellState> replaySurfaceStates;
        std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> controlLedger{};
        std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> replayLedger{};
        const bool downloadedBoth =
            replayWorld.activeViewMode == engine::camera::ViewMode::SurfaceVoxels &&
            !replayWorld.pendingSurfaceTransition.isReplayInProgress &&
            controlEngine.downloadActiveSurfaceStates(controlSurfaceStates) &&
            replayEngine.downloadActiveSurfaceStates(replaySurfaceStates) &&
            controlEngine.downloadSurfaceBoundaryLedger(controlLedger) &&
            replayEngine.downloadSurfaceBoundaryLedger(replayLedger);

        // Verify cancelled-submission rollback at 9 My preserves exact split SimulationClock (no sub-second loss).
        const time::SimulationClock preRollbackClock = engine::world::readWorldSimulationClock(controlWorld);
        const std::uint64_t preRollbackStepCount = controlWorld.completedSimulationSteps;
        {
            SDL_GPUCommandBuffer* cancelledCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            if (cancelledCommandBuffer != nullptr) {
                engine::world::advanceWorldSimulationClock(controlWorld, kCanonicalMicroStepSeconds);
                controlWorld.completedSimulationSteps += 1ULL;
                controlEngine.dispatchFrameSimulation(
                    cancelledCommandBuffer,
                    controlWorld,
                    kCanonicalMicroStepSeconds,
                    glm::vec3{0.0f, 2.0f, 0.0f},
                    glm::vec3{0.0f, -1.0f, 0.0f},
                    false
                );
                SDL_CancelGPUCommandBuffer(cancelledCommandBuffer);
                controlEngine.trackSubmittedFence(nullptr, false, &controlWorld);
            }
        }
        const time::SimulationClock postRollbackClock = engine::world::readWorldSimulationClock(controlWorld);
        const bool rollbackClockExact =
            time::areSimulationClocksEqual(postRollbackClock, preRollbackClock) &&
            controlWorld.completedSimulationSteps == preRollbackStepCount;

        controlEngine.shutdown();
        replayEngine.shutdown();
        if (!downloadedBoth || controlSurfaceStates.size() != replaySurfaceStates.size()) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#132 post-warp Path B replay did not complete): frames=%d viewMode=%d\n",
                replayFrameBudgetGuard,
                static_cast<int>(replayWorld.activeViewMode)
            );
            return false;
        }

        std::size_t differingCellCount = 0U;
        for (std::size_t cellIndex = 0U; cellIndex < controlSurfaceStates.size(); ++cellIndex) {
            if (std::memcmp(
                    &controlSurfaceStates[cellIndex],
                    &replaySurfaceStates[cellIndex],
                    sizeof(engine::gpu::GpuSurfaceCellState)
                ) != 0) {
                ++differingCellCount;
            }
        }
        const bool ledgerBitIdentical =
            std::memcmp(controlLedger.data(), replayLedger.data(), sizeof(controlLedger)) == 0;
        const double controlElapsedSinceWarpSeconds = time::computeSimulationClockDifferenceSeconds(
            engine::world::readWorldSimulationClock(controlWorld), postWarpClock
        );
        const double replayElapsedSinceWarpSeconds = time::computeSimulationClockDifferenceSeconds(
            engine::world::readWorldSimulationClock(replayWorld), postWarpClock
        );

        std::printf(
            "[test-gpu] #132 post-9My warp -> 1x Path B evicted replay: frames=%d dt=(%.9f vs %.9f s) diffCells=%zu/%zu ledgerExact=%d rollbackExact=%d\n",
            replayFrameBudgetGuard,
            controlElapsedSinceWarpSeconds,
            replayElapsedSinceWarpSeconds,
            differingCellCount,
            controlSurfaceStates.size(),
            ledgerBitIdentical ? 1 : 0,
            rollbackClockExact ? 1 : 0
        );

        if (differingCellCount != 0U ||
            !ledgerBitIdentical ||
            !rollbackClockExact ||
            std::abs(controlElapsedSinceWarpSeconds - 2.0) > 1.0e-12 ||
            std::abs(replayElapsedSinceWarpSeconds - 2.0) > 1.0e-12) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#132 post-9My warp Path B replay bit-exactness): diffCells=%zu ledgerExact=%d rollbackExact=%d dt=(%.12f vs %.12f)\n",
                differingCellCount,
                ledgerBitIdentical ? 1 : 0,
                rollbackClockExact ? 1 : 0,
                controlElapsedSinceWarpSeconds,
                replayElapsedSinceWarpSeconds
            );
            return false;
        }
    }
    return true;
}

} // namespace

bool verifyTimeEngineAndRadiativeContracts80To86(const render::device::GraphicsDevice& graphicsDevice) {
    return verifyLiveSimulationScheduler() &&
           verifyLiveSchedulerResetRetry(graphicsDevice) &&
           verifyContinuousSolarArcGpu80(graphicsDevice) &&
           verifyIceAlbedoAndOrbitalWarpDeterminism83(graphicsDevice) &&
           verifyNoDeferredSurfaceRadiationShift84(graphicsDevice) &&
           verifyPhysicalThermalColumnDepthAcrossDomains85(graphicsDevice) &&
           verifyDoubleSingleSurfaceRadiationPrecision86(graphicsDevice) &&
           verifyGeologicalClockLiveResumeAndReplay132(graphicsDevice);
}

} // namespace derivean::application::test
