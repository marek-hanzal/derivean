// The same solar arc fixture compares initial irradiance, live steps, and the short-arc GPU integral across backend tolerances (260 lines).
#include "clock/solar/SolarClockChecks.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"

#include "material/fn/BlackbodyRadiation.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "math/type/Vector3Double.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <numbers>
#include <vector>

namespace derivean::application::test::clock::solar {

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

} // namespace derivean::application::test::clock::solar
