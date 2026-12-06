// Cohesive GPU contract tests for #88 (seam clipping), #89 (SilicateMagma identity), and #90 (Domain 3 boundary) (298 lines).
#include "GpuContractTestHelpers.hpp"
#include "GpuContractTests.hpp"

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "planet/fn/AdvancePlanetContinuum.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"
#include "world/service/WorldRenderer.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <glm/gtc/matrix_transform.hpp>
#include <vector>

namespace derivean::application::test {

namespace {

bool verifySeamRenderingZeroHoles88(const render::device::GraphicsDevice& graphicsDevice) {
    engine::world::SimulationWorldState world = engine::world::createInitialSimulationWorld(42ULL);
    world.isSimulationPaused = true;
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::SurfaceVoxels);

    render::simulation::GpuSimulationEngine engine;
    render::world::WorldRenderer renderer;
    if (!engine.initialize(graphicsDevice, world) || !renderer.initialize(graphicsDevice)) {
        renderer.shutdown();
        engine.shutdown();
        return false;
    }

    // Standard 4 m east + 4 m north walking reanchor produces nonzero sub-cell remainders on Domains 1/2/3.
    engine::world::moveSurfaceCameraAndReanchor(world, 4.0f, 4.0f, 0.0f);
    {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        engine.dispatchFrameSimulation(
            cmd, world, 0.0, glm::vec3{0.0f, 20.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
        );
        SDL_SubmitGPUCommandBuffer(cmd);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }

    constexpr std::uint32_t kSize = 128U;
    SDL_GPUTextureCreateInfo colorInfo{};
    colorInfo.type = SDL_GPU_TEXTURETYPE_2D;
    colorInfo.format = graphicsDevice.swapchainFormat();
    colorInfo.usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET;
    colorInfo.width = kSize;
    colorInfo.height = kSize;
    colorInfo.layer_count_or_depth = 1U;
    colorInfo.num_levels = 1U;
    colorInfo.sample_count = SDL_GPU_SAMPLECOUNT_1;

    SDL_GPUTextureCreateInfo depthInfo = colorInfo;
    depthInfo.format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
    depthInfo.usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET;

    SDL_GPUTexture* colorTex = SDL_CreateGPUTexture(graphicsDevice.deviceHandle(), &colorInfo);
    SDL_GPUTexture* depthTex = SDL_CreateGPUTexture(graphicsDevice.deviceHandle(), &depthInfo);
    SDL_GPUTransferBufferCreateInfo xferInfo{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, kSize * kSize * 4U, 0U};
    SDL_GPUTransferBuffer* downloadBuf = SDL_CreateGPUTransferBuffer(graphicsDevice.deviceHandle(), &xferInfo);
    if (colorTex == nullptr || depthTex == nullptr || downloadBuf == nullptr) {
        if (downloadBuf != nullptr) SDL_ReleaseGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuf);
        if (depthTex != nullptr) SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), depthTex);
        if (colorTex != nullptr) SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), colorTex);
        renderer.shutdown();
        engine.shutdown();
        return false;
    }

    struct SeamProbeView {
        const char* label;
        float centerEastMeters;
        float centerNorthMeters;
    };
    const std::array<SeamProbeView, 6> views = {{
        {"D1/D2-east", 258.0f, 0.0f},
        {"D1/D2-west", -258.0f, 0.0f},
        {"D1/D2-north", 0.0f, 258.0f},
        {"D1/D2-corner", 258.0f, 258.0f},
        {"D2/D3-west", -2048.0f, 0.0f},
        {"D2/D3-south", 0.0f, -2048.0f},
    }};

    bool allClear = true;
    const glm::mat4 orthoProj = glm::orthoRH_ZO(-8.0f, 8.0f, -8.0f, 8.0f, 500.0f, 1.0f);

    for (const auto& view : views) {
        const glm::vec3 camPos{view.centerEastMeters, 100.0f, -view.centerNorthMeters};
        const glm::vec3 target{view.centerEastMeters, 0.0f, -view.centerNorthMeters};
        const glm::mat4 viewMat = glm::lookAtRH(camPos, target, glm::vec3{0.0f, 0.0f, -1.0f});

        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        renderer.drawWorld(
            cmd,
            colorTex,
            depthTex,
            engine,
            world,
            orthoProj * viewMat,
            camPos,
            glm::normalize(glm::vec3{0.3f, 0.9f, 0.3f})
        );
        SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(cmd);
        SDL_GPUTextureRegion srcRegion{colorTex, 0U, 0U, 0U, 0U, 0U, kSize, kSize, 1U};
        SDL_GPUTextureTransferInfo dstInfo{downloadBuf, 0U, kSize, kSize};
        SDL_DownloadFromGPUTexture(copyPass, &srcRegion, &dstInfo);
        SDL_EndGPUCopyPass(copyPass);
        SDL_SubmitGPUCommandBuffer(cmd);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

        const auto* pixels =
            static_cast<const std::uint8_t*>(SDL_MapGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuf, false));
        std::uint32_t clearPixels = 0U;
        if (pixels != nullptr) {
            for (std::uint32_t i = 0U; i < kSize * kSize; ++i) {
                const std::uint8_t c0 = pixels[i * 4U + 0U];
                const std::uint8_t c1 = pixels[i * 4U + 1U];
                const std::uint8_t c2 = pixels[i * 4U + 2U];
                if (c0 <= 12U && c1 <= 12U && c2 <= 12U) {
                    ++clearPixels;
                }
            }
            SDL_UnmapGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuf);
        } else {
            allClear = false;
            break;
        }
        if (clearPixels > 0U) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#88 seam %s at E=%.1f N=%.1f): %u / %u clear hole pixels\n",
                view.label, view.centerEastMeters, view.centerNorthMeters, clearPixels, kSize * kSize
            );
            allClear = false;
            break;
        }
    }

    SDL_ReleaseGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuf);
    SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), depthTex);
    SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), colorTex);
    renderer.shutdown();
    engine.shutdown();
    return allClear;
}

bool verifySilicateMagmaIdentityPreserved89(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation;

    auto runMaterialSequence = [&](material::MaterialIdentifier primaryMaterial, const char* label) -> bool {
        engine::world::SimulationWorldState world = engine::world::createInitialSimulationWorld(42ULL);
        world.planetConfiguration.primaryFluidMaterial = primaryMaterial;
        world.planetConfiguration.referenceFluidDepthMeters = 2000.0;
        world.planetConfiguration.initialMeanTemperatureKelvin = 1545.0;
        world.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        world.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        world.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
        world.initialPlanetState = planet::initializePlanetState(world.planetGrid, world.planetConfiguration);
        world.currentPlanetState = world.initialPlanetState;
        world.isSimulationPaused = true;

        planet::PlanetState cpuState = world.initialPlanetState;

        render::simulation::GpuSimulationEngine engine;
        if (!engine.initialize(graphicsDevice, world)) {
            return false;
        }

        auto applyJump = [&](double days) {
            planet::advancePlanetRadiativeJump(world.planetGrid, world.planetConfiguration, cpuState, days * 86400.0);
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            world.pendingRadiativeTimeJumpSeconds = days * 86400.0;
            engine.dispatchFrameSimulation(
                cmd, world, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
            );
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        };

        applyJump(10.0);
        if (!engine.syncCurrentPlanetStateBlocking(world)) {
            engine.shutdown();
            return false;
        }
        const double planetTempAfter10d = world.currentPlanetState.temperatureKelvin[0];
        const double planetSolidAfter10d = world.currentPlanetState.solidFraction[0];

        std::vector<engine::gpu::GpuSurfaceCellState> surfaceAfter10d;
        if (!engine.downloadActiveSurfaceStates(surfaceAfter10d)) {
            engine.shutdown();
            return false;
        }
        const auto& surfaceCell10d = surfaceAfter10d[flatSurfaceIndex(0U, 256U, 256U)];

        applyJump(1.0);
        if (!engine.syncCurrentPlanetStateBlocking(world)) {
            engine.shutdown();
            return false;
        }
        std::vector<engine::gpu::GpuSurfaceCellState> surfaceAfter11d;
        const bool downloaded11d = engine.downloadActiveSurfaceStates(surfaceAfter11d);
        engine.shutdown();
        if (!downloaded11d) {
            return false;
        }

        const double planetTempAfter11d = world.currentPlanetState.temperatureKelvin[0];
        const double planetSolidAfter11d = world.currentPlanetState.solidFraction[0];
        const double cpuTempAfter11d = cpuState.temperatureKelvin[0];
        const double cpuSolidAfter11d = cpuState.solidFraction[0];
        const auto& surfaceCell11d = surfaceAfter11d[flatSurfaceIndex(0U, 256U, 256U)];

        const bool monotonePlanet =
            planetTempAfter11d <= planetTempAfter10d + 1.0e-4 &&
            planetSolidAfter11d >= planetSolidAfter10d - 1.0e-5;
        const bool monotoneSurface =
            surfaceCell11d.temperatureKelvin <= surfaceCell10d.temperatureKelvin + 1.0e-3f &&
            surfaceCell11d.solidFraction >= surfaceCell10d.solidFraction - 1.0e-4f;
        const bool matchesCpuPlanet =
            std::abs(planetTempAfter11d - cpuTempAfter11d) < 0.05 &&
            std::abs(planetSolidAfter11d - cpuSolidAfter11d) < 1.0e-3;
        const bool matchesCpuSurface =
            std::abs(static_cast<double>(surfaceCell11d.temperatureKelvin) - cpuTempAfter11d) < 0.05 &&
            std::abs(static_cast<double>(surfaceCell11d.solidFraction) - cpuSolidAfter11d) < 1.0e-3;

        if (!monotonePlanet || !monotoneSurface || !matchesCpuPlanet || !matchesCpuSurface) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#89 %s): planet(10d->11d) T=%.3f->%.3f solid=%.4f->%.4f | surface T=%.3f->%.3f solid=%.4f->%.4f | cpu11d T=%.3f solid=%.4f\n",
                label,
                planetTempAfter10d, planetTempAfter11d, planetSolidAfter10d, planetSolidAfter11d,
                surfaceCell10d.temperatureKelvin, surfaceCell11d.temperatureKelvin,
                surfaceCell10d.solidFraction, surfaceCell11d.solidFraction,
                cpuTempAfter11d, cpuSolidAfter11d
            );
            return false;
        }
        return true;
    };

    return runMaterialSequence(material::MaterialIdentifier::SilicateMagma, "SilicateMagma") &&
           runMaterialSequence(material::makeMoltenMaterial(material::MaterialIdentifier::Basalt), "MoltenBasalt");
}

bool verifyDomain3PhysicalBoundaryNoWrap90(const render::device::GraphicsDevice& graphicsDevice) {
    engine::world::SimulationWorldState world = engine::world::createInitialSimulationWorld(42ULL);
    world.planetConfiguration.enableRadiativeCoolingToSpace = false;
    world.planetConfiguration.astronomyConfiguration.enableCoriolisForce = false;
    world.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
    world.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
    world.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
    world.initialPlanetState =
        simulation::planet::initializePlanetState(world.planetGrid, world.planetConfiguration);
    world.currentPlanetState = world.initialPlanetState;

    render::simulation::GpuSimulationEngine engine;
    if (!engine.initialize(graphicsDevice, world)) {
        return false;
    }

    std::vector<engine::gpu::GpuSurfaceCellState> states;
    if (!engine.downloadActiveSurfaceStates(states)) {
        engine.shutdown();
        return false;
    }

    const double uniformTheta =
        static_cast<double>(states[flatSurfaceIndex(3U, 256U, 256U)].depthTemperatureProduct) /
        static_cast<double>(states[flatSurfaceIndex(3U, 256U, 256U)].fluidDepthMeters);
    for (std::uint32_t d = 0U; d < engine::gpu::gpuSurfaceDomainCount; ++d) {
        const float refDepth = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[d];
        for (std::uint32_t i = 0U; i < engine::gpu::gpuSurfaceCellsPerDomain; ++i) {
            auto& cell = states[static_cast<std::size_t>(d) * engine::gpu::gpuSurfaceCellsPerDomain + i];
            cell.fluidDepthMeters = refDepth;
            cell.momentumEastMetersSquaredPerSecond = 0.0f;
            cell.momentumNorthMetersSquaredPerSecond = 0.0f;
            cell.depthTemperatureProduct = static_cast<float>(refDepth * uniformTheta);
            cell.depthTemperatureProductLow = 0.0f;
            cell.depthRateMetersPerSecond = 0.0f;
        }
    }

    // Perturb Domain 3 easternmost column 511 (+1 m) / 510 (-1 m) for rows 252..259, and northernmost row 511 / 510.
    for (std::uint32_t row = 252U; row <= 259U; ++row) {
        auto& eastEdge = states[flatSurfaceIndex(3U, 511U, row)];
        auto& eastInner = states[flatSurfaceIndex(3U, 510U, row)];
        eastEdge.fluidDepthMeters += 1.0f;
        eastInner.fluidDepthMeters -= 1.0f;
        eastEdge.depthTemperatureProduct = static_cast<float>(eastEdge.fluidDepthMeters * uniformTheta);
        eastInner.depthTemperatureProduct = static_cast<float>(eastInner.fluidDepthMeters * uniformTheta);
    }
    for (std::uint32_t col = 252U; col <= 259U; ++col) {
        auto& northEdge = states[flatSurfaceIndex(3U, col, 511U)];
        auto& northInner = states[flatSurfaceIndex(3U, col, 510U)];
        northEdge.fluidDepthMeters += 1.0f;
        northInner.fluidDepthMeters -= 1.0f;
        northEdge.depthTemperatureProduct = static_cast<float>(northEdge.fluidDepthMeters * uniformTheta);
        northInner.depthTemperatureProduct = static_cast<float>(northInner.fluidDepthMeters * uniformTheta);
    }

    double initialD3DepthSum = 0.0;
    double initialD3EnthalpySum = 0.0;
    const std::size_t d3Start = 3U * engine::gpu::gpuSurfaceCellsPerDomain;
    for (std::size_t i = 0U; i < engine::gpu::gpuSurfaceCellsPerDomain; ++i) {
        initialD3DepthSum += static_cast<double>(states[d3Start + i].fluidDepthMeters);
        initialD3EnthalpySum += static_cast<double>(states[d3Start + i].depthTemperatureProduct);
    }

    if (!engine.uploadSurfaceStatesBlocking(states)) {
        engine.shutdown();
        return false;
    }

    {
        const double dt = engine::world::consumeFrameSimulationDeltaSeconds(world, 0.016);
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        engine.dispatchFrameSimulation(
            cmd, world, dt, glm::vec3{0.0f, 20.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
        );
        SDL_SubmitGPUCommandBuffer(cmd);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }

    std::vector<engine::gpu::GpuSurfaceCellState> afterStates;
    const bool downloaded = engine.downloadActiveSurfaceStates(afterStates);
    engine.shutdown();
    if (!downloaded) {
        return false;
    }

    const auto& westOpposite = afterStates[flatSurfaceIndex(3U, 0U, 256U)];
    const auto& southOpposite = afterStates[flatSurfaceIndex(3U, 256U, 0U)];
    const auto& eastAdjacent = afterStates[flatSurfaceIndex(3U, 510U, 256U)];
    const auto& northAdjacent = afterStates[flatSurfaceIndex(3U, 256U, 510U)];

    double finalD3DepthSum = 0.0;
    double finalD3EnthalpySum = 0.0;
    for (std::size_t i = 0U; i < engine::gpu::gpuSurfaceCellsPerDomain; ++i) {
        finalD3DepthSum += static_cast<double>(afterStates[d3Start + i].fluidDepthMeters);
        finalD3EnthalpySum +=
            static_cast<double>(afterStates[d3Start + i].depthTemperatureProduct) +
            static_cast<double>(afterStates[d3Start + i].depthTemperatureProductLow);
    }
    const double relDepthDrift = std::abs(finalD3DepthSum - initialD3DepthSum) / std::max(initialD3DepthSum, 1.0);
    const double relEnthalpyDrift = std::abs(finalD3EnthalpySum - initialD3EnthalpySum) / std::max(initialD3EnthalpySum, 1.0);

    const bool oppositeUntouched =
        std::abs(westOpposite.fluidDepthMeters - 256.0f) < 1.0e-6f &&
        std::abs(westOpposite.depthRateMetersPerSecond) < 1.0e-6f &&
        std::abs(southOpposite.fluidDepthMeters - 256.0f) < 1.0e-6f &&
        std::abs(southOpposite.depthRateMetersPerSecond) < 1.0e-6f;
    const bool adjacentMoved =
        eastAdjacent.fluidDepthMeters > 255.001f && northAdjacent.fluidDepthMeters > 255.001f;

    if (!oppositeUntouched || !adjacentMoved || relDepthDrift > 1.0e-6 || relEnthalpyDrift > 1.0e-6) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#90 D3 boundary): west=(%.6f m, %.6f m/s) south=(%.6f m, %.6f m/s) adjE=%.6f adjN=%.6f volDrift=%.2e hDrift=%.2e\n",
            westOpposite.fluidDepthMeters, westOpposite.depthRateMetersPerSecond,
            southOpposite.fluidDepthMeters, southOpposite.depthRateMetersPerSecond,
            eastAdjacent.fluidDepthMeters, northAdjacent.fluidDepthMeters,
            relDepthDrift, relEnthalpyDrift
        );
        return false;
    }
    return true;
}

} // namespace

bool verifySurfaceSeamsMaterialIdentityAndBoundary88To90(const render::device::GraphicsDevice& graphicsDevice) {
    return verifySeamRenderingZeroHoles88(graphicsDevice) &&
           verifySilicateMagmaIdentityPreserved89(graphicsDevice) &&
           verifyDomain3PhysicalBoundaryNoWrap90(graphicsDevice);
}

} // namespace derivean::application::test
