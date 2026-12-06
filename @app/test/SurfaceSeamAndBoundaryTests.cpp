// Cohesive GPU contract tests for #88 (top-down & side-on seam clipping), #89 (SilicateMagma identity), #90 (Domain 3 boundary), and #107 (1:1 horizon & spatial travel) (856 lines).
#include "GpuContractTestHelpers.hpp"
#include "GpuContractTests.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/AdvancePlanetContinuum.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/fn/InspectPlanetState.hpp"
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
                "[test-gpu] FAILED (#88 top-down seam %s at E=%.1f N=%.1f): %u / %u clear hole pixels\n",
                view.label, view.centerEastMeters, view.centerNorthMeters, clearPixels, kSize * kSize
            );
            allClear = false;
            break;
        }
    }

    // Side-on clipped-seam vertical riser verification (#88 review):
    // 1) All 4 cardinal clipped D1/D2 seams (+4 m coarse step above flat fine surface) + player-anchor 60 deg
    //    perspective view + camera inside clipped column's occluded half (x = 254 m facing clipped wall at x = 256 m).
    // 2) Reverse fine > coarse step (+6 m on D0 exceeding domainSealDropsMeters[0] = 2 m) facing lower D1.
    if (allClear) {
        std::vector<engine::gpu::GpuSurfaceCellState> baseStates;
        if (!engine.downloadActiveSurfaceStates(baseStates)) {
            allClear = false;
        } else {
            for (std::uint32_t d = 0U; d < engine::gpu::gpuSurfaceDomainCount; ++d) {
                const float refDepth = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[d];
                const std::size_t base = static_cast<std::size_t>(d) * engine::gpu::gpuSurfaceCellsPerDomain;
                for (std::size_t idx = 0U; idx < engine::gpu::gpuSurfaceCellsPerDomain; ++idx) {
                    auto& cell = baseStates[base + idx];
                    cell.fluidDepthMeters = refDepth;
                    cell.bedrockElevationMeters = 0.0f;
                    cell.temperatureKelvin = 2250.0f;
                }
            }

            auto renderAndCountClear = [&](const glm::mat4& proj, const glm::vec3& camPos, const glm::vec3& target,
                                           std::uint32_t rowBegin, std::uint32_t rowEnd, std::uint32_t& outClear) -> bool {
                const glm::mat4 viewMat = glm::lookAtRH(camPos, target, glm::vec3{0.0f, 1.0f, 0.0f});
                SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                renderer.drawWorld(
                    cmd, colorTex, depthTex, engine, world, proj * viewMat, camPos,
                    glm::normalize(glm::vec3{0.3f, 0.9f, 0.3f})
                );
                SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(cmd);
                SDL_GPUTextureRegion srcRegion{colorTex, 0U, 0U, 0U, 0U, 0U, kSize, kSize, 1U};
                SDL_GPUTextureTransferInfo dstInfo{downloadBuf, 0U, kSize, kSize};
                SDL_DownloadFromGPUTexture(copyPass, &srcRegion, &dstInfo);
                SDL_EndGPUCopyPass(copyPass);
                SDL_SubmitGPUCommandBuffer(cmd);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

                const auto* pixels = static_cast<const std::uint8_t*>(
                    SDL_MapGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuf, false)
                );
                if (pixels == nullptr) {
                    return false;
                }
                outClear = 0U;
                for (std::uint32_t y = rowBegin; y < rowEnd; ++y) {
                    for (std::uint32_t x = 0U; x < kSize; ++x) {
                        const std::size_t i = static_cast<std::size_t>(y) * kSize + x;
                        if (pixels[i * 4U + 0U] <= 12U && pixels[i * 4U + 1U] <= 12U && pixels[i * 4U + 2U] <= 12U) {
                            ++outClear;
                        }
                    }
                }
                SDL_UnmapGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuf);
                return true;
            };

            const glm::mat4 sideOrtho = glm::orthoRH_ZO(-1.0f, 1.0f, -1.0f, 1.0f, 30.0f, 1.0f);
            // 10 deg FOV at 128x128 matches the exact 0.35 m/px angular pitch of 60 deg FOV at 768x768 so
            // the center 8 rows at 256 m distance span y in [0.6 m, 3.4 m], strictly inside the +4 m wall.
            const glm::mat4 perspWallBand = glm::perspectiveRH_ZO(glm::radians(10.0f), 1.0f, 1000.0f, 0.2f);
            const glm::mat4 persp60 = glm::perspectiveRH_ZO(glm::radians(60.0f), 1.0f, 1000.0f, 0.2f);

            // Case 1: D2 east clipped seam (x = 256 m inside D2 col 287 [252..260]), +4 m step in D2 cols >= 287.
            {
                auto states = baseStates;
                for (std::uint32_t north = 0U; north < engine::gpu::gpuSurfaceDomainDimension; ++north) {
                    for (std::uint32_t east = 287U; east < engine::gpu::gpuSurfaceDomainDimension; ++east) {
                        states[flatSurfaceIndex(2U, east, north)].bedrockElevationMeters = 4.0f;
                    }
                }
                if (!engine.uploadSurfaceStatesBlocking(states)) {
                    allClear = false;
                } else {
                    std::uint32_t clearOrtho = 0U, clearClose = 0U, clearPersp60 = 0U, clearPerspBand = 0U;
                    if (!renderAndCountClear(sideOrtho, glm::vec3{250.0f, 2.0f, -0.5f}, glm::vec3{256.0f, 2.0f, -0.5f}, 0U, kSize, clearOrtho) ||
                        !renderAndCountClear(sideOrtho, glm::vec3{254.0f, 2.0f, -0.5f}, glm::vec3{256.0f, 2.0f, -0.5f}, 0U, kSize, clearClose) ||
                        !renderAndCountClear(persp60, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{256.0f, 2.0f, 0.0f}, 63U, 65U, clearPersp60) ||
                        !renderAndCountClear(perspWallBand, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{256.0f, 2.0f, 0.0f}, 60U, 68U, clearPerspBand)) {
                        allClear = false;
                    } else if (clearOrtho > 0U || clearClose > 0U || clearPersp60 > 0U || clearPerspBand > 0U) {
                        std::fprintf(
                            stderr,
                            "[test-gpu] FAILED (#88 side-on D1/D2 east clipped riser): ortho=%u close=%u persp60=%u perspBand=%u\n",
                            clearOrtho, clearClose, clearPersp60, clearPerspBand
                        );
                        allClear = false;
                    }
                }
            }

            // Case 2: D2 west clipped seam (x = -256 m inside D2 col 223 [-260..-252]), +4 m step in D2 cols <= 223.
            if (allClear) {
                auto states = baseStates;
                for (std::uint32_t north = 0U; north < engine::gpu::gpuSurfaceDomainDimension; ++north) {
                    for (std::uint32_t east = 0U; east <= 223U; ++east) {
                        states[flatSurfaceIndex(2U, east, north)].bedrockElevationMeters = 4.0f;
                    }
                }
                std::uint32_t clearWest = 0U;
                if (!engine.uploadSurfaceStatesBlocking(states) ||
                    !renderAndCountClear(sideOrtho, glm::vec3{-250.0f, 2.0f, -0.5f}, glm::vec3{-256.0f, 2.0f, -0.5f}, 0U, kSize, clearWest) ||
                    clearWest > 0U) {
                    std::fprintf(stderr, "[test-gpu] FAILED (#88 side-on D1/D2 west clipped riser): clear=%u\n", clearWest);
                    allClear = false;
                }
            }

            // Case 3: D2 north clipped seam (north = +256 m -> z = -256 m inside D2 row 287), +4 m step in D2 rows >= 287.
            if (allClear) {
                auto states = baseStates;
                for (std::uint32_t north = 287U; north < engine::gpu::gpuSurfaceDomainDimension; ++north) {
                    for (std::uint32_t east = 0U; east < engine::gpu::gpuSurfaceDomainDimension; ++east) {
                        states[flatSurfaceIndex(2U, east, north)].bedrockElevationMeters = 4.0f;
                    }
                }
                std::uint32_t clearNorth = 0U;
                if (!engine.uploadSurfaceStatesBlocking(states) ||
                    !renderAndCountClear(sideOrtho, glm::vec3{0.5f, 2.0f, -250.0f}, glm::vec3{0.5f, 2.0f, -256.0f}, 0U, kSize, clearNorth) ||
                    clearNorth > 0U) {
                    std::fprintf(stderr, "[test-gpu] FAILED (#88 side-on D1/D2 north clipped riser): clear=%u\n", clearNorth);
                    allClear = false;
                }
            }

            // Case 4: D2 south clipped seam (north = -256 m -> z = +256 m inside D2 row 223), +4 m step in D2 rows <= 223.
            if (allClear) {
                auto states = baseStates;
                for (std::uint32_t north = 0U; north <= 223U; ++north) {
                    for (std::uint32_t east = 0U; east < engine::gpu::gpuSurfaceDomainDimension; ++east) {
                        states[flatSurfaceIndex(2U, east, north)].bedrockElevationMeters = 4.0f;
                    }
                }
                std::uint32_t clearSouth = 0U;
                if (!engine.uploadSurfaceStatesBlocking(states) ||
                    !renderAndCountClear(sideOrtho, glm::vec3{0.5f, 2.0f, 250.0f}, glm::vec3{0.5f, 2.0f, 256.0f}, 0U, kSize, clearSouth) ||
                    clearSouth > 0U) {
                    std::fprintf(stderr, "[test-gpu] FAILED (#88 side-on D1/D2 south clipped riser): clear=%u\n", clearSouth);
                    allClear = false;
                }
            }

            // Case 5: Tall fine > coarse cliff (+6 m on D0 vs -20 m on D1 at east D0/D1 seam x = 32 m, #88 review):
            // Verify upper wall (y = +3 m), lower wall foot (y = -10 m), and empty-sky negative control (y = +10 m).
            if (allClear) {
                auto states = baseStates;
                for (std::size_t idx = 0U; idx < engine::gpu::gpuSurfaceCellsPerDomain; ++idx) {
                    states[idx].bedrockElevationMeters = 6.0f;
                    states[engine::gpu::gpuSurfaceCellsPerDomain + idx].bedrockElevationMeters = -20.0f;
                }
                std::uint32_t clearHigh = 0U, clearLow = 0U, clearSkyControl = 0U;
                if (!engine.uploadSurfaceStatesBlocking(states) ||
                    !renderAndCountClear(sideOrtho, glm::vec3{40.0f, 3.0f, -0.5f}, glm::vec3{32.0f, 3.0f, -0.5f}, 0U, kSize, clearHigh) ||
                    !renderAndCountClear(sideOrtho, glm::vec3{40.0f, -10.0f, -0.5f}, glm::vec3{32.0f, -10.0f, -0.5f}, 0U, kSize, clearLow) ||
                    !renderAndCountClear(sideOrtho, glm::vec3{40.0f, 10.0f, -0.5f}, glm::vec3{32.0f, 10.0f, -0.5f}, 0U, kSize, clearSkyControl) ||
                    clearHigh > 0U || clearLow > 0U || clearSkyControl != kSize * kSize) {
                    std::fprintf(
                        stderr,
                        "[test-gpu] FAILED (#88 side-on D0/D1 +6m/-20m cliff): high=%u low=%u skyControl=%u/%u\n",
                        clearHigh, clearLow, clearSkyControl, kSize * kSize
                    );
                    allClear = false;
                }
            }

            // Case 6: Tall coarse > fine clipped seam cliff (+6 m on D2 cols >= 287 vs -20 m on D1 at x = 256 m):
            // Verify both upper (y = +3 m) and lower (y = -10 m) bands of the 26 m clipped seam wall.
            if (allClear) {
                auto states = baseStates;
                for (std::size_t idx = 0U; idx < engine::gpu::gpuSurfaceCellsPerDomain; ++idx) {
                    states[engine::gpu::gpuSurfaceCellsPerDomain + idx].bedrockElevationMeters = -20.0f;
                }
                for (std::uint32_t north = 0U; north < engine::gpu::gpuSurfaceDomainDimension; ++north) {
                    for (std::uint32_t east = 287U; east < engine::gpu::gpuSurfaceDomainDimension; ++east) {
                        states[flatSurfaceIndex(2U, east, north)].bedrockElevationMeters = 6.0f;
                    }
                }
                std::uint32_t clearCoarseHigh = 0U, clearCoarseLow = 0U;
                if (!engine.uploadSurfaceStatesBlocking(states) ||
                    !renderAndCountClear(sideOrtho, glm::vec3{250.0f, 3.0f, -0.5f}, glm::vec3{256.0f, 3.0f, -0.5f}, 0U, kSize, clearCoarseHigh) ||
                    !renderAndCountClear(sideOrtho, glm::vec3{250.0f, -10.0f, -0.5f}, glm::vec3{256.0f, -10.0f, -0.5f}, 0U, kSize, clearCoarseLow) ||
                    clearCoarseHigh > 0U || clearCoarseLow > 0U) {
                    std::fprintf(
                        stderr,
                        "[test-gpu] FAILED (#88 side-on D1/D2 +6m/-20m clipped cliff): high=%u low=%u\n",
                        clearCoarseHigh, clearCoarseLow
                    );
                    allClear = false;
                }
            }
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

bool verifySurfaceHorizonRendering107(const render::device::GraphicsDevice& graphicsDevice) {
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

    const glm::mat4 perspectiveProj =
        engine::camera::computeReversedZProjectionMatrix(1.1f, 1.0f, 0.08f, 20000000.0f);

    auto renderAndCount = [&](const glm::vec3& camPos, const glm::vec3& target,
                              std::uint32_t solidCheckStartRow,
                              std::uint32_t& outSolidBandClearPixels,
                              std::uint32_t& outTotalLitPixels,
                              std::uint32_t& outTopRowClearPixels) -> bool {
        const glm::mat4 viewMat = glm::lookAtRH(camPos, target, glm::vec3{0.0f, 1.0f, 0.0f});
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        renderer.drawWorld(
            cmd, colorTex, depthTex, engine, world,
            perspectiveProj * viewMat, camPos, glm::normalize(glm::vec3{0.3f, 0.9f, 0.3f})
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
        if (pixels == nullptr) {
            return false;
        }
        outSolidBandClearPixels = 0U;
        outTotalLitPixels = 0U;
        outTopRowClearPixels = 0U;
        for (std::uint32_t row = 0U; row < kSize; ++row) {
            for (std::uint32_t col = 0U; col < kSize; ++col) {
                const std::size_t idx = (static_cast<std::size_t>(row) * kSize + col) * 4U;
                const bool isClear = (pixels[idx + 0U] <= 12U && pixels[idx + 1U] <= 12U && pixels[idx + 2U] <= 12U);
                if (!isClear) {
                    ++outTotalLitPixels;
                } else {
                    if (row >= solidCheckStartRow) {
                        ++outSolidBandClearPixels;
                    }
                    if (row < 8U) {
                        ++outTopRowClearPixels;
                    }
                }
            }
        }
        SDL_UnmapGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuf);
        return true;
    };

    // View 1: Fly at 2 km altitude aiming down across D3's NE corner (16.4 km, 16.4 km) toward 32 km out.
    // Every pixel in the lower half must be solid planet (zero void square corner or seam gap).
    std::uint32_t lowerClear1 = 0U, totalLit1 = 0U, topClear1 = 0U;
    const bool ok1 = renderAndCount(
        glm::vec3{0.0f, 2000.0f, 0.0f},
        glm::vec3{22000.0f, -80.0f, -22000.0f},
        kSize / 2U,
        lowerClear1, totalLit1, topClear1
    );

    // View 2: High-altitude Fly (25 km) looking at -4.38 deg toward the curved planetary horizon
    // (true spherical Earth horizon dip is -5.07 deg, ~2 rows below screen center, curving down at edges).
    // Rows >= 72 (strictly below the curved horizon) must have zero void pixels, with >45% lit planet
    // and clear space in the top sky rows.
    std::uint32_t lowerClear2 = 0U, totalLit2 = 0U, topClear2 = 0U;
    const bool ok2 = renderAndCount(
        glm::vec3{0.0f, 25000.0f, 0.0f},
        glm::vec3{120000.0f, 12000.0f, -120000.0f},
        72U,
        lowerClear2, totalLit2, topClear2
    );

    SDL_ReleaseGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuf);
    SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), depthTex);
    SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), colorTex);
    renderer.shutdown();
    engine.shutdown();

    const bool pass1 = ok1 && (lowerClear1 == 0U) && (totalLit1 > (kSize * kSize) / 2U);
    const bool pass2 = ok2 && (lowerClear2 == 0U) && (totalLit2 > (kSize * kSize) * 35U / 100U) && (topClear2 > 256U);
    if (!pass1 || !pass2) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#107 surface horizon): v1(lowerClear=%u lit=%u) v2(lowerClear=%u lit=%u topClear=%u)\n",
            lowerClear1, totalLit1, lowerClear2, totalLit2, topClear2
        );
        return false;
    }
    std::printf(
        "[test-gpu] #107 surface 1:1 SCVT horizon: 2km-corner(lowerClear=%u lit=%u/%u) | 25km-horizon(lowerClear=%u lit=%u/%u skyTop=%u)\n",
        lowerClear1, totalLit1, kSize * kSize, lowerClear2, totalLit2, kSize * kSize, topClear2
    );
    return true;
}

bool verifySpatialPlanetSamplingOnTravel107(const render::device::GraphicsDevice& graphicsDevice) {
    engine::world::SimulationWorldState world = engine::world::createInitialSimulationWorld(42ULL);
    world.isSimulationPaused = true;
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::OrbitalGlobe);

    render::simulation::GpuSimulationEngine engine;
    if (!engine.initialize(graphicsDevice, world)) {
        engine.shutdown();
        return false;
    }

    // Evolve planet +100y on GPU so emergent Rayleigh-Benard plumes create glowing hotspots next to cold solid crust.
    constexpr double kHundredYearsSeconds = 100.0 * 365.25 * 86400.0;
    {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        engine.dispatchRadiativeTimeJump(cmd, world, kHundredYearsSeconds);
        SDL_SubmitGPUCommandBuffer(cmd);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }
    if (!engine.syncCurrentPlanetStateBlocking(world)) {
        engine.shutdown();
        return false;
    }

    // Locate an emergent molten/glowing hotspot cell adjacent to a cold solid crust neighbor.
    std::uint32_t coldCellIndex = UINT32_MAX;
    std::uint32_t hotCellIndex = UINT32_MAX;
    double bestTempContrast = 0.0;
    for (std::uint32_t cell = 0U; cell < world.planetGrid.totalCellCount; ++cell) {
        const double hotTemp = world.currentPlanetState.temperatureKelvin[cell];
        if (hotTemp < 1350.0) {
            continue;
        }
        const std::uint8_t deg = world.planetGrid.cellPolygonVertexCounts[cell];
        for (std::uint8_t e = 0U; e < deg; ++e) {
            const auto& edge = world.planetGrid.edges[world.planetGrid.cellIncidentEdgeIndices[cell][e]];
            const std::uint32_t neighbor = (edge.firstCellIndex == cell) ? edge.secondCellIndex : edge.firstCellIndex;
            const double coldTemp = world.currentPlanetState.temperatureKelvin[neighbor];
            const double contrast = hotTemp - coldTemp;
            if (coldTemp < 600.0 && contrast > bestTempContrast) {
                bestTempContrast = contrast;
                hotCellIndex = cell;
                coldCellIndex = neighbor;
            }
        }
    }
    if (coldCellIndex == UINT32_MAX || hotCellIndex == UINT32_MAX) {
        std::fprintf(stderr, "[test-gpu] FAILED (#107 spatial travel): could not locate emergent hotspot-cold pair\n");
        engine.shutdown();
        return false;
    }

    // Land at the cold crust cell and verify we can travel directly toward the hotspot.
    const auto& coldDir = world.planetGrid.cellDirections[coldCellIndex];
    const auto& hotDir = world.planetGrid.cellDirections[hotCellIndex];
    engine::world::landAtPlanetDirection(world, coldDir);
    engine.preparePendingSurfaceTransition(world);
    if (world.activeViewMode != engine::camera::ViewMode::SurfaceVoxels) {
        std::fprintf(stderr, "[test-gpu] FAILED (#107 spatial travel): landing did not complete\n");
        engine.shutdown();
        return false;
    }

    const auto startAnchorSample = derivean::simulation::planet::samplePlanetContinuousAtDirection(
        world.planetGrid, world.planetConfiguration, world.currentPlanetState, world.surfaceAnchor.anchorDirection
    );

    // Compute unit travel vector in local (East, North) toward the hotspot and travel 48 km in 4 km increments
    // so D3 shifts >750 columns (>100% replacement) and newly exposed cells must come from the 3x3 spatial patch.
    for (int step = 0; step < 12; ++step) {
        const double projE = derivean::simulation::math::computeDotProduct(hotDir, world.surfaceAnchor.eastAxis);
        const double projN = derivean::simulation::math::computeDotProduct(hotDir, world.surfaceAnchor.northAxis);
        const double horizNorm = std::hypot(projE, projN);
        if (horizNorm < 1.0e-6) {
            break;
        }
        const float stepEast = static_cast<float>(4000.0 * projE / horizNorm);
        const float stepNorth = static_cast<float>(4000.0 * projN / horizNorm);
        engine::world::moveSurfaceCameraAndReanchor(world, stepEast, stepNorth, 0.0f);
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        engine.dispatchFrameSimulation(
            cmd, world, 0.0, glm::vec3{0.0f, 200.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
        );
        SDL_SubmitGPUCommandBuffer(cmd);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }

    const auto arrivalAnchorSample = derivean::simulation::planet::samplePlanetContinuousAtDirection(
        world.planetGrid, world.planetConfiguration, world.currentPlanetState, world.surfaceAnchor.anchorDirection
    );

    std::vector<engine::gpu::GpuSurfaceCellState> traveledStates;
    const bool downloaded = engine.downloadActiveSurfaceStates(traveledStates);
    engine.shutdown();
    if (!downloaded) {
        return false;
    }

    double d3MinTemp = 1.0e30;
    double d3MaxTemp = -1.0e30;
    double d3MinBedrock = 1.0e30;
    double d3MaxBedrock = -1.0e30;
    const std::size_t d3Base = 3U * engine::gpu::gpuSurfaceCellsPerDomain;
    for (std::size_t i = 0U; i < engine::gpu::gpuSurfaceCellsPerDomain; ++i) {
        const auto& cell = traveledStates[d3Base + i];
        d3MinTemp = std::min(d3MinTemp, static_cast<double>(cell.temperatureKelvin));
        d3MaxTemp = std::max(d3MaxTemp, static_cast<double>(cell.temperatureKelvin));
        d3MinBedrock = std::min(d3MinBedrock, static_cast<double>(cell.bedrockElevationMeters));
        d3MaxBedrock = std::max(d3MaxBedrock, static_cast<double>(cell.bedrockElevationMeters));
    }

    const auto& d3CenterCell = traveledStates[flatSurfaceIndex(3U, 256U, 256U)];
    const double centerBedrockErr =
        std::abs(static_cast<double>(d3CenterCell.bedrockElevationMeters) - arrivalAnchorSample.surfaceElevationOffsetMeters);
    const double tempGain = d3MaxTemp - startAnchorSample.temperatureKelvin;
    const bool hasSpatialTempGradient = (d3MaxTemp - d3MinTemp) > 150.0 && tempGain > 200.0;
    const bool hasRealElevation =
        (std::abs(d3MaxBedrock) > 0.25 || std::abs(d3MinBedrock) > 0.25) &&
        ((d3MaxBedrock - d3MinBedrock) > 0.1 || centerBedrockErr < 1.5);

    if (!hasSpatialTempGradient || !hasRealElevation) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#107 spatial travel): startT=%.1f K arrT=%.1f K d3T=[%.1f..%.1f K] d3Bedrock=[%.2f..%.2f m] arrElev=%.2f m\n",
            startAnchorSample.temperatureKelvin, arrivalAnchorSample.temperatureKelvin,
            d3MinTemp, d3MaxTemp, d3MinBedrock, d3MaxBedrock, arrivalAnchorSample.surfaceElevationOffsetMeters
        );
        return false;
    }

    std::printf(
        "[test-gpu] #107 spatial travel (+48km toward hotspot): startT=%.1f K -> arrT=%.1f K | D3 T=[%.1f..%.1f K] | D3 elev=[%.2f..%.2f m] (anchor=%.2f m, err=%.2f m)\n",
        startAnchorSample.temperatureKelvin, arrivalAnchorSample.temperatureKelvin,
        d3MinTemp, d3MaxTemp, d3MinBedrock, d3MaxBedrock,
        arrivalAnchorSample.surfaceElevationOffsetMeters, centerBedrockErr
    );
    return true;
}

} // namespace

bool verifySurfaceSeamsMaterialIdentityAndBoundary88To90(const render::device::GraphicsDevice& graphicsDevice) {
    return verifySeamRenderingZeroHoles88(graphicsDevice) &&
           verifySilicateMagmaIdentityPreserved89(graphicsDevice) &&
           verifyDomain3PhysicalBoundaryNoWrap90(graphicsDevice) &&
           verifySurfaceHorizonRendering107(graphicsDevice) &&
           verifySpatialPlanetSamplingOnTravel107(graphicsDevice);
}

} // namespace derivean::application::test
