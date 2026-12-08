// Cohesive GPU contract tests for #88 (top-down & side-on seam clipping), #89 (SilicateMagma identity), #90 (Domain 3 boundary), #107 (watertight 1:1 Delaunay horizon, sky fallback, bounded shift history, exact spatial travel & Path B ledger recovery), #108 (Distant Horizons smooth LOD, fast-flight seams, D3/horizon ortho D32_FLOAT continuity & continuous flight to space), and #131 (shallow depth lake-at-rest, Zalesak donor-sum positivity-preserving flux-limited runoff, and elevated-bed elevation-shift invariance) (5740 lines).
#include "GpuContractTestHelpers.hpp"
#include "GpuContractTests.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/fn/BuildGpuInitialBuffers.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "simulation/fn/CommittedSimulationEventLedger.hpp"
#include "simulation/fn/GpuResourceFactory.hpp"
#include "simulation/fn/GpuTransferOperations.hpp"
#include "simulation/fn/PlanetComputeDispatch.hpp"
#include "simulation/fn/SurfaceComputeDispatch.hpp"
#include "simulation/fn/SurfaceRadiativeCoolingDispatch.hpp"
#include "simulation/fn/SurfaceRegionPersistence.hpp"
#include "simulation/fn/SurfaceRegionReplay.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "time/fn/SimulationClockOperations.hpp"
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
#include <initializer_list>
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
            {kSize, kSize},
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
        renderer.resolveHorizonSubmission(cmd, SDL_SubmitGPUCommandBuffer(cmd));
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
                    cell.thermalColumnDepthMeters =
                        static_cast<float>(world.planetConfiguration.referenceFluidDepthMeters);
                    cell.temperatureKelvin = 2250.0f;
                }
            }

            auto renderAndCountClear = [&](const glm::mat4& proj, const glm::vec3& camPos, const glm::vec3& target,
                                           std::uint32_t rowBegin, std::uint32_t rowEnd, std::uint32_t& outClear) -> bool {
                const glm::mat4 viewMat = glm::lookAtRH(camPos, target, glm::vec3{0.0f, 1.0f, 0.0f});
                SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                renderer.drawWorld(
                    cmd, colorTex, depthTex, {kSize, kSize}, engine, world, proj * viewMat, camPos,
                    glm::normalize(glm::vec3{0.3f, 0.9f, 0.3f})
                );
                SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(cmd);
                SDL_GPUTextureRegion srcRegion{colorTex, 0U, 0U, 0U, 0U, 0U, kSize, kSize, 1U};
                SDL_GPUTextureTransferInfo dstInfo{downloadBuf, 0U, kSize, kSize};
                SDL_DownloadFromGPUTexture(copyPass, &srcRegion, &dstInfo);
                SDL_EndGPUCopyPass(copyPass);
                renderer.resolveHorizonSubmission(cmd, SDL_SubmitGPUCommandBuffer(cmd));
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

        // Second GPU world verifying direct 1 x 11d semigroup invariance against 10d + 1d on GPU.
        engine::world::SimulationWorldState single11dWorld = engine::world::createInitialSimulationWorld(42ULL);
        single11dWorld.planetConfiguration = world.planetConfiguration;
        single11dWorld.initialPlanetState = world.initialPlanetState;
        single11dWorld.currentPlanetState = world.initialPlanetState;
        single11dWorld.isSimulationPaused = true;

        render::simulation::GpuSimulationEngine engine;
        if (!engine.initialize(graphicsDevice, world)) {
            return false;
        }

        auto applyJump = [&](double days) {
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

        render::simulation::GpuSimulationEngine singleEngine;
        if (!singleEngine.initialize(graphicsDevice, single11dWorld)) {
            return false;
        }
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            single11dWorld.pendingRadiativeTimeJumpSeconds = 11.0 * 86400.0;
            singleEngine.dispatchFrameSimulation(
                cmd, single11dWorld, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
            );
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        const bool syncedSingle11d = singleEngine.syncCurrentPlanetStateBlocking(single11dWorld);
        singleEngine.shutdown();
        if (!syncedSingle11d) {
            return false;
        }

        const double planetTempAfter11d = world.currentPlanetState.temperatureKelvin[0];
        const double planetSolidAfter11d = world.currentPlanetState.solidFraction[0];
        const double singleTempAfter11d = single11dWorld.currentPlanetState.temperatureKelvin[0];
        const double singleSolidAfter11d = single11dWorld.currentPlanetState.solidFraction[0];
        const auto& surfaceCell11d = surfaceAfter11d[flatSurfaceIndex(0U, 256U, 256U)];

        const bool monotonePlanet =
            planetTempAfter11d <= planetTempAfter10d + 1.0e-4 &&
            planetSolidAfter11d >= planetSolidAfter10d - 1.0e-5;
        const bool monotoneSurface =
            surfaceCell11d.temperatureKelvin <= surfaceCell10d.temperatureKelvin + 1.0e-3f &&
            surfaceCell11d.solidFraction >= surfaceCell10d.solidFraction - 1.0e-4f;
        const bool semigroupConsistentPlanet =
            std::abs(planetTempAfter11d - singleTempAfter11d) < 0.05 &&
            std::abs(planetSolidAfter11d - singleSolidAfter11d) < 1.0e-3;
        const bool surfaceMatchesPlanet =
            std::abs(static_cast<double>(surfaceCell11d.temperatureKelvin) - planetTempAfter11d) < 0.05 &&
            std::abs(static_cast<double>(surfaceCell11d.solidFraction) - planetSolidAfter11d) < 1.0e-3;
        const bool energyConserved =
            std::abs(world.latestPlanetDiagnostics.relativeEnergyBudgetDrift) < 1.0e-6;

        if (!monotonePlanet || !monotoneSurface || !semigroupConsistentPlanet || !surfaceMatchesPlanet || !energyConserved) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#89 %s): planet(10d->11d) T=%.3f->%.3f solid=%.4f->%.4f | surface T=%.3f->%.3f solid=%.4f->%.4f | gpu1x11d T=%.3f solid=%.4f drift=%+.2e\n",
                label,
                planetTempAfter10d, planetTempAfter11d, planetSolidAfter10d, planetSolidAfter11d,
                surfaceCell10d.temperatureKelvin, surfaceCell11d.temperatureKelvin,
                surfaceCell10d.solidFraction, surfaceCell11d.solidFraction,
                singleTempAfter11d, singleSolidAfter11d,
                world.latestPlanetDiagnostics.relativeEnergyBudgetDrift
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

    constexpr std::uint32_t kSize = 1024U;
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
            cmd, colorTex, depthTex, {kSize, kSize}, engine, world,
            perspectiveProj * viewMat, camPos, glm::normalize(glm::vec3{0.3f, 0.9f, 0.3f})
        );
        SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(cmd);
        SDL_GPUTextureRegion srcRegion{colorTex, 0U, 0U, 0U, 0U, 0U, kSize, kSize, 1U};
        SDL_GPUTextureTransferInfo dstInfo{downloadBuf, 0U, kSize, kSize};
        SDL_DownloadFromGPUTexture(copyPass, &srcRegion, &dstInfo);
        SDL_EndGPUCopyPass(copyPass);
        renderer.resolveHorizonSubmission(cmd, SDL_SubmitGPUCommandBuffer(cmd));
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
                    if (row < 32U) {
                        ++outTopRowClearPixels;
                    }
                }
            }
        }
        SDL_UnmapGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuf);
        return true;
    };

    // View 1: Fly at 2 km altitude aiming down across D3's NE corner (16.4 km, 16.4 km) toward 32 km out.
    std::uint32_t lowerClear1 = 0U, totalLit1 = 0U, topClear1 = 0U;
    const bool ok1 = renderAndCount(
        glm::vec3{0.0f, 2000.0f, 0.0f},
        glm::vec3{22000.0f, -80.0f, -22000.0f},
        kSize / 2U,
        lowerClear1, totalLit1, topClear1
    );

    // View 2: Exact #107 review repro — 1024x1024, FOV 1.1 rad, horizontal NW gaze from 5 km altitude.
    // Geometric spherical horizon dip is -2.27 deg (~row 545); rows >= 565 (20 px below horizon) MUST have 0 holes.
    std::uint32_t lowerClear5km = 0U, totalLit5km = 0U, topClear5km = 0U;
    const bool ok5km = renderAndCount(
        glm::vec3{0.0f, 5000.0f, 0.0f},
        glm::vec3{-100000.0f, 5000.0f, -100000.0f},
        565U,
        lowerClear5km, totalLit5km, topClear5km
    );

    // View 3: Exact #107 review repro — 1024x1024, FOV 1.1 rad, horizontal NW gaze from 25 km altitude.
    // Geometric spherical horizon dip is -5.07 deg (~row 586); rows >= 610 MUST have 0 holes.
    std::uint32_t lowerClear25km = 0U, totalLit25km = 0U, topClear25km = 0U;
    const bool ok25km = renderAndCount(
        glm::vec3{0.0f, 25000.0f, 0.0f},
        glm::vec3{-100000.0f, 25000.0f, -100000.0f},
        610U,
        lowerClear25km, totalLit25km, topClear25km
    );

    SDL_ReleaseGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuf);
    SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), depthTex);
    SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), colorTex);
    renderer.shutdown();
    engine.shutdown();

    const bool pass1 = ok1 && (lowerClear1 == 0U) && (totalLit1 > (kSize * kSize) / 2U);
    const bool pass5km = ok5km && (lowerClear5km == 0U) && (totalLit5km > (kSize * kSize) * 35U / 100U) && (topClear5km > 16384U);
    const bool pass25km = ok25km && (lowerClear25km == 0U) && (totalLit25km > (kSize * kSize) * 30U / 100U) && (topClear25km > 16384U);
    if (!pass1 || !pass5km || !pass25km) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#107 surface horizon 1024x1024): 2km(clear=%u lit=%u) 5km-NW(clear=%u lit=%u sky=%u) 25km-NW(clear=%u lit=%u sky=%u)\n",
            lowerClear1, totalLit1, lowerClear5km, totalLit5km, topClear5km, lowerClear25km, totalLit25km, topClear25km
        );
        return false;
    }
    std::printf(
        "[test-gpu] #107 watertight 1:1 Delaunay horizon (1024x1024): 2km-corner(holes=%u) | 5km-NW(holes=%u) | 25km-NW(holes=%u)\n",
        lowerClear1, lowerClear5km, lowerClear25km
    );
    return true;
}

bool verifySpatialPlanetSamplingOnTravel107(const render::device::GraphicsDevice& graphicsDevice) {
    // Part 1 (#107 review finding 2 + cell 39780 probe check): immediately at t=0 on seed 42,
    // verify bedrock == 0 m (never conflated with fluid elevation offset), spatially varying
    // thermalColumnDepthMeters matches exact Delaunay fluidDepthMeters across D3, and Walk/Fly crosshair hits work.
    {
        engine::world::SimulationWorldState initWorld = engine::world::createInitialSimulationWorld(42ULL);
        initWorld.isSimulationPaused = true;
        engine::world::switchActiveViewMode(initWorld, engine::camera::ViewMode::SurfaceVoxels);

        render::simulation::GpuSimulationEngine initEngine;
        if (!initEngine.initialize(graphicsDevice, initWorld)) {
            initEngine.shutdown();
            return false;
        }
        std::vector<engine::gpu::GpuSurfaceCellState> initStates;
        if (!initEngine.downloadActiveSurfaceStates(initStates)) {
            initEngine.shutdown();
            return false;
        }

        auto samplePlanetAtLocalMeters = [&](const engine::world::SimulationWorldState& w, double eastM, double northM) {
            const double R = w.planetConfiguration.planetRadiusMeters;
            const double dist = std::hypot(eastM, northM);
            auto dir = w.surfaceAnchor.anchorDirection;
            if (dist > 1.0e-6) {
                const double theta = dist / R;
                const auto tangent = derivean::simulation::math::scaleVector(
                    derivean::simulation::math::addVectors(
                        derivean::simulation::math::scaleVector(w.surfaceAnchor.eastAxis, eastM),
                        derivean::simulation::math::scaleVector(w.surfaceAnchor.northAxis, northM)
                    ),
                    1.0 / dist
                );
                dir = derivean::simulation::math::normalizeVector(derivean::simulation::math::addVectors(
                    derivean::simulation::math::scaleVector(w.surfaceAnchor.anchorDirection, std::cos(theta)),
                    derivean::simulation::math::scaleVector(tangent, std::sin(theta))
                ));
            }
            return derivean::simulation::planet::samplePlanetContinuousAtDirection(
                w.planetGrid, w.planetConfiguration, w.currentPlanetState, dir
            );
        };

        const double d3Spacing = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[3]);
        const double d3HalfSpan = 256.0 * d3Spacing;
        const auto& cell00 = initStates[flatSurfaceIndex(3U, 0U, 0U)];
        const auto& cell511 = initStates[flatSurfaceIndex(3U, 511U, 511U)];
        const auto planet00 = samplePlanetAtLocalMeters(initWorld, 0.5 * d3Spacing - d3HalfSpan, 0.5 * d3Spacing - d3HalfSpan);
        const auto planet511 = samplePlanetAtLocalMeters(initWorld, 511.5 * d3Spacing - d3HalfSpan, 511.5 * d3Spacing - d3HalfSpan);

        const double bedrockErr00 = std::abs(static_cast<double>(cell00.bedrockElevationMeters) - planet00.bedrockElevationMeters);
        const double bedrockErr511 = std::abs(static_cast<double>(cell511.bedrockElevationMeters) - planet511.bedrockElevationMeters);
        const double depthErr00 = std::abs(static_cast<double>(cell00.thermalColumnDepthMeters) - planet00.fluidDepthMeters);
        const double depthErr511 = std::abs(static_cast<double>(cell511.thermalColumnDepthMeters) - planet511.fluidDepthMeters);
        if (bedrockErr00 > 1.0e-4 || bedrockErr511 > 1.0e-4 || depthErr00 > 0.05 || depthErr511 > 0.05) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#107 bedrock/thermal separation): D3(0,0) bed=%.5f(exp %.5f) H=%.5f(exp %.5f) | D3(511,511) bed=%.5f(exp %.5f) H=%.5f(exp %.5f)\n",
                cell00.bedrockElevationMeters, planet00.bedrockElevationMeters,
                cell00.thermalColumnDepthMeters, planet00.fluidDepthMeters,
                cell511.bedrockElevationMeters, planet511.bedrockElevationMeters,
                cell511.thermalColumnDepthMeters, planet511.fluidDepthMeters
            );
            initEngine.shutdown();
            return false;
        }

        // Verify landing at cell 39780 (lat +28.12, lon +41.81) produces a valid GPU Walk probe hit AND
        // valid analytic 1:1 horizon fallback hit when aiming past D3 from 5 km Fly altitude.
        const auto target39780 = derivean::simulation::sphere::computeDirectionFromGeographicDegrees(28.12, 41.81);
        engine::world::landAtPlanetDirection(initWorld, target39780);
        initEngine.preparePendingSurfaceTransition(initWorld);
        {
            const auto ray = engine::camera::computeCameraRayFromNormalizedScreen(
                initWorld.cameraState, engine::camera::ViewMode::SurfaceVoxels, 16.0f / 10.0f, 0.5f, 0.5f
            );
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            initEngine.dispatchFrameSimulation(cmd, initWorld, 1.0 / 60.0, ray.origin, ray.directionUnit, false);
            SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(cmd);
            initEngine.trackSubmittedFence(fence, false);
            initEngine.pollCompletedReadbacks(initWorld, true);
        }
        const auto walkProbe = initEngine.latestProbeResult();
        initWorld.cameraState.isWalkModeEnabled = false;
        initWorld.cameraState.surfacePositionMeters.y = 5000.0f;
        initWorld.cameraState.surfacePitchRadians = -0.14f;
        engine::gpu::GpuSurfaceProbeResult missProbe{};
        const auto flyReport = engine::world::buildFrameDiagnosticReport(
            initWorld, missProbe, 16.0f / 10.0f, 0.5f, 0.5f, 60.0
        );
        const double flyHorizonMaxCoord = std::max(
            std::abs(flyReport.inspectedVoxelColumn.localEastMeters),
            std::abs(flyReport.inspectedVoxelColumn.localNorthMeters)
        );

        // #107 follow-up P2 regression 1: seed 42 normal start standing over a depression below reference
        // planet radius, switch to Fly, look UP into the sky at +0.5 rad and +0.1 rad.
        // GPU probe misses (hit=0) and analytic horizon fallback MUST report hasValidHit == false (no sky hit!).
        engine::world::SimulationWorldState skyWorld = engine::world::createInitialSimulationWorld(42ULL);
        engine::world::switchActiveViewMode(skyWorld, engine::camera::ViewMode::SurfaceVoxels);
        const auto startSample = derivean::simulation::planet::samplePlanetContinuousAtDirection(
            skyWorld.planetGrid, skyWorld.planetConfiguration, skyWorld.currentPlanetState,
            skyWorld.surfaceAnchor.anchorDirection
        );
        skyWorld.cameraState.isWalkModeEnabled = false;
        skyWorld.cameraState.surfacePositionMeters = glm::vec3{
            0.0f,
            static_cast<float>(startSample.surfaceElevationOffsetMeters) + 1.85f,
            0.0f,
        };
        skyWorld.cameraState.surfaceYawRadians = 0.0f;
        skyWorld.cameraState.surfacePitchRadians = 0.5f;
        const auto skyReport05 = engine::world::buildFrameDiagnosticReport(
            skyWorld, missProbe, 16.0f / 10.0f, 0.5f, 0.5f, 60.0
        );
        skyWorld.cameraState.surfacePitchRadians = 0.1f;
        const auto skyReport01 = engine::world::buildFrameDiagnosticReport(
            skyWorld, missProbe, 16.0f / 10.0f, 0.5f, 0.5f, 60.0
        );
        initEngine.shutdown();

        if (walkProbe.hitFoundFlag < 0.5f ||
            !flyReport.inspectedVoxelColumn.hasValidHit ||
            flyHorizonMaxCoord < 16300.0 ||
            skyReport05.inspectedVoxelColumn.hasValidHit ||
            skyReport01.inspectedVoxelColumn.hasValidHit) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#107 probe / sky fallback): walkHit=%.1f flyHorizonHit=%d (maxCoord=%.1f m) | sky+0.5hit=%d sky+0.1hit=%d\n",
                walkProbe.hitFoundFlag,
                flyReport.inspectedVoxelColumn.hasValidHit ? 1 : 0,
                flyHorizonMaxCoord,
                skyReport05.inspectedVoxelColumn.hasValidHit ? 1 : 0,
                skyReport01.inspectedVoxelColumn.hasValidHit ? 1 : 0
            );
            return false;
        }
        std::printf(
            "[test-gpu] #107 bedrock/thermal & probe: D3(0,0) bed=%.3f H=%.2f(exp %.2f) D3(511,511) H=%.2f(exp %.2f) | cell39780 walkHit=%.1f flyHorizonHit=1 (E=%.1f km N=%.1f km T=%.1f K) | sky(+0.5,+0.1)=0/0\n",
            cell00.bedrockElevationMeters, cell00.thermalColumnDepthMeters, planet00.fluidDepthMeters,
            cell511.thermalColumnDepthMeters, planet511.fluidDepthMeters,
            walkProbe.hitFoundFlag,
            flyReport.inspectedVoxelColumn.localEastMeters * 1.0e-3,
            flyReport.inspectedVoxelColumn.localNorthMeters * 1.0e-3,
            flyReport.inspectedVoxelColumn.temperatureKelvin
        );
    }

    // Part 1b (#107 follow-up P2 regression 2): High-speed 25 km/s Fly at 60 Hz with paused planetary time
    // across 120 and 240 frames (50 km and 100 km) via production moveSurfaceCameraAndReanchor must keep
    // retained shift-history + vertex-snapshot memory strictly O(1) bounded (< 64 KiB, not ~1 GiB/h)
    // AND reconstruct bit-identically after LRU cache eviction!
    {
        engine::world::SimulationWorldState flyWorld = engine::world::createInitialSimulationWorld(42ULL);
        flyWorld.isSimulationPaused = true;
        engine::world::switchActiveViewMode(flyWorld, engine::camera::ViewMode::SurfaceVoxels);
        flyWorld.cameraState.isWalkModeEnabled = false;
        flyWorld.cameraState.surfacePositionMeters.y = 5000.0f;

        render::simulation::GpuSimulationEngine flyEngine;
        if (!flyEngine.initialize(graphicsDevice, flyWorld)) {
            flyEngine.shutdown();
            return false;
        }

        const float stepMetersPerFrame = 25000.0f / 60.0f; // 25 km/s @ 60 Hz = 416.67 m/frame
        std::size_t bytesAfter120 = 0U;
        std::size_t shiftsAfter120 = 0U;
        for (int frameIndex = 0; frameIndex < 240; ++frameIndex) {
            engine::world::moveSurfaceCameraAndReanchor(
                flyWorld, stepMetersPerFrame, 0.0f, 0.0f
            );
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            if (commandBuffer == nullptr) {
                return false;
            }
            flyEngine.dispatchFrameSimulation(
                commandBuffer, flyWorld, 0.0, flyWorld.cameraState.surfacePositionMeters, glm::vec3{0.0f, -1.0f, 0.0f}, false
            );
            SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
            flyEngine.trackSubmittedFence(fence, false, &flyWorld);
            if (fence == nullptr) {
                return false;
            }
            if (frameIndex == 119) {
                bytesAfter120 = flyEngine.retainedShiftHistoryBytes();
                shiftsAfter120 = flyEngine.activeRegionShiftCount();
            }
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        const std::size_t bytesAfter240 = flyEngine.retainedShiftHistoryBytes();
        const std::size_t shiftsAfter240 = flyEngine.activeRegionShiftCount();
        const auto flownEndpointDirection = flyWorld.surfaceAnchor.anchorDirection;
        std::vector<engine::gpu::GpuSurfaceCellState> expectedFlownStates;
        std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> expectedFlownLedger{};
        if (!flyEngine.downloadActiveSurfaceStates(expectedFlownStates) ||
            !flyEngine.downloadSurfaceBoundaryLedger(expectedFlownLedger)) {
            flyEngine.shutdown();
            return false;
        }

        // Evict flown site from the 4-slot RAM LRU cache by visiting 5 distant antipodal sites.
        const derivean::simulation::math::Vector3Double distantSites[5] = {
            derivean::simulation::math::normalizeVector({1.0, 0.0, 0.0}),
            derivean::simulation::math::normalizeVector({-1.0, 0.0, 0.0}),
            derivean::simulation::math::normalizeVector({0.0, 1.0, 0.0}),
            derivean::simulation::math::normalizeVector({0.0, -1.0, 0.0}),
            derivean::simulation::math::normalizeVector({0.0, 0.0, 1.0}),
        };
        for (const auto& siteDir : distantSites) {
            engine::world::switchActiveViewMode(flyWorld, engine::camera::ViewMode::OrbitalGlobe);
            engine::world::landAtPlanetDirection(flyWorld, siteDir);
            flyEngine.preparePendingSurfaceTransition(flyWorld);
        }

        // Return to evicted flown endpoint and drain budgeted replay to completion.
        engine::world::switchActiveViewMode(flyWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(flyWorld, flownEndpointDirection);
        flyEngine.preparePendingSurfaceTransition(flyWorld);
        int replaySafetyFrames = 0;
        while (flyEngine.isSurfaceTransitionInProgress() && replaySafetyFrames < 100) {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            flyEngine.dispatchFrameSimulation(
                cmd, flyWorld, 0.0, flyWorld.cameraState.surfacePositionMeters, glm::vec3{0.0f, -1.0f, 0.0f}, false
            );
            SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(cmd);
            flyEngine.trackSubmittedFence(fence, false);
            replaySafetyFrames += 1;
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

        std::vector<engine::gpu::GpuSurfaceCellState> replayedFlownStates;
        std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> replayedFlownLedger{};
        const bool downloadedReplayed =
            flyEngine.downloadActiveSurfaceStates(replayedFlownStates) &&
            flyEngine.downloadSurfaceBoundaryLedger(replayedFlownLedger);
        const bool stillInProgress = flyEngine.isSurfaceTransitionInProgress();
        flyEngine.shutdown();

        const bool replayExactMatch =
            downloadedReplayed &&
            !stillInProgress &&
            replayedFlownStates.size() == expectedFlownStates.size() &&
            std::memcmp(
                expectedFlownStates.data(),
                replayedFlownStates.data(),
                expectedFlownStates.size() * sizeof(engine::gpu::GpuSurfaceCellState)
            ) == 0;
        const bool ledgerExactMatch =
            downloadedReplayed &&
            std::memcmp(
                expectedFlownLedger.data(),
                replayedFlownLedger.data(),
                expectedFlownLedger.size() * sizeof(render::simulation::SurfaceDomainLedgerEntry)
            ) == 0;
        if (bytesAfter120 >= 65536U || bytesAfter240 >= 65536U || !replayExactMatch || !ledgerExactMatch) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#107 25 km/s Fly shift-history bound/replay): 120f=(%zu B, %zu shifts) 240f=(%zu B, %zu shifts) exactReplay=%d exactLedger=%d (D3 events %.0f vs %.0f)\n",
                bytesAfter120, shiftsAfter120, bytesAfter240, shiftsAfter240,
                replayExactMatch ? 1 : 0, ledgerExactMatch ? 1 : 0,
                replayedFlownLedger[3].accountingEventCount, expectedFlownLedger[3].accountingEventCount
            );
            return false;
        }
        std::printf(
            "[test-gpu] #107 25 km/s Fly history bound & evicted replay: 120f=(%zu B, %zu shifts) | 240f=(%zu B, %zu shifts) | evictedReplayBitExact=1 | ledgerBitExact=1 (D3 events=%.0f)\n",
            bytesAfter120, shiftsAfter120, bytesAfter240, shiftsAfter240, replayedFlownLedger[3].accountingEventCount
        );
    }

    // Part 1c (#107 P2 review repro): Run 1 production Metal live step (1/60 s, completedStepCount == 1)
    // after landing on seed 42, THEN pause and fly straight East at 25 km/s (60 Hz) for 120 and 240 frames.
    // Compaction MUST still trigger across the same-eventIndex suffix (tailEventIndex > creationEventIndex),
    // keeping retained shift-history bytes < 64 KiB at both 120f and 240f with bit-exact evicted replay!
    {
        engine::world::SimulationWorldState flyWorld = engine::world::createInitialSimulationWorld(42ULL);
        flyWorld.isSimulationPaused = false;
        engine::world::switchActiveViewMode(flyWorld, engine::camera::ViewMode::SurfaceVoxels);
        flyWorld.cameraState.isWalkModeEnabled = false;
        flyWorld.cameraState.surfacePositionMeters.y = 5000.0f;

        render::simulation::GpuSimulationEngine flyEngine;
        if (!flyEngine.initialize(graphicsDevice, flyWorld)) {
            flyEngine.shutdown();
            return false;
        }

        // Execute exactly 1 production Metal live step (1/60 s) before pausing.
        stepEngineDesktopOrder(graphicsDevice, flyEngine, flyWorld, 1.0 / 60.0);
        if (flyWorld.completedSimulationSteps != 1ULL) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#107 post-step Fly): expected completedSimulationSteps==1, got %llu\n",
                static_cast<unsigned long long>(flyWorld.completedSimulationSteps)
            );
            flyEngine.shutdown();
            return false;
        }
        flyWorld.isSimulationPaused = true;

        const float stepMetersPerFrame = 25000.0f / 60.0f; // 25 km/s @ 60 Hz = 416.67 m/frame
        std::size_t bytesAfter120 = 0U;
        std::size_t shiftsAfter120 = 0U;
        for (int frameIndex = 0; frameIndex < 240; ++frameIndex) {
            engine::world::moveSurfaceCameraAndReanchor(
                flyWorld, stepMetersPerFrame, 0.0f, 0.0f
            );
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            if (commandBuffer == nullptr) {
                return false;
            }
            flyEngine.dispatchFrameSimulation(
                commandBuffer, flyWorld, 0.0, flyWorld.cameraState.surfacePositionMeters, glm::vec3{0.0f, -1.0f, 0.0f}, false
            );
            SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
            flyEngine.trackSubmittedFence(fence, false, &flyWorld);
            if (fence == nullptr) {
                return false;
            }
            if (frameIndex == 119) {
                bytesAfter120 = flyEngine.retainedShiftHistoryBytes();
                shiftsAfter120 = flyEngine.activeRegionShiftCount();
            }
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        const std::size_t bytesAfter240 = flyEngine.retainedShiftHistoryBytes();
        const std::size_t shiftsAfter240 = flyEngine.activeRegionShiftCount();
        const auto flownEndpointDirection = flyWorld.surfaceAnchor.anchorDirection;
        std::vector<engine::gpu::GpuSurfaceCellState> expectedFlownStates;
        std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> expectedFlownLedger{};
        if (!flyEngine.downloadActiveSurfaceStates(expectedFlownStates) ||
            !flyEngine.downloadSurfaceBoundaryLedger(expectedFlownLedger)) {
            flyEngine.shutdown();
            return false;
        }

        // Evict flown site from the 4-slot RAM LRU cache by visiting 5 distant antipodal sites.
        const derivean::simulation::math::Vector3Double distantSites[5] = {
            derivean::simulation::math::normalizeVector({1.0, 0.0, 0.0}),
            derivean::simulation::math::normalizeVector({-1.0, 0.0, 0.0}),
            derivean::simulation::math::normalizeVector({0.0, 1.0, 0.0}),
            derivean::simulation::math::normalizeVector({0.0, -1.0, 0.0}),
            derivean::simulation::math::normalizeVector({0.0, 0.0, 1.0}),
        };
        for (const auto& siteDir : distantSites) {
            engine::world::switchActiveViewMode(flyWorld, engine::camera::ViewMode::OrbitalGlobe);
            engine::world::landAtPlanetDirection(flyWorld, siteDir);
            flyEngine.preparePendingSurfaceTransition(flyWorld);
        }

        // Return to evicted flown endpoint and drain budgeted replay to completion.
        engine::world::switchActiveViewMode(flyWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(flyWorld, flownEndpointDirection);
        flyEngine.preparePendingSurfaceTransition(flyWorld);
        int replaySafetyFrames = 0;
        while (flyEngine.isSurfaceTransitionInProgress() && replaySafetyFrames < 100) {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            flyEngine.dispatchFrameSimulation(
                cmd, flyWorld, 0.0, flyWorld.cameraState.surfacePositionMeters, glm::vec3{0.0f, -1.0f, 0.0f}, false
            );
            SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(cmd);
            flyEngine.trackSubmittedFence(fence, false);
            replaySafetyFrames += 1;
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

        std::vector<engine::gpu::GpuSurfaceCellState> replayedFlownStates;
        std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> replayedFlownLedger{};
        const bool downloadedReplayed =
            flyEngine.downloadActiveSurfaceStates(replayedFlownStates) &&
            flyEngine.downloadSurfaceBoundaryLedger(replayedFlownLedger);
        const bool stillInProgress = flyEngine.isSurfaceTransitionInProgress();
        flyEngine.shutdown();

        const bool replayExactMatch =
            downloadedReplayed &&
            !stillInProgress &&
            replayedFlownStates.size() == expectedFlownStates.size() &&
            std::memcmp(
                expectedFlownStates.data(),
                replayedFlownStates.data(),
                expectedFlownStates.size() * sizeof(engine::gpu::GpuSurfaceCellState)
            ) == 0;
        const bool ledgerExactMatch =
            downloadedReplayed &&
            std::memcmp(
                expectedFlownLedger.data(),
                replayedFlownLedger.data(),
                expectedFlownLedger.size() * sizeof(render::simulation::SurfaceDomainLedgerEntry)
            ) == 0;
        if (flyWorld.currentPlanetState.completedStepCount != 1ULL ||
            bytesAfter120 >= 65536U ||
            bytesAfter240 >= 65536U ||
            shiftsAfter120 >= 120U ||
            shiftsAfter240 >= 120U ||
            !replayExactMatch ||
            !ledgerExactMatch) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#107 post-step 25 km/s Fly history bound/replay): planetSteps=%llu 120f=(%zu B, %zu shifts) 240f=(%zu B, %zu shifts) exactReplay=%d exactLedger=%d (D3 events %.0f vs %.0f, H %.6e vs %.6e, rad %.3f vs %.3f)\n",
                static_cast<unsigned long long>(flyWorld.currentPlanetState.completedStepCount),
                bytesAfter120, shiftsAfter120, bytesAfter240, shiftsAfter240,
                replayExactMatch ? 1 : 0, ledgerExactMatch ? 1 : 0,
                replayedFlownLedger[3].accountingEventCount, expectedFlownLedger[3].accountingEventCount,
                readSurfaceBoundaryEnthalpyKelvinCubicMeters(replayedFlownLedger[3]),
                readSurfaceBoundaryEnthalpyKelvinCubicMeters(expectedFlownLedger[3]),
                readSurfaceShiftedRadiatedEnthalpyKelvinCubicMeters(replayedFlownLedger[3]),
                readSurfaceShiftedRadiatedEnthalpyKelvinCubicMeters(expectedFlownLedger[3])
            );
            return false;
        }
        std::printf(
            "[test-gpu] #107 post-step (1 step -> pause) 25 km/s Fly history bound & evicted replay: 120f=(%zu B, %zu shifts) | 240f=(%zu B, %zu shifts) | evictedReplayBitExact=1 | ledgerBitExact=1 (D3 events=%.0f, H=%.6e, rad=%.3f)\n",
            bytesAfter120, shiftsAfter120, bytesAfter240, shiftsAfter240,
            replayedFlownLedger[3].accountingEventCount,
            readSurfaceBoundaryEnthalpyKelvinCubicMeters(replayedFlownLedger[3]),
            readSurfaceShiftedRadiatedEnthalpyKelvinCubicMeters(replayedFlownLedger[3])
        );
    }

    // Part 2 (#107 review finding 1 exact repro): +100y GPU Time-Warp on seed 42, disable sub-grid thermal
    // anomaly, keep physics dt=0, land at cold crust cell adjacent to an emergent hotspot, fly 48 km & 100 km
    // in 4 km increments across real Delaunay edges, and verify exact T, enthalpy, phase, bedrock & thermal depth
    // against CPU samplePlanetContinuousAtDirection at the exact same physical coordinates (including remainders).
    engine::world::SimulationWorldState world = engine::world::createInitialSimulationWorld(42ULL);
    world.isSimulationPaused = true;
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::OrbitalGlobe);

    render::simulation::GpuSimulationEngine engine;
    if (!engine.initialize(graphicsDevice, world)) {
        engine.shutdown();
        return false;
    }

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

    // Disable random sub-grid thermal wave anomaly so GPU surface states must match the authoritative
    // continuous Delaunay planetary field cell-for-cell at landing and after arbitrary shifts.
    world.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;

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

    const auto& coldDir = world.planetGrid.cellDirections[coldCellIndex];
    const auto& hotDir = world.planetGrid.cellDirections[hotCellIndex];
    engine::world::landAtPlanetDirection(world, coldDir);
    engine.preparePendingSurfaceTransition(world);
    if (world.activeViewMode != engine::camera::ViewMode::SurfaceVoxels) {
        std::fprintf(stderr, "[test-gpu] FAILED (#107 spatial travel): landing did not complete\n");
        engine.shutdown();
        return false;
    }

    auto evaluateExactSurfaceErrors = [&](double& outMaxD3TempErr, double& outMaxD0TempErr,
                                          std::uint32_t& outPhaseMismatchCount, double& outMaxDepthErr) -> bool {
        std::vector<engine::gpu::GpuSurfaceCellState> states;
        if (!engine.downloadActiveSurfaceStates(states)) {
            return false;
        }
        const glm::vec4 remEast = engine.domainShiftRemainderEastMeters();
        const glm::vec4 remNorth = engine.domainShiftRemainderNorthMeters();
        const double R = world.planetConfiguration.planetRadiusMeters;

        outMaxD3TempErr = 0.0;
        outMaxD0TempErr = 0.0;
        outPhaseMismatchCount = 0U;
        outMaxDepthErr = 0.0;

        auto checkDomain = [&](std::uint32_t domainIndex, std::uint32_t stride, double& maxTempErrOut) {
            const double dx = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[domainIndex]);
            const double halfSpan = 256.0 * dx;
            const double remE = static_cast<double>(remEast[static_cast<int>(domainIndex)]);
            const double remN = static_cast<double>(remNorth[static_cast<int>(domainIndex)]);
            for (std::uint32_t n = 0U; n < 512U; n += stride) {
                const double northM = (static_cast<double>(n) + 0.5) * dx - halfSpan - remN;
                for (std::uint32_t e = 0U; e < 512U; e += stride) {
                    const double eastM = (static_cast<double>(e) + 0.5) * dx - halfSpan - remE;
                    const double dist = std::hypot(eastM, northM);
                    auto dir = world.surfaceAnchor.anchorDirection;
                    if (dist > 1.0e-6) {
                        const double theta = dist / R;
                        const auto tangent = derivean::simulation::math::scaleVector(
                            derivean::simulation::math::addVectors(
                                derivean::simulation::math::scaleVector(world.surfaceAnchor.eastAxis, eastM),
                                derivean::simulation::math::scaleVector(world.surfaceAnchor.northAxis, northM)
                            ),
                            1.0 / dist
                        );
                        dir = derivean::simulation::math::normalizeVector(derivean::simulation::math::addVectors(
                            derivean::simulation::math::scaleVector(world.surfaceAnchor.anchorDirection, std::cos(theta)),
                            derivean::simulation::math::scaleVector(tangent, std::sin(theta))
                        ));
                    }
                    const auto expected = derivean::simulation::planet::samplePlanetContinuousAtDirection(
                        world.planetGrid, world.planetConfiguration, world.currentPlanetState, dir
                    );
                    const auto& cell = states[flatSurfaceIndex(domainIndex, e, n)];
                    const double tempErr = std::abs(static_cast<double>(cell.temperatureKelvin) - expected.temperatureKelvin);
                    const double depthErr = std::abs(static_cast<double>(cell.thermalColumnDepthMeters) - expected.fluidDepthMeters);
                    maxTempErrOut = std::max(maxTempErrOut, tempErr);
                    outMaxDepthErr = std::max(outMaxDepthErr, depthErr);
                    const bool gpuFullySolid = (cell.solidFraction >= 0.999f);
                    const bool expPartiallyMolten = (expected.solidFraction < 0.99);
                    if (domainIndex == 3U && gpuFullySolid && expPartiallyMolten) {
                        ++outPhaseMismatchCount;
                    }
                }
            }
        };

        checkDomain(3U, 4U, outMaxD3TempErr); // 128x128 = 16,384 samples across D3
        checkDomain(0U, 16U, outMaxD0TempErr);
        return true;
    };

    double initD3TempErr = 0.0, initD0TempErr = 0.0, initDepthErr = 0.0;
    std::uint32_t initPhaseMismatch = 0U;
    if (!evaluateExactSurfaceErrors(initD3TempErr, initD0TempErr, initPhaseMismatch, initDepthErr)) {
        engine.shutdown();
        return false;
    }

    auto flySteps = [&](int stepCount) {
        for (int step = 0; step < stepCount; ++step) {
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
    };

    flySteps(12); // +48 km across Delaunay edges
    double travel48D3Err = 0.0, travel48D0Err = 0.0, travel48DepthErr = 0.0;
    std::uint32_t travel48PhaseMismatch = 0U;
    if (!evaluateExactSurfaceErrors(travel48D3Err, travel48D0Err, travel48PhaseMismatch, travel48DepthErr)) {
        engine.shutdown();
        return false;
    }

    flySteps(13); // +100 km total directly into the molten hotspot
    double travel100D3Err = 0.0, travel100D0Err = 0.0, travel100DepthErr = 0.0;
    std::uint32_t travel100PhaseMismatch = 0U;
    if (!evaluateExactSurfaceErrors(travel100D3Err, travel100D0Err, travel100PhaseMismatch, travel100DepthErr)) {
        engine.shutdown();
        return false;
    }
    engine.shutdown();

    const bool passLanding = (initD3TempErr < 0.05) && (initD0TempErr < 0.05) && (initPhaseMismatch == 0U) && (initDepthErr < 0.05);
    const bool pass48km = (travel48D3Err < 0.15) && (travel48D0Err < 1.0) && (travel48PhaseMismatch == 0U) && (travel48DepthErr < 0.1);
    const bool pass100km = (travel100D3Err < 0.15) && (travel100D0Err < 1.0) && (travel100PhaseMismatch == 0U) && (travel100DepthErr < 0.1);
    if (!passLanding || !pass48km || !pass100km) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#107 exact Delaunay travel): init(d3=%.3fK d0=%.3fK phase=%u H=%.3fm) | +48km(d3=%.3fK d0=%.3fK phase=%u H=%.3fm) | +100km(d3=%.3fK d0=%.3fK phase=%u H=%.3fm)\n",
            initD3TempErr, initD0TempErr, initPhaseMismatch, initDepthErr,
            travel48D3Err, travel48D0Err, travel48PhaseMismatch, travel48DepthErr,
            travel100D3Err, travel100D0Err, travel100PhaseMismatch, travel100DepthErr
        );
        return false;
    }

    std::printf(
        "[test-gpu] #107 exact Delaunay travel (cell %u -> %u): init(D3=%.4fK D0=%.4fK) | +48km(D3=%.4fK D0=%.4fK phaseErr=%u) | +100km(D3=%.4fK D0=%.4fK phaseErr=%u)\n",
        coldCellIndex, hotCellIndex,
        initD3TempErr, initD0TempErr,
        travel48D3Err, travel48D0Err, travel48PhaseMismatch,
        travel100D3Err, travel100D0Err, travel100PhaseMismatch
    );
    return true;
}

bool verifyDistantHorizonsSmoothLod108(const render::device::GraphicsDevice& graphicsDevice) {
    // Part 1: Verify zero vertical domain-seam box-cliffs on t=0 molten ocean, t=41.17y solid crust,
    // and after fast high-speed flight (1600 m/step x 30 = 48 km) + Fly->Walk landing.
    auto checkSeamContinuity = [&](const std::vector<engine::gpu::GpuSurfaceCellState>& states,
                                   double planetRefDepth, double maxAllowedMeanBiasMeters, double maxAllowedLocalSlopeStepMeters,
                                   const char* stageLabel) -> bool {
        auto evalRawHeight = [&](std::uint32_t d, std::uint32_t e, std::uint32_t n) {
            const auto& c = states[flatSurfaceIndex(d, e, n)];
            const double planetOffset = (c.thermalColumnDepthMeters >= 0.0f)
                ? (static_cast<double>(c.thermalColumnDepthMeters) - planetRefDepth)
                : 0.0;
            return static_cast<double>(c.bedrockElevationMeters) + planetOffset +
                   (static_cast<double>(c.fluidDepthMeters) - static_cast<double>(engine::gpu::gpuSurfaceDomainReferenceDepthMeters[d]));
        };
        double worstMeanBias = 0.0;
        double worstLocalStep = 0.0;
        for (std::uint32_t fine = 0U; fine < 3U; ++fine) {
            const std::uint32_t coarse = fine + 1U;
            // Average signed (fineRim - coarseAdj) around all 4 edges: a vertical box-cliff produces a huge
            // systematic bias (~1-2 m), while genuine rolling topography cancels to ~0 with bounded local slope.
            double signedSum = 0.0;
            int sampleCount = 0;
            for (std::uint32_t k = 0U; k < 64U; ++k) {
                const std::uint32_t fIdx = k * 8U + 4U;
                const std::uint32_t cIdx = 224U + k;
                // Fine rim cell center lies at 9/16 of the way from coarse outer neighbor (223/288)
                // to coarse inner neighbor (224/287), so linear interpolation compares heights at the
                // exact same physical coordinate (zero false slope error on genuine hillsides!).
                constexpr double kInnerW = 9.0 / 16.0;
                constexpr double kOuterW = 7.0 / 16.0;
                const double cW = kOuterW * evalRawHeight(coarse, 223U, cIdx) + kInnerW * evalRawHeight(coarse, 224U, cIdx);
                const double cE = kOuterW * evalRawHeight(coarse, 288U, cIdx) + kInnerW * evalRawHeight(coarse, 287U, cIdx);
                const double cS = kOuterW * evalRawHeight(coarse, cIdx, 223U) + kInnerW * evalRawHeight(coarse, cIdx, 224U);
                const double cN = kOuterW * evalRawHeight(coarse, cIdx, 288U) + kInnerW * evalRawHeight(coarse, cIdx, 287U);
                const double dW = evalRawHeight(fine, 0U, fIdx) - cW;
                const double dE = evalRawHeight(fine, 511U, fIdx) - cE;
                const double dS = evalRawHeight(fine, fIdx, 0U) - cS;
                const double dN = evalRawHeight(fine, fIdx, 511U) - cN;
                signedSum += (dW + dE + dS + dN);
                sampleCount += 4;
                worstLocalStep = std::max(worstLocalStep, std::max(std::max(std::abs(dW), std::abs(dE)), std::max(std::abs(dS), std::abs(dN))));
            }
            worstMeanBias = std::max(worstMeanBias, std::abs(signedSum / static_cast<double>(sampleCount)));
        }
        if (worstMeanBias > maxAllowedMeanBiasMeters || worstLocalStep > maxAllowedLocalSlopeStepMeters) {
            std::fprintf(stderr, "[test-gpu] FAILED (#108 seam continuity %s): meanBias=%.4f m (lim %.4f) localStep=%.4f m (lim %.4f)\n",
                         stageLabel, worstMeanBias, maxAllowedMeanBiasMeters, worstLocalStep, maxAllowedLocalSlopeStepMeters);
            return false;
        }
        return true;
    };

    {
        engine::world::SimulationWorldState w = engine::world::createInitialSimulationWorld(42ULL);
        w.isSimulationPaused = true;
        render::simulation::GpuSimulationEngine eng;
        if (!eng.initialize(graphicsDevice, w)) {
            eng.shutdown();
            return false;
        }
        std::vector<engine::gpu::GpuSurfaceCellState> moltenInit;
        if (!eng.downloadActiveSurfaceStates(moltenInit) ||
            !checkSeamContinuity(moltenInit, w.planetConfiguration.referenceFluidDepthMeters, 0.08, 0.85, "t0-molten")) {
            eng.shutdown();
            return false;
        }

        // Fast-forward 41.17 years to 100% solid crust, land at cell 10091, fly 48 km fast (1600 m/step).
        engine::world::switchActiveViewMode(w, engine::camera::ViewMode::OrbitalGlobe);
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            eng.dispatchRadiativeTimeJump(cmd, w, 41.17 * 365.25 * 86400.0);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        eng.syncCurrentPlanetStateBlocking(w);
        const auto dir10091 = derivean::simulation::sphere::computeDirectionFromGeographicDegrees(-21.45, 97.12);
        engine::world::landAtPlanetDirection(w, dir10091);
        eng.preparePendingSurfaceTransition(w);

        std::vector<engine::gpu::GpuSurfaceCellState> solidInit;
        if (!eng.downloadActiveSurfaceStates(solidInit) ||
            !checkSeamContinuity(solidInit, w.planetConfiguration.referenceFluidDepthMeters, 0.12, 2.0, "41y-solid-init")) {
            eng.shutdown();
            return false;
        }

        w.cameraState.isWalkModeEnabled = false;
        for (int step = 0; step < 30; ++step) {
            engine::world::moveSurfaceCameraAndReanchor(w, 1600.0f, 960.0f, 0.0f);
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            eng.dispatchFrameSimulation(cmd, w, 0.0, glm::vec3{0.0f, 500.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        std::vector<engine::gpu::GpuSurfaceCellState> afterFastFly;
        if (!eng.downloadActiveSurfaceStates(afterFastFly) ||
            !checkSeamContinuity(afterFastFly, w.planetConfiguration.referenceFluidDepthMeters, 0.12, 2.0, "41y-after-48km-fast-fly")) {
            eng.shutdown();
            return false;
        }
        eng.shutdown();
    }

    // Part 2: Distant Horizons continuous smooth terrain slope lighting & zero-hole mountaintop vista test.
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

    std::vector<engine::gpu::GpuSurfaceCellState> states;
    if (!engine.downloadActiveSurfaceStates(states)) {
        renderer.shutdown();
        engine.shutdown();
        return false;
    }

    // Construct a continuous multi-scale mountain range (peaks up to +260 m, valleys, and a warm caldera)
    // across all 4 domains D0..D3 to verify seamless voxel-to-smooth morphing and slope-normal relief shading.
    const float solidPeridotiteSlot = 19.0f;
    const float planetRefDepth = static_cast<float>(world.planetConfiguration.referenceFluidDepthMeters);
    for (std::uint32_t d = 0U; d < engine::gpu::gpuSurfaceDomainCount; ++d) {
        const double dx = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[d]);
        const float refDepth = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[d];
        const double halfSpan = 256.0 * dx;
        for (std::uint32_t n = 0U; n < 512U; ++n) {
            const double northM = (static_cast<double>(n) + 0.5) * dx - halfSpan;
            for (std::uint32_t e = 0U; e < 512U; ++e) {
                const double eastM = (static_cast<double>(e) + 0.5) * dx - halfSpan;
                // Foreground foothill under camera + large sunlit/shaded twin mountain peaks across D1..D3.
                const double hill0 = 22.0 * std::exp(-((eastM) * (eastM) + (northM + 10.0) * (northM + 10.0)) / (2.0 * 90.0 * 90.0));
                const double peak1 = 220.0 * std::exp(-((eastM - 420.0) * (eastM - 420.0) + (northM - 780.0) * (northM - 780.0)) / (2.0 * 320.0 * 320.0));
                const double peak2 = 340.0 * std::exp(-((eastM + 900.0) * (eastM + 900.0) + (northM - 2400.0) * (northM - 2400.0)) / (2.0 * 750.0 * 750.0));
                const double ridge = 140.0 * std::exp(-((eastM - 2800.0) * (eastM - 2800.0) + (northM - 5200.0) * (northM - 5200.0)) / (2.0 * 1400.0 * 1400.0));
                const double gentleWaves = 4.5 * std::sin(eastM * 0.012) * std::cos(northM * 0.010) +
                                           1.8 * std::sin(eastM * 0.055 + northM * 0.04);
                const double bedrockM = hill0 + peak1 + peak2 + ridge + gentleWaves;

                auto& cell = states[flatSurfaceIndex(d, e, n)];
                cell.fluidDepthMeters = refDepth;
                cell.bedrockElevationMeters = static_cast<float>(bedrockM);
                cell.thermalColumnDepthMeters = planetRefDepth;
                cell.temperatureKelvin = 320.0f;
                cell.solidFraction = 1.0f;
                cell.gpuMaterialIndex = solidPeridotiteSlot;
            }
        }
    }
    if (!engine.uploadSurfaceStatesBlocking(states)) {
        renderer.shutdown();
        engine.shutdown();
        return false;
    }

    constexpr std::uint32_t kW = 640U, kH = 400U;
    SDL_GPUTextureCreateInfo ci{};
    ci.type = SDL_GPU_TEXTURETYPE_2D;
    ci.format = graphicsDevice.swapchainFormat();
    ci.usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET;
    ci.width = kW; ci.height = kH; ci.layer_count_or_depth = 1U; ci.num_levels = 1U; ci.sample_count = SDL_GPU_SAMPLECOUNT_1;
    SDL_GPUTextureCreateInfo di = ci;
    di.format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
    di.usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET;
    SDL_GPUTexture* colorTex = SDL_CreateGPUTexture(graphicsDevice.deviceHandle(), &ci);
    SDL_GPUTexture* depthTex = SDL_CreateGPUTexture(graphicsDevice.deviceHandle(), &di);
    SDL_GPUTransferBufferCreateInfo ti{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, kW * kH * 4U, 0U};
    SDL_GPUTransferBuffer* downloadBuf = SDL_CreateGPUTransferBuffer(graphicsDevice.deviceHandle(), &ti);
    if (colorTex == nullptr || depthTex == nullptr || downloadBuf == nullptr) {
        if (downloadBuf != nullptr) SDL_ReleaseGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuf);
        if (depthTex != nullptr) SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), depthTex);
        if (colorTex != nullptr) SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), colorTex);
        renderer.shutdown();
        engine.shutdown();
        return false;
    }

    const glm::mat4 proj = engine::camera::computeReversedZProjectionMatrix(0.95f, float(kW) / float(kH), 0.08f, 20000000.0f);
    const glm::vec3 camPos{0.0f, 55.0f, 0.0f};
    const glm::vec3 target{200.0f, 20.0f, -1200.0f};
    const glm::mat4 view = glm::lookAtRH(camPos, target, glm::vec3{0.0f, 1.0f, 0.0f});
    // Low eastern morning sun highlights sunlit east slopes vs shaded west slopes across D1..D3.
    const glm::vec3 sunDir = glm::normalize(glm::vec3{0.82f, 0.42f, 0.20f});

    SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    renderer.drawWorld(cmd, colorTex, depthTex, {kW, kH}, engine, world, proj * view, camPos, sunDir);
    SDL_GPUCopyPass* cp = SDL_BeginGPUCopyPass(cmd);
    SDL_GPUTextureRegion sr{colorTex, 0U, 0U, 0U, 0U, 0U, kW, kH, 1U};
    SDL_GPUTextureTransferInfo dstInfo{downloadBuf, 0U, kW, kH};
    SDL_DownloadFromGPUTexture(cp, &sr, &dstInfo);
    SDL_EndGPUCopyPass(cp);
    renderer.resolveHorizonSubmission(cmd, SDL_SubmitGPUCommandBuffer(cmd));
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

    std::uint32_t lowerClearPixels = 0U;
    double minLitLuma = 255.0;
    double maxLitLuma = 0.0;
    const auto* px = static_cast<const std::uint8_t*>(SDL_MapGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuf, false));
    if (px != nullptr) {
        const bool isBgra = (graphicsDevice.swapchainFormat() == SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM ||
                             graphicsDevice.swapchainFormat() == SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM_SRGB);
        for (std::uint32_t row = 0U; row < kH; ++row) {
            for (std::uint32_t col = 0U; col < kW; ++col) {
                const std::size_t idx = (static_cast<std::size_t>(row) * kW + col) * 4U;
                const std::uint8_t r = isBgra ? px[idx + 2U] : px[idx + 0U];
                const std::uint8_t g = px[idx + 1U];
                const std::uint8_t b = isBgra ? px[idx + 0U] : px[idx + 2U];
                if (r <= 12U && g <= 12U && b <= 12U) {
                    if (row >= kH / 2U) {
                        ++lowerClearPixels;
                    }
                } else {
                    const double luma = 0.2126 * r + 0.7152 * g + 0.0722 * b;
                    minLitLuma = std::min(minLitLuma, luma);
                    maxLitLuma = std::max(maxLitLuma, luma);
                }
            }
        }
        SDL_UnmapGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuf);
    }

    // Part 3: Verify flying seamlessly up into space (12,000 km altitude) renders the entire 360-deg Earth globe
    // surrounded by space with zero holes inside the planetary disk (#108).
    {
        const glm::mat4 spaceProj =
            engine::camera::computeReversedZProjectionMatrix(0.95f, float(kW) / float(kH), 6000.0f, 60000000.0f);
        const glm::vec3 spaceEye{0.0f, 12000000.0f, 0.0f};
        const glm::vec3 earthCenter{0.0f, -6371000.0f, 0.0f};
        const glm::mat4 spaceView = glm::lookAtRH(spaceEye, earthCenter, glm::vec3{0.0f, 0.0f, -1.0f});
        SDL_GPUCommandBuffer* spaceCmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        renderer.drawWorld(spaceCmd, colorTex, depthTex, {kW, kH}, engine, world, spaceProj * spaceView, spaceEye,
                           glm::normalize(glm::vec3{0.6f, 0.7f, 0.35f}));
        SDL_GPUCopyPass* scp = SDL_BeginGPUCopyPass(spaceCmd);
        SDL_GPUTextureRegion ssr{colorTex, 0U, 0U, 0U, 0U, 0U, kW, kH, 1U};
        SDL_GPUTextureTransferInfo sdst{downloadBuf, 0U, kW, kH};
        SDL_DownloadFromGPUTexture(scp, &ssr, &sdst);
        SDL_EndGPUCopyPass(scp);
        renderer.resolveHorizonSubmission(spaceCmd, SDL_SubmitGPUCommandBuffer(spaceCmd));
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

        std::uint32_t centerDiskHoles = 0U;
        std::uint32_t borderSpacePixels = 0U;
        const auto* spx = static_cast<const std::uint8_t*>(SDL_MapGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuf, false));
        if (spx != nullptr) {
            for (std::uint32_t row = 0U; row < kH; ++row) {
                for (std::uint32_t col = 0U; col < kW; ++col) {
                    const std::size_t idx = (static_cast<std::size_t>(row) * kW + col) * 4U;
                    const bool isClear = (spx[idx + 0U] <= 12U && spx[idx + 1U] <= 12U && spx[idx + 2U] <= 12U);
                    const float dr = float(row) - 0.5f * float(kH);
                    const float dc = float(col) - 0.5f * float(kW);
                    if (dr * dr + dc * dc < 110.0f * 110.0f && isClear) {
                        ++centerDiskHoles;
                    }
                    if ((row < 8U || row >= kH - 8U || col < 8U || col >= kW - 8U) && isClear) {
                        ++borderSpacePixels;
                    }
                }
            }
            SDL_UnmapGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuf);
        }
        if (centerDiskHoles > 0U || borderSpacePixels < 8000U) {
            std::fprintf(stderr, "[test-gpu] FAILED (#108 continuous flight to space): centerDiskHoles=%u borderSpace=%u\n",
                         centerDiskHoles, borderSpacePixels);
            SDL_ReleaseGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuf);
            SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), depthTex);
            SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), colorTex);
            renderer.shutdown();
            engine.shutdown();
            return false;
        }
    }

    SDL_ReleaseGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuf);
    SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), depthTex);
    SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), colorTex);
    renderer.shutdown();
    engine.shutdown();

    const bool hasReliefContrast = (maxLitLuma > minLitLuma * 1.35) && (maxLitLuma - minLitLuma > 25.0);
    if (lowerClearPixels > 0U || !hasReliefContrast) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#108 Distant Horizons smooth LOD): lowerClear=%u luma=[%.1f..%.1f]\n",
            lowerClearPixels, minLitLuma, maxLitLuma
        );
        return false;
    }
    std::printf(
        "[test-gpu] #108 Distant Horizons smooth LOD & fast-flight seams: lowerClear=%u | slopeLuma=[%.1f..%.1f] (ratio=%.2fx) | 48km fast-fly seams=PASS\n",
        lowerClearPixels, minLitLuma, maxLitLuma, maxLitLuma / std::max(minLitLuma, 1.0)
    );
    return true;
}

bool verifyCrustReliefPathIndependenceVolumeAndHighProbe108(const render::device::GraphicsDevice& graphicsDevice) {
    auto computeNonOverlappingWaveVolumeError =
        [](const std::vector<engine::gpu::GpuSurfaceCellState>& states, double& outD0MeanDepth) -> double {
            double d0DepthSum = 0.0;
            double totalVolumeDelta = 0.0;
            for (std::uint32_t d = 0U; d < engine::gpu::gpuSurfaceDomainCount; ++d) {
                const double dx = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[d]);
                const double cellArea = dx * dx;
                const double refDepth = static_cast<double>(engine::gpu::gpuSurfaceDomainReferenceDepthMeters[d]);
                for (std::uint32_t n = 0U; n < 512U; ++n) {
                    for (std::uint32_t e = 0U; e < 512U; ++e) {
                        const double h = static_cast<double>(states[flatSurfaceIndex(d, e, n)].fluidDepthMeters);
                        if (d == 0U) {
                            d0DepthSum += h;
                        }
                        if (d > 0U && e >= 224U && e < 288U && n >= 224U && n < 288U) {
                            continue; // Covered by finer domain d - 1.
                        }
                        totalVolumeDelta += (h - refDepth) * cellArea;
                    }
                }
            }
            outD0MeanDepth = d0DepthSum / static_cast<double>(engine::gpu::gpuSurfaceCellsPerDomain);
            return totalVolumeDelta;
        };

    // 1. Finding 2 (molten t=0): exact zero-volume odd-symmetric local waves on D0..D3 (GPU-initialized, #112).
    {
        engine::world::SimulationWorldState moltenWorld = engine::world::createInitialSimulationWorld(42ULL);
        render::simulation::GpuSimulationEngine moltenEngine;
        if (!moltenEngine.initialize(graphicsDevice, moltenWorld)) {
            std::fprintf(stderr, "[test-gpu] FAILED (#108 Finding 2 molten): GpuSimulationEngine::initialize failed\n");
            return false;
        }
        std::vector<engine::gpu::GpuSurfaceCellState> moltenStates;
        const bool downloaded = moltenEngine.downloadActiveSurfaceStates(moltenStates);
        moltenEngine.shutdown();
        if (!downloaded) {
            std::fprintf(stderr, "[test-gpu] FAILED (#108 Finding 2 molten): downloadActiveSurfaceStates failed\n");
            return false;
        }
        double d0MeanMolten = 0.0;
        const double volErrMolten = computeNonOverlappingWaveVolumeError(moltenStates, d0MeanMolten);
        double perDomainNonOverlapVolumeError[engine::gpu::gpuSurfaceDomainCount] = {0.0, 0.0, 0.0, 0.0};
        double maximumAntipodalPairResidualMeters = 0.0;
        for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
            const double spacingMeters = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[domainIndex]);
            const double cellAreaSquareMeters = spacingMeters * spacingMeters;
            const double referenceDepthMeters =
                static_cast<double>(engine::gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex]);
            for (std::uint32_t northIndex = 0U; northIndex < 512U; ++northIndex) {
                for (std::uint32_t eastIndex = 0U; eastIndex < 512U; ++eastIndex) {
                    if (domainIndex > 0U && eastIndex >= 224U && eastIndex < 288U && northIndex >= 224U && northIndex < 288U) {
                        continue;
                    }
                    const double depthMeters =
                        static_cast<double>(moltenStates[flatSurfaceIndex(domainIndex, eastIndex, northIndex)].fluidDepthMeters);
                    perDomainNonOverlapVolumeError[domainIndex] += (depthMeters - referenceDepthMeters) * cellAreaSquareMeters;
                    if (northIndex < 256U) {
                        const double mirrorDepthMeters = static_cast<double>(
                            moltenStates[flatSurfaceIndex(domainIndex, 511U - eastIndex, 511U - northIndex)].fluidDepthMeters
                        );
                        const double antipodalResidualMeters =
                            (depthMeters - referenceDepthMeters) + (mirrorDepthMeters - referenceDepthMeters);
                        maximumAntipodalPairResidualMeters =
                            std::max(maximumAntipodalPairResidualMeters, std::abs(antipodalResidualMeters));
                    }
                }
            }
        }
        std::printf(
            "[test-gpu] #108/#129 initial molten wave volume: D0Mean=%.6f m nonOverlapVolErr=%+.6f m^3 (D0=%+.6f D1=%+.6f D2=%+.6f D3=%+.6f) maxAntipodalPair=%.3e m\n",
            d0MeanMolten,
            volErrMolten,
            perDomainNonOverlapVolumeError[0],
            perDomainNonOverlapVolumeError[1],
            perDomainNonOverlapVolumeError[2],
            perDomainNonOverlapVolumeError[3],
            maximumAntipodalPairResidualMeters
        );
        const bool perDomainBalanced =
            std::abs(perDomainNonOverlapVolumeError[0]) <= 0.5 &&
            std::abs(perDomainNonOverlapVolumeError[1]) <= 0.5 &&
            std::abs(perDomainNonOverlapVolumeError[2]) <= 0.5 &&
            std::abs(perDomainNonOverlapVolumeError[3]) <= 0.5;
        if (std::abs(d0MeanMolten - 4.0) > 1.0e-4 || std::abs(volErrMolten) > 5.0 ||
            !perDomainBalanced || maximumAntipodalPairResidualMeters > 1.0e-6) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#108/#129 molten volume): D0Mean=%.6f m (exp 4.0) nonOverlapVolErr=%+.6f m^3 (D0=%+.6f D1=%+.6f D2=%+.6f D3=%+.6f) maxPair=%.3e m\n",
                d0MeanMolten,
                volErrMolten,
                perDomainNonOverlapVolumeError[0],
                perDomainNonOverlapVolumeError[1],
                perDomainNonOverlapVolumeError[2],
                perDomainNonOverlapVolumeError[3],
                maximumAntipodalPairResidualMeters
            );
            return false;
        }
    }

    // 2. Findings 1, 2 (frozen), & 3: seed 42, +41.17 y, land at (-21.45, +97.12), fly 188 x (256 E, 192 N) = 60.16 km,
    //    verify path-independent crust relief matching fresh landing at the exact same final anchor,
    //    zero frozen wave volume drift, and downward GPU probe hits at 10 km, 17 km, 22 km, and 35 km.
    engine::world::SimulationWorldState world = engine::world::createInitialSimulationWorld(42ULL);
    world.isSimulationPaused = true;
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::OrbitalGlobe);

    render::simulation::GpuSimulationEngine engine;
    if (!engine.initialize(graphicsDevice, world)) {
        engine.shutdown();
        return false;
    }

    constexpr double kFortyOneYearsSeconds = 41.17 * 365.25 * 86400.0;
    {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        engine.dispatchRadiativeTimeJump(cmd, world, kFortyOneYearsSeconds);
        SDL_SubmitGPUCommandBuffer(cmd);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }
    if (!engine.syncCurrentPlanetStateBlocking(world)) {
        engine.shutdown();
        return false;
    }

    const auto startDir = derivean::simulation::sphere::computeDirectionFromGeographicDegrees(-21.45, 97.12);
    engine::world::landAtPlanetDirection(world, startDir);
    engine.preparePendingSurfaceTransition(world);

    std::vector<engine::gpu::GpuSurfaceCellState> initialFrozenStates;
    if (!engine.downloadActiveSurfaceStates(initialFrozenStates)) {
        engine.shutdown();
        return false;
    }
    double d0MeanFrozen = 0.0;
    const double volErrFrozen = computeNonOverlappingWaveVolumeError(initialFrozenStates, d0MeanFrozen);
    if (std::abs(d0MeanFrozen - 4.0) > 1.0e-5 || std::abs(volErrFrozen) > 1.0) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#108 Finding 2 frozen volume): D0Mean=%.6f m (exp 4.0) nonOverlapVolErr=%+.3f m^3\n",
            d0MeanFrozen, volErrFrozen
        );
        engine.shutdown();
        return false;
    }

    // Perform 188 shifts of (256 m E, 192 m N) = 320 m per frame (60.16 km total, paused time).
    for (int step = 0; step < 188; ++step) {
        engine::world::moveSurfaceCameraAndReanchor(world, 256.0f, 192.0f, 0.0f);
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        engine.dispatchFrameSimulation(
            cmd, world, 0.0, glm::vec3{0.0f, 200.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
        );
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(cmd);
        engine.trackSubmittedFence(fence, false);
        engine.pollCompletedReadbacks(world, true);
    }

    std::vector<engine::gpu::GpuSurfaceCellState> flewStates;
    if (!engine.downloadActiveSurfaceStates(flewStates)) {
        engine.shutdown();
        return false;
    }

    // Build direct fresh GPU landing at the exact same final anchor & planet snapshot (#112).
    std::vector<engine::gpu::GpuSurfaceCellState> directStates;
    {
        engine::world::SimulationWorldState directWorld{};
        directWorld.planetConfiguration = world.planetConfiguration;
        directWorld.planetGrid = world.planetGrid;
        directWorld.initialPlanetState = world.currentPlanetState;
        directWorld.currentPlanetState = world.currentPlanetState;
        directWorld.surfaceAnchor = world.surfaceAnchor;
        directWorld.elapsedSimulationSeconds = world.elapsedSimulationSeconds;
        render::simulation::GpuSimulationEngine directEngine;
        if (!directEngine.initialize(graphicsDevice, directWorld) ||
            !directEngine.downloadActiveSurfaceStates(directStates)) {
            directEngine.shutdown();
            engine.shutdown();
            return false;
        }
        directEngine.shutdown();
    }

    const glm::vec4 remEast = engine.domainShiftRemainderEastMeters();
    const glm::vec4 remNorth = engine.domainShiftRemainderNorthMeters();
    const double planetRefDepth = world.planetConfiguration.referenceFluidDepthMeters;

    auto cellTotalHeight = [&](const engine::gpu::GpuSurfaceCellState& c, std::uint32_t d) {
        const double planetOffset =
            (c.thermalColumnDepthMeters >= 0.0f && planetRefDepth > 0.0)
                ? (static_cast<double>(c.thermalColumnDepthMeters) - planetRefDepth)
                : 0.0;
        return static_cast<double>(c.bedrockElevationMeters) + planetOffset +
               (static_cast<double>(c.fluidDepthMeters) -
                static_cast<double>(engine::gpu::gpuSurfaceDomainReferenceDepthMeters[d]));
    };

    double maxDiffPerDomain[4] = {0.0, 0.0, 0.0, 0.0};
    double d0MinBed = 1.0e9, d0MaxBed = -1.0e9;
    double d2MinBed = 1.0e9, d2MaxBed = -1.0e9;
    for (std::uint32_t d = 0U; d < 4U; ++d) {
        const double dx = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[d]);
        const double halfSpan = 256.0 * dx;
        const double rE = static_cast<double>(remEast[static_cast<int>(d)]);
        const double rN = static_cast<double>(remNorth[static_cast<int>(d)]);
        const std::uint32_t stride = (d == 0U) ? 8U : 4U;
        for (std::uint32_t n = 4U; n < 508U; n += stride) {
            const double physNorth = (static_cast<double>(n) + 0.5) * dx - halfSpan - rN;
            const double directNorthF = (physNorth + halfSpan) / dx - 0.5;
            const int dn0 = std::clamp(static_cast<int>(std::floor(directNorthF)), 0, 510);
            const double wn = std::clamp(directNorthF - static_cast<double>(dn0), 0.0, 1.0);
            for (std::uint32_t e = 4U; e < 508U; e += stride) {
                const double physEast = (static_cast<double>(e) + 0.5) * dx - halfSpan - rE;
                const double directEastF = (physEast + halfSpan) / dx - 0.5;
                const int de0 = std::clamp(static_cast<int>(std::floor(directEastF)), 0, 510);
                const double we = std::clamp(directEastF - static_cast<double>(de0), 0.0, 1.0);

                const auto& flewCell = flewStates[flatSurfaceIndex(d, e, n)];
                if (d == 0U) {
                    d0MinBed = std::min(d0MinBed, static_cast<double>(flewCell.bedrockElevationMeters));
                    d0MaxBed = std::max(d0MaxBed, static_cast<double>(flewCell.bedrockElevationMeters));
                } else if (d == 2U) {
                    d2MinBed = std::min(d2MinBed, static_cast<double>(flewCell.bedrockElevationMeters));
                    d2MaxBed = std::max(d2MaxBed, static_cast<double>(flewCell.bedrockElevationMeters));
                }

                const double hFlew = cellTotalHeight(flewCell, d);
                const double hSW = cellTotalHeight(directStates[flatSurfaceIndex(d, static_cast<std::uint32_t>(de0), static_cast<std::uint32_t>(dn0))], d);
                const double hSE = cellTotalHeight(directStates[flatSurfaceIndex(d, static_cast<std::uint32_t>(de0 + 1), static_cast<std::uint32_t>(dn0))], d);
                const double hNW = cellTotalHeight(directStates[flatSurfaceIndex(d, static_cast<std::uint32_t>(de0), static_cast<std::uint32_t>(dn0 + 1))], d);
                const double hNE = cellTotalHeight(directStates[flatSurfaceIndex(d, static_cast<std::uint32_t>(de0 + 1), static_cast<std::uint32_t>(dn0 + 1))], d);
                const double hDirect =
                    (1.0 - we) * (1.0 - wn) * hSW + we * (1.0 - wn) * hSE +
                    (1.0 - we) * wn * hNW + we * wn * hNE;
                maxDiffPerDomain[d] = std::max(maxDiffPerDomain[d], std::abs(hFlew - hDirect));
            }
        }
    }

    // 3. Finding 3: verify downward GPU raymarch probe hits actual D0 center height from 10 km, 17 km, 22 km, and 35 km.
    const double actualCenterH = cellTotalHeight(flewStates[flatSurfaceIndex(0U, 256U, 256U)], 0U);
    constexpr float kProbeAltitudes[4] = {10000.0f, 17000.0f, 22000.0f, 35000.0f};
    double maxHighProbeErr = 0.0;
    for (float alt : kProbeAltitudes) {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        engine.dispatchFrameSimulation(
            cmd, world, 0.0, glm::vec3{0.0f, alt, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
        );
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(cmd);
        engine.trackSubmittedFence(fence, false);
        engine.pollCompletedReadbacks(world, true);
        const auto probe = engine.latestProbeResult();
        const double err = std::abs(static_cast<double>(probe.hitSurfaceHeightMeters) - actualCenterH);
        maxHighProbeErr = std::max(maxHighProbeErr, err);
        if (probe.hitFoundFlag < 0.5f || err > 0.5) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#108 Finding 3 high-altitude probe at %.0f m): hit=%.1f probeH=%.3f actualH=%.3f err=%.3f\n",
                alt, probe.hitFoundFlag, probe.hitSurfaceHeightMeters, actualCenterH, err
            );
            engine.shutdown();
            return false;
        }
    }

    // 4. Follow-up review P2 exact repro: top-down Metal D32_FLOAT ortho render straddling D3's outer east edge
    //    (512 m E x 32,000 m N on 128 x 512 texture from (16320, 6000, 0)) verifying zero holes & < 2.5 m height step
    //    across the D3/Horizon handoff (was 35.21 m before N=48 near collar + live Delaunay D3 outer morph).
    double maxD3HorizonStepMeters = 0.0;
    std::uint32_t d3HorizonHolePixels = 0U;
    {
        render::world::WorldRenderer renderer;
        if (!renderer.initialize(graphicsDevice)) {
            engine.shutdown();
            return false;
        }
        constexpr std::uint32_t kOrthoW = 128U;
        constexpr std::uint32_t kOrthoH = 512U;
        SDL_GPUTextureCreateInfo colorInfo{};
        colorInfo.type = SDL_GPU_TEXTURETYPE_2D;
        colorInfo.format = graphicsDevice.swapchainFormat();
        colorInfo.usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET;
        colorInfo.width = kOrthoW;
        colorInfo.height = kOrthoH;
        colorInfo.layer_count_or_depth = 1U;
        colorInfo.num_levels = 1U;
        colorInfo.sample_count = SDL_GPU_SAMPLECOUNT_1;

        SDL_GPUTextureCreateInfo depthInfo{};
        depthInfo.type = SDL_GPU_TEXTURETYPE_2D;
        depthInfo.format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
        depthInfo.usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET;
        depthInfo.width = kOrthoW;
        depthInfo.height = kOrthoH;
        depthInfo.layer_count_or_depth = 1U;
        depthInfo.num_levels = 1U;
        depthInfo.sample_count = SDL_GPU_SAMPLECOUNT_1;

        SDL_GPUTexture* orthoColor = SDL_CreateGPUTexture(graphicsDevice.deviceHandle(), &colorInfo);
        SDL_GPUTexture* orthoDepth = SDL_CreateGPUTexture(graphicsDevice.deviceHandle(), &depthInfo);
        const std::uint32_t depthBytes = kOrthoW * kOrthoH * sizeof(float);
        SDL_GPUTransferBufferCreateInfo dlInfo{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, depthBytes, 0U};
        SDL_GPUTransferBuffer* depthTransfer = SDL_CreateGPUTransferBuffer(graphicsDevice.deviceHandle(), &dlInfo);
        if (orthoColor == nullptr || orthoDepth == nullptr || depthTransfer == nullptr) {
            if (depthTransfer != nullptr) SDL_ReleaseGPUTransferBuffer(graphicsDevice.deviceHandle(), depthTransfer);
            if (orthoDepth != nullptr) SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), orthoDepth);
            if (orthoColor != nullptr) SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), orthoColor);
            renderer.shutdown();
            engine.shutdown();
            return false;
        }

        const glm::vec3 camPos{16320.0f, 6000.0f, 0.0f};
        const glm::mat4 view = glm::lookAt(camPos, glm::vec3{16320.0f, 0.0f, 0.0f}, glm::vec3{0.0f, 0.0f, -1.0f});
        // Reversed-Z ortho [z_ndc = 1 at near=0 m, z_ndc = 0 at far=12000 m]: worldY = camPos.y - (1 - z_ndc) * 12000.
        constexpr float kOrthoNear = 0.0f;
        constexpr float kOrthoFar = 12000.0f;
        glm::mat4 proj(0.0f);
        proj[0][0] = 2.0f / 512.0f;
        proj[1][1] = 2.0f / 32000.0f;
        proj[2][2] = 1.0f / (kOrthoFar - kOrthoNear);
        proj[3][2] = kOrthoFar / (kOrthoFar - kOrthoNear);
        proj[3][3] = 1.0f;
        const glm::mat4 vp = proj * view;

        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        renderer.drawWorld(
            cmd, orthoColor, orthoDepth, {kOrthoW, kOrthoH}, engine, world, vp, camPos, glm::normalize(glm::vec3{0.4f, 0.85f, 0.3f})
        );
        SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(cmd);
        SDL_GPUTextureRegion srcRegion{};
        srcRegion.texture = orthoDepth;
        srcRegion.w = kOrthoW;
        srcRegion.h = kOrthoH;
        srcRegion.d = 1U;
        SDL_GPUTextureTransferInfo dstInfo{};
        dstInfo.transfer_buffer = depthTransfer;
        dstInfo.pixels_per_row = kOrthoW;
        dstInfo.rows_per_layer = kOrthoH;
        SDL_DownloadFromGPUTexture(copyPass, &srcRegion, &dstInfo);
        SDL_EndGPUCopyPass(copyPass);
        renderer.resolveHorizonSubmission(cmd, SDL_SubmitGPUCommandBuffer(cmd));
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

        std::vector<float> depthPixels(kOrthoW * kOrthoH, 0.0f);
        if (const void* mapped = SDL_MapGPUTransferBuffer(graphicsDevice.deviceHandle(), depthTransfer, false)) {
            std::memcpy(depthPixels.data(), mapped, depthBytes);
            SDL_UnmapGPUTransferBuffer(graphicsDevice.deviceHandle(), depthTransfer);
        }
        SDL_ReleaseGPUTransferBuffer(graphicsDevice.deviceHandle(), depthTransfer);
        SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), orthoDepth);
        SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), orthoColor);
        renderer.shutdown();

        for (std::uint32_t row = 4U; row < kOrthoH - 4U; ++row) {
            for (std::uint32_t col = 4U; col < kOrthoW - 5U; ++col) {
                const float z0 = depthPixels[row * kOrthoW + col];
                const float z1 = depthPixels[row * kOrthoW + col + 1U];
                if (z0 <= 0.0f || z1 <= 0.0f) {
                    ++d3HorizonHolePixels;
                    continue;
                }
                const double y0 = static_cast<double>(camPos.y) - (1.0 - static_cast<double>(z0)) * static_cast<double>(kOrthoFar);
                const double y1 = static_cast<double>(camPos.y) - (1.0 - static_cast<double>(z1)) * static_cast<double>(kOrthoFar);
                maxD3HorizonStepMeters = std::max(maxD3HorizonStepMeters, std::abs(y1 - y0));
            }
        }

        // #108 P2 follow-up: Verify GPU SurfaceProbe matches the rendered D32_FLOAT height BOTH vertically
        // and along an oblique perspective ray from (0, 6000, 0) inside D3's outer morph collar (E=16338, N=-10531.25).
        const double probeTargetE = 16338.0;
        const double probeTargetN = -10531.25;
        // Ortho covers X in [16320 - 256, 16320 + 256] (col) and Z in [-16000, +16000] (row, +Z = -North = down).
        const std::uint32_t targetCol = static_cast<std::uint32_t>(std::clamp(
            std::lround(((probeTargetE - (16320.0 - 256.0)) / 512.0) * static_cast<double>(kOrthoW) - 0.5),
            0L, static_cast<long>(kOrthoW - 1U)
        ));
        const std::uint32_t targetRow = static_cast<std::uint32_t>(std::clamp(
            std::lround((((-probeTargetN) + 16000.0) / 32000.0) * static_cast<double>(kOrthoH) - 0.5),
            0L, static_cast<long>(kOrthoH - 1U)
        ));
        const float renderedZ = depthPixels[targetRow * kOrthoW + targetCol];
        const double renderedY =
            static_cast<double>(camPos.y) - (1.0 - static_cast<double>(renderedZ)) * static_cast<double>(kOrthoFar);

        auto runProbeRay = [&](const glm::vec3& origin, const glm::vec3& dir) {
            SDL_GPUCommandBuffer* pcmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            engine.dispatchFrameSimulation(pcmd, world, 0.0, origin, dir, false);
            SDL_GPUFence* pfence = SDL_SubmitGPUCommandBufferAndAcquireFence(pcmd);
            engine.trackSubmittedFence(pfence, false);
            engine.pollCompletedReadbacks(world, true);
            return engine.latestProbeResult();
        };
        const double rPlanet = world.planetConfiguration.planetRadiusMeters;
        const double d2Target = probeTargetE * probeTargetE + probeTargetN * probeTargetN;
        const double curvDropTarget =
            (d2Target / (2.0 * rPlanet)) * (1.0 - d2Target / (12.0 * rPlanet * rPlanet));

        const auto vertProbe = runProbeRay(
            glm::vec3{static_cast<float>(probeTargetE), 6000.0f, static_cast<float>(-probeTargetN)},
            glm::vec3{0.0f, -1.0f, 0.0f}
        );
        const double vertProbeY = static_cast<double>(vertProbe.hitSurfaceHeightMeters) - curvDropTarget;
        const double vertDiffMeters = std::abs(vertProbeY - renderedY);

        const glm::vec3 obliqueOrigin{0.0f, 6000.0f, 0.0f};
        const glm::vec3 obliqueTarget{
            static_cast<float>(probeTargetE),
            static_cast<float>(renderedY),
            static_cast<float>(-probeTargetN),
        };
        const glm::vec3 obliqueDir = glm::normalize(obliqueTarget - obliqueOrigin);
        const auto obliqueProbe = runProbeRay(obliqueOrigin, obliqueDir);
        const double d2Oblique =
            static_cast<double>(obliqueProbe.hitEastMeters) * obliqueProbe.hitEastMeters +
            static_cast<double>(obliqueProbe.hitNorthMeters) * obliqueProbe.hitNorthMeters;
        const double curvDropOblique =
            (d2Oblique / (2.0 * rPlanet)) * (1.0 - d2Oblique / (12.0 * rPlanet * rPlanet));
        const glm::vec3 obliqueHitPos{
            obliqueProbe.hitEastMeters,
            static_cast<float>(static_cast<double>(obliqueProbe.hitSurfaceHeightMeters) - curvDropOblique),
            -obliqueProbe.hitNorthMeters,
        };
        const double obliquePosErrMeters = glm::length(obliqueHitPos - obliqueTarget);
        if (vertProbe.hitFoundFlag < 0.5f || obliqueProbe.hitFoundFlag < 0.5f ||
            vertDiffMeters > 2.5 || obliquePosErrMeters > 10.0) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#108 P2 D3 morph collar probe/render parity): renderedY=%.2f vertProbeY=%.2f (diff=%.2f m) | obliqueErr=%.2f m\n",
                renderedY, vertProbeY, vertDiffMeters, obliquePosErrMeters
            );
            engine.shutdown();
            return false;
        }
        std::printf(
            "[test-gpu] #108 P2 D3 outer-collar probe/render parity (E=16338, N=-10531): renderedY=%.2f m vertProbeY=%.2f m (diff=%.2f m) | obliqueErr=%.2f m\n",
            renderedY, vertProbeY, vertDiffMeters, obliquePosErrMeters
        );
    }

    engine.shutdown();

    const bool hasRealRelief = ((d2MaxBed - d2MinBed) > 4.0) && ((d0MaxBed - d0MinBed) > 0.25);
    const bool pathIndependent =
        maxDiffPerDomain[0] < 0.05 && maxDiffPerDomain[1] < 0.05 &&
        maxDiffPerDomain[2] < 0.05 && maxDiffPerDomain[3] < 0.05;
    const bool d3HorizonSeamless = (d3HorizonHolePixels == 0U) && (maxD3HorizonStepMeters < 2.5);
    std::printf(
        "[test-gpu] #108 60km travel relief/volume/45km-probe/D3-seam: D0bed=[%.2f..%.2f] D2bed=[%.2f..%.2f] | max|flew-direct|=(%.4f,%.4f,%.4f,%.4f) m | frozenVolErr=%+.3f m^3 | 35kmProbeErr=%.3f m | D3EdgeStep=%.3f m (holes=%u)\n",
        d0MinBed, d0MaxBed, d2MinBed, d2MaxBed,
        maxDiffPerDomain[0], maxDiffPerDomain[1], maxDiffPerDomain[2], maxDiffPerDomain[3],
        volErrFrozen, maxHighProbeErr, maxD3HorizonStepMeters, d3HorizonHolePixels
    );
    if (!hasRealRelief || !pathIndependent || !d3HorizonSeamless) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#108): hasRealRelief=%d pathIndep=%d d3Seam=%d (step=%.3f m holes=%u) maxDiff=(%.4f,%.4f,%.4f,%.4f)\n",
            hasRealRelief ? 1 : 0, pathIndependent ? 1 : 0, d3HorizonSeamless ? 1 : 0,
            maxD3HorizonStepMeters, d3HorizonHolePixels,
            maxDiffPerDomain[0], maxDiffPerDomain[1], maxDiffPerDomain[2], maxDiffPerDomain[3]
        );
        return false;
    }
    return true;
}

bool verifyPathBDepartureLedgerUploadFailureRecovery107(const render::device::GraphicsDevice& graphicsDevice) {
    auto submitCommandBufferAndWait = [&](SDL_GPUCommandBuffer* commandBuffer) noexcept {
        SDL_GPUFence* submissionFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        if (submissionFence != nullptr) {
            SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &submissionFence, 1U);
            SDL_ReleaseGPUFence(graphicsDevice.deviceHandle(), submissionFence);
        } else {
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
    };

    auto verifyAllDomainsBitIdentical = [&](
        const char* branchLabel,
        const std::vector<engine::gpu::GpuSurfaceCellState>& expectedStates,
        const std::vector<engine::gpu::GpuSurfaceCellState>& recoveredStates,
        const std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>& expectedLedger,
        const std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>& recoveredLedger
    ) -> bool {
        const bool cellsBitIdentical =
            recoveredStates.size() == expectedStates.size() &&
            std::memcmp(
                expectedStates.data(),
                recoveredStates.data(),
                expectedStates.size() * sizeof(engine::gpu::GpuSurfaceCellState)
            ) == 0;
        const bool ledgerBitIdentical =
            std::memcmp(
                expectedLedger.data(),
                recoveredLedger.data(),
                expectedLedger.size() * sizeof(render::simulation::SurfaceDomainLedgerEntry)
            ) == 0;
        if (!cellsBitIdentical || !ledgerBitIdentical) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#107 P2 %s): cellsBitIdentical=%d ledgerBitIdentical=%d\n",
                branchLabel,
                cellsBitIdentical ? 1 : 0,
                ledgerBitIdentical ? 1 : 0
            );
            for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
                std::fprintf(
                    stderr,
                    "  D%u events=%.0f vs %.0f | volume=%.6e vs %.6e | enthalpy=%.6e vs %.6e | radiated=%.3f vs %.3f\n",
                    domainIndex,
                    recoveredLedger[domainIndex].accountingEventCount,
                    expectedLedger[domainIndex].accountingEventCount,
                    readSurfaceBoundaryVolumeCubicMeters(recoveredLedger[domainIndex]),
                    readSurfaceBoundaryVolumeCubicMeters(expectedLedger[domainIndex]),
                    readSurfaceBoundaryEnthalpyKelvinCubicMeters(recoveredLedger[domainIndex]),
                    readSurfaceBoundaryEnthalpyKelvinCubicMeters(expectedLedger[domainIndex]),
                    readSurfaceShiftedRadiatedEnthalpyKelvinCubicMeters(recoveredLedger[domainIndex]),
                    readSurfaceShiftedRadiatedEnthalpyKelvinCubicMeters(expectedLedger[domainIndex])
                );
            }
            return false;
        }
        return true;
    };

    const std::array<derivean::simulation::math::Vector3Double, 5> distantEvictionDirections = {{
        derivean::simulation::math::normalizeVector({1.0, 0.0, 0.0}),
        derivean::simulation::math::normalizeVector({-1.0, 0.0, 0.0}),
        derivean::simulation::math::normalizeVector({0.0, 1.0, 0.0}),
        derivean::simulation::math::normalizeVector({0.0, -1.0, 0.0}),
        derivean::simulation::math::normalizeVector({0.0, 0.0, 1.0}),
    }};

    // Branch 1 (#107 P2 active replay): seed 42, 1 live simulation step, pause, 240 frames @ 25 km/s flight,
    // LRU eviction, Path B return, missing ledgerUploadStagingBuffer on checkpoint restore upload ->
    // preserve checkpoint & cursors, defer landing completion, retry after buffer restoration -> bit-exact cells & D0..D3 ledger.
    {
        engine::world::SimulationWorldState activeReplayWorld = engine::world::createInitialSimulationWorld(42ULL);
        activeReplayWorld.isSimulationPaused = false;
        engine::world::switchActiveViewMode(activeReplayWorld, engine::camera::ViewMode::SurfaceVoxels);
        activeReplayWorld.cameraState.isWalkModeEnabled = false;
        activeReplayWorld.cameraState.surfacePositionMeters.y = 5000.0f;

        render::simulation::GpuSimulationResources activeReplayResources{};
        if (!render::simulation::initializeGpuSimulationResources(graphicsDevice, activeReplayWorld, activeReplayResources)) {
            return false;
        }
        activeReplayResources.activeRecordingCommandBuffer = nullptr;
        activeReplayResources.preRecordPlanetElapsedSeconds = activeReplayWorld.elapsedSimulationSeconds;
        activeReplayResources.preRecordPlanetStepCount = activeReplayWorld.completedSimulationSteps;
        activeReplayResources.gpuPlanetCommittedElapsedSeconds = activeReplayWorld.elapsedSimulationSeconds;
        activeReplayResources.gpuPlanetCommittedStepCount = activeReplayWorld.completedSimulationSteps;
        if (!render::simulation::publishAuthoritativeGpuOriginFootProbe(activeReplayResources, activeReplayWorld, false)) {
            render::simulation::releaseGpuSimulationResources(activeReplayResources);
            return false;
        }

        render::simulation::SurfaceRegionPersistenceState activeReplayPersistence{};
        render::simulation::resetSurfaceRegionPersistence(activeReplayPersistence, activeReplayWorld, true);

        // Execute 1 production Metal live simulation step (1/60 s) before pausing.
        {
            const double consumedStepDeltaSeconds =
                engine::world::consumeFrameSimulationDeltaSeconds(activeReplayWorld, 1.0 / 60.0);
            const double stepStartElapsedSeconds =
                std::max(0.0, activeReplayWorld.elapsedSimulationSeconds - consumedStepDeltaSeconds);
            render::simulation::appendCommittedSimulationEvent(
                activeReplayPersistence.committedSimulationEvents,
                render::simulation::CommittedSimulationEvent{stepStartElapsedSeconds, consumedStepDeltaSeconds, false}
            );
            SDL_GPUCommandBuffer* stepCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            render::simulation::dispatchPlanetContinuumStep(
                stepCommandBuffer,
                activeReplayResources,
                activeReplayWorld,
                stepStartElapsedSeconds,
                consumedStepDeltaSeconds
            );
            render::simulation::dispatchSurfacePhysicsSubsteps(
                stepCommandBuffer,
                activeReplayResources,
                activeReplayWorld,
                activeReplayWorld.surfaceAnchor,
                stepStartElapsedSeconds,
                consumedStepDeltaSeconds
            );
            render::simulation::dispatchSurfaceRadiativeCoolingPassWithClock(
                stepCommandBuffer,
                activeReplayResources,
                activeReplayWorld,
                activeReplayWorld.surfaceAnchor,
                derivean::simulation::time::makeSimulationClock(stepStartElapsedSeconds),
                consumedStepDeltaSeconds
            );
            submitCommandBufferAndWait(stepCommandBuffer);
            activeReplayResources.activeRecordingCommandBuffer = nullptr;
        }
        if (activeReplayWorld.completedSimulationSteps != 1ULL) {
            std::fprintf(stderr, "[test-gpu] FAILED (#107 P2 active replay): expected 1 live step.\n");
            render::simulation::releaseGpuSimulationResources(activeReplayResources);
            return false;
        }
        activeReplayWorld.isSimulationPaused = true;

        // Fly straight East at 25 km/s @ 60 Hz for 240 frames using the exact production shift path.
        const float stepMetersPerFrame = 25000.0f / 60.0f;
        for (int frameIndex = 0; frameIndex < 240; ++frameIndex) {
            engine::world::moveSurfaceCameraAndReanchor(activeReplayWorld, stepMetersPerFrame, 0.0f, 0.0f);
            const double shiftEastMeters = activeReplayWorld.pendingGpuShiftEastMeters;
            const double shiftNorthMeters = activeReplayWorld.pendingGpuShiftNorthMeters;
            activeReplayWorld.pendingGpuShiftEastMeters = 0.0;
            activeReplayWorld.pendingGpuShiftNorthMeters = 0.0;

            SDL_GPUCommandBuffer* shiftCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            const double domain3SpacingMeters = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[3]);
            const bool willShiftDomain3 =
                (std::abs(activeReplayResources.domainShiftRemainderEastMeters[3] + shiftEastMeters) >= 0.5 * domain3SpacingMeters) ||
                (std::abs(activeReplayResources.domainShiftRemainderNorthMeters[3] + shiftNorthMeters) >= 0.5 * domain3SpacingMeters);
            const bool isPlanetSyncStale =
                std::abs(activeReplayResources.gpuPlanetCommittedElapsedSeconds - activeReplayWorld.lastSyncedPlanetTimeSeconds) > 1.0e-9 ||
                activeReplayWorld.currentPlanetState.completedStepCount != activeReplayResources.gpuPlanetCommittedStepCount;
            if (willShiftDomain3 && isPlanetSyncStale) {
                render::simulation::syncCurrentPlanetStateBlocking(
                    activeReplayResources, activeReplayWorld, shiftCommandBuffer
                );
            }

            const std::uint64_t shiftSnapshotEpoch =
                render::simulation::resolveCurrentPlanetSnapshotEpoch(activeReplayPersistence, activeReplayWorld);
            const auto anchorSample = derivean::simulation::planet::samplePlanetContinuousAtDirection(
                activeReplayWorld.planetGrid,
                activeReplayWorld.planetConfiguration,
                activeReplayWorld.currentPlanetState,
                activeReplayWorld.surfaceAnchor.anchorDirection
            );
            const engine::gpu::SurfacePlanetSpatialPatch shiftSpatialPatch =
                engine::gpu::sampleSurfacePlanetSpatialPatchAndCaptureVertices(
                    activeReplayWorld.planetGrid,
                    activeReplayWorld.planetConfiguration,
                    activeReplayWorld.currentPlanetState,
                    activeReplayWorld.surfaceAnchor,
                    shiftSnapshotEpoch,
                    activeReplayPersistence.recordedPlanetCellSnapshots
                );
            const glm::vec4 fallbackState{
                0.0f,
                static_cast<float>(anchorSample.specificEnthalpyEquivalentKelvin),
                static_cast<float>(derivean::simulation::material::computeGpuMaterialTableIndex(
                    derivean::simulation::material::resolveThermodynamicMaterialIdentifier(
                        activeReplayWorld.currentPlanetState.primaryFluidMaterial
                    )
                )),
                static_cast<float>(anchorSample.bedrockElevationMeters),
            };
            const render::simulation::SurfaceAnchorInteriorColumn hostInteriorColumn =
                render::simulation::sampleAuthoritativeHostInteriorColumn(
                    activeReplayWorld, activeReplayWorld.surfaceAnchor
                );
            render::simulation::uploadSurfaceAnchorInteriorWithinCommandBuffer(
                shiftCommandBuffer, activeReplayResources, hostInteriorColumn
            );
            const engine::gpu::GpuCrustReliefParams shiftCrustRelief =
                engine::gpu::buildSurfaceCrustReliefParams(
                    activeReplayWorld.planetConfiguration, activeReplayWorld.surfaceAnchor
                );
            render::simulation::dispatchSurfaceShift(
                shiftCommandBuffer,
                activeReplayResources,
                shiftEastMeters,
                shiftNorthMeters,
                fallbackState,
                anchorSample.specificEnthalpyEquivalentKelvin,
                anchorSample.fluidDepthMeters,
                &shiftSpatialPatch,
                &shiftCrustRelief
            );
            render::simulation::recordActiveRegionShift(
                activeReplayPersistence,
                activeReplayWorld.surfaceAnchor,
                shiftEastMeters,
                shiftNorthMeters,
                fallbackState,
                anchorSample.specificEnthalpyEquivalentKelvin,
                anchorSample.fluidDepthMeters,
                hostInteriorColumn,
                true,
                shiftSnapshotEpoch,
                activeReplayWorld.currentPlanetState.primaryFluidMaterial,
                shiftSpatialPatch.hasSpatialSamples,
                activeReplayResources.domainShiftRemainderEastMeters,
                activeReplayResources.domainShiftRemainderNorthMeters
            );
            SDL_SubmitGPUCommandBuffer(shiftCommandBuffer);
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

        const auto flownEndpointDirection = activeReplayWorld.surfaceAnchor.anchorDirection;
        std::vector<engine::gpu::GpuSurfaceCellState> expectedActiveSurfaceStates;
        std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> expectedActiveBoundaryLedger{};
        if (!render::simulation::downloadActiveSurfaceStates(activeReplayResources, expectedActiveSurfaceStates) ||
            !render::simulation::downloadSurfaceBoundaryLedger(activeReplayResources, expectedActiveBoundaryLedger)) {
            render::simulation::releaseGpuSimulationResources(activeReplayResources);
            return false;
        }

        // Evict flown site from the 4-slot RAM LRU cache via 5 distant landings.
        for (const auto& distantDirection : distantEvictionDirections) {
            engine::world::switchActiveViewMode(activeReplayWorld, engine::camera::ViewMode::OrbitalGlobe);
            engine::world::landAtPlanetDirection(activeReplayWorld, distantDirection);
            render::simulation::preparePendingSurfaceTransition(
                activeReplayResources, activeReplayPersistence, activeReplayWorld
            );
        }

        // Return to evicted flown endpoint via Path B.
        engine::world::switchActiveViewMode(activeReplayWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(activeReplayWorld, flownEndpointDirection);
        render::simulation::preparePendingSurfaceTransition(
            activeReplayResources, activeReplayPersistence, activeReplayWorld
        );

        const std::uint64_t checkpointEventIndex = activeReplayPersistence.replayState.departureLedgerEventIndex;
        const std::size_t checkpointShiftCount = activeReplayPersistence.replayState.departureLedgerShiftCount;
        if (!activeReplayPersistence.replayState.isActive ||
            !activeReplayPersistence.replayState.hasDepartureBoundaryLedger ||
            checkpointEventIndex != 1ULL ||
            checkpointShiftCount == 0U) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#107 P2 active replay setup): active=%d hasLedger=%d checkpoint=(%llu,%zu)\n",
                activeReplayPersistence.replayState.isActive ? 1 : 0,
                activeReplayPersistence.replayState.hasDepartureBoundaryLedger ? 1 : 0,
                static_cast<unsigned long long>(checkpointEventIndex),
                checkpointShiftCount
            );
            render::simulation::releaseGpuSimulationResources(activeReplayResources);
            return false;
        }

        // Drain replay batches until the final batch that reaches the departure ledger checkpoint.
        int preCheckpointSafetyFrames = 0;
        while (activeReplayPersistence.replayState.shiftHistoryCursor + activeReplayPersistence.replayStepBudgetPerFrame <
                   checkpointShiftCount &&
               preCheckpointSafetyFrames < 100) {
            SDL_GPUCommandBuffer* replayCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            render::simulation::advanceReplayBudgetOnCommandBuffer(
                replayCommandBuffer,
                activeReplayResources,
                activeReplayPersistence,
                activeReplayWorld,
                activeReplayPersistence.replayStepBudgetPerFrame
            );
            submitCommandBufferAndWait(replayCommandBuffer);
            render::simulation::commitPendingReplaySubmission(activeReplayPersistence);
            preCheckpointSafetyFrames += 1;
        }

        // Inject missing ledgerUploadStagingBuffer on the checkpoint-reaching upload (and verify a second failed retry too).
        SDL_GPUTransferBuffer* savedLedgerUploadStagingBuffer = activeReplayResources.ledgerUploadStagingBuffer;
        activeReplayResources.ledgerUploadStagingBuffer = nullptr;

        for (int failedAttemptIndex = 0; failedAttemptIndex < 2; ++failedAttemptIndex) {
            SDL_GPUCommandBuffer* failingReplayCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            render::simulation::advanceReplayBudgetOnCommandBuffer(
                failingReplayCommandBuffer,
                activeReplayResources,
                activeReplayPersistence,
                activeReplayWorld,
                activeReplayPersistence.replayStepBudgetPerFrame
            );
            submitCommandBufferAndWait(failingReplayCommandBuffer);
            render::simulation::commitPendingReplaySubmission(activeReplayPersistence);

            const bool completedDespiteFailure = render::simulation::completePendingArrivalProbeIfReady(
                activeReplayResources, activeReplayPersistence, activeReplayWorld
            );
            if (completedDespiteFailure ||
                !activeReplayPersistence.replayState.isActive ||
                activeReplayPersistence.replayState.awaitingArrivalProbe ||
                !activeReplayPersistence.replayState.hasDepartureBoundaryLedger ||
                activeReplayPersistence.replayState.replayEventCursor != checkpointEventIndex ||
                activeReplayPersistence.replayState.shiftHistoryCursor != checkpointShiftCount ||
                !activeReplayWorld.pendingSurfaceTransition.isReplayInProgress ||
                activeReplayWorld.activeViewMode != engine::camera::ViewMode::OrbitalGlobe) {
                activeReplayResources.ledgerUploadStagingBuffer = savedLedgerUploadStagingBuffer;
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#107 P2 active replay fault attempt %d): completed=%d active=%d awaitingProbe=%d hasLedger=%d cursor=(%llu,%zu) expected=(%llu,%zu) view=%d\n",
                    failedAttemptIndex,
                    completedDespiteFailure ? 1 : 0,
                    activeReplayPersistence.replayState.isActive ? 1 : 0,
                    activeReplayPersistence.replayState.awaitingArrivalProbe ? 1 : 0,
                    activeReplayPersistence.replayState.hasDepartureBoundaryLedger ? 1 : 0,
                    static_cast<unsigned long long>(activeReplayPersistence.replayState.replayEventCursor),
                    activeReplayPersistence.replayState.shiftHistoryCursor,
                    static_cast<unsigned long long>(checkpointEventIndex),
                    checkpointShiftCount,
                    static_cast<int>(activeReplayWorld.activeViewMode)
                );
                render::simulation::releaseGpuSimulationResources(activeReplayResources);
                return false;
            }
        }

        // Restore staging buffer, record the checkpoint departure ledger upload, verify arrival cannot finalize
        // before GPU submission commits, then cancel that exact command buffer and verify rollback preserves
        // hasDepartureBoundaryLedger and cursors at (event=1, shift=92) (#107 P2).
        activeReplayResources.ledgerUploadStagingBuffer = savedLedgerUploadStagingBuffer;
        {
            SDL_GPUCommandBuffer* cancelledUploadCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            render::simulation::advanceReplayBudgetOnCommandBuffer(
                cancelledUploadCommandBuffer,
                activeReplayResources,
                activeReplayPersistence,
                activeReplayWorld,
                activeReplayPersistence.replayStepBudgetPerFrame
            );
            const bool completedBeforeSubmissionCommit = render::simulation::completePendingArrivalProbeIfReady(
                activeReplayResources, activeReplayPersistence, activeReplayWorld
            );
            const bool pendingSnapshotActive = activeReplayPersistence.replayState.pendingSubmissionSnapshot.isValid;

            SDL_CancelGPUCommandBuffer(cancelledUploadCommandBuffer);
            render::simulation::rollbackPendingReplaySubmission(
                activeReplayResources, activeReplayPersistence, &activeReplayWorld
            );

            const bool completedAfterCancelledSubmission = render::simulation::completePendingArrivalProbeIfReady(
                activeReplayResources, activeReplayPersistence, activeReplayWorld
            );
            if (completedBeforeSubmissionCommit ||
                !pendingSnapshotActive ||
                completedAfterCancelledSubmission ||
                activeReplayPersistence.replayState.pendingSubmissionSnapshot.isValid ||
                !activeReplayPersistence.replayState.isActive ||
                activeReplayPersistence.replayState.awaitingArrivalProbe ||
                !activeReplayPersistence.replayState.hasDepartureBoundaryLedger ||
                activeReplayPersistence.replayState.replayEventCursor != checkpointEventIndex ||
                activeReplayPersistence.replayState.shiftHistoryCursor != checkpointShiftCount ||
                !activeReplayWorld.pendingSurfaceTransition.isReplayInProgress ||
                activeReplayWorld.activeViewMode != engine::camera::ViewMode::OrbitalGlobe) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#107 P2 active replay cancelled upload rollback): beforeCommit=%d pending=%d afterCancel=%d active=%d awaitingProbe=%d hasLedger=%d cursor=(%llu,%zu) expected=(%llu,%zu) view=%d\n",
                    completedBeforeSubmissionCommit ? 1 : 0,
                    pendingSnapshotActive ? 1 : 0,
                    completedAfterCancelledSubmission ? 1 : 0,
                    activeReplayPersistence.replayState.isActive ? 1 : 0,
                    activeReplayPersistence.replayState.awaitingArrivalProbe ? 1 : 0,
                    activeReplayPersistence.replayState.hasDepartureBoundaryLedger ? 1 : 0,
                    static_cast<unsigned long long>(activeReplayPersistence.replayState.replayEventCursor),
                    activeReplayPersistence.replayState.shiftHistoryCursor,
                    static_cast<unsigned long long>(checkpointEventIndex),
                    checkpointShiftCount,
                    static_cast<int>(activeReplayWorld.activeViewMode)
                );
                render::simulation::releaseGpuSimulationResources(activeReplayResources);
                return false;
            }
        }

        // Now submit the retried departure ledger upload with a real fence and verify bit-exact recovery.
        {
            SDL_GPUCommandBuffer* recoveryCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            render::simulation::advanceReplayBudgetOnCommandBuffer(
                recoveryCommandBuffer,
                activeReplayResources,
                activeReplayPersistence,
                activeReplayWorld,
                activeReplayPersistence.replayStepBudgetPerFrame
            );
            submitCommandBufferAndWait(recoveryCommandBuffer);
            render::simulation::commitPendingReplaySubmission(activeReplayPersistence);
        }
        const bool completedAfterRecovery = render::simulation::completePendingArrivalProbeIfReady(
            activeReplayResources, activeReplayPersistence, activeReplayWorld
        );
        std::vector<engine::gpu::GpuSurfaceCellState> recoveredActiveSurfaceStates;
        std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> recoveredActiveBoundaryLedger{};
        const bool downloadedRecovered =
            render::simulation::downloadActiveSurfaceStates(activeReplayResources, recoveredActiveSurfaceStates) &&
            render::simulation::downloadSurfaceBoundaryLedger(activeReplayResources, recoveredActiveBoundaryLedger);
        render::simulation::releaseGpuSimulationResources(activeReplayResources);

        if (!completedAfterRecovery ||
            !downloadedRecovered ||
            activeReplayPersistence.replayState.isActive ||
            activeReplayPersistence.replayState.awaitingArrivalProbe ||
            activeReplayPersistence.replayState.hasDepartureBoundaryLedger ||
            activeReplayWorld.pendingSurfaceTransition.isReplayInProgress ||
            activeReplayWorld.activeViewMode != engine::camera::ViewMode::SurfaceVoxels) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#107 P2 active replay recovery completion): completed=%d downloaded=%d active=%d view=%d\n",
                completedAfterRecovery ? 1 : 0,
                downloadedRecovered ? 1 : 0,
                activeReplayPersistence.replayState.isActive ? 1 : 0,
                static_cast<int>(activeReplayWorld.activeViewMode)
            );
            return false;
        }
        if (!verifyAllDomainsBitIdentical(
                "active replay branch",
                expectedActiveSurfaceStates,
                recoveredActiveSurfaceStates,
                expectedActiveBoundaryLedger,
                recoveredActiveBoundaryLedger
            )) {
            return false;
        }
        std::printf(
            "[test-gpu] #107 P2 Path B active-replay ledger upload failure & retry: checkpoint=(event=%llu, shift=%zu) | deferred=1 | retryBitExact=1 (D3 events=%.0f, H=%.6e, rad=%.3f)\n",
            static_cast<unsigned long long>(checkpointEventIndex),
            checkpointShiftCount,
            recoveredActiveBoundaryLedger[3].accountingEventCount,
            readSurfaceBoundaryEnthalpyKelvinCubicMeters(recoveredActiveBoundaryLedger[3]),
            readSurfaceShiftedRadiatedEnthalpyKelvinCubicMeters(recoveredActiveBoundaryLedger[3])
        );
    }

    // Branch 2 (#107 P2 zero-replay-work branch): evicted site with zero pending events and zero shifts,
    // non-zero captured D0..D3 departure boundary ledger, missing ledgerUploadStagingBuffer on restore upload ->
    // preserve checkpoint & cursors, defer landing completion, retry after buffer restoration -> bit-exact cells & D0..D3 ledger.
    {
        engine::world::SimulationWorldState zeroWorkWorld = engine::world::createInitialSimulationWorld(42ULL);
        zeroWorkWorld.isSimulationPaused = true;
        engine::world::switchActiveViewMode(zeroWorkWorld, engine::camera::ViewMode::SurfaceVoxels);

        render::simulation::GpuSimulationResources zeroWorkResources{};
        if (!render::simulation::initializeGpuSimulationResources(graphicsDevice, zeroWorkWorld, zeroWorkResources)) {
            return false;
        }
        zeroWorkResources.activeRecordingCommandBuffer = nullptr;
        zeroWorkResources.preRecordPlanetElapsedSeconds = zeroWorkWorld.elapsedSimulationSeconds;
        zeroWorkResources.preRecordPlanetStepCount = zeroWorkWorld.completedSimulationSteps;
        zeroWorkResources.gpuPlanetCommittedElapsedSeconds = zeroWorkWorld.elapsedSimulationSeconds;
        zeroWorkResources.gpuPlanetCommittedStepCount = zeroWorkWorld.completedSimulationSteps;
        if (!render::simulation::publishAuthoritativeGpuOriginFootProbe(zeroWorkResources, zeroWorkWorld, false)) {
            render::simulation::releaseGpuSimulationResources(zeroWorkResources);
            return false;
        }

        render::simulation::SurfaceRegionPersistenceState zeroWorkPersistence{};
        render::simulation::resetSurfaceRegionPersistence(zeroWorkPersistence, zeroWorkWorld, true);

        const std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
            expectedZeroWorkBoundaryLedger = {{
                {1.25e5f, 3.125e8f, -412.5f, 17.0f},
                {2.50e6f, 6.250e9f, -5184.25f, 41.0f},
                {4.75e7f, 1.1875e11f, -64210.75f, 103.0f},
                {9.50e8f, 2.426733e12f, -830458.938f, 242.0f},
            }};
        if (!render::simulation::uploadSurfaceBoundaryLedgerBlocking(zeroWorkResources, expectedZeroWorkBoundaryLedger)) {
            render::simulation::releaseGpuSimulationResources(zeroWorkResources);
            return false;
        }

        const auto originAnchorDirection = zeroWorkWorld.surfaceAnchor.anchorDirection;
        std::vector<engine::gpu::GpuSurfaceCellState> expectedZeroWorkSurfaceStates;
        if (!render::simulation::downloadActiveSurfaceStates(zeroWorkResources, expectedZeroWorkSurfaceStates)) {
            render::simulation::releaseGpuSimulationResources(zeroWorkResources);
            return false;
        }

        // Depart and evict origin site so visitedRegionHistories records its exact departure ledger with 0 shifts & 0 events.
        for (const auto& distantDirection : distantEvictionDirections) {
            engine::world::switchActiveViewMode(zeroWorkWorld, engine::camera::ViewMode::OrbitalGlobe);
            engine::world::landAtPlanetDirection(zeroWorkWorld, distantDirection);
            render::simulation::preparePendingSurfaceTransition(zeroWorkResources, zeroWorkPersistence, zeroWorkWorld);
        }

        const render::simulation::VisitedSurfaceRegionHistory* evictedOriginHistory = nullptr;
        for (const auto& visitedHistory : zeroWorkPersistence.visitedRegionHistories) {
            const double cosineAngle = std::clamp(
                derivean::simulation::math::computeDotProduct(
                    visitedHistory.currentAnchor.anchorDirection,
                    originAnchorDirection
                ),
                -1.0,
                1.0
            );
            if (std::acos(cosineAngle) * zeroWorkWorld.planetConfiguration.planetRadiusMeters < 1.0) {
                evictedOriginHistory = &visitedHistory;
                break;
            }
        }
        if (evictedOriginHistory == nullptr ||
            !evictedOriginHistory->hasDepartureBoundaryLedger ||
            !evictedOriginHistory->appliedShifts.empty() ||
            evictedOriginHistory->creationEventIndex !=
                render::simulation::computeCommittedSimulationEventCount(zeroWorkPersistence.committedSimulationEvents)) {
            std::fprintf(stderr, "[test-gpu] FAILED (#107 P2 zero-work setup): evicted zero-work history missing.\n");
            render::simulation::releaseGpuSimulationResources(zeroWorkResources);
            return false;
        }

        // Execute Path B GPU domain initialization (which resets the GPU boundary ledger to zeros), then invoke
        // queueOrCompleteSurfaceReplay with ledgerUploadStagingBuffer == nullptr on the zero-replay-work branch.
        engine::gpu::SurfacePlanetSpatialPatch creationSpatialPatch{};
        if (evictedOriginHistory->hasCreationSpatialPatch) {
            creationSpatialPatch = engine::gpu::reconstructSurfacePlanetSpatialPatchFromSnapshots(
                zeroWorkWorld.planetGrid,
                zeroWorkWorld.planetConfiguration,
                evictedOriginHistory->creationAnchor,
                evictedOriginHistory->creationPlanetSnapshotEpoch,
                zeroWorkPersistence.recordedPlanetCellSnapshots
            );
        }
        if (!render::simulation::initializeSurfaceDomainsAndResetLedgerOnGpu(
                zeroWorkResources,
                zeroWorkWorld.planetConfiguration,
                evictedOriginHistory->creationAnchorSpecificEnthalpyEquivalentKelvin,
                evictedOriginHistory->creationPrimaryMaterial,
                evictedOriginHistory->creationAnchor,
                evictedOriginHistory->creationElapsedTimeSeconds,
                evictedOriginHistory->creationThermalColumnDepthMeters,
                creationSpatialPatch.hasSpatialSamples ? &creationSpatialPatch : nullptr,
                evictedOriginHistory->creationInteriorColumn,
                true
            )) {
            render::simulation::releaseGpuSimulationResources(zeroWorkResources);
            return false;
        }

        zeroWorkPersistence.replayState = render::simulation::PendingSurfaceReplayState{};
        zeroWorkPersistence.activeRegionHistory = *evictedOriginHistory;
        zeroWorkWorld.surfaceAnchor = evictedOriginHistory->currentAnchor;
        zeroWorkWorld.surfaceAnchorGeneration += 1ULL;
        zeroWorkResources.domainShiftRemainderEastMeters = evictedOriginHistory->creationDomainShiftRemainderEastMeters;
        zeroWorkResources.domainShiftRemainderNorthMeters = evictedOriginHistory->creationDomainShiftRemainderNorthMeters;
        engine::world::switchActiveViewMode(zeroWorkWorld, engine::camera::ViewMode::OrbitalGlobe);

        const std::uint64_t zeroWorkExecutedStepCount =
            render::simulation::computeCommittedSimulationEventCount(zeroWorkPersistence.committedSimulationEvents);
        SDL_GPUTransferBuffer* savedLedgerUploadStagingBuffer = zeroWorkResources.ledgerUploadStagingBuffer;
        zeroWorkResources.ledgerUploadStagingBuffer = nullptr;

        render::simulation::queueOrCompleteSurfaceReplay(
            zeroWorkResources,
            zeroWorkPersistence,
            zeroWorkWorld,
            evictedOriginHistory->creationAnchor,
            evictedOriginHistory->creationEventIndex,
            zeroWorkExecutedStepCount,
            evictedOriginHistory->appliedShifts,
            true
        );

        const bool completedImmediatelyDespiteFailure = render::simulation::completePendingArrivalProbeIfReady(
            zeroWorkResources, zeroWorkPersistence, zeroWorkWorld
        );
        if (completedImmediatelyDespiteFailure ||
            !zeroWorkPersistence.replayState.isActive ||
            zeroWorkPersistence.replayState.awaitingArrivalProbe ||
            !zeroWorkPersistence.replayState.hasDepartureBoundaryLedger ||
            zeroWorkPersistence.replayState.replayEventCursor != zeroWorkExecutedStepCount ||
            zeroWorkPersistence.replayState.shiftHistoryCursor != 0U ||
            !zeroWorkWorld.pendingSurfaceTransition.isReplayInProgress ||
            zeroWorkWorld.activeViewMode != engine::camera::ViewMode::OrbitalGlobe) {
            zeroWorkResources.ledgerUploadStagingBuffer = savedLedgerUploadStagingBuffer;
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#107 P2 zero-work immediate fault): completed=%d active=%d awaitingProbe=%d hasLedger=%d cursor=(%llu,%zu) view=%d\n",
                completedImmediatelyDespiteFailure ? 1 : 0,
                zeroWorkPersistence.replayState.isActive ? 1 : 0,
                zeroWorkPersistence.replayState.awaitingArrivalProbe ? 1 : 0,
                zeroWorkPersistence.replayState.hasDepartureBoundaryLedger ? 1 : 0,
                static_cast<unsigned long long>(zeroWorkPersistence.replayState.replayEventCursor),
                zeroWorkPersistence.replayState.shiftHistoryCursor,
                static_cast<int>(zeroWorkWorld.activeViewMode)
            );
            render::simulation::releaseGpuSimulationResources(zeroWorkResources);
            return false;
        }

        // Verify an additional retry frame while staging buffer is still missing stays deferred with checkpoint intact.
        {
            SDL_GPUCommandBuffer* failingRetryCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            render::simulation::advanceReplayBudgetOnCommandBuffer(
                failingRetryCommandBuffer,
                zeroWorkResources,
                zeroWorkPersistence,
                zeroWorkWorld,
                zeroWorkPersistence.replayStepBudgetPerFrame
            );
            submitCommandBufferAndWait(failingRetryCommandBuffer);
            render::simulation::commitPendingReplaySubmission(zeroWorkPersistence);
        }
        const bool completedOnStillBrokenRetry = render::simulation::completePendingArrivalProbeIfReady(
            zeroWorkResources, zeroWorkPersistence, zeroWorkWorld
        );
        if (completedOnStillBrokenRetry ||
            !zeroWorkPersistence.replayState.isActive ||
            zeroWorkPersistence.replayState.awaitingArrivalProbe ||
            !zeroWorkPersistence.replayState.hasDepartureBoundaryLedger ||
            zeroWorkPersistence.replayState.replayEventCursor != zeroWorkExecutedStepCount ||
            zeroWorkPersistence.replayState.shiftHistoryCursor != 0U ||
            zeroWorkWorld.activeViewMode != engine::camera::ViewMode::OrbitalGlobe) {
            zeroWorkResources.ledgerUploadStagingBuffer = savedLedgerUploadStagingBuffer;
            std::fprintf(stderr, "[test-gpu] FAILED (#107 P2 zero-work repeated fault): replay state corrupted.\n");
            render::simulation::releaseGpuSimulationResources(zeroWorkResources);
            return false;
        }

        // Restore staging buffer, cancel the first recorded retry upload command buffer, verify rollback preserves
        // hasDepartureBoundaryLedger and defers arrival, then complete cleanly with a real submitted fence (#107 P2).
        zeroWorkResources.ledgerUploadStagingBuffer = savedLedgerUploadStagingBuffer;
        {
            SDL_GPUCommandBuffer* cancelledZeroWorkCommandBuffer =
                SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            render::simulation::advanceReplayBudgetOnCommandBuffer(
                cancelledZeroWorkCommandBuffer,
                zeroWorkResources,
                zeroWorkPersistence,
                zeroWorkWorld,
                zeroWorkPersistence.replayStepBudgetPerFrame
            );
            const bool completedBeforeZeroWorkCommit = render::simulation::completePendingArrivalProbeIfReady(
                zeroWorkResources, zeroWorkPersistence, zeroWorkWorld
            );
            const bool zeroWorkPendingSnapshotActive =
                zeroWorkPersistence.replayState.pendingSubmissionSnapshot.isValid;

            SDL_CancelGPUCommandBuffer(cancelledZeroWorkCommandBuffer);
            render::simulation::rollbackPendingReplaySubmission(
                zeroWorkResources, zeroWorkPersistence, &zeroWorkWorld
            );

            const bool completedAfterZeroWorkCancel = render::simulation::completePendingArrivalProbeIfReady(
                zeroWorkResources, zeroWorkPersistence, zeroWorkWorld
            );
            if (completedBeforeZeroWorkCommit ||
                !zeroWorkPendingSnapshotActive ||
                completedAfterZeroWorkCancel ||
                zeroWorkPersistence.replayState.pendingSubmissionSnapshot.isValid ||
                !zeroWorkPersistence.replayState.isActive ||
                zeroWorkPersistence.replayState.awaitingArrivalProbe ||
                !zeroWorkPersistence.replayState.hasDepartureBoundaryLedger ||
                zeroWorkPersistence.replayState.replayEventCursor != zeroWorkExecutedStepCount ||
                zeroWorkPersistence.replayState.shiftHistoryCursor != 0U ||
                zeroWorkWorld.activeViewMode != engine::camera::ViewMode::OrbitalGlobe) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#107 P2 zero-work cancelled upload rollback): beforeCommit=%d pending=%d afterCancel=%d active=%d hasLedger=%d view=%d\n",
                    completedBeforeZeroWorkCommit ? 1 : 0,
                    zeroWorkPendingSnapshotActive ? 1 : 0,
                    completedAfterZeroWorkCancel ? 1 : 0,
                    zeroWorkPersistence.replayState.isActive ? 1 : 0,
                    zeroWorkPersistence.replayState.hasDepartureBoundaryLedger ? 1 : 0,
                    static_cast<int>(zeroWorkWorld.activeViewMode)
                );
                render::simulation::releaseGpuSimulationResources(zeroWorkResources);
                return false;
            }
        }
        {
            SDL_GPUCommandBuffer* recoveryCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            render::simulation::advanceReplayBudgetOnCommandBuffer(
                recoveryCommandBuffer,
                zeroWorkResources,
                zeroWorkPersistence,
                zeroWorkWorld,
                zeroWorkPersistence.replayStepBudgetPerFrame
            );
            submitCommandBufferAndWait(recoveryCommandBuffer);
            render::simulation::commitPendingReplaySubmission(zeroWorkPersistence);
        }
        const bool completedAfterRecovery = render::simulation::completePendingArrivalProbeIfReady(
            zeroWorkResources, zeroWorkPersistence, zeroWorkWorld
        );
        std::vector<engine::gpu::GpuSurfaceCellState> recoveredZeroWorkSurfaceStates;
        std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> recoveredZeroWorkBoundaryLedger{};
        const bool downloadedRecovered =
            render::simulation::downloadActiveSurfaceStates(zeroWorkResources, recoveredZeroWorkSurfaceStates) &&
            render::simulation::downloadSurfaceBoundaryLedger(zeroWorkResources, recoveredZeroWorkBoundaryLedger);
        render::simulation::releaseGpuSimulationResources(zeroWorkResources);

        if (!completedAfterRecovery ||
            !downloadedRecovered ||
            zeroWorkPersistence.replayState.isActive ||
            zeroWorkPersistence.replayState.awaitingArrivalProbe ||
            zeroWorkPersistence.replayState.hasDepartureBoundaryLedger ||
            zeroWorkWorld.pendingSurfaceTransition.isReplayInProgress ||
            zeroWorkWorld.activeViewMode != engine::camera::ViewMode::SurfaceVoxels) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#107 P2 zero-work recovery completion): completed=%d downloaded=%d active=%d view=%d\n",
                completedAfterRecovery ? 1 : 0,
                downloadedRecovered ? 1 : 0,
                zeroWorkPersistence.replayState.isActive ? 1 : 0,
                static_cast<int>(zeroWorkWorld.activeViewMode)
            );
            return false;
        }
        if (!verifyAllDomainsBitIdentical(
                "zero-replay-work branch",
                expectedZeroWorkSurfaceStates,
                recoveredZeroWorkSurfaceStates,
                expectedZeroWorkBoundaryLedger,
                recoveredZeroWorkBoundaryLedger
            )) {
            return false;
        }
        std::printf(
            "[test-gpu] #107 P2 Path B zero-replay-work ledger upload failure & retry: deferred=1 | retryBitExact=1 (D0..D3 events=%.0f/%.0f/%.0f/%.0f)\n",
            recoveredZeroWorkBoundaryLedger[0].accountingEventCount,
            recoveredZeroWorkBoundaryLedger[1].accountingEventCount,
            recoveredZeroWorkBoundaryLedger[2].accountingEventCount,
            recoveredZeroWorkBoundaryLedger[3].accountingEventCount
        );
    }

    // Branch 3 (#107 P2 production GpuSimulationEngine trackSubmittedFence(nullptr) rollback):
    // Seed 42, 1 live Metal step, pause, 240 frames @ 25 km/s flight, LRU eviction, Path B return through
    // the production GpuSimulationEngine facade. Cancel both a mid-replay shift batch (verifying surface
    // buffer index and remainder rollback) and the checkpoint-reaching departure-ledger batch via
    // SDL_CancelGPUCommandBuffer + trackSubmittedFence(nullptr, false), verify landing stays deferred in
    // OrbitalGlobe, then retry with real fences and verify bit-exact parity against a clean Path B landing.
    {
        auto prepareEvictedPathBReturn = [&](
            render::simulation::GpuSimulationEngine& simulationEngine,
            engine::world::SimulationWorldState& simulationWorld,
            std::vector<engine::gpu::GpuSurfaceCellState>& outDepartedSurfaceStates,
            std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>& outDepartedBoundaryLedger
        ) -> bool {
            simulationWorld = engine::world::createInitialSimulationWorld(42ULL);
            simulationWorld.isSimulationPaused = false;
            engine::world::switchActiveViewMode(simulationWorld, engine::camera::ViewMode::SurfaceVoxels);
            simulationWorld.cameraState.isWalkModeEnabled = false;
            simulationWorld.cameraState.surfacePositionMeters.y = 5000.0f;
            if (!simulationEngine.initialize(graphicsDevice, simulationWorld)) {
                return false;
            }

            {
                const double consumedStepDeltaSeconds =
                    engine::world::consumeFrameSimulationDeltaSeconds(simulationWorld, 1.0 / 60.0);
                SDL_GPUCommandBuffer* stepCommandBuffer =
                    SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                simulationEngine.dispatchFrameSimulation(
                    stepCommandBuffer,
                    simulationWorld,
                    consumedStepDeltaSeconds,
                    simulationWorld.cameraState.surfacePositionMeters,
                    glm::vec3{0.0f, -1.0f, 0.0f},
                    false
                );
                SDL_GPUFence* stepFence = SDL_SubmitGPUCommandBufferAndAcquireFence(stepCommandBuffer);
                if (stepFence != nullptr) {
                    SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &stepFence, 1U);
                }
                simulationEngine.trackSubmittedFence(stepFence, false);
            }
            if (simulationWorld.completedSimulationSteps != 1ULL) {
                return false;
            }
            simulationWorld.isSimulationPaused = true;

            const float stepMetersPerFrame = 25000.0f / 60.0f;
            for (int frameIndex = 0; frameIndex < 240; ++frameIndex) {
                engine::world::moveSurfaceCameraAndReanchor(simulationWorld, stepMetersPerFrame, 0.0f, 0.0f);
                SDL_GPUCommandBuffer* flightCommandBuffer =
                    SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                simulationEngine.dispatchFrameSimulation(
                    flightCommandBuffer,
                    simulationWorld,
                    0.0,
                    simulationWorld.cameraState.surfacePositionMeters,
                    glm::vec3{0.0f, -1.0f, 0.0f},
                    false
                );
                SDL_GPUFence* flightFence = SDL_SubmitGPUCommandBufferAndAcquireFence(flightCommandBuffer);
                simulationEngine.trackSubmittedFence(flightFence, false);
            }
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

            const auto flownEndpointDirection = simulationWorld.surfaceAnchor.anchorDirection;
            if (!simulationEngine.downloadActiveSurfaceStates(outDepartedSurfaceStates) ||
                !simulationEngine.downloadSurfaceBoundaryLedger(outDepartedBoundaryLedger)) {
                return false;
            }

            for (const auto& distantDirection : distantEvictionDirections) {
                engine::world::switchActiveViewMode(simulationWorld, engine::camera::ViewMode::OrbitalGlobe);
                engine::world::landAtPlanetDirection(simulationWorld, distantDirection);
                simulationEngine.preparePendingSurfaceTransition(simulationWorld);
            }

            engine::world::switchActiveViewMode(simulationWorld, engine::camera::ViewMode::OrbitalGlobe);
            engine::world::landAtPlanetDirection(simulationWorld, flownEndpointDirection);
            simulationEngine.preparePendingSurfaceTransition(simulationWorld);
            return simulationEngine.isSurfaceTransitionInProgress() &&
                   simulationWorld.activeViewMode == engine::camera::ViewMode::OrbitalGlobe;
        };

        render::simulation::GpuSimulationEngine cleanEngine;
        engine::world::SimulationWorldState cleanWorld{};
        std::vector<engine::gpu::GpuSurfaceCellState> cleanDepartedSurfaceStates;
        std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
            cleanDepartedBoundaryLedger{};
        if (!prepareEvictedPathBReturn(
                cleanEngine, cleanWorld, cleanDepartedSurfaceStates, cleanDepartedBoundaryLedger
            )) {
            std::fprintf(stderr, "[test-gpu] FAILED (#107 P2 engine rollback): clean Path B setup failed.\n");
            cleanEngine.shutdown();
            return false;
        }
        int cleanReplayFrames = 0;
        while (cleanEngine.isSurfaceTransitionInProgress() && cleanReplayFrames < 100) {
            cleanEngine.preparePendingSurfaceTransition(cleanWorld);
            if (!cleanEngine.isSurfaceTransitionInProgress()) {
                break;
            }
            SDL_GPUCommandBuffer* replayCommandBuffer =
                SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            cleanEngine.dispatchFrameSimulation(
                replayCommandBuffer,
                cleanWorld,
                0.0,
                cleanWorld.cameraState.surfacePositionMeters,
                glm::vec3{0.0f, -1.0f, 0.0f},
                false
            );
            SDL_GPUFence* replayFence = SDL_SubmitGPUCommandBufferAndAcquireFence(replayCommandBuffer);
            cleanEngine.trackSubmittedFence(replayFence, false);
            cleanReplayFrames += 1;
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        cleanEngine.pollCompletedReadbacks(cleanWorld, true);
        const std::size_t cleanRemainingRetiredFences = cleanEngine.pendingRetiredSubmissionFenceCount();
        std::vector<engine::gpu::GpuSurfaceCellState> cleanLandedSurfaceStates;
        std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
            cleanLandedBoundaryLedger{};
        const bool cleanDownloaded =
            cleanRemainingRetiredFences == 0U &&
            !cleanEngine.isSurfaceTransitionInProgress() &&
            cleanWorld.activeViewMode == engine::camera::ViewMode::SurfaceVoxels &&
            cleanEngine.downloadActiveSurfaceStates(cleanLandedSurfaceStates) &&
            cleanEngine.downloadSurfaceBoundaryLedger(cleanLandedBoundaryLedger);
        cleanEngine.shutdown();
        if (!cleanDownloaded ||
            cleanLandedBoundaryLedger[3].accountingEventCount != 242.0f ||
            readSurfaceShiftedRadiatedEnthalpyKelvinCubicMeters(cleanLandedBoundaryLedger[3]) >= -1.0f) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#107 P2 engine rollback): clean Path B landing did not complete cleanly (downloaded=%d retiredFences=%zu D3 events=%.0f rad=%.3f).\n",
                cleanDownloaded ? 1 : 0,
                cleanRemainingRetiredFences,
                cleanLandedBoundaryLedger[3].accountingEventCount,
                readSurfaceShiftedRadiatedEnthalpyKelvinCubicMeters(cleanLandedBoundaryLedger[3])
            );
            return false;
        }
        if (!verifyAllDomainsBitIdentical(
                "clean Path B landing vs departed surface",
                cleanDepartedSurfaceStates,
                cleanLandedSurfaceStates,
                cleanDepartedBoundaryLedger,
                cleanLandedBoundaryLedger
            )) {
            return false;
        }

        // Execute multiple independent cancelled-submission Path B recovery runs with escalating
        // mid-replay and repeated checkpoint cancellations so rapid async fence submission/retirement
        // is verified bit-identically across all 4 domains (events, volume, enthalpy, radiative sum) (#107).
        struct CancelledPathBSchedule {
            int requiredMidReplayCancels = 1;
            int requiredCheckpointCancels = 1;
            std::array<int, 3> midReplayCancelAttempts{-1, -1, -1};
        };
        constexpr std::array<CancelledPathBSchedule, 3> cancelledPathBSchedules = {{
            {1, 1, {2, -1, -1}},
            {2, 2, {1, 5, -1}},
            {3, 2, {0, 4, 9}},
        }};

        int lastRecoveredReplayFrames = 0;
        std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
            lastRecoveredBoundaryLedger{};
        for (std::size_t iterationIndex = 0U; iterationIndex < cancelledPathBSchedules.size(); ++iterationIndex) {
            const CancelledPathBSchedule& schedule = cancelledPathBSchedules[iterationIndex];
            render::simulation::GpuSimulationEngine cancelledSubmissionEngine;
            engine::world::SimulationWorldState cancelledSubmissionWorld{};
            std::vector<engine::gpu::GpuSurfaceCellState> cancelledDepartedSurfaceStates;
            std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
                cancelledDepartedBoundaryLedger{};
            if (!prepareEvictedPathBReturn(
                    cancelledSubmissionEngine,
                    cancelledSubmissionWorld,
                    cancelledDepartedSurfaceStates,
                    cancelledDepartedBoundaryLedger
                )) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#107 P2 engine rollback iter=%zu): fault-injected Path B setup failed.\n",
                    iterationIndex
                );
                cancelledSubmissionEngine.shutdown();
                return false;
            }

            int completedMidReplayCancels = 0;
            int completedCheckpointCancels = 0;
            int recoveredReplayFrames = 0;
            while (cancelledSubmissionEngine.isSurfaceTransitionInProgress() && recoveredReplayFrames < 140) {
                cancelledSubmissionEngine.preparePendingSurfaceTransition(cancelledSubmissionWorld);
                if (!cancelledSubmissionEngine.isSurfaceTransitionInProgress()) {
                    break;
                }
                const SDL_GPUBuffer* preBatchSurfaceBuffer = cancelledSubmissionEngine.activeSurfaceCellStateBuffer();
                const glm::vec4 preBatchRemainderEastMeters = cancelledSubmissionEngine.domainShiftRemainderEastMeters();
                const glm::vec4 preBatchRemainderNorthMeters = cancelledSubmissionEngine.domainShiftRemainderNorthMeters();

                SDL_GPUCommandBuffer* replayCommandBuffer =
                    SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                cancelledSubmissionEngine.dispatchFrameSimulation(
                    replayCommandBuffer,
                    cancelledSubmissionWorld,
                    0.0,
                    cancelledSubmissionWorld.cameraState.surfacePositionMeters,
                    glm::vec3{0.0f, -1.0f, 0.0f},
                    false
                );

                const bool shouldCancelMidReplay =
                    completedMidReplayCancels < schedule.requiredMidReplayCancels &&
                    recoveredReplayFrames == schedule.midReplayCancelAttempts[static_cast<std::size_t>(completedMidReplayCancels)];
                if (shouldCancelMidReplay) {
                    SDL_CancelGPUCommandBuffer(replayCommandBuffer);
                    cancelledSubmissionEngine.trackSubmittedFence(nullptr, false);
                    cancelledSubmissionEngine.preparePendingSurfaceTransition(cancelledSubmissionWorld);
                    const bool surfaceBufferRestored =
                        cancelledSubmissionEngine.activeSurfaceCellStateBuffer() == preBatchSurfaceBuffer;
                    const bool remaindersRestored =
                        cancelledSubmissionEngine.domainShiftRemainderEastMeters() == preBatchRemainderEastMeters &&
                        cancelledSubmissionEngine.domainShiftRemainderNorthMeters() == preBatchRemainderNorthMeters;
                    if (!surfaceBufferRestored ||
                        !remaindersRestored ||
                        !cancelledSubmissionEngine.isSurfaceTransitionInProgress() ||
                        cancelledSubmissionWorld.activeViewMode != engine::camera::ViewMode::OrbitalGlobe) {
                        std::fprintf(
                            stderr,
                            "[test-gpu] FAILED (#107 P2 engine mid-replay cancel iter=%zu): bufferRestored=%d remaindersRestored=%d active=%d view=%d\n",
                            iterationIndex,
                            surfaceBufferRestored ? 1 : 0,
                            remaindersRestored ? 1 : 0,
                            cancelledSubmissionEngine.isSurfaceTransitionInProgress() ? 1 : 0,
                            static_cast<int>(cancelledSubmissionWorld.activeViewMode)
                        );
                        cancelledSubmissionEngine.shutdown();
                        return false;
                    }
                    completedMidReplayCancels += 1;
                    recoveredReplayFrames += 1;
                    continue;
                }

                if (completedCheckpointCancels < schedule.requiredCheckpointCancels &&
                    cancelledSubmissionWorld.pendingSurfaceTransition.replayProgressFraction >= 0.989) {
                    // Verify arrival cannot finalize while the final batch is still unsubmitted.
                    cancelledSubmissionEngine.preparePendingSurfaceTransition(cancelledSubmissionWorld);
                    const bool stayedDeferredBeforeCommit =
                        cancelledSubmissionEngine.isSurfaceTransitionInProgress() &&
                        cancelledSubmissionWorld.activeViewMode == engine::camera::ViewMode::OrbitalGlobe;

                    // Cancel this exact checkpoint-reaching command buffer and report failed submission via trackSubmittedFence(nullptr).
                    SDL_CancelGPUCommandBuffer(replayCommandBuffer);
                    cancelledSubmissionEngine.trackSubmittedFence(nullptr, false);
                    cancelledSubmissionEngine.preparePendingSurfaceTransition(cancelledSubmissionWorld);

                    const bool stayedDeferredAfterCancel =
                        cancelledSubmissionEngine.isSurfaceTransitionInProgress() &&
                        cancelledSubmissionWorld.activeViewMode == engine::camera::ViewMode::OrbitalGlobe &&
                        cancelledSubmissionWorld.pendingSurfaceTransition.isReplayInProgress &&
                        cancelledSubmissionWorld.pendingSurfaceTransition.replayProgressFraction < 0.985 &&
                        cancelledSubmissionEngine.activeSurfaceCellStateBuffer() == preBatchSurfaceBuffer &&
                        cancelledSubmissionEngine.domainShiftRemainderEastMeters() == preBatchRemainderEastMeters &&
                        cancelledSubmissionEngine.domainShiftRemainderNorthMeters() == preBatchRemainderNorthMeters;
                    if (!stayedDeferredBeforeCommit || !stayedDeferredAfterCancel) {
                        std::fprintf(
                            stderr,
                            "[test-gpu] FAILED (#107 P2 engine checkpoint cancel iter=%zu): beforeCommit=%d afterCancel=%d active=%d view=%d progress=%.4f\n",
                            iterationIndex,
                            stayedDeferredBeforeCommit ? 1 : 0,
                            stayedDeferredAfterCancel ? 1 : 0,
                            cancelledSubmissionEngine.isSurfaceTransitionInProgress() ? 1 : 0,
                            static_cast<int>(cancelledSubmissionWorld.activeViewMode),
                            cancelledSubmissionWorld.pendingSurfaceTransition.replayProgressFraction
                        );
                        cancelledSubmissionEngine.shutdown();
                        return false;
                    }
                    completedCheckpointCancels += 1;
                    recoveredReplayFrames += 1;
                    continue;
                }

                SDL_GPUFence* replayFence = SDL_SubmitGPUCommandBufferAndAcquireFence(replayCommandBuffer);
                cancelledSubmissionEngine.trackSubmittedFence(replayFence, false);
                recoveredReplayFrames += 1;
            }
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            cancelledSubmissionEngine.pollCompletedReadbacks(cancelledSubmissionWorld, true);
            const std::size_t remainingRetiredFences = cancelledSubmissionEngine.pendingRetiredSubmissionFenceCount();

            std::vector<engine::gpu::GpuSurfaceCellState> recoveredEngineSurfaceStates;
            std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
                recoveredEngineBoundaryLedger{};
            const bool recoveredDownloaded =
                remainingRetiredFences == 0U &&
                completedMidReplayCancels == schedule.requiredMidReplayCancels &&
                completedCheckpointCancels == schedule.requiredCheckpointCancels &&
                !cancelledSubmissionEngine.isSurfaceTransitionInProgress() &&
                cancelledSubmissionWorld.activeViewMode == engine::camera::ViewMode::SurfaceVoxels &&
                cancelledSubmissionEngine.downloadActiveSurfaceStates(recoveredEngineSurfaceStates) &&
                cancelledSubmissionEngine.downloadSurfaceBoundaryLedger(recoveredEngineBoundaryLedger);
            cancelledSubmissionEngine.shutdown();

            bool allDomainLedgersPopulated = true;
            for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
                if (recoveredEngineBoundaryLedger[domainIndex].accountingEventCount !=
                    cleanLandedBoundaryLedger[domainIndex].accountingEventCount ||
                    recoveredEngineBoundaryLedger[domainIndex].accountingEventCount <= 0.0f) {
                    allDomainLedgersPopulated = false;
                }
            }

            if (!recoveredDownloaded ||
                !allDomainLedgersPopulated ||
                recoveredEngineBoundaryLedger[3].accountingEventCount != 242.0f ||
                readSurfaceShiftedRadiatedEnthalpyKelvinCubicMeters(recoveredEngineBoundaryLedger[3]) >= -1.0f) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#107 P2 engine cancelled-submission recovery iter=%zu): downloaded=%d retiredFences=%zu midCancel=%d/%d checkpointCancel=%d/%d D0..D3 events=%.0f/%.0f/%.0f/%.0f D3(H=%.6e, rad=%.3f)\n",
                    iterationIndex,
                    recoveredDownloaded ? 1 : 0,
                    remainingRetiredFences,
                    completedMidReplayCancels,
                    schedule.requiredMidReplayCancels,
                    completedCheckpointCancels,
                    schedule.requiredCheckpointCancels,
                    recoveredEngineBoundaryLedger[0].accountingEventCount,
                    recoveredEngineBoundaryLedger[1].accountingEventCount,
                    recoveredEngineBoundaryLedger[2].accountingEventCount,
                    recoveredEngineBoundaryLedger[3].accountingEventCount,
                    readSurfaceBoundaryEnthalpyKelvinCubicMeters(recoveredEngineBoundaryLedger[3]),
                    readSurfaceShiftedRadiatedEnthalpyKelvinCubicMeters(recoveredEngineBoundaryLedger[3])
                );
                return false;
            }
            if (!verifyAllDomainsBitIdentical(
                    "engine cancelled-submission vs clean Path B landing",
                    cleanLandedSurfaceStates,
                    recoveredEngineSurfaceStates,
                    cleanLandedBoundaryLedger,
                    recoveredEngineBoundaryLedger
                ) ||
                !verifyAllDomainsBitIdentical(
                    "engine cancelled-submission vs departed surface",
                    cancelledDepartedSurfaceStates,
                    recoveredEngineSurfaceStates,
                    cancelledDepartedBoundaryLedger,
                    recoveredEngineBoundaryLedger
                )) {
                return false;
            }
            lastRecoveredReplayFrames = recoveredReplayFrames;
            lastRecoveredBoundaryLedger = recoveredEngineBoundaryLedger;
        }
        std::printf(
            "[test-gpu] #107 P2 GpuSimulationEngine trackSubmittedFence(nullptr) rollback (3 iterations, up to 3 mid-cancels + 2 checkpoint-cancels): lastFrames=%d (clean=%d) | bitExactVsClean=1 | D0..D3 events=%.0f/%.0f/%.0f/%.0f (D3 H=%.6e, rad=%.3f)\n",
            lastRecoveredReplayFrames,
            cleanReplayFrames,
            lastRecoveredBoundaryLedger[0].accountingEventCount,
            lastRecoveredBoundaryLedger[1].accountingEventCount,
            lastRecoveredBoundaryLedger[2].accountingEventCount,
            lastRecoveredBoundaryLedger[3].accountingEventCount,
            readSurfaceBoundaryEnthalpyKelvinCubicMeters(lastRecoveredBoundaryLedger[3]),
            readSurfaceShiftedRadiatedEnthalpyKelvinCubicMeters(lastRecoveredBoundaryLedger[3])
        );

        // Branch 4 (#107 review P2 running-simulation trackSubmittedFence(nullptr) rollback):
        // Execute an unpaused Path B replay with live 1/60 s simulation steps (including a 2-step
        // multi-step command buffer on submittedFrame 3), cancelling a single-step mid-replay batch,
        // a 2-step multi-step batch, and the checkpoint-reaching batch, then verify bit-exact parity
        // against a clean running Path B across planet epoch, all 40,962 planet cells, all 4 surface
        // domains, and boundary ledger.
        constexpr double liveReplayStepDeltaSeconds = 1.0 / 60.0;
        auto runFrameStepsForSubmittedIndex = [](int submittedFrameIndex) noexcept -> int {
            return (submittedFrameIndex == 3) ? 2 : 1;
        };

        render::simulation::GpuSimulationEngine cleanRunningEngine;
        engine::world::SimulationWorldState cleanRunningWorld{};
        std::vector<engine::gpu::GpuSurfaceCellState> cleanRunningDepartedSurface;
        std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
            cleanRunningDepartedLedger{};
        if (!prepareEvictedPathBReturn(
                cleanRunningEngine, cleanRunningWorld, cleanRunningDepartedSurface, cleanRunningDepartedLedger
            )) {
            std::fprintf(stderr, "[test-gpu] FAILED (#107 review P2 running rollback): clean setup failed.\n");
            cleanRunningEngine.shutdown();
            return false;
        }
        int cleanRunningSubmittedFrames = 0;
        while (cleanRunningEngine.isSurfaceTransitionInProgress() && cleanRunningSubmittedFrames < 120) {
            cleanRunningEngine.preparePendingSurfaceTransition(cleanRunningWorld);
            if (!cleanRunningEngine.isSurfaceTransitionInProgress()) {
                break;
            }
            const int stepCountThisFrame = runFrameStepsForSubmittedIndex(cleanRunningSubmittedFrames);
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            for (int stepIndex = 0; stepIndex < stepCountThisFrame; ++stepIndex) {
                cleanRunningWorld.elapsedSimulationSeconds += liveReplayStepDeltaSeconds;
                cleanRunningWorld.completedSimulationSteps += 1ULL;
                cleanRunningEngine.dispatchFrameSimulation(
                    commandBuffer,
                    cleanRunningWorld,
                    liveReplayStepDeltaSeconds,
                    cleanRunningWorld.cameraState.surfacePositionMeters,
                    glm::vec3{0.0f, -1.0f, 0.0f},
                    false
                );
            }
            SDL_GPUFence* frameFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
            cleanRunningEngine.trackSubmittedFence(frameFence, false, &cleanRunningWorld);
            ++cleanRunningSubmittedFrames;
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        std::vector<engine::gpu::GpuPlanetCellState> cleanRunningGpuPlanetStates;
        std::vector<engine::gpu::GpuPlanetMantleLayerState> cleanRunningGpuMantleStates;
        std::vector<engine::gpu::GpuSurfaceCellState> cleanRunningSurfaceStates;
        std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
            cleanRunningBoundaryLedger{};
        const bool cleanRunningSynced =
            !cleanRunningEngine.isSurfaceTransitionInProgress() &&
            cleanRunningWorld.activeViewMode == engine::camera::ViewMode::SurfaceVoxels &&
            cleanRunningEngine.syncCurrentPlanetStateBlocking(cleanRunningWorld) &&
            cleanRunningEngine.downloadActivePlanetAndMantleStates(
                cleanRunningGpuPlanetStates, cleanRunningGpuMantleStates
            ) &&
            cleanRunningEngine.downloadActiveSurfaceStates(cleanRunningSurfaceStates) &&
            cleanRunningEngine.downloadSurfaceBoundaryLedger(cleanRunningBoundaryLedger);
        cleanRunningEngine.shutdown();
        if (!cleanRunningSynced) {
            std::fprintf(stderr, "[test-gpu] FAILED (#107 review P2 running rollback): clean running Path B did not complete.\n");
            return false;
        }

        render::simulation::GpuSimulationEngine cancelledRunningEngine;
        engine::world::SimulationWorldState cancelledRunningWorld{};
        std::vector<engine::gpu::GpuSurfaceCellState> cancelledRunningDepartedSurface;
        std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
            cancelledRunningDepartedLedger{};
        if (!prepareEvictedPathBReturn(
                cancelledRunningEngine,
                cancelledRunningWorld,
                cancelledRunningDepartedSurface,
                cancelledRunningDepartedLedger
            )) {
            std::fprintf(stderr, "[test-gpu] FAILED (#107 review P2 running rollback): fault setup failed.\n");
            cancelledRunningEngine.shutdown();
            return false;
        }
        bool cancelledSingleStepBatch = false;
        bool cancelledMultiStepBatch = false;
        bool cancelledRunningCheckpointBatch = false;
        int cancelledRunningSubmittedFrames = 0;
        int totalRunningAttempts = 0;
        while (cancelledRunningEngine.isSurfaceTransitionInProgress() && totalRunningAttempts < 140) {
            cancelledRunningEngine.preparePendingSurfaceTransition(cancelledRunningWorld);
            if (!cancelledRunningEngine.isSurfaceTransitionInProgress()) {
                break;
            }
            const SDL_GPUBuffer* preBatchPlanetBuffer = cancelledRunningEngine.activePlanetCellStateBuffer();
            const SDL_GPUBuffer* preBatchSurfaceBuffer = cancelledRunningEngine.activeSurfaceCellStateBuffer();
            const glm::vec4 preBatchRemainderEast = cancelledRunningEngine.domainShiftRemainderEastMeters();
            const glm::vec4 preBatchRemainderNorth = cancelledRunningEngine.domainShiftRemainderNorthMeters();
            const double preBatchElapsedSeconds = cancelledRunningWorld.elapsedSimulationSeconds;
            const std::uint64_t preBatchCompletedSteps = cancelledRunningWorld.completedSimulationSteps;

            const int stepCountThisFrame = runFrameStepsForSubmittedIndex(cancelledRunningSubmittedFrames);
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            for (int stepIndex = 0; stepIndex < stepCountThisFrame; ++stepIndex) {
                cancelledRunningWorld.elapsedSimulationSeconds += liveReplayStepDeltaSeconds;
                cancelledRunningWorld.completedSimulationSteps += 1ULL;
                cancelledRunningEngine.dispatchFrameSimulation(
                    commandBuffer,
                    cancelledRunningWorld,
                    liveReplayStepDeltaSeconds,
                    cancelledRunningWorld.cameraState.surfacePositionMeters,
                    glm::vec3{0.0f, -1.0f, 0.0f},
                    false
                );
            }

            const bool shouldCancelSingleStep =
                (!cancelledSingleStepBatch && cancelledRunningSubmittedFrames == 2);
            const bool shouldCancelMultiStep =
                (!cancelledMultiStepBatch && cancelledRunningSubmittedFrames == 3);
            const bool shouldCancelCheckpoint =
                (!cancelledRunningCheckpointBatch &&
                 cancelledSingleStepBatch &&
                 cancelledMultiStepBatch &&
                 cancelledRunningWorld.pendingSurfaceTransition.replayProgressFraction >= 0.989);
            if (shouldCancelSingleStep || shouldCancelMultiStep || shouldCancelCheckpoint) {
                SDL_CancelGPUCommandBuffer(commandBuffer);
                cancelledRunningEngine.trackSubmittedFence(nullptr, false, &cancelledRunningWorld);
                cancelledRunningEngine.preparePendingSurfaceTransition(cancelledRunningWorld);

                const bool hostClockRestored =
                    (cancelledRunningWorld.completedSimulationSteps == preBatchCompletedSteps) &&
                    (std::abs(cancelledRunningWorld.elapsedSimulationSeconds - preBatchElapsedSeconds) < 1.0e-12);
                const bool firstCancelExactThreeSteps =
                    !shouldCancelSingleStep ||
                    (cancelledRunningWorld.completedSimulationSteps == 3ULL &&
                     std::abs(cancelledRunningWorld.elapsedSimulationSeconds - 0.05) < 1.0e-12);
                const bool planetBufferRestored =
                    cancelledRunningEngine.activePlanetCellStateBuffer() == preBatchPlanetBuffer;
                const bool surfaceBufferRestored =
                    cancelledRunningEngine.activeSurfaceCellStateBuffer() == preBatchSurfaceBuffer;
                const bool remaindersRestored =
                    cancelledRunningEngine.domainShiftRemainderEastMeters() == preBatchRemainderEast &&
                    cancelledRunningEngine.domainShiftRemainderNorthMeters() == preBatchRemainderNorth;
                if (!hostClockRestored ||
                    !firstCancelExactThreeSteps ||
                    !planetBufferRestored ||
                    !surfaceBufferRestored ||
                    !remaindersRestored ||
                    !cancelledRunningEngine.isSurfaceTransitionInProgress() ||
                    cancelledRunningWorld.activeViewMode != engine::camera::ViewMode::OrbitalGlobe) {
                    std::fprintf(
                        stderr,
                        "[test-gpu] FAILED (#107 review P2 running cancel frame=%d steps=%d): "
                        "hostClock=%d firstCancelThreeSteps=%d elapsed=%.6f/%.6f completedSteps=%llu/%llu "
                        "planetBuffer=%d surfaceBuffer=%d remainders=%d active=%d\n",
                        cancelledRunningSubmittedFrames,
                        stepCountThisFrame,
                        hostClockRestored ? 1 : 0,
                        firstCancelExactThreeSteps ? 1 : 0,
                        cancelledRunningWorld.elapsedSimulationSeconds,
                        preBatchElapsedSeconds,
                        static_cast<unsigned long long>(cancelledRunningWorld.completedSimulationSteps),
                        static_cast<unsigned long long>(preBatchCompletedSteps),
                        planetBufferRestored ? 1 : 0,
                        surfaceBufferRestored ? 1 : 0,
                        remaindersRestored ? 1 : 0,
                        cancelledRunningEngine.isSurfaceTransitionInProgress() ? 1 : 0
                    );
                    cancelledRunningEngine.shutdown();
                    return false;
                }
                if (shouldCancelSingleStep) {
                    cancelledSingleStepBatch = true;
                } else if (shouldCancelMultiStep) {
                    cancelledMultiStepBatch = true;
                } else {
                    cancelledRunningCheckpointBatch = true;
                }
                ++totalRunningAttempts;
                continue;
            }

            SDL_GPUFence* frameFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
            cancelledRunningEngine.trackSubmittedFence(frameFence, false, &cancelledRunningWorld);
            ++cancelledRunningSubmittedFrames;
            ++totalRunningAttempts;
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

        std::vector<engine::gpu::GpuPlanetCellState> cancelledRunningGpuPlanetStates;
        std::vector<engine::gpu::GpuPlanetMantleLayerState> cancelledRunningGpuMantleStates;
        std::vector<engine::gpu::GpuSurfaceCellState> cancelledRunningSurfaceStates;
        std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
            cancelledRunningBoundaryLedger{};
        const bool cancelledRunningSynced =
            cancelledSingleStepBatch &&
            cancelledMultiStepBatch &&
            cancelledRunningCheckpointBatch &&
            !cancelledRunningEngine.isSurfaceTransitionInProgress() &&
            cancelledRunningWorld.activeViewMode == engine::camera::ViewMode::SurfaceVoxels &&
            cancelledRunningEngine.syncCurrentPlanetStateBlocking(cancelledRunningWorld) &&
            cancelledRunningEngine.downloadActivePlanetAndMantleStates(
                cancelledRunningGpuPlanetStates, cancelledRunningGpuMantleStates
            ) &&
            cancelledRunningEngine.downloadActiveSurfaceStates(cancelledRunningSurfaceStates) &&
            cancelledRunningEngine.downloadSurfaceBoundaryLedger(cancelledRunningBoundaryLedger);
        cancelledRunningEngine.shutdown();

        const auto& cleanPlanet = cleanRunningWorld.currentPlanetState;
        const auto& recoveredPlanet = cancelledRunningWorld.currentPlanetState;
        // 1 initial step + 23 single-step frames + 1 two-step frame (frame 3, sharing one 5-event replay
        // budget across both microsteps, #130) = 24 submitted frames and 26 completed steps (26/60 s).
        const bool hostClockMatchesExact =
            (cleanRunningWorld.completedSimulationSteps == cancelledRunningWorld.completedSimulationSteps) &&
            (cancelledRunningWorld.completedSimulationSteps == 26ULL) &&
            (std::abs(cleanRunningWorld.elapsedSimulationSeconds - cancelledRunningWorld.elapsedSimulationSeconds) < 1.0e-12) &&
            (std::abs(cancelledRunningWorld.elapsedSimulationSeconds - (26.0 / 60.0)) < 1.0e-12);
        const bool planetEpochMatches =
            (cleanRunningSubmittedFrames == cancelledRunningSubmittedFrames) &&
            (cleanPlanet.completedStepCount == recoveredPlanet.completedStepCount) &&
            (std::abs(cleanPlanet.elapsedTimeSeconds - recoveredPlanet.elapsedTimeSeconds) < 1.0e-12);
        const bool gpuPlanetAndMantleBuffersBitExact =
            (cleanRunningGpuPlanetStates.size() == cancelledRunningGpuPlanetStates.size()) &&
            (cleanRunningGpuMantleStates.size() == cancelledRunningGpuMantleStates.size()) &&
            !cleanRunningGpuPlanetStates.empty() &&
            !cleanRunningGpuMantleStates.empty() &&
            (std::memcmp(
                 cleanRunningGpuPlanetStates.data(),
                 cancelledRunningGpuPlanetStates.data(),
                 cleanRunningGpuPlanetStates.size() * sizeof(engine::gpu::GpuPlanetCellState)
             ) == 0) &&
            (std::memcmp(
                 cleanRunningGpuMantleStates.data(),
                 cancelledRunningGpuMantleStates.data(),
                 cleanRunningGpuMantleStates.size() * sizeof(engine::gpu::GpuPlanetMantleLayerState)
             ) == 0);
        const bool planetCellsMatchExact =
            gpuPlanetAndMantleBuffersBitExact &&
            (cleanPlanet.fluidDepthMeters == recoveredPlanet.fluidDepthMeters) &&
            (cleanPlanet.temperatureKelvin == recoveredPlanet.temperatureKelvin) &&
            (cleanPlanet.depthTemperatureProduct == recoveredPlanet.depthTemperatureProduct) &&
            (cleanPlanet.solidFraction == recoveredPlanet.solidFraction) &&
            (cleanPlanet.cellMaterialIdentifiers == recoveredPlanet.cellMaterialIdentifiers) &&
            (cleanPlanet.cumulativeRadiatedDepthTemperature == recoveredPlanet.cumulativeRadiatedDepthTemperature) &&
            (cleanPlanet.mantleTemperatureDeltaKelvin == recoveredPlanet.mantleTemperatureDeltaKelvin);

        if (!cancelledRunningSynced || !hostClockMatchesExact || !planetEpochMatches || !planetCellsMatchExact) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#107 review P2 running Path B parity): synced=%d single=%d multi=%d checkpoint=%d "
                "hostClock=%d hostSteps=%llu/%llu hostElapsed=%.6f/%.6f frames=%d/%d planetSteps=%llu/%llu "
                "planetElapsed=%.6f/%.6f planetAndMantleBitExact=%d D3events=%.0f/%.0f\n",
                cancelledRunningSynced ? 1 : 0,
                cancelledSingleStepBatch ? 1 : 0,
                cancelledMultiStepBatch ? 1 : 0,
                cancelledRunningCheckpointBatch ? 1 : 0,
                hostClockMatchesExact ? 1 : 0,
                static_cast<unsigned long long>(cancelledRunningWorld.completedSimulationSteps),
                static_cast<unsigned long long>(cleanRunningWorld.completedSimulationSteps),
                cancelledRunningWorld.elapsedSimulationSeconds,
                cleanRunningWorld.elapsedSimulationSeconds,
                cancelledRunningSubmittedFrames,
                cleanRunningSubmittedFrames,
                static_cast<unsigned long long>(recoveredPlanet.completedStepCount),
                static_cast<unsigned long long>(cleanPlanet.completedStepCount),
                recoveredPlanet.elapsedTimeSeconds,
                cleanPlanet.elapsedTimeSeconds,
                planetCellsMatchExact ? 1 : 0,
                cancelledRunningBoundaryLedger[3].accountingEventCount,
                cleanRunningBoundaryLedger[3].accountingEventCount
            );
            return false;
        }
        if (!verifyAllDomainsBitIdentical(
                "running cancelled-submission vs clean running Path B landing",
                cleanRunningSurfaceStates,
                cancelledRunningSurfaceStates,
                cleanRunningBoundaryLedger,
                cancelledRunningBoundaryLedger
            )) {
            return false;
        }
        std::printf(
            "[test-gpu] #107 review P2 running Path B rollback (1-step + 2-step + checkpoint cancel, zero manual clock overrides): "
            "frames=%d hostSteps=%llu hostElapsed=%.6fs planetSteps=%llu | planetAndMantleBitExact=1 surfaceBitExact=1 | "
            "D3 events=%.0f (clean=%.0f)\n",
            cancelledRunningSubmittedFrames,
            static_cast<unsigned long long>(cancelledRunningWorld.completedSimulationSteps),
            cancelledRunningWorld.elapsedSimulationSeconds,
            static_cast<unsigned long long>(recoveredPlanet.completedStepCount),
            cancelledRunningBoundaryLedger[3].accountingEventCount,
            cleanRunningBoundaryLedger[3].accountingEventCount
        );

        // Branch 5 (#107 review P2 desktop beginFrameSubmission + micro-step scheduler rollback):
        // Verify that submission rollback keeps the elapsed time recorded before beginFrameSubmission.
        // Only the attempted debit, manual-step request, clocks, and GPU state roll back.
        {
            render::simulation::GpuSimulationEngine cleanSchedulerEngine;
            engine::world::SimulationWorldState cleanSchedulerWorld = engine::world::createInitialSimulationWorld(42ULL);
            cleanSchedulerWorld.isSimulationPaused = false;
            engine::world::switchActiveViewMode(cleanSchedulerWorld, engine::camera::ViewMode::SurfaceVoxels);
            if (!cleanSchedulerEngine.initialize(graphicsDevice, cleanSchedulerWorld)) {
                std::fprintf(stderr, "[test-gpu] FAILED (#107 review P2 scheduler rollback): clean initialize failed.\n");
                return false;
            }

            render::simulation::GpuSimulationEngine cancelledSchedulerEngine;
            engine::world::SimulationWorldState cancelledSchedulerWorld = engine::world::createInitialSimulationWorld(42ULL);
            cancelledSchedulerWorld.isSimulationPaused = false;
            engine::world::switchActiveViewMode(cancelledSchedulerWorld, engine::camera::ViewMode::SurfaceVoxels);
            if (!cancelledSchedulerEngine.initialize(graphicsDevice, cancelledSchedulerWorld)) {
                cleanSchedulerEngine.shutdown();
                std::fprintf(stderr, "[test-gpu] FAILED (#107 review P2 scheduler rollback): fault initialize failed.\n");
                return false;
            }

            auto runDesktopFrameSequence = [&](
                render::simulation::GpuSimulationEngine& simulationEngine,
                engine::world::SimulationWorldState& worldState,
                double frameDeltaSeconds,
                bool cancelSubmission
            ) -> bool {
                engine::world::accumulateLiveSimulationTime(worldState, frameDeltaSeconds);
                SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                if (commandBuffer == nullptr) {
                    return false;
                }
                const bool simulationReady = simulationEngine.beginFrameSubmission(commandBuffer, worldState);
                const std::uint32_t fixedMicroStepCount = simulationReady
                    ? engine::world::consumeDeterministicMicroStepCount(worldState)
                    : 0U;
                if (fixedMicroStepCount == 0U) {
                    simulationEngine.dispatchFrameSimulation(
                        commandBuffer,
                        worldState,
                        0.0,
                        worldState.cameraState.surfacePositionMeters,
                        glm::vec3{0.0f, -1.0f, 0.0f},
                        false
                    );
                } else {
                    for (std::uint32_t microStepIndex = 0U; microStepIndex < fixedMicroStepCount; ++microStepIndex) {
                        engine::world::advanceWorldSimulationClock(worldState, engine::world::kCanonicalMicroStepSeconds);
                        worldState.completedSimulationSteps += 1ULL;
                        simulationEngine.dispatchFrameSimulation(
                            commandBuffer,
                            worldState,
                            engine::world::kCanonicalMicroStepSeconds,
                            worldState.cameraState.surfacePositionMeters,
                            glm::vec3{0.0f, -1.0f, 0.0f},
                            false
                        );
                    }
                }
                if (cancelSubmission) {
                    SDL_CancelGPUCommandBuffer(commandBuffer);
                    simulationEngine.trackSubmittedFence(nullptr, false, &worldState);
                    return true;
                }
                SDL_GPUFence* frameFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
                simulationEngine.trackSubmittedFence(frameFence, false, &worldState);
                return frameFence != nullptr;
            };

            // A stalled frame has enough time to run four steps and still leave a backlog.
            constexpr double stalledFrameSeconds = 0.25;
            const double expectedRetainedSeconds = cancelledSchedulerWorld.microStepAccumulatorSeconds + stalledFrameSeconds;
            const double preMultiCancelElapsed = cancelledSchedulerWorld.elapsedSimulationSeconds;
            const std::uint64_t preMultiCancelSteps = cancelledSchedulerWorld.completedSimulationSteps;
            if (!runDesktopFrameSequence(cancelledSchedulerEngine, cancelledSchedulerWorld, stalledFrameSeconds, true)) {
                cleanSchedulerEngine.shutdown();
                cancelledSchedulerEngine.shutdown();
                return false;
            }
            const bool multiStepSchedulerRolledBack =
                (cancelledSchedulerWorld.completedSimulationSteps == preMultiCancelSteps) &&
                (std::abs(cancelledSchedulerWorld.elapsedSimulationSeconds - preMultiCancelElapsed) < 1.0e-12) &&
                (std::abs(cancelledSchedulerWorld.microStepAccumulatorSeconds - expectedRetainedSeconds) < 1.0e-12);
            if (!multiStepSchedulerRolledBack) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#107 review P2 scheduler multi-step cancel): steps=%llu/%llu elapsed=%.6f/%.6f accumulator=%.6f/%.6f\n",
                    static_cast<unsigned long long>(cancelledSchedulerWorld.completedSimulationSteps),
                    static_cast<unsigned long long>(preMultiCancelSteps),
                    cancelledSchedulerWorld.elapsedSimulationSeconds,
                    preMultiCancelElapsed,
                    cancelledSchedulerWorld.microStepAccumulatorSeconds,
                    expectedRetainedSeconds
                );
                cleanSchedulerEngine.shutdown();
                cancelledSchedulerEngine.shutdown();
                return false;
            }

            // The retry can consume already-recorded time without receiving the interval again.
            if (!runDesktopFrameSequence(cleanSchedulerEngine, cleanSchedulerWorld, stalledFrameSeconds, false) ||
                !runDesktopFrameSequence(cancelledSchedulerEngine, cancelledSchedulerWorld, 0.0, false)) {
                cleanSchedulerEngine.shutdown();
                cancelledSchedulerEngine.shutdown();
                return false;
            }

            // Pause and queue a manual single-step; cancel its command buffer and verify pendingSingleStepCount
            // and microStepAccumulatorSeconds both roll back cleanly before retrying.
            cleanSchedulerWorld.isSimulationPaused = true;
            cleanSchedulerWorld.pendingSingleStepCount = 1U;
            cancelledSchedulerWorld.isSimulationPaused = true;
            cancelledSchedulerWorld.pendingSingleStepCount = 1U;
            const double preSingleCancelAccumulator = cancelledSchedulerWorld.microStepAccumulatorSeconds;
            const double preSingleCancelElapsed = cancelledSchedulerWorld.elapsedSimulationSeconds;
            const std::uint64_t preSingleCancelSteps = cancelledSchedulerWorld.completedSimulationSteps;
            if (!runDesktopFrameSequence(cancelledSchedulerEngine, cancelledSchedulerWorld, 1.0 / 60.0, true)) {
                cleanSchedulerEngine.shutdown();
                cancelledSchedulerEngine.shutdown();
                return false;
            }
            const bool singleStepSchedulerRolledBack =
                (cancelledSchedulerWorld.pendingSingleStepCount == 1U) &&
                (cancelledSchedulerWorld.completedSimulationSteps == preSingleCancelSteps) &&
                (std::abs(cancelledSchedulerWorld.elapsedSimulationSeconds - preSingleCancelElapsed) < 1.0e-12) &&
                (std::abs(cancelledSchedulerWorld.microStepAccumulatorSeconds - preSingleCancelAccumulator) < 1.0e-12);
            if (!singleStepSchedulerRolledBack) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#107 review P2 scheduler single-step cancel): pendingSingleStepCount=%u steps=%llu/%llu accumulator=%.6f/%.6f\n",
                    cancelledSchedulerWorld.pendingSingleStepCount,
                    static_cast<unsigned long long>(cancelledSchedulerWorld.completedSimulationSteps),
                    static_cast<unsigned long long>(preSingleCancelSteps),
                    cancelledSchedulerWorld.microStepAccumulatorSeconds,
                    preSingleCancelAccumulator
                );
                cleanSchedulerEngine.shutdown();
                cancelledSchedulerEngine.shutdown();
                return false;
            }

            if (!runDesktopFrameSequence(cleanSchedulerEngine, cleanSchedulerWorld, 1.0 / 60.0, false) ||
                !runDesktopFrameSequence(cancelledSchedulerEngine, cancelledSchedulerWorld, 1.0 / 60.0, false)) {
                cleanSchedulerEngine.shutdown();
                cancelledSchedulerEngine.shutdown();
                return false;
            }
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

            std::vector<engine::gpu::GpuPlanetCellState> cleanSchedulerPlanetStates;
            std::vector<engine::gpu::GpuPlanetMantleLayerState> cleanSchedulerMantleStates;
            std::vector<engine::gpu::GpuSurfaceCellState> cleanSchedulerSurfaceStates;
            std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
                cleanSchedulerBoundaryLedger{};
            std::vector<engine::gpu::GpuPlanetCellState> cancelledSchedulerPlanetStates;
            std::vector<engine::gpu::GpuPlanetMantleLayerState> cancelledSchedulerMantleStates;
            std::vector<engine::gpu::GpuSurfaceCellState> cancelledSchedulerSurfaceStates;
            std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
                cancelledSchedulerBoundaryLedger{};
            const bool schedulerDownloaded =
                cleanSchedulerEngine.downloadActivePlanetAndMantleStates(cleanSchedulerPlanetStates, cleanSchedulerMantleStates) &&
                cleanSchedulerEngine.downloadActiveSurfaceStates(cleanSchedulerSurfaceStates) &&
                cleanSchedulerEngine.downloadSurfaceBoundaryLedger(cleanSchedulerBoundaryLedger) &&
                cancelledSchedulerEngine.downloadActivePlanetAndMantleStates(cancelledSchedulerPlanetStates, cancelledSchedulerMantleStates) &&
                cancelledSchedulerEngine.downloadActiveSurfaceStates(cancelledSchedulerSurfaceStates) &&
                cancelledSchedulerEngine.downloadSurfaceBoundaryLedger(cancelledSchedulerBoundaryLedger);
            cleanSchedulerEngine.shutdown();
            cancelledSchedulerEngine.shutdown();

            const bool schedulerStateExact =
                schedulerDownloaded &&
                (cleanSchedulerWorld.completedSimulationSteps == cancelledSchedulerWorld.completedSimulationSteps) &&
                (cleanSchedulerWorld.pendingSingleStepCount == cancelledSchedulerWorld.pendingSingleStepCount) &&
                (std::abs(cleanSchedulerWorld.elapsedSimulationSeconds - cancelledSchedulerWorld.elapsedSimulationSeconds) < 1.0e-12) &&
                (std::abs(cleanSchedulerWorld.microStepAccumulatorSeconds - cancelledSchedulerWorld.microStepAccumulatorSeconds) < 1.0e-12) &&
                (std::memcmp(
                     cleanSchedulerPlanetStates.data(),
                     cancelledSchedulerPlanetStates.data(),
                     cleanSchedulerPlanetStates.size() * sizeof(engine::gpu::GpuPlanetCellState)
                 ) == 0) &&
                (std::memcmp(
                     cleanSchedulerMantleStates.data(),
                     cancelledSchedulerMantleStates.data(),
                     cleanSchedulerMantleStates.size() * sizeof(engine::gpu::GpuPlanetMantleLayerState)
                 ) == 0);
            if (!schedulerStateExact ||
                !verifyAllDomainsBitIdentical(
                    "desktop scheduler cancelled-submission vs clean run",
                    cleanSchedulerSurfaceStates,
                    cancelledSchedulerSurfaceStates,
                    cleanSchedulerBoundaryLedger,
                    cancelledSchedulerBoundaryLedger
                )) {
                std::fprintf(stderr, "[test-gpu] FAILED (#107 review P2 desktop scheduler parity).\n");
                return false;
            }
            std::printf(
                "[test-gpu] #107 review P2 desktop beginFrameSubmission scheduler rollback: steps=%llu elapsed=%.6fs "
                "pendingSingleStepCount=%u | planetAndMantleBitExact=1 surfaceBitExact=1\n",
                static_cast<unsigned long long>(cancelledSchedulerWorld.completedSimulationSteps),
                cancelledSchedulerWorld.elapsedSimulationSeconds,
                cancelledSchedulerWorld.pendingSingleStepCount
            );
        }
    }

    return true;
}

bool uploadAdvectionTestMaterialTable(
    const render::device::GraphicsDevice& graphicsDevice,
    const simulation::planet::PlanetConfiguration& configuration,
    const render::simulation::GpuSimulationEngine& simulationEngine,
    std::initializer_list<simulation::material::MaterialIdentifier> inviscidMaterials
) {
    auto materialTable = engine::gpu::buildGpuMaterialParametersTable(configuration);
    for (const auto identifier : inviscidMaterials) {
        const auto thermodynamicMaterial = simulation::material::resolveThermodynamicMaterialIdentifier(identifier);
        auto& material = materialTable[simulation::material::computeGpuMaterialTableIndex(thermodynamicMaterial)];
        // The inverse density here scales dynamic viscosity in the local resistance update.
        // Keep the density, heat capacity, and phase map of the advected column.
        material.inverseReferenceDensity = 0.0f;
        material.basalDragCoefficient = 0.0f;
    }
    const auto byteCount = static_cast<std::uint32_t>(materialTable.size() * sizeof(materialTable.front()));
    const SDL_GPUTransferBufferCreateInfo uploadDescription{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, byteCount, 0U};
    SDL_GPUDevice* gpuDevice = graphicsDevice.deviceHandle();
    SDL_GPUTransferBuffer* uploadBuffer = SDL_CreateGPUTransferBuffer(gpuDevice, &uploadDescription);
    if (uploadBuffer == nullptr) {
        return false;
    }
    const bool uploaded = render::simulation::uploadBufferBlocking(
        gpuDevice, simulationEngine.materialTableBuffer(), uploadBuffer, materialTable.data(), byteCount
    );
    SDL_ReleaseGPUTransferBuffer(gpuDevice, uploadBuffer);
    return uploaded;
}

// Verifies #131: live GPU surface continuum step preserves exact lake-at-rest over raised shallow bathymetry
// (32x32 D0 cells at 0.30 m, 0.05 m sub-shoal, and dry island) without post-step depth-floor mass injection,
// and conserves volume, enthalpy, and phase during shallow runoff, dry-bed wetting, mushy flow, and high-CFL limiting.
bool verifyShallowDepthConservationAndRunoff131(const render::device::GraphicsDevice& graphicsDevice) {
    engine::world::SimulationWorldState simulationWorld = engine::world::createInitialSimulationWorld(42ULL);
    simulationWorld.planetConfiguration.enableRadiativeCoolingToSpace = false;
    simulationWorld.planetConfiguration.astronomyConfiguration.enableCoriolisForce = false;
    simulationWorld.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
    simulationWorld.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat = false;
    simulationWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
    simulationWorld.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
    simulationWorld.initialPlanetState =
        simulation::planet::initializePlanetState(simulationWorld.planetGrid, simulationWorld.planetConfiguration);
    simulationWorld.currentPlanetState = simulationWorld.initialPlanetState;

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, simulationWorld)) {
        return false;
    }

    std::vector<engine::gpu::GpuSurfaceCellState> initialStates;
    if (!simulationEngine.downloadActiveSurfaceStates(initialStates)) {
        simulationEngine.shutdown();
        return false;
    }

    const simulation::material::MaterialIdentifier primaryMaterial =
        simulation::material::MaterialIdentifier::SilicateMagma;
    const simulation::material::MaterialIdentifier waterMaterial =
        simulation::material::MaterialIdentifier::Water;
    const float liquidMaterialIndex =
        static_cast<float>(simulation::material::computeGpuMaterialTableIndex(primaryMaterial));
    const float thermodynamicMaterialIndex = static_cast<float>(
        simulation::material::computeGpuMaterialTableIndex(
            simulation::material::resolveThermodynamicMaterialIdentifier(primaryMaterial)
        )
    );
    const float waterMaterialIndex =
        static_cast<float>(simulation::material::computeGpuMaterialTableIndex(waterMaterial));
    const float waterThermodynamicMaterialIndex = static_cast<float>(
        simulation::material::computeGpuMaterialTableIndex(
            simulation::material::resolveThermodynamicMaterialIdentifier(waterMaterial)
        )
    );
    constexpr double restingTemperatureKelvin = 2250.0;
    const double restingSpecificEnthalpy =
        simulation::material::computeSpecificEnthalpyEquivalentKelvin(restingTemperatureKelvin, primaryMaterial);
    constexpr double waterTemperatureKelvin = 293.15;
    const double waterSpecificEnthalpy =
        simulation::material::computeSpecificEnthalpyEquivalentKelvin(waterTemperatureKelvin, waterMaterial);
    const double mushyTemperatureKelvin = 1645.0; // 30% solid, 70% liquid (mobile fraction 0.50) for SilicateMagma
    const double mushySpecificEnthalpy =
        simulation::material::computeSpecificEnthalpyEquivalentKelvin(mushyTemperatureKelvin, primaryMaterial);
    const simulation::material::PhaseEquilibriumState expectedMushyPhase =
        simulation::material::equilibratePhaseFromEnthalpy(mushySpecificEnthalpy, primaryMaterial);

    auto assignColumnStateWithMaterial = [&](engine::gpu::GpuSurfaceCellState& cell,
                                             float fluidDepthMeters,
                                             float bedrockElevationMeters,
                                             double specificEnthalpyKelvin,
                                             double temperatureKelvin,
                                             float solidFraction,
                                             float velocityEastMetersPerSecond,
                                             float columnMaterialIndex,
                                             float columnThermodynamicIndex) {
        const double totalEnthalpy = static_cast<double>(fluidDepthMeters) * specificEnthalpyKelvin;
        const float enthalpyHigh = static_cast<float>(totalEnthalpy);
        const float enthalpyLow = static_cast<float>(totalEnthalpy - static_cast<double>(enthalpyHigh));
        cell.fluidDepthMeters = fluidDepthMeters;
        cell.momentumEastMetersSquaredPerSecond = fluidDepthMeters * velocityEastMetersPerSecond;
        cell.momentumNorthMetersSquaredPerSecond = 0.0f;
        cell.temperatureKelvin = static_cast<float>(temperatureKelvin);
        cell.depthTemperatureProduct = enthalpyHigh;
        cell.depthTemperatureProductLow = enthalpyLow;
        cell.depthRateMetersPerSecond = 0.0f;
        cell.temperatureRateKelvinPerSecond = 0.0f;
        cell.solidFraction = solidFraction;
        cell.bedrockElevationMeters = bedrockElevationMeters;
        cell.gpuMaterialIndex = columnMaterialIndex;
        cell.thermodynamicMaterialIndex = columnThermodynamicIndex;
    };
    auto assignColumnState = [&](engine::gpu::GpuSurfaceCellState& cell,
                                 float fluidDepthMeters,
                                 float bedrockElevationMeters,
                                 double specificEnthalpyKelvin,
                                 double temperatureKelvin,
                                 float solidFraction,
                                 float velocityEastMetersPerSecond) {
        assignColumnStateWithMaterial(
            cell,
            fluidDepthMeters,
            bedrockElevationMeters,
            specificEnthalpyKelvin,
            temperatureKelvin,
            solidFraction,
            velocityEastMetersPerSecond,
            liquidMaterialIndex,
            thermodynamicMaterialIndex
        );
    };

    // Part 1: Exact #131 Metal reproduction — calm flat free surface over uneven raised shallow bathymetry in D0.
    std::vector<engine::gpu::GpuSurfaceCellState> lakeAtRestStates = initialStates;
    for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
        const float domainReferenceDepthMeters = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex];
        const std::size_t domainOffset =
            static_cast<std::size_t>(domainIndex) * engine::gpu::gpuSurfaceCellsPerDomain;
        for (std::size_t cellOffset = 0U; cellOffset < engine::gpu::gpuSurfaceCellsPerDomain; ++cellOffset) {
            assignColumnState(
                lakeAtRestStates[domainOffset + cellOffset],
                domainReferenceDepthMeters,
                0.0f,
                restingSpecificEnthalpy,
                restingTemperatureKelvin,
                0.0f,
                0.0f
            );
        }
    }

    const float domainZeroReferenceDepthMeters = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[0U];
    const float domainOneReferenceDepthMeters = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[1U];
    constexpr float shallowPatchDepthMeters = 0.30f;
    constexpr float ultraShallowShoalDepthMeters = 0.05f;
    constexpr float subMillimeterFilmDepthMeters = 0.0004f;
    constexpr std::uint32_t patchMinimumIndex = 240U;
    constexpr std::uint32_t patchMaximumIndex = 271U;
    for (std::uint32_t northIndex = patchMinimumIndex; northIndex <= patchMaximumIndex; ++northIndex) {
        for (std::uint32_t eastIndex = patchMinimumIndex; eastIndex <= patchMaximumIndex; ++eastIndex) {
            assignColumnState(
                lakeAtRestStates[flatSurfaceIndex(0U, eastIndex, northIndex)],
                shallowPatchDepthMeters,
                domainZeroReferenceDepthMeters - shallowPatchDepthMeters,
                restingSpecificEnthalpy,
                restingTemperatureKelvin,
                0.0f,
                0.0f
            );
        }
    }
    // Add a 0.05 m sub-shoal, a 0.4 mm sub-millimeter film, and a dry island (h = 0, b = 4.50 m) inside D0,
    // plus a 0.30 m shallow flat-surface patch inside D1 (single-substep SurfaceContinuumStep coverage).
    for (std::uint32_t northIndex = 200U; northIndex < 216U; ++northIndex) {
        for (std::uint32_t eastIndex = 200U; eastIndex < 216U; ++eastIndex) {
            assignColumnState(
                lakeAtRestStates[flatSurfaceIndex(0U, eastIndex, northIndex)],
                ultraShallowShoalDepthMeters,
                domainZeroReferenceDepthMeters - ultraShallowShoalDepthMeters,
                restingSpecificEnthalpy,
                restingTemperatureKelvin,
                0.0f,
                0.0f
            );
        }
    }
    for (std::uint32_t northIndex = 200U; northIndex < 212U; ++northIndex) {
        for (std::uint32_t eastIndex = 232U; eastIndex < 244U; ++eastIndex) {
            assignColumnState(
                lakeAtRestStates[flatSurfaceIndex(0U, eastIndex, northIndex)],
                subMillimeterFilmDepthMeters,
                domainZeroReferenceDepthMeters - subMillimeterFilmDepthMeters,
                restingSpecificEnthalpy,
                restingTemperatureKelvin,
                0.0f,
                0.0f
            );
        }
    }
    for (std::uint32_t northIndex = 200U; northIndex < 212U; ++northIndex) {
        for (std::uint32_t eastIndex = 296U; eastIndex < 308U; ++eastIndex) {
            assignColumnState(
                lakeAtRestStates[flatSurfaceIndex(0U, eastIndex, northIndex)],
                0.0f,
                domainZeroReferenceDepthMeters + 0.50f,
                restingSpecificEnthalpy,
                restingTemperatureKelvin,
                0.0f,
                0.0f
            );
        }
    }
    for (std::uint32_t northIndex = 100U; northIndex < 116U; ++northIndex) {
        for (std::uint32_t eastIndex = 100U; eastIndex < 116U; ++eastIndex) {
            assignColumnState(
                lakeAtRestStates[flatSurfaceIndex(1U, eastIndex, northIndex)],
                shallowPatchDepthMeters,
                domainOneReferenceDepthMeters - shallowPatchDepthMeters,
                restingSpecificEnthalpy,
                restingTemperatureKelvin,
                0.0f,
                0.0f
            );
        }
    }

    const double domainZeroCellAreaSquareMeters =
        static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[0U]) *
        static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[0U]);
    double initialLakeVolumeCubicMeters = 0.0;
    double initialLakeEnthalpyKelvinCubicMeters = 0.0;
    for (std::size_t cellOffset = 0U; cellOffset < engine::gpu::gpuSurfaceCellsPerDomain; ++cellOffset) {
        const auto& cell = lakeAtRestStates[cellOffset];
        initialLakeVolumeCubicMeters += static_cast<double>(cell.fluidDepthMeters) * domainZeroCellAreaSquareMeters;
        initialLakeEnthalpyKelvinCubicMeters +=
            (static_cast<double>(cell.depthTemperatureProduct) + static_cast<double>(cell.depthTemperatureProductLow)) *
            domainZeroCellAreaSquareMeters;
    }

    if (!simulationEngine.uploadSurfaceStatesBlocking(lakeAtRestStates)) {
        simulationEngine.shutdown();
        return false;
    }

    auto advanceSurfaceFrames = [&](std::uint32_t frameCount) {
        for (std::uint32_t frameIndex = 0U; frameIndex < frameCount; ++frameIndex) {
            const double stepDeltaSeconds = engine::world::consumeFrameSimulationDeltaSeconds(simulationWorld, 1.0 / 60.0);
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            simulationEngine.dispatchFrameSimulation(
                commandBuffer,
                simulationWorld,
                stepDeltaSeconds,
                glm::vec3{0.0f, 20.0f, 0.0f},
                glm::vec3{0.0f, -1.0f, 0.0f},
                false
            );
            SDL_SubmitGPUCommandBuffer(commandBuffer);
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    };

    advanceSurfaceFrames(1U);
    std::vector<engine::gpu::GpuSurfaceCellState> afterOneTickLakeStates;
    if (!simulationEngine.downloadActiveSurfaceStates(afterOneTickLakeStates)) {
        simulationEngine.shutdown();
        return false;
    }

    advanceSurfaceFrames(9U);
    std::vector<engine::gpu::GpuSurfaceCellState> afterTenTicksLakeStates;
    if (!simulationEngine.downloadActiveSurfaceStates(afterTenTicksLakeStates)) {
        simulationEngine.shutdown();
        return false;
    }

    auto measureDomainZeroTotals = [&](const std::vector<engine::gpu::GpuSurfaceCellState>& states,
                                       double& volumeCubicMetersOut,
                                       double& enthalpyKelvinCubicMetersOut,
                                       double& maximumSpeedMetersPerSecondOut) {
        volumeCubicMetersOut = 0.0;
        enthalpyKelvinCubicMetersOut = 0.0;
        maximumSpeedMetersPerSecondOut = 0.0;
        for (std::size_t cellOffset = 0U; cellOffset < engine::gpu::gpuSurfaceCellsPerDomain; ++cellOffset) {
            const auto& cell = states[cellOffset];
            volumeCubicMetersOut += static_cast<double>(cell.fluidDepthMeters) * domainZeroCellAreaSquareMeters;
            enthalpyKelvinCubicMetersOut +=
                (static_cast<double>(cell.depthTemperatureProduct) + static_cast<double>(cell.depthTemperatureProductLow)) *
                domainZeroCellAreaSquareMeters;
            if (cell.fluidDepthMeters > 1.0e-6f) {
                const double speed = std::hypot(
                    static_cast<double>(cell.momentumEastMetersSquaredPerSecond),
                    static_cast<double>(cell.momentumNorthMetersSquaredPerSecond)
                ) / static_cast<double>(cell.fluidDepthMeters);
                maximumSpeedMetersPerSecondOut = std::max(maximumSpeedMetersPerSecondOut, speed);
            }
        }
    };

    double oneTickVolumeCubicMeters = 0.0;
    double oneTickEnthalpyKelvinCubicMeters = 0.0;
    double oneTickMaximumSpeed = 0.0;
    measureDomainZeroTotals(
        afterOneTickLakeStates, oneTickVolumeCubicMeters, oneTickEnthalpyKelvinCubicMeters, oneTickMaximumSpeed
    );

    double tenTickVolumeCubicMeters = 0.0;
    double tenTickEnthalpyKelvinCubicMeters = 0.0;
    double tenTickMaximumSpeed = 0.0;
    measureDomainZeroTotals(
        afterTenTicksLakeStates, tenTickVolumeCubicMeters, tenTickEnthalpyKelvinCubicMeters, tenTickMaximumSpeed
    );

    const auto& centerOneTick = afterOneTickLakeStates[flatSurfaceIndex(0U, 256U, 256U)];
    const auto& centerTenTicks = afterTenTicksLakeStates[flatSurfaceIndex(0U, 256U, 256U)];
    const auto& shoalTenTicks = afterTenTicksLakeStates[flatSurfaceIndex(0U, 208U, 208U)];
    const auto& subMillimeterTenTicks = afterTenTicksLakeStates[flatSurfaceIndex(0U, 238U, 206U)];
    const auto& islandTenTicks = afterTenTicksLakeStates[flatSurfaceIndex(0U, 302U, 206U)];
    const auto& domainOneShallowTenTicks = afterTenTicksLakeStates[flatSurfaceIndex(1U, 108U, 108U)];

    const double oneTickVolumeDeltaCubicMeters = oneTickVolumeCubicMeters - initialLakeVolumeCubicMeters;
    const double tenTickVolumeDeltaCubicMeters = tenTickVolumeCubicMeters - initialLakeVolumeCubicMeters;
    const double tenTickRelativeEnthalpyDrift =
        std::abs(tenTickEnthalpyKelvinCubicMeters - initialLakeEnthalpyKelvinCubicMeters) /
        std::max(std::abs(initialLakeEnthalpyKelvinCubicMeters), 1.0);

    const bool lakeAtRestPassed =
        (std::abs(centerOneTick.fluidDepthMeters - shallowPatchDepthMeters) < 1.0e-6f) &&
        (std::abs(centerOneTick.temperatureKelvin - static_cast<float>(restingTemperatureKelvin)) < 1.0e-2f) &&
        (std::abs(centerOneTick.depthRateMetersPerSecond) < 1.0e-6f) &&
        (centerOneTick.solidFraction == 0.0f) &&
        (std::abs(centerTenTicks.fluidDepthMeters - shallowPatchDepthMeters) < 1.0e-6f) &&
        (std::abs(centerTenTicks.temperatureKelvin - static_cast<float>(restingTemperatureKelvin)) < 1.0e-2f) &&
        (std::abs(shoalTenTicks.fluidDepthMeters - ultraShallowShoalDepthMeters) < 1.0e-6f) &&
        (std::abs(shoalTenTicks.temperatureKelvin - static_cast<float>(restingTemperatureKelvin)) < 1.0e-2f) &&
        (std::abs(subMillimeterTenTicks.fluidDepthMeters - subMillimeterFilmDepthMeters) < 1.0e-6f) &&
        (std::abs(subMillimeterTenTicks.temperatureKelvin - static_cast<float>(restingTemperatureKelvin)) < 1.0e-2f) &&
        (islandTenTicks.fluidDepthMeters == 0.0f) &&
        (std::abs(domainOneShallowTenTicks.fluidDepthMeters - shallowPatchDepthMeters) < 1.0e-6f) &&
        (std::abs(domainOneShallowTenTicks.temperatureKelvin - static_cast<float>(restingTemperatureKelvin)) < 1.0e-2f) &&
        (std::abs(oneTickVolumeDeltaCubicMeters) < 1.0e-5) &&
        (std::abs(tenTickVolumeDeltaCubicMeters) < 1.0e-5) &&
        (tenTickRelativeEnthalpyDrift < 1.0e-6) &&
        (oneTickMaximumSpeed < 1.0e-5) &&
        (tenTickMaximumSpeed < 1.0e-5);

    if (!lakeAtRestPassed) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#131 lake-at-rest over raised shallow bed): 1tick(h=%.6f T=%.2f dhdt=%.3e dV=%+.6f m^3 maxU=%.3e) | "
            "10tick(h=%.6f T=%.2f shoal=%.6f subMm=%.6f island=%.6f d1=%.6f dV=%+.6f m^3 relH=%.3e maxU=%.3e)\n",
            centerOneTick.fluidDepthMeters,
            centerOneTick.temperatureKelvin,
            centerOneTick.depthRateMetersPerSecond,
            oneTickVolumeDeltaCubicMeters,
            oneTickMaximumSpeed,
            centerTenTicks.fluidDepthMeters,
            centerTenTicks.temperatureKelvin,
            shoalTenTicks.fluidDepthMeters,
            subMillimeterTenTicks.fluidDepthMeters,
            islandTenTicks.fluidDepthMeters,
            domainOneShallowTenTicks.fluidDepthMeters,
            tenTickVolumeDeltaCubicMeters,
            tenTickRelativeEnthalpyDrift,
            tenTickMaximumSpeed
        );
        simulationEngine.shutdown();
        return false;
    }

    // Part 2: Shallow runoff onto dry bed + thin film (< 1 mm) + mushy two-phase flow + high-CFL limiter stress.
    // Three isolated basins inside D0 surrounded by high dry walls (b = 30 m, h = 0) completely decouple interior
    // runoff conservation from the outer D0/D1 coupling halo.
    std::vector<engine::gpu::GpuSurfaceCellState> runoffStates = initialStates;
    for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
        const float domainReferenceDepthMeters = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex];
        const std::size_t domainOffset =
            static_cast<std::size_t>(domainIndex) * engine::gpu::gpuSurfaceCellsPerDomain;
        for (std::size_t cellOffset = 0U; cellOffset < engine::gpu::gpuSurfaceCellsPerDomain; ++cellOffset) {
            assignColumnState(
                runoffStates[domainOffset + cellOffset],
                domainReferenceDepthMeters,
                0.0f,
                restingSpecificEnthalpy,
                restingTemperatureKelvin,
                0.0f,
                0.0f
            );
        }
    }

    constexpr std::uint32_t liquidBasinMinimumEast = 192U;
    constexpr std::uint32_t liquidBasinMaximumEast = 255U;
    constexpr std::uint32_t liquidBasinMinimumNorth = 192U;
    constexpr std::uint32_t liquidBasinMaximumNorth = 255U;
    for (std::uint32_t northIndex = liquidBasinMinimumNorth; northIndex <= liquidBasinMaximumNorth; ++northIndex) {
        for (std::uint32_t eastIndex = liquidBasinMinimumEast; eastIndex <= liquidBasinMaximumEast; ++eastIndex) {
            const bool isWall =
                (eastIndex < liquidBasinMinimumEast + 2U || eastIndex > liquidBasinMaximumEast - 2U ||
                 northIndex < liquidBasinMinimumNorth + 2U || northIndex > liquidBasinMaximumNorth - 2U);
            if (isWall) {
                assignColumnState(
                    runoffStates[flatSurfaceIndex(0U, eastIndex, northIndex)],
                    0.0f,
                    30.0f,
                    restingSpecificEnthalpy,
                    restingTemperatureKelvin,
                    0.0f,
                    0.0f
                );
            } else if (eastIndex < 204U) {
                // Thin 3 mm film on an elevated crest draining onto a steep step -> thins well below 1 mm.
                const float slopeOffset = static_cast<float>(204U - eastIndex) * 0.08f;
                assignColumnState(
                    runoffStates[flatSurfaceIndex(0U, eastIndex, northIndex)],
                    0.003f,
                    2.5f + slopeOffset,
                    restingSpecificEnthalpy,
                    restingTemperatureKelvin,
                    0.0f,
                    0.0f
                );
            } else if (eastIndex < 224U) {
                // Shallow 0.20 m molten sheet on an inclined terrace draining down onto dry floor.
                const float terraceBedrockMeters = 1.8f - static_cast<float>(eastIndex - 204U) * 0.06f;
                assignColumnState(
                    runoffStates[flatSurfaceIndex(0U, eastIndex, northIndex)],
                    0.20f,
                    terraceBedrockMeters,
                    restingSpecificEnthalpy,
                    restingTemperatureKelvin,
                    0.0f,
                    0.0f
                );
            } else {
                // Dry lower basin floor receiving runoff.
                assignColumnState(
                    runoffStates[flatSurfaceIndex(0U, eastIndex, northIndex)],
                    0.0f,
                    0.0f,
                    restingSpecificEnthalpy,
                    restingTemperatureKelvin,
                    0.0f,
                    0.0f
                );
            }
        }
    }

    // Second sealed basin: mushy two-phase sheet (30% solid) + supercritical jet (25 m/s -> CFL > 0.5)
    // deliberately exercising the symmetric positivity-preserving flux limiter without negative depth or mass loss.
    constexpr std::uint32_t stressBasinMinimumEast = 272U;
    constexpr std::uint32_t stressBasinMaximumEast = 335U;
    constexpr std::uint32_t stressBasinMinimumNorth = 192U;
    constexpr std::uint32_t stressBasinMaximumNorth = 255U;
    for (std::uint32_t northIndex = stressBasinMinimumNorth; northIndex <= stressBasinMaximumNorth; ++northIndex) {
        for (std::uint32_t eastIndex = stressBasinMinimumEast; eastIndex <= stressBasinMaximumEast; ++eastIndex) {
            const bool isWall =
                (eastIndex < stressBasinMinimumEast + 2U || eastIndex > stressBasinMaximumEast - 2U ||
                 northIndex < stressBasinMinimumNorth + 2U || northIndex > stressBasinMaximumNorth - 2U);
            if (isWall) {
                assignColumnState(
                    runoffStates[flatSurfaceIndex(0U, eastIndex, northIndex)],
                    0.0f,
                    30.0f,
                    mushySpecificEnthalpy,
                    mushyTemperatureKelvin,
                    static_cast<float>(expectedMushyPhase.solidFraction),
                    0.0f
                );
            } else if (eastIndex < 292U) {
                const float jetVelocityMetersPerSecond = (eastIndex >= 288U) ? 25.0f : 0.0f;
                const float sheetDepthMeters = (eastIndex >= 288U) ? 0.015f : 0.18f;
                assignColumnState(
                    runoffStates[flatSurfaceIndex(0U, eastIndex, northIndex)],
                    sheetDepthMeters,
                    1.2f,
                    mushySpecificEnthalpy,
                    mushyTemperatureKelvin,
                    static_cast<float>(expectedMushyPhase.solidFraction),
                    jetVelocityMetersPerSecond
                );
            } else {
                assignColumnState(
                    runoffStates[flatSurfaceIndex(0U, eastIndex, northIndex)],
                    0.0f,
                    0.0f,
                    mushySpecificEnthalpy,
                    mushyTemperatureKelvin,
                    static_cast<float>(expectedMushyPhase.solidFraction),
                    0.0f
                );
            }
        }
    }

    // Third sealed basin: low-viscosity Water 1.2 mm film draining strictly below 1 mm onto a dry lower floor,
    // verifying that crossing the 1 mm division-only velocity floor neither clamps depth nor corrupts enthalpy/phase.
    constexpr std::uint32_t waterBasinMinimumEast = 352U;
    constexpr std::uint32_t waterBasinMaximumEast = 415U;
    constexpr std::uint32_t waterBasinMinimumNorth = 192U;
    constexpr std::uint32_t waterBasinMaximumNorth = 255U;
    for (std::uint32_t northIndex = waterBasinMinimumNorth; northIndex <= waterBasinMaximumNorth; ++northIndex) {
        for (std::uint32_t eastIndex = waterBasinMinimumEast; eastIndex <= waterBasinMaximumEast; ++eastIndex) {
            const bool isWall =
                (eastIndex < waterBasinMinimumEast + 2U || eastIndex > waterBasinMaximumEast - 2U ||
                 northIndex < waterBasinMinimumNorth + 2U || northIndex > waterBasinMaximumNorth - 2U);
            if (isWall) {
                assignColumnStateWithMaterial(
                    runoffStates[flatSurfaceIndex(0U, eastIndex, northIndex)],
                    0.0f,
                    30.0f,
                    waterSpecificEnthalpy,
                    waterTemperatureKelvin,
                    0.0f,
                    0.0f,
                    waterMaterialIndex,
                    waterThermodynamicMaterialIndex
                );
            } else if (eastIndex < 368U) {
                const float slopeHeightMeters = 1.6f - static_cast<float>(eastIndex - (waterBasinMinimumEast + 2U)) * 0.08f;
                assignColumnStateWithMaterial(
                    runoffStates[flatSurfaceIndex(0U, eastIndex, northIndex)],
                    0.0012f,
                    slopeHeightMeters,
                    waterSpecificEnthalpy,
                    waterTemperatureKelvin,
                    0.0f,
                    0.5f,
                    waterMaterialIndex,
                    waterThermodynamicMaterialIndex
                );
            } else {
                assignColumnStateWithMaterial(
                    runoffStates[flatSurfaceIndex(0U, eastIndex, northIndex)],
                    0.0f,
                    0.0f,
                    waterSpecificEnthalpy,
                    waterTemperatureKelvin,
                    0.0f,
                    0.0f,
                    waterMaterialIndex,
                    waterThermodynamicMaterialIndex
                );
            }
        }
    }

    auto measureBasinMetrics = [&](const std::vector<engine::gpu::GpuSurfaceCellState>& states,
                                   std::uint32_t minimumEast,
                                   std::uint32_t maximumEast,
                                   std::uint32_t minimumNorth,
                                   std::uint32_t maximumNorth,
                                   double expectedTemperatureKelvin,
                                   double expectedSolidFraction,
                                   double& volumeOut,
                                   double& enthalpyOut,
                                   float& minimumDepthOut,
                                   double& maximumTemperatureErrorOut,
                                   double& maximumSolidFractionErrorOut,
                                   bool& allFiniteOut) {
        volumeOut = 0.0;
        enthalpyOut = 0.0;
        minimumDepthOut = 1.0e30f;
        maximumTemperatureErrorOut = 0.0;
        maximumSolidFractionErrorOut = 0.0;
        allFiniteOut = true;
        for (std::uint32_t northIndex = minimumNorth + 2U; northIndex <= maximumNorth - 2U; ++northIndex) {
            for (std::uint32_t eastIndex = minimumEast + 2U; eastIndex <= maximumEast - 2U; ++eastIndex) {
                const auto& cell = states[flatSurfaceIndex(0U, eastIndex, northIndex)];
                if (!std::isfinite(cell.fluidDepthMeters) ||
                    !std::isfinite(cell.depthTemperatureProduct) ||
                    !std::isfinite(cell.depthTemperatureProductLow) ||
                    !std::isfinite(cell.temperatureKelvin) ||
                    !std::isfinite(cell.momentumEastMetersSquaredPerSecond) ||
                    !std::isfinite(cell.momentumNorthMetersSquaredPerSecond)) {
                    allFiniteOut = false;
                }
                minimumDepthOut = std::min(minimumDepthOut, cell.fluidDepthMeters);
                volumeOut += static_cast<double>(cell.fluidDepthMeters) * domainZeroCellAreaSquareMeters;
                enthalpyOut +=
                    (static_cast<double>(cell.depthTemperatureProduct) + static_cast<double>(cell.depthTemperatureProductLow)) *
                    domainZeroCellAreaSquareMeters;
                if (cell.fluidDepthMeters > 1.0e-6f) {
                    maximumTemperatureErrorOut = std::max(
                        maximumTemperatureErrorOut,
                        std::abs(static_cast<double>(cell.temperatureKelvin) - expectedTemperatureKelvin)
                    );
                    maximumSolidFractionErrorOut = std::max(
                        maximumSolidFractionErrorOut,
                        std::abs(static_cast<double>(cell.solidFraction) - expectedSolidFraction)
                    );
                }
            }
        }
    };

    double initialLiquidVolume = 0.0;
    double initialLiquidEnthalpy = 0.0;
    float initialLiquidMinimumDepth = 0.0f;
    double unusedTemperatureError = 0.0;
    double unusedSolidError = 0.0;
    bool initialLiquidFinite = true;
    measureBasinMetrics(
        runoffStates,
        liquidBasinMinimumEast, liquidBasinMaximumEast, liquidBasinMinimumNorth, liquidBasinMaximumNorth,
        restingTemperatureKelvin, 0.0,
        initialLiquidVolume, initialLiquidEnthalpy, initialLiquidMinimumDepth,
        unusedTemperatureError, unusedSolidError, initialLiquidFinite
    );

    double initialStressVolume = 0.0;
    double initialStressEnthalpy = 0.0;
    float initialStressMinimumDepth = 0.0f;
    bool initialStressFinite = true;
    measureBasinMetrics(
        runoffStates,
        stressBasinMinimumEast, stressBasinMaximumEast, stressBasinMinimumNorth, stressBasinMaximumNorth,
        mushyTemperatureKelvin, expectedMushyPhase.solidFraction,
        initialStressVolume, initialStressEnthalpy, initialStressMinimumDepth,
        unusedTemperatureError, unusedSolidError, initialStressFinite
    );

    double initialWaterVolume = 0.0;
    double initialWaterEnthalpy = 0.0;
    float initialWaterMinimumDepth = 0.0f;
    bool initialWaterFinite = true;
    measureBasinMetrics(
        runoffStates,
        waterBasinMinimumEast, waterBasinMaximumEast, waterBasinMinimumNorth, waterBasinMaximumNorth,
        waterTemperatureKelvin, 0.0,
        initialWaterVolume, initialWaterEnthalpy, initialWaterMinimumDepth,
        unusedTemperatureError, unusedSolidError, initialWaterFinite
    );

    // The runoff checks isolate advection of the original temperature and phase through a dry front.
    simulationWorld.planetConfiguration.turbulentBasalDragCoefficient = 0.0;
    if (!uploadAdvectionTestMaterialTable(
            graphicsDevice, simulationWorld.planetConfiguration, simulationEngine, {primaryMaterial, waterMaterial}
        ) ||
        !simulationEngine.uploadSurfaceStatesBlocking(runoffStates)) {
        simulationEngine.shutdown();
        return false;
    }

    advanceSurfaceFrames(30U);
    std::vector<engine::gpu::GpuSurfaceCellState> afterRunoffStates;
    const bool downloadedRunoff = simulationEngine.downloadActiveSurfaceStates(afterRunoffStates);
    simulationEngine.shutdown();
    if (!downloadedRunoff) {
        return false;
    }

    double finalLiquidVolume = 0.0;
    double finalLiquidEnthalpy = 0.0;
    float finalLiquidMinimumDepth = 0.0f;
    double finalLiquidTemperatureError = 0.0;
    double finalLiquidSolidFractionError = 0.0;
    bool finalLiquidFinite = true;
    measureBasinMetrics(
        afterRunoffStates,
        liquidBasinMinimumEast, liquidBasinMaximumEast, liquidBasinMinimumNorth, liquidBasinMaximumNorth,
        restingTemperatureKelvin, 0.0,
        finalLiquidVolume, finalLiquidEnthalpy, finalLiquidMinimumDepth,
        finalLiquidTemperatureError, finalLiquidSolidFractionError, finalLiquidFinite
    );

    double finalStressVolume = 0.0;
    double finalStressEnthalpy = 0.0;
    float finalStressMinimumDepth = 0.0f;
    double finalStressTemperatureError = 0.0;
    double finalStressSolidFractionError = 0.0;
    bool finalStressFinite = true;
    measureBasinMetrics(
        afterRunoffStates,
        stressBasinMinimumEast, stressBasinMaximumEast, stressBasinMinimumNorth, stressBasinMaximumNorth,
        mushyTemperatureKelvin, expectedMushyPhase.solidFraction,
        finalStressVolume, finalStressEnthalpy, finalStressMinimumDepth,
        finalStressTemperatureError, finalStressSolidFractionError, finalStressFinite
    );

    double finalWaterVolume = 0.0;
    double finalWaterEnthalpy = 0.0;
    float finalWaterMinimumDepth = 0.0f;
    double finalWaterTemperatureError = 0.0;
    double finalWaterSolidFractionError = 0.0;
    bool finalWaterFinite = true;
    measureBasinMetrics(
        afterRunoffStates,
        waterBasinMinimumEast, waterBasinMaximumEast, waterBasinMinimumNorth, waterBasinMaximumNorth,
        waterTemperatureKelvin, 0.0,
        finalWaterVolume, finalWaterEnthalpy, finalWaterMinimumDepth,
        finalWaterTemperatureError, finalWaterSolidFractionError, finalWaterFinite
    );

    const float drainedCrestFilmDepth = afterRunoffStates[flatSurfaceIndex(0U, 203U, 224U)].fluidDepthMeters;
    const float wettedFloorDepth = afterRunoffStates[flatSurfaceIndex(0U, 226U, 224U)].fluidDepthMeters;
    const float wettedMushyFloorDepth = afterRunoffStates[flatSurfaceIndex(0U, 294U, 224U)].fluidDepthMeters;
    const float drainedWaterCrestDepth = afterRunoffStates[flatSurfaceIndex(0U, 354U, 224U)].fluidDepthMeters;
    const float wettedWaterFloorDepth = afterRunoffStates[flatSurfaceIndex(0U, 368U, 224U)].fluidDepthMeters;

    const double liquidRelativeVolumeDrift =
        std::abs(finalLiquidVolume - initialLiquidVolume) / std::max(initialLiquidVolume, 1.0e-9);
    const double liquidRelativeEnthalpyDrift =
        std::abs(finalLiquidEnthalpy - initialLiquidEnthalpy) / std::max(std::abs(initialLiquidEnthalpy), 1.0e-9);
    const double stressRelativeVolumeDrift =
        std::abs(finalStressVolume - initialStressVolume) / std::max(initialStressVolume, 1.0e-9);
    const double stressRelativeEnthalpyDrift =
        std::abs(finalStressEnthalpy - initialStressEnthalpy) / std::max(std::abs(initialStressEnthalpy), 1.0e-9);
    const double waterRelativeVolumeDrift =
        std::abs(finalWaterVolume - initialWaterVolume) / std::max(initialWaterVolume, 1.0e-9);
    const double waterRelativeEnthalpyDrift =
        std::abs(finalWaterEnthalpy - initialWaterEnthalpy) / std::max(std::abs(initialWaterEnthalpy), 1.0e-9);

    const bool runoffPassed =
        finalLiquidFinite &&
        finalStressFinite &&
        finalWaterFinite &&
        (finalLiquidMinimumDepth >= 0.0f) &&
        (finalStressMinimumDepth >= 0.0f) &&
        (finalWaterMinimumDepth >= 0.0f) &&
        (drainedCrestFilmDepth < 0.003f) &&
        (wettedFloorDepth > 0.01f) &&
        (wettedMushyFloorDepth > 0.001f) &&
        (drainedWaterCrestDepth < 0.001f) &&
        (wettedWaterFloorDepth > 1.0e-4f) &&
        (liquidRelativeVolumeDrift < 1.0e-5) &&
        (liquidRelativeEnthalpyDrift < 1.0e-5) &&
        (finalLiquidTemperatureError < 0.1) &&
        (finalLiquidSolidFractionError < 1.0e-5) &&
        (stressRelativeVolumeDrift < 1.0e-5) &&
        (stressRelativeEnthalpyDrift < 1.0e-5) &&
        (finalStressTemperatureError < 0.1) &&
        (finalStressSolidFractionError < 1.0e-4) &&
        (waterRelativeVolumeDrift < 1.0e-5) &&
        (waterRelativeEnthalpyDrift < 1.0e-5) &&
        (finalWaterTemperatureError < 0.1) &&
        (finalWaterSolidFractionError < 1.0e-5);

    if (!runoffPassed) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#131 shallow runoff/limiter): liquid(finite=%d minH=%.3e crest=%.5f wetFloor=%.5f "
            "relV=%.3e relH=%.3e maxdT=%.4f maxdPhi=%.3e) | mushyJet(finite=%d minH=%.3e wetFloor=%.5f "
            "relV=%.3e relH=%.3e maxdT=%.4f maxdPhi=%.3e) | waterSubMm(finite=%d minH=%.3e crest=%.5f wetFloor=%.5f "
            "relV=%.3e relH=%.3e maxdT=%.4f maxdPhi=%.3e)\n",
            finalLiquidFinite ? 1 : 0,
            finalLiquidMinimumDepth,
            drainedCrestFilmDepth,
            wettedFloorDepth,
            liquidRelativeVolumeDrift,
            liquidRelativeEnthalpyDrift,
            finalLiquidTemperatureError,
            finalLiquidSolidFractionError,
            finalStressFinite ? 1 : 0,
            finalStressMinimumDepth,
            wettedMushyFloorDepth,
            stressRelativeVolumeDrift,
            stressRelativeEnthalpyDrift,
            finalStressTemperatureError,
            finalStressSolidFractionError,
            finalWaterFinite ? 1 : 0,
            finalWaterMinimumDepth,
            drainedWaterCrestDepth,
            wettedWaterFloorDepth,
            waterRelativeVolumeDrift,
            waterRelativeEnthalpyDrift,
            finalWaterTemperatureError,
            finalWaterSolidFractionError
        );
        return false;
    }

    std::printf(
        "[test-gpu] #131 shallow lake-at-rest & runoff: rest(h=%.4f m d1=%.4f m subMm=%.4f m T=%.2f K dV=%+.3e m^3 relH=%.2e) | "
        "runoff(crest=%.5f m wet=%.4f m relV=%.2e relH=%.2e maxdT=%.4f K) | "
        "mushyJet(wet=%.4f m relV=%.2e relH=%.2e maxdT=%.4f K maxdPhi=%.2e) | "
        "waterSubMm(crest=%.5f m wet=%.5f m relV=%.2e relH=%.2e maxdT=%.4f K)\n",
        centerTenTicks.fluidDepthMeters,
        domainOneShallowTenTicks.fluidDepthMeters,
        subMillimeterTenTicks.fluidDepthMeters,
        centerTenTicks.temperatureKelvin,
        tenTickVolumeDeltaCubicMeters,
        tenTickRelativeEnthalpyDrift,
        drainedCrestFilmDepth,
        wettedFloorDepth,
        liquidRelativeVolumeDrift,
        liquidRelativeEnthalpyDrift,
        finalLiquidTemperatureError,
        wettedMushyFloorDepth,
        stressRelativeVolumeDrift,
        stressRelativeEnthalpyDrift,
        finalStressTemperatureError,
        finalStressSolidFractionError,
        drainedWaterCrestDepth,
        wettedWaterFloorDepth,
        waterRelativeVolumeDrift,
        waterRelativeEnthalpyDrift,
        finalWaterTemperatureError
    );
    return true;
}

// Verifies #131 review fix: Zalesak (1979) donor total-outflow-sum positivity limiter remains strictly inactive
// across the operating CFL range (exact unclipped Rusanov flux at CFL 0.20, 0.29, and 0.40 on a 1.2 mm flat-bed
// water cell draining into a dry neighbor at D0 dx = 0.125 m, dt = 0.004166667 s), actively limits high-CFL
// unidirectional (CFL 1.25) and 2D four-face radial bursts with exact conservation and non-negative depth, and
// maintains bit-exact parity between SurfaceContinuumStep (single-substep) and SurfaceContinuumStepDual (fused).
bool verifyDonorSumPositivityLimiterCourant131(const render::device::GraphicsDevice& graphicsDevice) {
    engine::world::SimulationWorldState simulationWorld = engine::world::createInitialSimulationWorld(42ULL);
    const double originalTurbulentDrag = simulationWorld.planetConfiguration.turbulentBasalDragCoefficient;
    simulationWorld.planetConfiguration.turbulentBasalDragCoefficient = 0.0;
    simulationWorld.planetConfiguration.enableRadiativeCoolingToSpace = false;
    simulationWorld.planetConfiguration.astronomyConfiguration.enableCoriolisForce = false;
    simulationWorld.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
    simulationWorld.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat = false;
    simulationWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
    simulationWorld.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
    simulationWorld.initialPlanetState =
        simulation::planet::initializePlanetState(simulationWorld.planetGrid, simulationWorld.planetConfiguration);
    simulationWorld.currentPlanetState = simulationWorld.initialPlanetState;

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, simulationWorld) ||
        !uploadAdvectionTestMaterialTable(
            graphicsDevice, simulationWorld.planetConfiguration, simulationEngine, {simulation::material::MaterialIdentifier::Water}
        )) {
        return false;
    }

    std::vector<engine::gpu::GpuSurfaceCellState> templateStates;
    if (!simulationEngine.downloadActiveSurfaceStates(templateStates)) {
        simulationEngine.shutdown();
        return false;
    }

    const simulation::material::MaterialIdentifier waterMaterial = simulation::material::MaterialIdentifier::Water;
    const float waterMaterialIndex =
        static_cast<float>(simulation::material::computeGpuMaterialTableIndex(waterMaterial));
    const float waterThermodynamicMaterialIndex = static_cast<float>(
        simulation::material::computeGpuMaterialTableIndex(
            simulation::material::resolveThermodynamicMaterialIdentifier(waterMaterial)
        )
    );
    constexpr double waterTemperatureKelvin = 293.15;
    const double waterSpecificEnthalpy =
        simulation::material::computeSpecificEnthalpyEquivalentKelvin(waterTemperatureKelvin, waterMaterial);
    const double gravityMetersPerSecondSquared =
        simulationWorld.planetConfiguration.surfaceGravityMetersPerSecondSquared;
    const double domainZeroSpacingMeters = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[0U]);
    const double domainZeroCellAreaSquareMeters = domainZeroSpacingMeters * domainZeroSpacingMeters;
    constexpr double singleSubstepDeltaSeconds = 1.0 / 240.0; // 0.004166667 s -> exactly 1 D0 substep
    constexpr double shallowWaterDepthMeters = 0.0012;        // 1.2 mm flat-bed water layer
    constexpr double donorTotalOutflowFraction = 0.9999;

    auto assignFlatWaterColumn = [&](engine::gpu::GpuSurfaceCellState& cell,
                                     double fluidDepthMeters,
                                     double velocityEastMetersPerSecond,
                                     double velocityNorthMetersPerSecond) {
        const double totalEnthalpy = fluidDepthMeters * waterSpecificEnthalpy;
        const float enthalpyHigh = static_cast<float>(totalEnthalpy);
        const float enthalpyLow = static_cast<float>(totalEnthalpy - static_cast<double>(enthalpyHigh));
        cell.fluidDepthMeters = static_cast<float>(fluidDepthMeters);
        cell.momentumEastMetersSquaredPerSecond = static_cast<float>(fluidDepthMeters * velocityEastMetersPerSecond);
        cell.momentumNorthMetersSquaredPerSecond = static_cast<float>(fluidDepthMeters * velocityNorthMetersPerSecond);
        cell.temperatureKelvin = static_cast<float>(waterTemperatureKelvin);
        cell.depthTemperatureProduct = enthalpyHigh;
        cell.depthTemperatureProductLow = enthalpyLow;
        cell.depthRateMetersPerSecond = 0.0f;
        cell.temperatureRateKelvinPerSecond = 0.0f;
        cell.solidFraction = 0.0f;
        cell.bedrockElevationMeters = 0.0f;
        cell.gpuMaterialIndex = waterMaterialIndex;
        cell.thermodynamicMaterialIndex = waterThermodynamicMaterialIndex;
    };

    auto makeAllDryFlatStates = [&]() {
        std::vector<engine::gpu::GpuSurfaceCellState> states = templateStates;
        for (auto& cell : states) {
            assignFlatWaterColumn(cell, 0.0, 0.0, 0.0);
        }
        return states;
    };

    auto runSurfaceFrame = [&](double frameDeltaSeconds) {
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        simulationEngine.dispatchFrameSimulation(
            commandBuffer,
            simulationWorld,
            frameDeltaSeconds,
            glm::vec3{0.0f, 20.0f, 0.0f},
            glm::vec3{0.0f, -1.0f, 0.0f},
            false
        );
        SDL_SubmitGPUCommandBuffer(commandBuffer);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    };

    auto buildUnidirectionalSlabStates = [&](double targetCourantNumber) {
        std::vector<engine::gpu::GpuSurfaceCellState> states = makeAllDryFlatStates();
        const double gravityWaveSpeedMetersPerSecond =
            std::sqrt(gravityMetersPerSecondSquared * shallowWaterDepthMeters);
        const double velocityEastMetersPerSecond =
            targetCourantNumber * (domainZeroSpacingMeters / singleSubstepDeltaSeconds) - gravityWaveSpeedMetersPerSecond;
        for (std::uint32_t northIndex = 224U; northIndex <= 287U; ++northIndex) {
            for (std::uint32_t eastIndex = 224U; eastIndex <= 255U; ++eastIndex) {
                assignFlatWaterColumn(
                    states[flatSurfaceIndex(0U, eastIndex, northIndex)],
                    shallowWaterDepthMeters,
                    velocityEastMetersPerSecond,
                    0.0
                );
            }
        }
        return states;
    };

    auto measureWindowTotals = [&](const std::vector<engine::gpu::GpuSurfaceCellState>& states,
                                   std::uint32_t minimumIndex,
                                   std::uint32_t maximumIndex,
                                   double& volumeCubicMetersOut,
                                   double& enthalpyKelvinCubicMetersOut,
                                   float& minimumDepthMetersOut,
                                   double& maximumTemperatureErrorOut) {
        volumeCubicMetersOut = 0.0;
        enthalpyKelvinCubicMetersOut = 0.0;
        minimumDepthMetersOut = 1.0e30f;
        maximumTemperatureErrorOut = 0.0;
        for (std::uint32_t northIndex = minimumIndex; northIndex <= maximumIndex; ++northIndex) {
            for (std::uint32_t eastIndex = minimumIndex; eastIndex <= maximumIndex; ++eastIndex) {
                const auto& cell = states[flatSurfaceIndex(0U, eastIndex, northIndex)];
                minimumDepthMetersOut = std::min(minimumDepthMetersOut, cell.fluidDepthMeters);
                volumeCubicMetersOut += static_cast<double>(cell.fluidDepthMeters) * domainZeroCellAreaSquareMeters;
                enthalpyKelvinCubicMetersOut +=
                    (static_cast<double>(cell.depthTemperatureProduct) +
                     static_cast<double>(cell.depthTemperatureProductLow)) *
                    domainZeroCellAreaSquareMeters;
                if (cell.fluidDepthMeters > 1.0e-6f) {
                    maximumTemperatureErrorOut = std::max(
                        maximumTemperatureErrorOut,
                        std::abs(static_cast<double>(cell.temperatureKelvin) - waterTemperatureKelvin)
                    );
                }
            }
        }
    };

    // Part A: Exact external-review reproduction at CFL 0.20, 0.29, and 0.40 on interface (255, 256) -> (256, 256),
    // plus CFL 0.60 crossing the 0.499 workgroup fast-path threshold to prove the exact slow-path donor-sum limiter
    // remains strictly unclipped (scale == 1.0) for 1D unidirectional flows up to CFL < 0.9999.
    constexpr double unclippedCourantTargets[4] = {0.20, 0.29, 0.40, 0.60};
    double measuredTransferredMillimeters[4] = {0.0, 0.0, 0.0, 0.0};
    double expectedTransferredMillimeters[4] = {0.0, 0.0, 0.0, 0.0};
    const double gravityWaveSpeedMetersPerSecond =
        std::sqrt(gravityMetersPerSecondSquared * shallowWaterDepthMeters);

    for (std::size_t caseIndex = 0U; caseIndex < 4U; ++caseIndex) {
        const double targetCourantNumber = unclippedCourantTargets[caseIndex];
        const double velocityEastMetersPerSecond =
            targetCourantNumber * (domainZeroSpacingMeters / singleSubstepDeltaSeconds) - gravityWaveSpeedMetersPerSecond;
        const double expectedDryReceiverDepthMeters =
            (singleSubstepDeltaSeconds / domainZeroSpacingMeters) * shallowWaterDepthMeters *
            (velocityEastMetersPerSecond + 0.5 * gravityWaveSpeedMetersPerSecond);
        expectedTransferredMillimeters[caseIndex] = expectedDryReceiverDepthMeters * 1000.0;

        const std::vector<engine::gpu::GpuSurfaceCellState> initialCaseStates =
            buildUnidirectionalSlabStates(targetCourantNumber);
        double initialVolume = 0.0;
        double initialEnthalpy = 0.0;
        float initialMinimumDepth = 0.0f;
        double unusedTemperatureError = 0.0;
        measureWindowTotals(
            initialCaseStates, 200U, 300U, initialVolume, initialEnthalpy, initialMinimumDepth, unusedTemperatureError
        );

        if (!simulationEngine.uploadSurfaceStatesBlocking(initialCaseStates)) {
            simulationEngine.shutdown();
            return false;
        }
        runSurfaceFrame(singleSubstepDeltaSeconds);

        std::vector<engine::gpu::GpuSurfaceCellState> steppedStates;
        if (!simulationEngine.downloadActiveSurfaceStates(steppedStates)) {
            simulationEngine.shutdown();
            return false;
        }

        double finalVolume = 0.0;
        double finalEnthalpy = 0.0;
        float finalMinimumDepth = 0.0f;
        double finalMaximumTemperatureError = 0.0;
        measureWindowTotals(
            steppedStates, 200U, 300U, finalVolume, finalEnthalpy, finalMinimumDepth, finalMaximumTemperatureError
        );

        const auto& receiverCell = steppedStates[flatSurfaceIndex(0U, 256U, 256U)];
        const auto& donorCell = steppedStates[flatSurfaceIndex(0U, 255U, 256U)];
        measuredTransferredMillimeters[caseIndex] = static_cast<double>(receiverCell.fluidDepthMeters) * 1000.0;

        const double depthErrorMeters =
            std::abs(static_cast<double>(receiverCell.fluidDepthMeters) - expectedDryReceiverDepthMeters);
        const double relativeVolumeDrift =
            std::abs(finalVolume - initialVolume) / std::max(initialVolume, 1.0e-12);
        const double relativeEnthalpyDrift =
            std::abs(finalEnthalpy - initialEnthalpy) / std::max(std::abs(initialEnthalpy), 1.0e-12);

        if (depthErrorMeters > 1.0e-7 ||
            donorCell.fluidDepthMeters < 0.0f ||
            finalMinimumDepth < 0.0f ||
            relativeVolumeDrift > 1.0e-6 ||
            relativeEnthalpyDrift > 1.0e-6 ||
            finalMaximumTemperatureError > 0.05) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#131 unclipped CFL=%.2f): receiver=%.6f mm (expected %.6f mm, err=%.3e m) | "
                "donor=%.6f mm minH=%.3e relV=%.3e relH=%.3e maxdT=%.4f K\n",
                targetCourantNumber,
                measuredTransferredMillimeters[caseIndex],
                expectedTransferredMillimeters[caseIndex],
                depthErrorMeters,
                static_cast<double>(donorCell.fluidDepthMeters) * 1000.0,
                finalMinimumDepth,
                relativeVolumeDrift,
                relativeEnthalpyDrift,
                finalMaximumTemperatureError
            );
            simulationEngine.shutdown();
            return false;
        }
    }

    // Part B: High-CFL unidirectional case (CFL = 1.25) actively invokes the donor-sum limiter, capping outflow at
    // 0.9999 * 1.2 mm = 1.199880 mm without negative depth or mass/enthalpy loss.
    constexpr double highUnidirectionalCourantNumber = 1.25;
    double highCourantMeasuredReceiverMillimeters = 0.0;
    const double highCourantExpectedCappedMillimeters = donorTotalOutflowFraction * shallowWaterDepthMeters * 1000.0;
    {
        const std::vector<engine::gpu::GpuSurfaceCellState> highCourantInitialStates =
            buildUnidirectionalSlabStates(highUnidirectionalCourantNumber);
        double initialVolume = 0.0;
        double initialEnthalpy = 0.0;
        float initialMinimumDepth = 0.0f;
        double unusedTemperatureError = 0.0;
        measureWindowTotals(
            highCourantInitialStates, 200U, 300U, initialVolume, initialEnthalpy, initialMinimumDepth, unusedTemperatureError
        );

        if (!simulationEngine.uploadSurfaceStatesBlocking(highCourantInitialStates)) {
            simulationEngine.shutdown();
            return false;
        }
        runSurfaceFrame(singleSubstepDeltaSeconds);

        std::vector<engine::gpu::GpuSurfaceCellState> highCourantSteppedStates;
        if (!simulationEngine.downloadActiveSurfaceStates(highCourantSteppedStates)) {
            simulationEngine.shutdown();
            return false;
        }

        double finalVolume = 0.0;
        double finalEnthalpy = 0.0;
        float finalMinimumDepth = 0.0f;
        double finalMaximumTemperatureError = 0.0;
        measureWindowTotals(
            highCourantSteppedStates, 200U, 300U, finalVolume, finalEnthalpy, finalMinimumDepth, finalMaximumTemperatureError
        );

        const auto& receiverCell = highCourantSteppedStates[flatSurfaceIndex(0U, 256U, 256U)];
        const auto& donorCell = highCourantSteppedStates[flatSurfaceIndex(0U, 255U, 256U)];
        highCourantMeasuredReceiverMillimeters = static_cast<double>(receiverCell.fluidDepthMeters) * 1000.0;
        const double capErrorMillimeters =
            std::abs(highCourantMeasuredReceiverMillimeters - highCourantExpectedCappedMillimeters);
        const double relativeVolumeDrift =
            std::abs(finalVolume - initialVolume) / std::max(initialVolume, 1.0e-12);
        const double relativeEnthalpyDrift =
            std::abs(finalEnthalpy - initialEnthalpy) / std::max(std::abs(initialEnthalpy), 1.0e-12);

        if (capErrorMillimeters > 1.0e-3 ||
            donorCell.fluidDepthMeters < 0.0f ||
            finalMinimumDepth < 0.0f ||
            relativeVolumeDrift > 1.0e-6 ||
            relativeEnthalpyDrift > 1.0e-6 ||
            finalMaximumTemperatureError > 0.05) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#131 high-CFL 1D limiter CFL=%.2f): receiver=%.6f mm (expected %.6f mm) | "
                "donor=%.6f mm minH=%.3e relV=%.3e relH=%.3e maxdT=%.4f K\n",
                highUnidirectionalCourantNumber,
                highCourantMeasuredReceiverMillimeters,
                highCourantExpectedCappedMillimeters,
                static_cast<double>(donorCell.fluidDepthMeters) * 1000.0,
                finalMinimumDepth,
                relativeVolumeDrift,
                relativeEnthalpyDrift,
                finalMaximumTemperatureError
            );
            simulationEngine.shutdown();
            return false;
        }
    }

    // Part C: 2D four-face high-CFL burst (CFL_east = 0.70, CFL_north = 0.70 -> sum 1.40 > 0.9999) from a single
    // isolated 1.2 mm water cell surrounded by 4 dry neighbors. All 4 outgoing faces share one donor-sum scale.
    double burstCenterRemainingMillimeters = 0.0;
    double burstRelativeVolumeDrift = 0.0;
    {
        std::vector<engine::gpu::GpuSurfaceCellState> burstInitialStates = makeAllDryFlatStates();
        const double burstAxisVelocityMetersPerSecond =
            0.70 * (domainZeroSpacingMeters / singleSubstepDeltaSeconds) - gravityWaveSpeedMetersPerSecond;
        assignFlatWaterColumn(
            burstInitialStates[flatSurfaceIndex(0U, 256U, 256U)],
            shallowWaterDepthMeters,
            burstAxisVelocityMetersPerSecond,
            burstAxisVelocityMetersPerSecond
        );

        if (!simulationEngine.uploadSurfaceStatesBlocking(burstInitialStates)) {
            simulationEngine.shutdown();
            return false;
        }
        runSurfaceFrame(singleSubstepDeltaSeconds);

        std::vector<engine::gpu::GpuSurfaceCellState> burstSteppedStates;
        if (!simulationEngine.downloadActiveSurfaceStates(burstSteppedStates)) {
            simulationEngine.shutdown();
            return false;
        }

        const auto& centerCell = burstSteppedStates[flatSurfaceIndex(0U, 256U, 256U)];
        const auto& eastCell = burstSteppedStates[flatSurfaceIndex(0U, 257U, 256U)];
        const auto& westCell = burstSteppedStates[flatSurfaceIndex(0U, 255U, 256U)];
        const auto& northCell = burstSteppedStates[flatSurfaceIndex(0U, 256U, 257U)];
        const auto& southCell = burstSteppedStates[flatSurfaceIndex(0U, 256U, 255U)];
        const double fiveCellDepthSumMeters =
            static_cast<double>(centerCell.fluidDepthMeters) +
            static_cast<double>(eastCell.fluidDepthMeters) +
            static_cast<double>(westCell.fluidDepthMeters) +
            static_cast<double>(northCell.fluidDepthMeters) +
            static_cast<double>(southCell.fluidDepthMeters);
        const double expectedRemainingMeters = (1.0 - donorTotalOutflowFraction) * shallowWaterDepthMeters;
        burstCenterRemainingMillimeters = static_cast<double>(centerCell.fluidDepthMeters) * 1000.0;
        burstRelativeVolumeDrift =
            std::abs(fiveCellDepthSumMeters - shallowWaterDepthMeters) / shallowWaterDepthMeters;

        const bool burstPassed =
            (centerCell.fluidDepthMeters > 0.0f) &&
            (std::abs(static_cast<double>(centerCell.fluidDepthMeters) - expectedRemainingMeters) < 1.0e-6) &&
            (eastCell.fluidDepthMeters > 0.0f) &&
            (westCell.fluidDepthMeters > 0.0f) &&
            (northCell.fluidDepthMeters > 0.0f) &&
            (southCell.fluidDepthMeters > 0.0f) &&
            (burstRelativeVolumeDrift < 1.0e-6);
        if (!burstPassed) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#131 2D 4-face burst): center=%.6f mm (exp %.6f mm) E/W/N/S=(%.5f,%.5f,%.5f,%.5f) mm relV=%.3e\n",
                burstCenterRemainingMillimeters,
                expectedRemainingMeters * 1000.0,
                static_cast<double>(eastCell.fluidDepthMeters) * 1000.0,
                static_cast<double>(westCell.fluidDepthMeters) * 1000.0,
                static_cast<double>(northCell.fluidDepthMeters) * 1000.0,
                static_cast<double>(southCell.fluidDepthMeters) * 1000.0,
                burstRelativeVolumeDrift
            );
            simulationEngine.shutdown();
            return false;
        }
    }

    // Part D: Bit-exact parity between 5x SurfaceContinuumStep (dt = 1/240 s) and 1x fused 5-substep frame
    // (5/240 s = 1 SurfaceContinuumStep + 2 SurfaceContinuumStepDual) on BOTH CFL 0.29 (unclipped) and CFL 1.25
    // (donor-sum limiter actively engaged across shared tile boundaries).
    auto verifySingleVsDualBitExact = [&](double targetCourantNumber, const char* label) -> bool {
        const std::vector<engine::gpu::GpuSurfaceCellState> initialCaseStates =
            buildUnidirectionalSlabStates(targetCourantNumber);

        if (!simulationEngine.uploadSurfaceStatesBlocking(initialCaseStates)) {
            return false;
        }
        for (int substepIndex = 0; substepIndex < 5; ++substepIndex) {
            runSurfaceFrame(singleSubstepDeltaSeconds);
        }
        std::vector<engine::gpu::GpuSurfaceCellState> singlePathStates;
        if (!simulationEngine.downloadActiveSurfaceStates(singlePathStates)) {
            return false;
        }

        if (!simulationEngine.uploadSurfaceStatesBlocking(initialCaseStates)) {
            return false;
        }
        runSurfaceFrame(5.0 * singleSubstepDeltaSeconds);
        std::vector<engine::gpu::GpuSurfaceCellState> dualPathStates;
        if (!simulationEngine.downloadActiveSurfaceStates(dualPathStates)) {
            return false;
        }

        std::uint32_t mismatchCount = 0U;
        float maximumDepthDifference = 0.0f;
        for (std::uint32_t northIndex = 210U; northIndex <= 290U; ++northIndex) {
            for (std::uint32_t eastIndex = 210U; eastIndex <= 290U; ++eastIndex) {
                const auto& singleCell = singlePathStates[flatSurfaceIndex(0U, eastIndex, northIndex)];
                const auto& dualCell = dualPathStates[flatSurfaceIndex(0U, eastIndex, northIndex)];
                maximumDepthDifference =
                    std::max(maximumDepthDifference, std::abs(singleCell.fluidDepthMeters - dualCell.fluidDepthMeters));
                if (std::memcmp(&singleCell, &dualCell, sizeof(engine::gpu::GpuSurfaceCellState)) != 0) {
                    ++mismatchCount;
                }
            }
        }
        if (mismatchCount > 0U) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#131 single vs dual parity %s CFL=%.2f): mismatches=%u maxDepthDiff=%.3e m\n",
                label,
                targetCourantNumber,
                mismatchCount,
                maximumDepthDifference
            );
            return false;
        }
        return true;
    };

    // Restore physical resistance for bit-exact parity, including the thermal contribution.
    simulationWorld.planetConfiguration.turbulentBasalDragCoefficient = originalTurbulentDrag;
    const bool dualParityPassed =
        uploadAdvectionTestMaterialTable(graphicsDevice, simulationWorld.planetConfiguration, simulationEngine, {}) &&
        verifySingleVsDualBitExact(0.29, "unclipped") &&
        verifySingleVsDualBitExact(1.25, "limited");
    simulationEngine.shutdown();
    if (!dualParityPassed) {
        return false;
    }

    std::printf(
        "[test-gpu] #131 donor-sum limiter CFL sweep: "
        "CFL0.20=%.6f mm (exp %.6f) | CFL0.29=%.6f mm (exp %.6f) | CFL0.40=%.6f mm (exp %.6f) | "
        "CFL0.60=%.6f mm (exp %.6f) | CFL1.25=%.6f mm (cap %.6f) | 2Dbust(rem=%.6f mm relV=%.2e) | singleVsDualBitExact=1\n",
        measuredTransferredMillimeters[0], expectedTransferredMillimeters[0],
        measuredTransferredMillimeters[1], expectedTransferredMillimeters[1],
        measuredTransferredMillimeters[2], expectedTransferredMillimeters[2],
        measuredTransferredMillimeters[3], expectedTransferredMillimeters[3],
        highCourantMeasuredReceiverMillimeters, highCourantExpectedCappedMillimeters,
        burstCenterRemainingMillimeters, burstRelativeVolumeDrift
    );
    return true;
}

// Verifies #131 v3 external-review fix: elevation-shift-invariant Audusse hydrostatic depth reconstruction
// guarantees 0 <= reconstructedDepth <= mobileDepth at arbitrary bedrock elevation (z = 0 m vs z = 2048 m, flat
// and sloped), reproduces the exact 0.125 mm single-cell CFL 0.29 / 0.45 review table across interior, 16x16
// (15/16), and 12x12 (11/12) workgroup boundaries, exercises fast-path vs slow-path adjacent workgroups, and
// preserves single-substep vs fused dual-substep bit-exact parity on elevated beds.
bool verifyElevatedBedElevationShiftInvariance131(const render::device::GraphicsDevice& graphicsDevice) {
    engine::world::SimulationWorldState simulationWorld = engine::world::createInitialSimulationWorld(42ULL);
    simulationWorld.planetConfiguration.turbulentBasalDragCoefficient = 0.0;
    simulationWorld.planetConfiguration.enableRadiativeCoolingToSpace = false;
    simulationWorld.planetConfiguration.astronomyConfiguration.enableCoriolisForce = false;
    simulationWorld.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
    simulationWorld.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat = false;
    simulationWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
    simulationWorld.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
    simulationWorld.initialPlanetState =
        simulation::planet::initializePlanetState(simulationWorld.planetGrid, simulationWorld.planetConfiguration);
    simulationWorld.currentPlanetState = simulationWorld.initialPlanetState;

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, simulationWorld) ||
        !uploadAdvectionTestMaterialTable(
            graphicsDevice, simulationWorld.planetConfiguration, simulationEngine, {simulation::material::MaterialIdentifier::Water}
        )) {
        return false;
    }

    std::vector<engine::gpu::GpuSurfaceCellState> templateStates;
    if (!simulationEngine.downloadActiveSurfaceStates(templateStates)) {
        simulationEngine.shutdown();
        return false;
    }

    const simulation::material::MaterialIdentifier waterMaterial = simulation::material::MaterialIdentifier::Water;
    const float waterMaterialIndex =
        static_cast<float>(simulation::material::computeGpuMaterialTableIndex(waterMaterial));
    const float waterThermodynamicMaterialIndex = static_cast<float>(
        simulation::material::computeGpuMaterialTableIndex(
            simulation::material::resolveThermodynamicMaterialIdentifier(waterMaterial)
        )
    );
    constexpr double waterTemperatureKelvin = 293.15;
    const double waterSpecificEnthalpy =
        simulation::material::computeSpecificEnthalpyEquivalentKelvin(waterTemperatureKelvin, waterMaterial);
    const double gravityMetersPerSecondSquared =
        simulationWorld.planetConfiguration.surfaceGravityMetersPerSecondSquared;
    const double domainZeroSpacingMeters = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[0U]);
    constexpr double singleSubstepDeltaSeconds = 1.0 / 240.0;
    constexpr double subMillimeterWaterDepthMeters = 0.000125; // 0.125 mm film
    constexpr double velocityDivisionDepthFloorMeters = 0.001; // 1.0 mm production stencil denominator
    constexpr double donorTotalOutflowFraction = 0.9999;
    constexpr float elevatedBedrockMeters = 2048.0f;

    auto assignWaterColumnAtElevation = [&](engine::gpu::GpuSurfaceCellState& cell,
                                            double fluidDepthMeters,
                                            float bedrockElevationMeters,
                                            double momentumEastMetersSquaredPerSecond,
                                            double momentumNorthMetersSquaredPerSecond) {
        const double totalEnthalpy = fluidDepthMeters * waterSpecificEnthalpy;
        const float enthalpyHigh = static_cast<float>(totalEnthalpy);
        const float enthalpyLow = static_cast<float>(totalEnthalpy - static_cast<double>(enthalpyHigh));
        cell.fluidDepthMeters = static_cast<float>(fluidDepthMeters);
        cell.momentumEastMetersSquaredPerSecond = static_cast<float>(momentumEastMetersSquaredPerSecond);
        cell.momentumNorthMetersSquaredPerSecond = static_cast<float>(momentumNorthMetersSquaredPerSecond);
        cell.temperatureKelvin = static_cast<float>(waterTemperatureKelvin);
        cell.depthTemperatureProduct = enthalpyHigh;
        cell.depthTemperatureProductLow = enthalpyLow;
        cell.depthRateMetersPerSecond = 0.0f;
        cell.temperatureRateKelvinPerSecond = 0.0f;
        cell.solidFraction = 0.0f;
        cell.bedrockElevationMeters = bedrockElevationMeters;
        cell.gpuMaterialIndex = waterMaterialIndex;
        cell.thermodynamicMaterialIndex = waterThermodynamicMaterialIndex;
    };

    auto makeAllDryStatesAtElevation = [&](float bedrockElevationMeters) {
        std::vector<engine::gpu::GpuSurfaceCellState> states = templateStates;
        for (auto& cell : states) {
            assignWaterColumnAtElevation(cell, 0.0, bedrockElevationMeters, 0.0, 0.0);
        }
        return states;
    };

    auto runSurfaceFrame = [&](double frameDeltaSeconds) {
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        simulationEngine.dispatchFrameSimulation(
            commandBuffer,
            simulationWorld,
            frameDeltaSeconds,
            glm::vec3{0.0f, 20.0f, 0.0f},
            glm::vec3{0.0f, -1.0f, 0.0f},
            false
        );
        SDL_SubmitGPUCommandBuffer(commandBuffer);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    };

    auto computeAxisMomentumForTargetCourant = [&](double fluidDepthMeters, double targetCourantNumber) {
        const double gravityWaveSpeedMetersPerSecond =
            std::sqrt(gravityMetersPerSecondSquared * fluidDepthMeters);
        const double axisSpeedMetersPerSecond =
            targetCourantNumber * (domainZeroSpacingMeters / singleSubstepDeltaSeconds) - gravityWaveSpeedMetersPerSecond;
        return std::max(fluidDepthMeters, velocityDivisionDepthFloorMeters) * axisSpeedMetersPerSecond;
    };

    struct ProbePosition {
        const char* label;
        std::uint32_t eastIndex;
        std::uint32_t northIndex;
    };
    const std::array<ProbePosition, 3> probePositions = {{
        {"interior(135,135)", 135U, 135U},
        {"singleBoundary(15,15)", 15U, 15U},
        {"dualBoundary(11,83)", 11U, 83U},
    }};

    auto sumFiveCellStencil = [](const std::vector<engine::gpu::GpuSurfaceCellState>& states,
                                 std::uint32_t eastIndex,
                                 std::uint32_t northIndex,
                                 double& depthSumMetersOut,
                                 double& enthalpySumOut,
                                 float& minimumDepthMetersOut,
                                 double& maximumTemperatureErrorOut) {
        const std::array<std::pair<std::uint32_t, std::uint32_t>, 5> coordinates = {{
            {eastIndex, northIndex},
            {eastIndex + 1U, northIndex},
            {eastIndex - 1U, northIndex},
            {eastIndex, northIndex + 1U},
            {eastIndex, northIndex - 1U},
        }};
        depthSumMetersOut = 0.0;
        enthalpySumOut = 0.0;
        minimumDepthMetersOut = 1.0e30f;
        maximumTemperatureErrorOut = 0.0;
        for (const auto& coordinate : coordinates) {
            const auto& cell = states[flatSurfaceIndex(0U, coordinate.first, coordinate.second)];
            depthSumMetersOut += static_cast<double>(cell.fluidDepthMeters);
            enthalpySumOut +=
                static_cast<double>(cell.depthTemperatureProduct) +
                static_cast<double>(cell.depthTemperatureProductLow);
            minimumDepthMetersOut = std::min(minimumDepthMetersOut, cell.fluidDepthMeters);
            if (cell.fluidDepthMeters > 1.0e-7f) {
                maximumTemperatureErrorOut = std::max(
                    maximumTemperatureErrorOut,
                    std::abs(static_cast<double>(cell.temperatureKelvin) - waterTemperatureKelvin)
                );
            }
        }
    };

    // Part A: Exact external-review table on a 0.125 mm water cell surrounded by dry neighbors at z = 0 m and
    // z = 2048 m, for CFL = 0.29 and CFL = 0.45 on BOTH axes, placed inside a workgroup and directly on 16x16
    // (x = 15/16) and 12x12 (x = 11/12) workgroup boundaries.
    constexpr double reviewCourantTargets[2] = {0.29, 0.45};
    double elevatedDonorMillimeters[2] = {0.0, 0.0};
    double elevatedVolumeDrift[2] = {0.0, 0.0};
    double elevatedEnthalpyDrift[2] = {0.0, 0.0};

    for (std::size_t caseIndex = 0U; caseIndex < 2U; ++caseIndex) {
        const double targetCourantNumber = reviewCourantTargets[caseIndex];
        const double axisMomentum =
            computeAxisMomentumForTargetCourant(subMillimeterWaterDepthMeters, targetCourantNumber);
        const double expectedRemainingDonorDepthMeters =
            (1.0 - 2.0 * targetCourantNumber) * subMillimeterWaterDepthMeters;
        const double initialCellEnthalpy = subMillimeterWaterDepthMeters * waterSpecificEnthalpy;

        std::vector<engine::gpu::GpuSurfaceCellState> zeroElevationInitialStates = makeAllDryStatesAtElevation(0.0f);
        std::vector<engine::gpu::GpuSurfaceCellState> elevatedInitialStates =
            makeAllDryStatesAtElevation(elevatedBedrockMeters);
        for (const auto& probe : probePositions) {
            assignWaterColumnAtElevation(
                zeroElevationInitialStates[flatSurfaceIndex(0U, probe.eastIndex, probe.northIndex)],
                subMillimeterWaterDepthMeters,
                0.0f,
                axisMomentum,
                axisMomentum
            );
            assignWaterColumnAtElevation(
                elevatedInitialStates[flatSurfaceIndex(0U, probe.eastIndex, probe.northIndex)],
                subMillimeterWaterDepthMeters,
                elevatedBedrockMeters,
                axisMomentum,
                axisMomentum
            );
        }

        if (!simulationEngine.uploadSurfaceStatesBlocking(zeroElevationInitialStates)) {
            simulationEngine.shutdown();
            return false;
        }
        runSurfaceFrame(singleSubstepDeltaSeconds);
        std::vector<engine::gpu::GpuSurfaceCellState> zeroElevationSteppedStates;
        if (!simulationEngine.downloadActiveSurfaceStates(zeroElevationSteppedStates)) {
            simulationEngine.shutdown();
            return false;
        }

        if (!simulationEngine.uploadSurfaceStatesBlocking(elevatedInitialStates)) {
            simulationEngine.shutdown();
            return false;
        }
        runSurfaceFrame(singleSubstepDeltaSeconds);
        std::vector<engine::gpu::GpuSurfaceCellState> elevatedSteppedStates;
        if (!simulationEngine.downloadActiveSurfaceStates(elevatedSteppedStates)) {
            simulationEngine.shutdown();
            return false;
        }

        for (const auto& probe : probePositions) {
            double zeroDepthSum = 0.0;
            double zeroEnthalpySum = 0.0;
            float zeroMinimumDepth = 0.0f;
            double zeroMaximumTemperatureError = 0.0;
            sumFiveCellStencil(
                zeroElevationSteppedStates,
                probe.eastIndex,
                probe.northIndex,
                zeroDepthSum,
                zeroEnthalpySum,
                zeroMinimumDepth,
                zeroMaximumTemperatureError
            );

            double elevatedDepthSum = 0.0;
            double elevatedEnthalpySum = 0.0;
            float elevatedMinimumDepth = 0.0f;
            double elevatedMaximumTemperatureError = 0.0;
            sumFiveCellStencil(
                elevatedSteppedStates,
                probe.eastIndex,
                probe.northIndex,
                elevatedDepthSum,
                elevatedEnthalpySum,
                elevatedMinimumDepth,
                elevatedMaximumTemperatureError
            );

            const auto& zeroDonor = zeroElevationSteppedStates[flatSurfaceIndex(0U, probe.eastIndex, probe.northIndex)];
            const auto& elevatedDonor = elevatedSteppedStates[flatSurfaceIndex(0U, probe.eastIndex, probe.northIndex)];
            const double zeroDonorErrorMeters =
                std::abs(static_cast<double>(zeroDonor.fluidDepthMeters) - expectedRemainingDonorDepthMeters);
            const double elevatedDonorErrorMeters =
                std::abs(static_cast<double>(elevatedDonor.fluidDepthMeters) - expectedRemainingDonorDepthMeters);
            const double relativeVolumeDriftZero =
                std::abs(zeroDepthSum - subMillimeterWaterDepthMeters) / subMillimeterWaterDepthMeters;
            const double relativeEnthalpyDriftZero =
                std::abs(zeroEnthalpySum - initialCellEnthalpy) / std::abs(initialCellEnthalpy);
            const double relativeVolumeDriftElevated =
                std::abs(elevatedDepthSum - subMillimeterWaterDepthMeters) / subMillimeterWaterDepthMeters;
            const double relativeEnthalpyDriftElevated =
                std::abs(elevatedEnthalpySum - initialCellEnthalpy) / std::abs(initialCellEnthalpy);

            double maximumElevationShiftDepthDifference = 0.0;
            double maximumElevationShiftEnthalpyDifference = 0.0;
            const std::array<std::pair<std::uint32_t, std::uint32_t>, 5> stencilCoordinates = {{
                {probe.eastIndex, probe.northIndex},
                {probe.eastIndex + 1U, probe.northIndex},
                {probe.eastIndex - 1U, probe.northIndex},
                {probe.eastIndex, probe.northIndex + 1U},
                {probe.eastIndex, probe.northIndex - 1U},
            }};
            for (const auto& coordinate : stencilCoordinates) {
                const auto& zeroCell = zeroElevationSteppedStates[flatSurfaceIndex(0U, coordinate.first, coordinate.second)];
                const auto& elevatedCell = elevatedSteppedStates[flatSurfaceIndex(0U, coordinate.first, coordinate.second)];
                maximumElevationShiftDepthDifference = std::max(
                    maximumElevationShiftDepthDifference,
                    std::abs(static_cast<double>(elevatedCell.fluidDepthMeters) - static_cast<double>(zeroCell.fluidDepthMeters))
                );
                const double zeroCellEnthalpy =
                    static_cast<double>(zeroCell.depthTemperatureProduct) +
                    static_cast<double>(zeroCell.depthTemperatureProductLow);
                const double elevatedCellEnthalpy =
                    static_cast<double>(elevatedCell.depthTemperatureProduct) +
                    static_cast<double>(elevatedCell.depthTemperatureProductLow);
                maximumElevationShiftEnthalpyDifference = std::max(
                    maximumElevationShiftEnthalpyDifference,
                    std::abs(elevatedCellEnthalpy - zeroCellEnthalpy)
                );
            }

            if (probe.eastIndex == 15U && probe.northIndex == 15U) {
                elevatedDonorMillimeters[caseIndex] = static_cast<double>(elevatedDonor.fluidDepthMeters) * 1000.0;
                elevatedVolumeDrift[caseIndex] = relativeVolumeDriftElevated;
                elevatedEnthalpyDrift[caseIndex] = relativeEnthalpyDriftElevated;
            }

            if (zeroDonorErrorMeters > 1.0e-7 ||
                elevatedDonorErrorMeters > 1.0e-7 ||
                zeroMinimumDepth < 0.0f ||
                elevatedMinimumDepth < 0.0f ||
                relativeVolumeDriftZero > 1.0e-6 ||
                relativeEnthalpyDriftZero > 1.0e-6 ||
                relativeVolumeDriftElevated > 1.0e-6 ||
                relativeEnthalpyDriftElevated > 1.0e-6 ||
                maximumElevationShiftDepthDifference > 1.0e-12 ||
                maximumElevationShiftEnthalpyDifference > 1.0e-9 ||
                zeroMaximumTemperatureError > 0.05 ||
                elevatedMaximumTemperatureError > 0.05) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#131 v3 elevated flat %s CFL=%.2f): donor0=%.6f mm donor2048=%.6f mm "
                    "(exp %.6f mm) | relV0=%.3e relV2048=%.3e relH2048=%.3e | shiftDiff(h=%.3e H=%.3e)\n",
                    probe.label,
                    targetCourantNumber,
                    static_cast<double>(zeroDonor.fluidDepthMeters) * 1000.0,
                    static_cast<double>(elevatedDonor.fluidDepthMeters) * 1000.0,
                    expectedRemainingDonorDepthMeters * 1000.0,
                    relativeVolumeDriftZero,
                    relativeVolumeDriftElevated,
                    relativeEnthalpyDriftElevated,
                    maximumElevationShiftDepthDifference,
                    maximumElevationShiftEnthalpyDifference
                );
                simulationEngine.shutdown();
                return false;
            }
        }
    }

    // Part B1: Elevated sloped lake-at-rest C-property (z = 2048 m + binary-fraction slope, free surface 2048.30 m)
    // spanning both x = 11/12 and x = 15/16 workgroup boundaries over 5 fused substeps.
    double elevatedLakeMaximumDepthDriftMeters = 0.0;
    {
        std::vector<engine::gpu::GpuSurfaceCellState> lakeInitialStates =
            makeAllDryStatesAtElevation(elevatedBedrockMeters + 30.0f);
        constexpr float restingSurfaceElevationMeters = elevatedBedrockMeters + 0.30f;
        double initialLakeDepthSum = 0.0;
        double initialLakeEnthalpySum = 0.0;
        for (std::uint32_t northIndex = 10U; northIndex <= 29U; ++northIndex) {
            for (std::uint32_t eastIndex = 10U; eastIndex <= 29U; ++eastIndex) {
                const float slopeStepMeters =
                    0.015625f * static_cast<float>((eastIndex - 10U) % 8U) +
                    0.0078125f * static_cast<float>((northIndex - 10U) % 4U);
                const float cellBedrockMeters = elevatedBedrockMeters + slopeStepMeters;
                const float cellDepthMeters = restingSurfaceElevationMeters - cellBedrockMeters;
                auto& cell = lakeInitialStates[flatSurfaceIndex(0U, eastIndex, northIndex)];
                assignWaterColumnAtElevation(cell, static_cast<double>(cellDepthMeters), cellBedrockMeters, 0.0, 0.0);
                initialLakeDepthSum += static_cast<double>(cell.fluidDepthMeters);
                initialLakeEnthalpySum +=
                    static_cast<double>(cell.depthTemperatureProduct) +
                    static_cast<double>(cell.depthTemperatureProductLow);
            }
        }

        if (!simulationEngine.uploadSurfaceStatesBlocking(lakeInitialStates)) {
            simulationEngine.shutdown();
            return false;
        }
        runSurfaceFrame(5.0 * singleSubstepDeltaSeconds);
        std::vector<engine::gpu::GpuSurfaceCellState> lakeSteppedStates;
        if (!simulationEngine.downloadActiveSurfaceStates(lakeSteppedStates)) {
            simulationEngine.shutdown();
            return false;
        }

        double finalLakeDepthSum = 0.0;
        double finalLakeEnthalpySum = 0.0;
        double maximumSpeedMetersPerSecond = 0.0;
        double maximumTemperatureError = 0.0;
        for (std::uint32_t northIndex = 10U; northIndex <= 29U; ++northIndex) {
            for (std::uint32_t eastIndex = 10U; eastIndex <= 29U; ++eastIndex) {
                const auto& initialCell = lakeInitialStates[flatSurfaceIndex(0U, eastIndex, northIndex)];
                const auto& steppedCell = lakeSteppedStates[flatSurfaceIndex(0U, eastIndex, northIndex)];
                elevatedLakeMaximumDepthDriftMeters = std::max(
                    elevatedLakeMaximumDepthDriftMeters,
                    std::abs(static_cast<double>(steppedCell.fluidDepthMeters) - static_cast<double>(initialCell.fluidDepthMeters))
                );
                const double speedMetersPerSecond = std::hypot(
                    static_cast<double>(steppedCell.momentumEastMetersSquaredPerSecond),
                    static_cast<double>(steppedCell.momentumNorthMetersSquaredPerSecond)
                ) / std::max(static_cast<double>(steppedCell.fluidDepthMeters), velocityDivisionDepthFloorMeters);
                maximumSpeedMetersPerSecond = std::max(maximumSpeedMetersPerSecond, speedMetersPerSecond);
                maximumTemperatureError = std::max(
                    maximumTemperatureError,
                    std::abs(static_cast<double>(steppedCell.temperatureKelvin) - waterTemperatureKelvin)
                );
                finalLakeDepthSum += static_cast<double>(steppedCell.fluidDepthMeters);
                finalLakeEnthalpySum +=
                    static_cast<double>(steppedCell.depthTemperatureProduct) +
                    static_cast<double>(steppedCell.depthTemperatureProductLow);
            }
        }
        const double lakeRelativeVolumeDrift =
            std::abs(finalLakeDepthSum - initialLakeDepthSum) / std::max(initialLakeDepthSum, 1.0e-12);
        const double lakeRelativeEnthalpyDrift =
            std::abs(finalLakeEnthalpySum - initialLakeEnthalpySum) / std::max(std::abs(initialLakeEnthalpySum), 1.0e-12);
        if (elevatedLakeMaximumDepthDriftMeters > 1.0e-6 ||
            maximumSpeedMetersPerSecond > 1.0e-5 ||
            lakeRelativeVolumeDrift > 1.0e-6 ||
            lakeRelativeEnthalpyDrift > 1.0e-6 ||
            maximumTemperatureError > 0.05) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#131 v3 elevated sloped lake-at-rest): maxdh=%.3e m maxSpeed=%.3e m/s "
                "relV=%.3e relH=%.3e maxdT=%.4f K\n",
                elevatedLakeMaximumDepthDriftMeters,
                maximumSpeedMetersPerSecond,
                lakeRelativeVolumeDrift,
                lakeRelativeEnthalpyDrift,
                maximumTemperatureError
            );
            simulationEngine.shutdown();
            return false;
        }
    }

    // Part B2: Elevated sloped thin-film (0.125 mm) elevation-shift invariance (z = 0 m + slope vs z = 2048 m + slope)
    // across both 15/16 and 11/12 workgroup boundaries with downhill runoff faces and uphill blocking cliffs.
    auto buildSlopedThinFilmStates = [&](float baseElevationMeters, double targetCourantNumber) {
        std::vector<engine::gpu::GpuSurfaceCellState> states = makeAllDryStatesAtElevation(baseElevationMeters);
        const double axisMomentum =
            computeAxisMomentumForTargetCourant(subMillimeterWaterDepthMeters, targetCourantNumber);
        for (const auto& probe : probePositions) {
            assignWaterColumnAtElevation(
                states[flatSurfaceIndex(0U, probe.eastIndex, probe.northIndex)],
                subMillimeterWaterDepthMeters,
                baseElevationMeters,
                axisMomentum,
                axisMomentum
            );
            states[flatSurfaceIndex(0U, probe.eastIndex + 1U, probe.northIndex)].bedrockElevationMeters =
                baseElevationMeters - 0.125f;
            states[flatSurfaceIndex(0U, probe.eastIndex, probe.northIndex + 1U)].bedrockElevationMeters =
                baseElevationMeters - 0.0625f;
            states[flatSurfaceIndex(0U, probe.eastIndex - 1U, probe.northIndex)].bedrockElevationMeters =
                baseElevationMeters + 0.25f;
            states[flatSurfaceIndex(0U, probe.eastIndex, probe.northIndex - 1U)].bedrockElevationMeters =
                baseElevationMeters + 0.25f;
        }
        return states;
    };

    double slopedShiftMaximumDepthDifference = 0.0;
    for (double targetCourantNumber : reviewCourantTargets) {
        const std::vector<engine::gpu::GpuSurfaceCellState> zeroSlopeInitial =
            buildSlopedThinFilmStates(0.0f, targetCourantNumber);
        const std::vector<engine::gpu::GpuSurfaceCellState> elevatedSlopeInitial =
            buildSlopedThinFilmStates(elevatedBedrockMeters, targetCourantNumber);
        const double initialCellEnthalpy = subMillimeterWaterDepthMeters * waterSpecificEnthalpy;

        if (!simulationEngine.uploadSurfaceStatesBlocking(zeroSlopeInitial)) {
            simulationEngine.shutdown();
            return false;
        }
        runSurfaceFrame(singleSubstepDeltaSeconds);
        std::vector<engine::gpu::GpuSurfaceCellState> zeroSlopeStepped;
        if (!simulationEngine.downloadActiveSurfaceStates(zeroSlopeStepped)) {
            simulationEngine.shutdown();
            return false;
        }

        if (!simulationEngine.uploadSurfaceStatesBlocking(elevatedSlopeInitial)) {
            simulationEngine.shutdown();
            return false;
        }
        runSurfaceFrame(singleSubstepDeltaSeconds);
        std::vector<engine::gpu::GpuSurfaceCellState> elevatedSlopeStepped;
        if (!simulationEngine.downloadActiveSurfaceStates(elevatedSlopeStepped)) {
            simulationEngine.shutdown();
            return false;
        }

        for (const auto& probe : probePositions) {
            double elevatedDepthSum = 0.0;
            double elevatedEnthalpySum = 0.0;
            float elevatedMinimumDepth = 0.0f;
            double elevatedMaximumTemperatureError = 0.0;
            sumFiveCellStencil(
                elevatedSlopeStepped,
                probe.eastIndex,
                probe.northIndex,
                elevatedDepthSum,
                elevatedEnthalpySum,
                elevatedMinimumDepth,
                elevatedMaximumTemperatureError
            );
            const auto& donorCell = elevatedSlopeStepped[flatSurfaceIndex(0U, probe.eastIndex, probe.northIndex)];
            const auto& eastDownhill = elevatedSlopeStepped[flatSurfaceIndex(0U, probe.eastIndex + 1U, probe.northIndex)];
            const auto& northDownhill = elevatedSlopeStepped[flatSurfaceIndex(0U, probe.eastIndex, probe.northIndex + 1U)];
            const auto& westUphill = elevatedSlopeStepped[flatSurfaceIndex(0U, probe.eastIndex - 1U, probe.northIndex)];
            const auto& southUphill = elevatedSlopeStepped[flatSurfaceIndex(0U, probe.eastIndex, probe.northIndex - 1U)];

            const std::array<std::pair<std::uint32_t, std::uint32_t>, 5> stencilCoordinates = {{
                {probe.eastIndex, probe.northIndex},
                {probe.eastIndex + 1U, probe.northIndex},
                {probe.eastIndex - 1U, probe.northIndex},
                {probe.eastIndex, probe.northIndex + 1U},
                {probe.eastIndex, probe.northIndex - 1U},
            }};
            for (const auto& coordinate : stencilCoordinates) {
                const auto& zeroCell = zeroSlopeStepped[flatSurfaceIndex(0U, coordinate.first, coordinate.second)];
                const auto& elevatedCell = elevatedSlopeStepped[flatSurfaceIndex(0U, coordinate.first, coordinate.second)];
                slopedShiftMaximumDepthDifference = std::max(
                    slopedShiftMaximumDepthDifference,
                    std::abs(static_cast<double>(elevatedCell.fluidDepthMeters) - static_cast<double>(zeroCell.fluidDepthMeters))
                );
            }

            const double relativeVolumeDrift =
                std::abs(elevatedDepthSum - subMillimeterWaterDepthMeters) / subMillimeterWaterDepthMeters;
            const double relativeEnthalpyDrift =
                std::abs(elevatedEnthalpySum - initialCellEnthalpy) / std::abs(initialCellEnthalpy);

            if (donorCell.fluidDepthMeters <= 0.0f ||
                eastDownhill.fluidDepthMeters <= 0.0f ||
                northDownhill.fluidDepthMeters <= 0.0f ||
                westUphill.fluidDepthMeters != 0.0f ||
                southUphill.fluidDepthMeters != 0.0f ||
                elevatedMinimumDepth < 0.0f ||
                slopedShiftMaximumDepthDifference > 1.0e-12 ||
                relativeVolumeDrift > 1.0e-6 ||
                relativeEnthalpyDrift > 1.0e-6 ||
                elevatedMaximumTemperatureError > 0.05) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#131 v3 elevated sloped film %s CFL=%.2f): donor=%.6f mm east=%.6f mm "
                    "north=%.6f mm west=%.6f mm south=%.6f mm shiftDiff=%.3e relV=%.3e relH=%.3e\n",
                    probe.label,
                    targetCourantNumber,
                    static_cast<double>(donorCell.fluidDepthMeters) * 1000.0,
                    static_cast<double>(eastDownhill.fluidDepthMeters) * 1000.0,
                    static_cast<double>(northDownhill.fluidDepthMeters) * 1000.0,
                    static_cast<double>(westUphill.fluidDepthMeters) * 1000.0,
                    static_cast<double>(southUphill.fluidDepthMeters) * 1000.0,
                    slopedShiftMaximumDepthDifference,
                    relativeVolumeDrift,
                    relativeEnthalpyDrift
                );
                simulationEngine.shutdown();
                return false;
            }
        }
    }

    // Part C: Mixed fast-path / slow-path adjacent workgroups at z = 2048 m AND single-substep vs fused dual-substep
    // bit-exact parity across both x = 15/16 (16x16 tile) and x = 11/12 (12x12 tile) workgroup boundaries.
    auto verifyElevatedSingleVsDualParity = [&](const std::vector<engine::gpu::GpuSurfaceCellState>& initialStates,
                                                const char* label) -> bool {
        if (!simulationEngine.uploadSurfaceStatesBlocking(initialStates)) {
            return false;
        }
        for (int substepIndex = 0; substepIndex < 5; ++substepIndex) {
            runSurfaceFrame(singleSubstepDeltaSeconds);
        }
        std::vector<engine::gpu::GpuSurfaceCellState> singlePathStates;
        if (!simulationEngine.downloadActiveSurfaceStates(singlePathStates)) {
            return false;
        }

        if (!simulationEngine.uploadSurfaceStatesBlocking(initialStates)) {
            return false;
        }
        runSurfaceFrame(5.0 * singleSubstepDeltaSeconds);
        std::vector<engine::gpu::GpuSurfaceCellState> dualPathStates;
        if (!simulationEngine.downloadActiveSurfaceStates(dualPathStates)) {
            return false;
        }

        double initialRegionDepthSum = 0.0;
        double initialRegionEnthalpySum = 0.0;
        double finalRegionDepthSum = 0.0;
        double finalRegionEnthalpySum = 0.0;
        std::uint32_t mismatchCount = 0U;
        float maximumDepthDifference = 0.0f;
        for (std::uint32_t northIndex = 0U; northIndex <= 104U; ++northIndex) {
            for (std::uint32_t eastIndex = 0U; eastIndex <= 48U; ++eastIndex) {
                const auto& initialCell = initialStates[flatSurfaceIndex(0U, eastIndex, northIndex)];
                const auto& singleCell = singlePathStates[flatSurfaceIndex(0U, eastIndex, northIndex)];
                const auto& dualCell = dualPathStates[flatSurfaceIndex(0U, eastIndex, northIndex)];
                initialRegionDepthSum += static_cast<double>(initialCell.fluidDepthMeters);
                initialRegionEnthalpySum +=
                    static_cast<double>(initialCell.depthTemperatureProduct) +
                    static_cast<double>(initialCell.depthTemperatureProductLow);
                finalRegionDepthSum += static_cast<double>(dualCell.fluidDepthMeters);
                finalRegionEnthalpySum +=
                    static_cast<double>(dualCell.depthTemperatureProduct) +
                    static_cast<double>(dualCell.depthTemperatureProductLow);
                maximumDepthDifference =
                    std::max(maximumDepthDifference, std::abs(singleCell.fluidDepthMeters - dualCell.fluidDepthMeters));
                if (std::memcmp(&singleCell, &dualCell, sizeof(engine::gpu::GpuSurfaceCellState)) != 0) {
                    ++mismatchCount;
                }
            }
        }

        const double relativeVolumeDrift =
            std::abs(finalRegionDepthSum - initialRegionDepthSum) / std::max(initialRegionDepthSum, 1.0e-12);
        const double relativeEnthalpyDrift =
            std::abs(finalRegionEnthalpySum - initialRegionEnthalpySum) / std::max(std::abs(initialRegionEnthalpySum), 1.0e-12);
        if (mismatchCount > 0U || relativeVolumeDrift > 1.0e-6 || relativeEnthalpyDrift > 1.0e-6) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#131 v3 elevated single vs dual %s): mismatches=%u maxDepthDiff=%.3e m "
                "relV=%.3e relH=%.3e\n",
                label,
                mismatchCount,
                maximumDepthDifference,
                relativeVolumeDrift,
                relativeEnthalpyDrift
            );
            return false;
        }
        return true;
    };

    std::vector<engine::gpu::GpuSurfaceCellState> mixedWorkgroupElevatedStates =
        makeAllDryStatesAtElevation(elevatedBedrockMeters);
    const double momentumCourant029 = computeAxisMomentumForTargetCourant(subMillimeterWaterDepthMeters, 0.29);
    const double momentumCourant045 = computeAxisMomentumForTargetCourant(subMillimeterWaterDepthMeters, 0.45);
    const double momentumCourant060 = computeAxisMomentumForTargetCourant(subMillimeterWaterDepthMeters, 0.60);
    // (15, 15) stays in fast-path WG (0,0) while (25, 15) forces adjacent WG (1,0) onto the slow path.
    assignWaterColumnAtElevation(
        mixedWorkgroupElevatedStates[flatSurfaceIndex(0U, 15U, 15U)],
        subMillimeterWaterDepthMeters, elevatedBedrockMeters, momentumCourant029, momentumCourant029
    );
    assignWaterColumnAtElevation(
        mixedWorkgroupElevatedStates[flatSurfaceIndex(0U, 25U, 15U)],
        subMillimeterWaterDepthMeters, elevatedBedrockMeters, momentumCourant060, momentumCourant060
    );
    // (11, 83) sits on 12x12 dual-substep boundary (11/12) while (21, 83) forces the east dual tile onto slow path.
    assignWaterColumnAtElevation(
        mixedWorkgroupElevatedStates[flatSurfaceIndex(0U, 11U, 83U)],
        subMillimeterWaterDepthMeters, elevatedBedrockMeters, momentumCourant045, momentumCourant045
    );
    assignWaterColumnAtElevation(
        mixedWorkgroupElevatedStates[flatSurfaceIndex(0U, 21U, 83U)],
        subMillimeterWaterDepthMeters, elevatedBedrockMeters, momentumCourant060, momentumCourant060
    );

    // Verify 1-substep fast/slow boundary agreement and slow-path positivity cap at z = 2048 m.
    if (!simulationEngine.uploadSurfaceStatesBlocking(mixedWorkgroupElevatedStates)) {
        simulationEngine.shutdown();
        return false;
    }
    runSurfaceFrame(singleSubstepDeltaSeconds);
    std::vector<engine::gpu::GpuSurfaceCellState> mixedSteppedOneSubstep;
    if (!simulationEngine.downloadActiveSurfaceStates(mixedSteppedOneSubstep)) {
        simulationEngine.shutdown();
        return false;
    }
    const auto& fastSlowBoundaryDonor = mixedSteppedOneSubstep[flatSurfaceIndex(0U, 15U, 15U)];
    const auto& slowPathElevatedDonor = mixedSteppedOneSubstep[flatSurfaceIndex(0U, 25U, 15U)];
    const double expectedSlowPathRemainingMeters =
        (1.0 - donorTotalOutflowFraction) * subMillimeterWaterDepthMeters;
    double fastSlowDepthSum = 0.0;
    double fastSlowEnthalpySum = 0.0;
    float fastSlowMinimumDepth = 0.0f;
    double fastSlowTemperatureError = 0.0;
    sumFiveCellStencil(
        mixedSteppedOneSubstep, 15U, 15U, fastSlowDepthSum, fastSlowEnthalpySum, fastSlowMinimumDepth, fastSlowTemperatureError
    );
    double slowClusterDepthSum = 0.0;
    double slowClusterEnthalpySum = 0.0;
    float slowClusterMinimumDepth = 0.0f;
    double slowClusterTemperatureError = 0.0;
    sumFiveCellStencil(
        mixedSteppedOneSubstep, 25U, 15U, slowClusterDepthSum, slowClusterEnthalpySum, slowClusterMinimumDepth, slowClusterTemperatureError
    );
    const double initialSingleCellEnthalpy = subMillimeterWaterDepthMeters * waterSpecificEnthalpy;
    const double fastSlowRelativeVolumeDrift =
        std::abs(fastSlowDepthSum - subMillimeterWaterDepthMeters) / subMillimeterWaterDepthMeters;
    const double fastSlowRelativeEnthalpyDrift =
        std::abs(fastSlowEnthalpySum - initialSingleCellEnthalpy) / std::abs(initialSingleCellEnthalpy);
    const double slowClusterRelativeVolumeDrift =
        std::abs(slowClusterDepthSum - subMillimeterWaterDepthMeters) / subMillimeterWaterDepthMeters;
    const double slowClusterRelativeEnthalpyDrift =
        std::abs(slowClusterEnthalpySum - initialSingleCellEnthalpy) / std::abs(initialSingleCellEnthalpy);

    if (std::abs(static_cast<double>(fastSlowBoundaryDonor.fluidDepthMeters) - 0.0000525) > 1.0e-7 ||
        std::abs(static_cast<double>(slowPathElevatedDonor.fluidDepthMeters) - expectedSlowPathRemainingMeters) > 1.0e-7 ||
        slowPathElevatedDonor.fluidDepthMeters <= 0.0f ||
        fastSlowRelativeVolumeDrift > 1.0e-6 ||
        fastSlowRelativeEnthalpyDrift > 1.0e-6 ||
        slowClusterRelativeVolumeDrift > 1.0e-6 ||
        slowClusterRelativeEnthalpyDrift > 1.0e-6) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#131 v3 fast/slow WG boundary z=2048m): boundaryDonor=%.6f mm (exp 0.052500) "
            "slowDonor=%.6f mm (exp %.6f) | relV=(%.3e, %.3e) relH=(%.3e, %.3e)\n",
            static_cast<double>(fastSlowBoundaryDonor.fluidDepthMeters) * 1000.0,
            static_cast<double>(slowPathElevatedDonor.fluidDepthMeters) * 1000.0,
            expectedSlowPathRemainingMeters * 1000.0,
            fastSlowRelativeVolumeDrift,
            slowClusterRelativeVolumeDrift,
            fastSlowRelativeEnthalpyDrift,
            slowClusterRelativeEnthalpyDrift
        );
        simulationEngine.shutdown();
        return false;
    }

    const std::vector<engine::gpu::GpuSurfaceCellState> elevatedSlopedParityInitial =
        buildSlopedThinFilmStates(elevatedBedrockMeters, 0.45);
    const bool parityPassed =
        verifyElevatedSingleVsDualParity(mixedWorkgroupElevatedStates, "flat-z2048-fast-slow") &&
        verifyElevatedSingleVsDualParity(elevatedSlopedParityInitial, "sloped-z2048-CFL0.45");
    simulationEngine.shutdown();
    if (!parityPassed) {
        return false;
    }

    std::printf(
        "[test-gpu] #131 v3 elevated-bed invariance (z=2048m, 0.125mm): "
        "CFL0.29(donor=%.6f mm relV=%.2e relH=%.2e) | CFL0.45(donor=%.6f mm relV=%.2e relH=%.2e) | "
        "slopedLakeMaxDh=%.2e m | slopedShiftDiff=%.2e m | singleVsDualBitExact=1\n",
        elevatedDonorMillimeters[0], elevatedVolumeDrift[0], elevatedEnthalpyDrift[0],
        elevatedDonorMillimeters[1], elevatedVolumeDrift[1], elevatedEnthalpyDrift[1],
        elevatedLakeMaximumDepthDriftMeters,
        slopedShiftMaximumDepthDifference
    );
    return true;
}

} // namespace

bool verifySurfaceSeamsMaterialIdentityAndBoundary88To90(const render::device::GraphicsDevice& graphicsDevice) {
    return verifyProbeHorizonSeamUpload(graphicsDevice) &&
           verifySeamRenderingZeroHoles88(graphicsDevice) &&
           verifySilicateMagmaIdentityPreserved89(graphicsDevice) &&
           verifyDomain3PhysicalBoundaryNoWrap90(graphicsDevice) &&
           verifyShallowDepthConservationAndRunoff131(graphicsDevice) &&
           verifyDonorSumPositivityLimiterCourant131(graphicsDevice) &&
           verifyElevatedBedElevationShiftInvariance131(graphicsDevice) &&
           verifySurfaceHorizonRendering107(graphicsDevice) &&
           verifySpatialPlanetSamplingOnTravel107(graphicsDevice) &&
           verifyPathBDepartureLedgerUploadFailureRecovery107(graphicsDevice) &&
           verifyDistantHorizonsSmoothLod108(graphicsDevice) &&
           verifyCrustReliefPathIndependenceVolumeAndHighProbe108(graphicsDevice);
}

} // namespace derivean::application::test
