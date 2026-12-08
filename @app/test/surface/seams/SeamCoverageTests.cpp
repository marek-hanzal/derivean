// The rendered seam fixture shares its seeded scene and captures to compare coverage at the same seam from above and from the side (367 lines).
#include "surface/seams/SurfaceSeamChecks.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/fn/BuildGpuInitialBuffers.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "material/type/MaterialIdentifier.hpp"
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

namespace derivean::application::test::surface::seams {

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

} // namespace derivean::application::test::surface::seams
