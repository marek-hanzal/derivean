#include "surface/horizon/HorizonSeamChecks.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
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

namespace derivean::application::test::surface::horizon {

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

} // namespace derivean::application::test::surface::horizon
