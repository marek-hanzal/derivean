#include "player/fixture/PlayerWaveScenarios.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"
#include "world/service/WorldRenderer.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <numbers>
#include <vector>

namespace derivean::application::test::player_contract::submergence {

// 3e. Intentional C-dive sub-surface rendering safety: looking upward from 1.5 m below the surface
//     renders physical underside / bulk fluid radiance with ZERO black/starfield void pixels.
bool verifySubmergedFluidUnderside(const PlayerWaveFixture& fixture) {
    using namespace derivean::engine;

    auto& graphicsDevice = fixture.graphicsDevice;
    auto& waveWorld = fixture.world;
    auto& waveEngine = fixture.simulation;
    const float planetReferenceDepthMeters = fixture.planetReferenceDepthMeters;
    const float magmaMaterialSlot = fixture.magmaMaterialSlot;
    const float waterMaterialSlot = fixture.waterMaterialSlot;

    render::world::WorldRenderer worldRenderer;
    if (!worldRenderer.initialize(graphicsDevice)) {
        waveEngine.shutdown();
        return false;
    }

    constexpr std::uint32_t kOffscreenWidthPixels = 128U;
    constexpr std::uint32_t kOffscreenHeightPixels = 72U;
    const SDL_GPUTextureFormat colorFormat = graphicsDevice.swapchainFormat();
    const bool isBlueGreenRedAlpha =
        (colorFormat == SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM ||
         colorFormat == SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM_SRGB);

    SDL_GPUTextureCreateInfo colorInfo{};
    colorInfo.type = SDL_GPU_TEXTURETYPE_2D;
    colorInfo.format = colorFormat;
    colorInfo.usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
    colorInfo.width = kOffscreenWidthPixels;
    colorInfo.height = kOffscreenHeightPixels;
    colorInfo.layer_count_or_depth = 1U;
    colorInfo.num_levels = 1U;
    colorInfo.sample_count = SDL_GPU_SAMPLECOUNT_1;

    SDL_GPUTextureCreateInfo depthInfo{};
    depthInfo.type = SDL_GPU_TEXTURETYPE_2D;
    depthInfo.format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
    depthInfo.usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET;
    depthInfo.width = kOffscreenWidthPixels;
    depthInfo.height = kOffscreenHeightPixels;
    depthInfo.layer_count_or_depth = 1U;
    depthInfo.num_levels = 1U;
    depthInfo.sample_count = SDL_GPU_SAMPLECOUNT_1;

    SDL_GPUTexture* colorTexture = SDL_CreateGPUTexture(graphicsDevice.deviceHandle(), &colorInfo);
    SDL_GPUTexture* depthTexture = SDL_CreateGPUTexture(graphicsDevice.deviceHandle(), &depthInfo);
    SDL_GPUTransferBufferCreateInfo downloadInfo{
        SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
        kOffscreenWidthPixels * kOffscreenHeightPixels * 4U,
        0U,
    };
    SDL_GPUTransferBuffer* downloadBuffer =
        SDL_CreateGPUTransferBuffer(graphicsDevice.deviceHandle(), &downloadInfo);

    bool renderCheckPassed = (colorTexture != nullptr && depthTexture != nullptr && downloadBuffer != nullptr);
    auto renderSubmergedFluidCheck = [&](float materialSlot, float temperatureKelvin, float enthalpyKelvin,
                                         double atmosphericPressurePascals,
                                         double& outMeanRed, double& outMeanBlue,
                                         std::uint32_t& outDarkVoidPixelCount) -> bool {
        std::vector<gpu::GpuSurfaceCellState> fluidStates;
        if (!waveEngine.downloadActiveSurfaceStates(fluidStates)) {
            return false;
        }
        for (std::uint32_t domainIndex = 0U; domainIndex < 4U; ++domainIndex) {
            const float referenceDepthMeters = gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex];
            const std::size_t domainBase = static_cast<std::size_t>(domainIndex) * 512U * 512U;
            for (std::size_t cellIndex = 0U; cellIndex < 512U * 512U; ++cellIndex) {
                auto& cell = fluidStates[domainBase + cellIndex];
                cell.fluidDepthMeters = referenceDepthMeters;
                cell.bedrockElevationMeters = 0.0f;
                cell.temperatureKelvin = temperatureKelvin;
                cell.depthTemperatureProduct = referenceDepthMeters * enthalpyKelvin;
                cell.depthTemperatureProductLow = 0.0f;
                cell.solidFraction = 0.0f;
                cell.gpuMaterialIndex = materialSlot;
                cell.thermodynamicMaterialIndex = materialSlot;
                cell.thermalColumnDepthMeters = planetReferenceDepthMeters;
            }
        }
        if (!waveEngine.uploadSurfaceStatesBlocking(fluidStates)) {
            return false;
        }
        waveWorld.currentPlanetState.surfaceAtmosphericPressurePascals = atmosphericPressurePascals;
        waveWorld.cameraState.isWalkModeEnabled = true;
        waveWorld.cameraState.surfaceYawRadians = 0.0f;
        waveWorld.cameraState.surfacePitchRadians = 0.75f; // Looking upward at wave underside!
        waveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 0.0f, 0.0f};
        dispatchBlockingWaveProbe(fixture, 0.0);
        const float surfaceMeters = waveWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters;
        waveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, surfaceMeters - 1.5f, 0.0f};
        dispatchBlockingWaveProbe(fixture, 0.0);

        const glm::mat4 projectionMatrix = camera::computeReversedZProjectionMatrix(
            waveWorld.cameraState.verticalFieldOfViewRadians,
            static_cast<float>(kOffscreenWidthPixels) / static_cast<float>(kOffscreenHeightPixels),
            0.08f,
            5000000.0f
        );
        const glm::mat4 viewMatrix =
            camera::computeCameraViewMatrix(waveWorld.cameraState, camera::ViewMode::SurfaceVoxels);
        const glm::mat4 viewProjectionMatrix = projectionMatrix * viewMatrix;
        SDL_GPUCommandBuffer* renderCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        worldRenderer.drawWorld(
            renderCommandBuffer,
            colorTexture,
            depthTexture,
            {kOffscreenWidthPixels, kOffscreenHeightPixels},
            waveEngine,
            waveWorld,
            viewProjectionMatrix,
            waveWorld.cameraState.surfacePositionMeters,
            glm::normalize(glm::vec3{0.25f, 0.90f, 0.35f})
        );
        SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(renderCommandBuffer);
        SDL_GPUTextureRegion sourceRegion{
            colorTexture, 0U, 0U, 0U, 0U, 0U, kOffscreenWidthPixels, kOffscreenHeightPixels, 1U
        };
        SDL_GPUTextureTransferInfo destinationInfo{
            downloadBuffer, 0U, kOffscreenWidthPixels, kOffscreenHeightPixels
        };
        SDL_DownloadFromGPUTexture(copyPass, &sourceRegion, &destinationInfo);
        SDL_EndGPUCopyPass(copyPass);
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(renderCommandBuffer);
        worldRenderer.resolveHorizonSubmission(renderCommandBuffer, fence != nullptr);
        SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
        SDL_ReleaseGPUFence(graphicsDevice.deviceHandle(), fence);

        const auto* mappedPixels =
            static_cast<const std::uint8_t*>(SDL_MapGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuffer, false));
        if (mappedPixels == nullptr) {
            return false;
        }
        double sumRed = 0.0;
        double sumBlue = 0.0;
        std::uint32_t darkVoidPixels = 0U;
        constexpr std::uint32_t kPixelCount = kOffscreenWidthPixels * kOffscreenHeightPixels;
        for (std::uint32_t pixelIndex = 0U; pixelIndex < kPixelCount; ++pixelIndex) {
            const std::size_t byteOffset = static_cast<std::size_t>(pixelIndex) * 4U;
            const double red = static_cast<double>(isBlueGreenRedAlpha ? mappedPixels[byteOffset + 2U] : mappedPixels[byteOffset + 0U]);
            const double green = static_cast<double>(mappedPixels[byteOffset + 1U]);
            const double blue = static_cast<double>(isBlueGreenRedAlpha ? mappedPixels[byteOffset + 0U] : mappedPixels[byteOffset + 2U]);
            const double luminance = 0.2126 * red + 0.7152 * green + 0.0722 * blue;
            sumRed += red;
            sumBlue += blue;
            if (luminance < 4.0) {
                ++darkVoidPixels;
            }
        }
        SDL_UnmapGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuffer);
        outMeanRed = sumRed / static_cast<double>(kPixelCount);
        outMeanBlue = sumBlue / static_cast<double>(kPixelCount);
        outDarkVoidPixelCount = darkVoidPixels;
        return true;
    };

    double magmaMeanRed = 0.0, magmaMeanBlue = 0.0;
    std::uint32_t magmaDarkPixels = 0U;
    double waterMeanRed = 0.0, waterMeanBlue = 0.0;
    std::uint32_t waterDarkPixels = 0U;
    if (renderCheckPassed) {
        renderCheckPassed =
            renderSubmergedFluidCheck(magmaMaterialSlot, 2250.0f, 2250.0f + 400000.0f / 1200.0f, 0.0,
                                      magmaMeanRed, magmaMeanBlue, magmaDarkPixels) &&
            renderSubmergedFluidCheck(waterMaterialSlot, 293.15f, 293.15f + 333500.0f / 4182.0f, 101325.0,
                                      waterMeanRed, waterMeanBlue, waterDarkPixels);
    }

    if (downloadBuffer != nullptr) SDL_ReleaseGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuffer);
    if (depthTexture != nullptr) SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), depthTexture);
    if (colorTexture != nullptr) SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), colorTexture);
    worldRenderer.shutdown();

    if (!renderCheckPassed || magmaDarkPixels > 0U || magmaMeanRed < 40.0 ||
        magmaMeanRed <= magmaMeanBlue + 20.0 || waterDarkPixels > 0U || waterMeanBlue < 15.0) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#127 sub-surface underside render): magma(R=%.1f B=%.1f void=%u) water(R=%.1f B=%.1f void=%u)\n",
            magmaMeanRed, magmaMeanBlue, magmaDarkPixels, waterMeanRed, waterMeanBlue, waterDarkPixels
        );
        waveEngine.shutdown();
        return false;
    }
    std::printf(
        "[test-gpu] #127 sub-surface underside render (1.5 m below waves): magma(R=%.1f B=%.1f void=%u) | water(R=%.1f B=%.1f void=%u)\n",
        magmaMeanRed, magmaMeanBlue, magmaDarkPixels, waterMeanRed, waterMeanBlue, waterDarkPixels
    );
    return true;
}

} // namespace derivean::application::test::player_contract::submergence
