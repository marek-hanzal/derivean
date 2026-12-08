#include "VoxelShadowCasterTests.hpp"

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"
#include "world/service/WorldRenderer.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <glm/gtc/matrix_transform.hpp>
#include <memory>
#include <vector>

namespace derivean::application::test {
namespace {

constexpr std::uint32_t imageWidth = 480U;
constexpr std::uint32_t imageHeight = 240U;
constexpr float imageLeftEastMeters = -3.0f;
constexpr float metersPerPixel = 12.0f / static_cast<float>(imageWidth);
constexpr float wallHeightMeters = 2.0f;
constexpr float sunElevationTangent = 0.5f;
using ColumnLuminances = std::array<double, imageWidth>;

double averageLuminance(const ColumnLuminances& luminances, float minimumEastMeters, float maximumEastMeters) {
    double sum = 0.0;
    std::uint32_t columnCount = 0U;
    for (std::uint32_t column = 0U; column < imageWidth; ++column) {
        const float eastMeters = imageLeftEastMeters + (static_cast<float>(column) + 0.5f) * metersPerPixel;
        if (eastMeters >= minimumEastMeters && eastMeters < maximumEastMeters) {
            sum += luminances[column];
            ++columnCount;
        }
    }
    return sum / static_cast<double>(columnCount);
}

float measureShadowEndMeters(
    const ColumnLuminances& openLuminances,
    const ColumnLuminances& wallLuminances,
    double minimumDarkening
) {
    float lastShadowedMeters = 0.0f;
    for (std::uint32_t column = 0U; column < imageWidth; ++column) {
        const float eastMeters = imageLeftEastMeters + (static_cast<float>(column) + 0.5f) * metersPerPixel;
        if (eastMeters >= 0.5f && openLuminances[column] - wallLuminances[column] >= minimumDarkening) {
            lastShadowedMeters = eastMeters;
        }
    }
    return lastShadowedMeters;
}

} // namespace

bool verifyThinVoxelCasterShadows(const render::device::GraphicsDevice& graphicsDevice) {
    namespace gpu = engine::gpu;
    namespace material = simulation::material;
    auto worldState = engine::world::createInitialSimulationWorld(42ULL);
    worldState.isSimulationPaused = true;
    worldState.currentPlanetState.surfaceAtmosphericPressurePascals = 101325.0;
    engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::SurfaceVoxels);

    render::simulation::GpuSimulationEngine simulationEngine;
    render::world::WorldRenderer renderer;
    if (!simulationEngine.initialize(graphicsDevice, worldState) || !renderer.initialize(graphicsDevice)) {
        std::fprintf(stderr, "[test-271] Initializing the renderer failed: %s\n", SDL_GetError());
        return false;
    }
    SDL_GPUDevice* device = graphicsDevice.deviceHandle();
    const auto releaseTexture = [device](SDL_GPUTexture* texture) { SDL_ReleaseGPUTexture(device, texture); };
    const auto releaseTransfer = [device](SDL_GPUTransferBuffer* transfer) { SDL_ReleaseGPUTransferBuffer(device, transfer); };
    SDL_GPUTextureCreateInfo colorInformation{};
    colorInformation.type = SDL_GPU_TEXTURETYPE_2D;
    colorInformation.format = graphicsDevice.swapchainFormat();
    colorInformation.usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET;
    colorInformation.width = imageWidth;
    colorInformation.height = imageHeight;
    colorInformation.layer_count_or_depth = 1U;
    colorInformation.num_levels = 1U;
    colorInformation.sample_count = SDL_GPU_SAMPLECOUNT_1;
    SDL_GPUTextureCreateInfo depthInformation = colorInformation;
    depthInformation.format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
    depthInformation.usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET;
    const std::unique_ptr<SDL_GPUTexture, decltype(releaseTexture)> colorTarget(
        SDL_CreateGPUTexture(device, &colorInformation), releaseTexture
    );
    const std::unique_ptr<SDL_GPUTexture, decltype(releaseTexture)> depthTarget(
        SDL_CreateGPUTexture(device, &depthInformation), releaseTexture
    );
    const SDL_GPUTransferBufferCreateInfo transferInformation{
        SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, imageWidth * imageHeight * 4U, 0U
    };
    const std::unique_ptr<SDL_GPUTransferBuffer, decltype(releaseTransfer)> download(
        SDL_CreateGPUTransferBuffer(device, &transferInformation), releaseTransfer
    );
    if (!colorTarget || !depthTarget || !download) {
        std::fprintf(stderr, "[test-271] Creating render targets failed: %s\n", SDL_GetError());
        return false;
    }

    std::vector<gpu::GpuSurfaceCellState> surfaceStates(gpu::gpuSurfaceTotalCellCount);
    const float graniteIndex = static_cast<float>(material::computeGpuMaterialTableIndex(material::MaterialIdentifier::Granite));
    for (std::uint32_t domain = 0U; domain < gpu::gpuSurfaceDomainCount; ++domain) {
        for (std::uint32_t index = 0U; index < gpu::gpuSurfaceCellsPerDomain; ++index) {
            auto& cell = surfaceStates[domain * gpu::gpuSurfaceCellsPerDomain + index];
            cell.fluidDepthMeters = gpu::gpuSurfaceDomainReferenceDepthMeters[domain];
            cell.thermalColumnDepthMeters = static_cast<float>(worldState.planetConfiguration.referenceFluidDepthMeters);
            cell.temperatureKelvin = 320.0f;
            cell.solidFraction = 1.0f;
            cell.gpuMaterialIndex = graniteIndex;
        }
    }

    const glm::vec3 eyeMeters{3.0f, 12.0f, 0.0f};
    const glm::vec3 sunDirection = glm::normalize(glm::vec3{-1.0f, sunElevationTangent, 0.0f});
    const glm::mat4 viewProjection = glm::orthoRH_ZO(-6.0f, 6.0f, -3.0f, 3.0f, 80.0f, 0.5f) *
        glm::lookAtRH(eyeMeters, glm::vec3{3.0f, 0.0f, 0.0f}, glm::vec3{0.0f, 0.0f, -1.0f});
    const bool usesBlueFirst = colorInformation.format == SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM ||
        colorInformation.format == SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM_SRGB;
    const auto captureLuminance = [&](ColumnLuminances& luminances, double& frameMilliseconds) {
        const auto start = std::chrono::steady_clock::now();
        SDL_GPUCommandBuffer* commands = SDL_AcquireGPUCommandBuffer(device);
        if (commands == nullptr) {
            return false;
        }
        renderer.drawWorld(
            commands, colorTarget.get(), depthTarget.get(), {imageWidth, imageHeight}, simulationEngine, worldState,
            viewProjection, eyeMeters, sunDirection
        );
        SDL_GPUCopyPass* copy = SDL_BeginGPUCopyPass(commands);
        if (copy == nullptr) {
            SDL_CancelGPUCommandBuffer(commands);
            renderer.resolveHorizonSubmission(commands, false);
            return false;
        }
        const SDL_GPUTextureRegion region{colorTarget.get(), 0U, 0U, 0U, 0U, 0U, imageWidth, imageHeight, 1U};
        const SDL_GPUTextureTransferInfo destination{download.get(), 0U, imageWidth, imageHeight};
        SDL_DownloadFromGPUTexture(copy, &region, &destination);
        SDL_EndGPUCopyPass(copy);
        const bool submitted = SDL_SubmitGPUCommandBuffer(commands);
        renderer.resolveHorizonSubmission(commands, submitted);
        if (!submitted || !SDL_WaitForGPUIdle(device)) {
            return false;
        }
        frameMilliseconds = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
        const auto* pixels = static_cast<const std::uint8_t*>(SDL_MapGPUTransferBuffer(device, download.get(), false));
        if (pixels == nullptr) {
            return false;
        }
        constexpr std::uint32_t firstRow = imageHeight / 4U;
        constexpr std::uint32_t lastRow = 3U * imageHeight / 4U;
        for (std::uint32_t row = firstRow; row < lastRow; ++row) {
            for (std::uint32_t column = 0U; column < imageWidth; ++column) {
                const auto* pixel = pixels + (row * imageWidth + column) * 4U;
                luminances[column] +=
                    0.2126 * pixel[usesBlueFirst ? 2 : 0] + 0.7152 * pixel[1] + 0.0722 * pixel[usesBlueFirst ? 0 : 2];
            }
        }
        SDL_UnmapGPUTransferBuffer(device, download.get());
        for (auto& luminance : luminances) {
            luminance /= static_cast<double>(lastRow - firstRow);
        }
        return true;
    };

    constexpr std::array wallWidthsInVoxels{0U, 1U, 6U};
    constexpr auto center = gpu::gpuSurfaceDomainHalfDimension;
    constexpr auto dimension = gpu::gpuSurfaceDomainDimension;
    std::array<ColumnLuminances, wallWidthsInVoxels.size()> captures{};
    std::array<double, wallWidthsInVoxels.size()> frameMilliseconds{};
    for (std::size_t scene = 0U; scene < wallWidthsInVoxels.size(); ++scene) {
        for (std::uint32_t row = center - 80U; row < center + 80U; ++row) {
            for (std::uint32_t column = center - wallWidthsInVoxels[scene]; column < center; ++column) {
                surfaceStates[row * dimension + column].bedrockElevationMeters = wallHeightMeters;
            }
        }
        if (!simulationEngine.uploadSurfaceStatesBlocking(surfaceStates) ||
            !captureLuminance(captures[scene], frameMilliseconds[scene])) {
            std::fprintf(stderr, "[test-271] Rendering wall width %u failed: %s\n", wallWidthsInVoxels[scene], SDL_GetError());
            return false;
        }
    }

    const double open = averageLuminance(captures[0], 2.8f, 3.2f);
    const double thin = averageLuminance(captures[1], 2.8f, 3.2f);
    const double wide = averageLuminance(captures[2], 2.8f, 3.2f);
    const double minimumDarkening = 0.5 * (open - wide);
    const float thinEndMeters = measureShadowEndMeters(captures[0], captures[1], minimumDarkening);
    const float wideEndMeters = measureShadowEndMeters(captures[0], captures[2], minimumDarkening);
    constexpr float expectedEndMeters = wallHeightMeters / sunElevationTangent;
    // At this angle, the C0 PCF and nearest-texel footprint projects to about 0.14 m along the ground.
    // The receiver's normal offset projects to about 0.12 m. Allow the remaining margin for image sampling
    // and rasterizer bias, well below a voxel column's 2 m shadow loss from averaging its height in half.
    constexpr float shadowEndToleranceMeters = 0.35f;
    const bool passed = open - wide >= 30.0 && std::abs(thin - wide) <= 12.0 &&
        std::abs(thinEndMeters - expectedEndMeters) <= shadowEndToleranceMeters &&
        std::abs(wideEndMeters - expectedEndMeters) <= shadowEndToleranceMeters;
    std::printf(
        "[test-271] luminance at 3 m (open/thin/wide)=%.1f/%.1f/%.1f | "
        "shadow end (thin/wide/expected)=%.3f/%.3f/%.3f m | frame+readback=%.2f/%.2f/%.2f ms (%s)\n",
        open, thin, wide, thinEndMeters, wideEndMeters, expectedEndMeters,
        frameMilliseconds[0], frameMilliseconds[1], frameMilliseconds[2], passed ? "PASS" : "FAIL"
    );
    return passed;
}

} // namespace derivean::application::test
