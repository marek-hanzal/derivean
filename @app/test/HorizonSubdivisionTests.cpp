#include "HorizonSubdivisionTests.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/service/WorldRenderer.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <glm/gtc/matrix_transform.hpp>
#include <memory>
#include <vector>

namespace derivean::application::test {
namespace {

constexpr std::uint32_t imageSide = 512U;
constexpr std::uint32_t imageBytes = imageSide * imageSide * sizeof(float);
constexpr std::uint32_t firstMeasuredColumn = imageSide / 8U;
constexpr std::uint32_t measuredColumnCount = imageSide * 3U / 4U;
constexpr float transitionHeightMeters = 400000.0f;
constexpr float closestHeightBelowMeters = transitionHeightMeters - 0.5f;
constexpr float closestHeightAboveMeters = transitionHeightMeters + 0.5f;
constexpr float diagnosticFieldOfViewRadians = 0.008f;
constexpr float gameplayFieldOfViewRadians = 0.9f;
using Silhouette = std::array<std::uint32_t, measuredColumnCount>;

std::uint32_t maximumSilhouetteDisplacementPixels(const Silhouette& first, const Silhouette& second) {
    std::uint32_t maximumDisplacement = 0U;
    for (std::size_t columnIndex = 0U; columnIndex < first.size(); ++columnIndex) {
        const auto [lower, higher] = std::minmax(first[columnIndex], second[columnIndex]);
        maximumDisplacement = std::max(maximumDisplacement, higher - lower);
    }
    return maximumDisplacement;
}

} // namespace

bool verifyHorizonSubdivisionContinuity(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace engine;
    auto worldState = world::createInitialSimulationWorld(42ULL);
    world::switchActiveViewMode(worldState, camera::ViewMode::SurfaceVoxels);
    worldState.isSimulationPaused = true;
    auto& configuration = worldState.planetConfiguration;
    configuration.primaryFluidMaterial = simulation::material::MaterialIdentifier::Granite;
    configuration.initialWaveAmplitudeMeters = 0.0;
    configuration.initialTemperatureAnomalyKelvin = 0.0;
    const double tangentAngleRadians = std::acos(configuration.planetRadiusMeters /
        (configuration.planetRadiusMeters + transitionHeightMeters));
    const auto tangentDirection = simulation::math::addVectors(
        simulation::math::scaleVector(worldState.surfaceAnchor.upAxis, std::cos(tangentAngleRadians)),
        simulation::math::scaleVector(worldState.surfaceAnchor.northAxis, std::sin(tangentAngleRadians))
    );
    const glm::vec3 viewDirection{
        0.0f, -static_cast<float>(std::sin(tangentAngleRadians)), -static_cast<float>(std::cos(tangentAngleRadians))
    };
    const glm::vec3 sunDirection{0.0f, 1.0f, 0.0f};
    // Build the rotation at the origin so adding a unit vector to a 400 km eye cannot round the pitch.
    const auto viewRotation = glm::lookAtRH(glm::vec3{0.0f}, viewDirection, glm::vec3{0.0f, 1.0f, 0.0f});

    const auto device = graphicsDevice.deviceHandle();
    SDL_GPUTextureCreateInfo colorInformation{};
    colorInformation.type = SDL_GPU_TEXTURETYPE_2D;
    colorInformation.format = graphicsDevice.swapchainFormat();
    colorInformation.usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET;
    colorInformation.width = colorInformation.height = imageSide;
    colorInformation.layer_count_or_depth = colorInformation.num_levels = 1U;
    colorInformation.sample_count = SDL_GPU_SAMPLECOUNT_1;
    auto depthInformation = colorInformation;
    depthInformation.format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
    depthInformation.usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET;
    const auto releaseTexture = [device](SDL_GPUTexture* texture) { SDL_ReleaseGPUTexture(device, texture); };
    const auto releaseBuffer = [device](SDL_GPUTransferBuffer* buffer) { SDL_ReleaseGPUTransferBuffer(device, buffer); };
    const std::unique_ptr<SDL_GPUTexture, decltype(releaseTexture)> color(
        SDL_CreateGPUTexture(device, &colorInformation), releaseTexture);
    const std::unique_ptr<SDL_GPUTexture, decltype(releaseTexture)> depth(
        SDL_CreateGPUTexture(device, &depthInformation), releaseTexture);
    const SDL_GPUTransferBufferCreateInfo transferInformation{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, imageBytes, 0U};
    const std::unique_ptr<SDL_GPUTransferBuffer, decltype(releaseBuffer)> transfer(
        SDL_CreateGPUTransferBuffer(device, &transferInformation), releaseBuffer);
    if (!color || !depth || !transfer) {
        return false;
    }

    Silhouette smoothSilhouette{};
    bool passed = true;
    for (const bool elevatedTerrain : {false, true}) {
        auto& initialPlanet = worldState.initialPlanetState;
        initialPlanet = simulation::planet::initializePlanetState(worldState.planetGrid, configuration);
        for (std::size_t cellIndex = 0U; cellIndex < initialPlanet.bedrockElevationMeters.size(); ++cellIndex) {
            // A Gaussian ridge centered on the sightline to the limb ensures the relief fixture actually affects it.
            const double tangentDot = simulation::math::computeDotProduct(
                tangentDirection, worldState.planetGrid.cellDirections[cellIndex]
            );
            initialPlanet.bedrockElevationMeters[cellIndex] = elevatedTerrain
                ? 1600.0 * std::exp(-std::max(0.0, 1.0 - tangentDot) / 0.00015)
                : 0.0;
            initialPlanet.fluidDepthMeters[cellIndex] = configuration.referenceFluidDepthMeters;
        }
        worldState.currentPlanetState = initialPlanet;
        worldState.currentPlanetState.surfaceAtmosphericPressurePascals = 0.0;

        render::simulation::GpuSimulationEngine simulationEngine;
        render::world::WorldRenderer renderer;
        if (!simulationEngine.initialize(graphicsDevice, worldState) || !renderer.initialize(graphicsDevice)) {
            return false;
        }
        const auto capture = [&](float altitudeMeters, float fieldOfViewRadians, Silhouette* silhouette) {
            const glm::vec3 eye{0.0f, altitudeMeters, 0.0f};
            worldState.cameraState.surfacePositionMeters = eye;
            worldState.cameraState.verticalFieldOfViewRadians = fieldOfViewRadians;
            const auto viewProjection = camera::computeReversedZProjectionMatrix(fieldOfViewRadians, 1.0f, 0.08f, 2.0e7f) *
                glm::translate(viewRotation, -eye);
            auto* commands = SDL_AcquireGPUCommandBuffer(device);
            if (commands == nullptr) {
                return false;
            }
            renderer.drawWorld(commands, color.get(), depth.get(), {imageSide, imageSide}, simulationEngine, worldState,
                               viewProjection, eye, sunDirection);
            if (silhouette != nullptr) {
                auto* copyPass = SDL_BeginGPUCopyPass(commands);
                if (copyPass == nullptr) {
                    SDL_CancelGPUCommandBuffer(commands);
                    renderer.resolveHorizonSubmission(commands, false);
                    return false;
                }
                SDL_GPUTextureRegion source{};
                source.texture = depth.get();
                source.w = source.h = imageSide;
                source.d = 1U;
                const SDL_GPUTextureTransferInfo destination{transfer.get(), 0U, imageSide, imageSide};
                SDL_DownloadFromGPUTexture(copyPass, &source, &destination);
                SDL_EndGPUCopyPass(copyPass);
            }
            auto* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commands);
            renderer.resolveHorizonSubmission(commands, fence != nullptr);
            if (fence == nullptr) {
                return false;
            }
            const bool finished = SDL_WaitForGPUFences(device, true, &fence, 1U);
            SDL_ReleaseGPUFence(device, fence);
            if (!finished || silhouette == nullptr) {
                return finished;
            }
            const auto* pixels = static_cast<const float*>(SDL_MapGPUTransferBuffer(device, transfer.get(), false));
            if (pixels == nullptr) {
                return false;
            }
            bool allColumnsIncludeSkyAndLand = true;
            for (std::uint32_t index = 0U; index < measuredColumnCount; ++index) {
                const std::uint32_t column = firstMeasuredColumn + index;
                std::uint32_t row = 0U;
                while (row < imageSide && pixels[row * imageSide + column] == 0.0f) {
                    ++row;
                }
                (*silhouette)[index] = row;
                allColumnsIncludeSkyAndLand = allColumnsIncludeSkyAndLand && row > 0U && row < imageSide;
            }
            SDL_UnmapGPUTransferBuffer(device, transfer.get());
            if (!allColumnsIncludeSkyAndLand) {
                const auto [minimumRow, maximumRow] = std::minmax_element(silhouette->begin(), silhouette->end());
                std::fprintf(stderr, "[test-292] missing edge at %.1f m and %.3f rad, visible edge rows %u–%u\n",
                             altitudeMeters, fieldOfViewRadians, *minimumRow, *maximumRow);
            }
            return allColumnsIncludeSkyAndLand;
        };

        Silhouette below{}, above{}, belowAgain{}, aboveAgain{};
        if (!capture(closestHeightBelowMeters, diagnosticFieldOfViewRadians, &below) ||
            !capture(closestHeightAboveMeters, diagnosticFieldOfViewRadians, &above) ||
            !capture(closestHeightBelowMeters, diagnosticFieldOfViewRadians, &belowAgain) ||
            !capture(closestHeightAboveMeters, diagnosticFieldOfViewRadians, &aboveAgain)) {
            return false;
        }
        // A 1 m change in tangent altitude moves the analytic limb by 0.026 px at this field of view.
        // Allow one full pixel for discrete raster coverage across the two triangulations.
        const auto ascentDisplacement = maximumSilhouetteDisplacementPixels(below, above);
        const auto descentDisplacement = maximumSilhouetteDisplacementPixels(above, belowAgain);
        const auto repeatDisplacement = std::max(maximumSilhouetteDisplacementPixels(below, belowAgain),
                                                 maximumSilhouetteDisplacementPixels(above, aboveAgain));
        if (!elevatedTerrain) {
            smoothSilhouette = above;
        }
        const auto reliefDisplacement = maximumSilhouetteDisplacementPixels(smoothSilhouette, above);
        const bool continuous = ascentDisplacement <= 1U && descentDisplacement <= 1U && repeatDisplacement == 0U &&
            (!elevatedTerrain || reliefDisplacement >= 4U);
        std::printf("[test-292] relief=%d narrow edge ascent=%u descent=%u repeat=%u relief=%u px %s\n",
                    elevatedTerrain, ascentDisplacement, descentDisplacement, repeatDisplacement, reliefDisplacement,
                    continuous ? "PASS" : "FAIL");
        passed = passed && continuous;

        if (!capture(closestHeightBelowMeters, gameplayFieldOfViewRadians, &below) ||
            !capture(closestHeightAboveMeters, gameplayFieldOfViewRadians, &above)) {
            return false;
        }
        const auto normalViewDisplacement = maximumSilhouetteDisplacementPixels(below, above);
        passed = passed && normalViewDisplacement <= 1U;
        std::printf("[test-292] relief=%d normal view edge=%u px %s\n",
                    elevatedTerrain, normalViewDisplacement, normalViewDisplacement <= 1U ? "PASS" : "FAIL");

        constexpr float profileAltitudeMeters = 375000.0f;
        constexpr int profileFrameCount = 12;
        if (!capture(profileAltitudeMeters, gameplayFieldOfViewRadians, nullptr)) {
            return false;
        }
        const auto profileStart = std::chrono::steady_clock::now();
        for (int frameIndex = 0; frameIndex < profileFrameCount; ++frameIndex) {
            if (!capture(profileAltitudeMeters, gameplayFieldOfViewRadians, nullptr)) {
                return false;
            }
        }
        const double millisecondsPerFrame = std::chrono::duration<double, std::milli>(
            std::chrono::steady_clock::now() - profileStart
        ).count() / profileFrameCount;
        std::printf("[test-292] relief=%d normal view at 375 km: %.3f ms/frame (%d offscreen frames)\n",
                    elevatedTerrain, millisecondsPerFrame, profileFrameCount);
    }
    return passed;
}

} // namespace derivean::application::test
