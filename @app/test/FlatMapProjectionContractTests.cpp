#include "FlatMapProjectionContractTests.hpp"
#include "OrbitalPlayerArrowContractTests.hpp"
#include "SignedGeothermalOverlayContractTests.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "globe/fn/RaycastPlanetGlobe.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"
#include "world/service/WorldRenderer.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <numbers>
#include <vector>

namespace derivean::application::test {

bool verifyFlatMapProjection(const render::device::GraphicsDevice& graphicsDevice) {
    constexpr std::uint32_t imageWidth = 1280U;
    constexpr std::uint32_t imageHeight = 720U;
    constexpr float viewportAspect = static_cast<float>(imageWidth) / imageHeight;
    constexpr std::uint32_t bytesPerPixel = 4U;
    constexpr std::uint32_t imageBytes = imageWidth * imageHeight * bytesPerPixel;
    constexpr double halfTurn = std::numbers::pi;
    constexpr double quarterTurn = halfTurn * 0.5;
    const auto device = graphicsDevice.deviceHandle();
    auto world = engine::world::createInitialSimulationWorld(42ULL);
    world.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
    world.cameraState.orbitalFlatMapEnabled = true;
    world.cameraState.orbitalUnlitEnabled = true;

    render::simulation::GpuSimulationEngine simulation;
    render::world::WorldRenderer renderer;
    if (!simulation.initialize(graphicsDevice, world) || !renderer.initialize(graphicsDevice)) {
        std::fprintf(stderr, "[test-gpu] flat map setup failed: %s\n", SDL_GetError());
        return false;
    }

    SDL_GPUTextureCreateInfo colorInformation{};
    colorInformation.type = SDL_GPU_TEXTURETYPE_2D;
    colorInformation.format = graphicsDevice.swapchainFormat();
    colorInformation.usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET;
    colorInformation.width = imageWidth;
    colorInformation.height = imageHeight;
    colorInformation.layer_count_or_depth = 1U;
    colorInformation.num_levels = 1U;
    colorInformation.sample_count = SDL_GPU_SAMPLECOUNT_1;
    auto depthInformation = colorInformation;
    depthInformation.format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
    depthInformation.usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET;

    const auto releaseTexture = [device](SDL_GPUTexture* texture) { SDL_ReleaseGPUTexture(device, texture); };
    const std::unique_ptr<SDL_GPUTexture, decltype(releaseTexture)> colorTexture(
        SDL_CreateGPUTexture(device, &colorInformation), releaseTexture
    );
    const std::unique_ptr<SDL_GPUTexture, decltype(releaseTexture)> depthTexture(
        SDL_CreateGPUTexture(device, &depthInformation), releaseTexture
    );
    SDL_GPUTransferBufferCreateInfo transferInformation{};
    transferInformation.usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD;
    transferInformation.size = imageBytes;
    const auto releaseTransferBuffer =
        [device](SDL_GPUTransferBuffer* transferBuffer) { SDL_ReleaseGPUTransferBuffer(device, transferBuffer); };
    const std::unique_ptr<SDL_GPUTransferBuffer, decltype(releaseTransferBuffer)> downloadBuffer(
        SDL_CreateGPUTransferBuffer(device, &transferInformation), releaseTransferBuffer
    );
    if (!colorTexture || !depthTexture || !downloadBuffer) {
        std::fprintf(stderr, "[test-gpu] flat map render targets failed: %s\n", SDL_GetError());
        return false;
    }

    using engine::camera::OrbitalDiagnosticOverlayMode;
    const auto capture = [&](OrbitalDiagnosticOverlayMode overlayMode, std::vector<std::uint8_t>& image) {
        world.cameraState.orbitalDiagnosticOverlayMode = overlayMode;
        const auto viewProjection = engine::camera::computeReversedZProjectionMatrix(
            world.cameraState.verticalFieldOfViewRadians, viewportAspect, 0.08f, 400000.0f
        ) * engine::camera::computeCameraViewMatrix(world.cameraState, world.activeViewMode);
        const auto cameraPosition = engine::camera::computeActiveCameraPosition(world.cameraState, world.activeViewMode);
        auto* commandBuffer = SDL_AcquireGPUCommandBuffer(device);
        if (commandBuffer == nullptr) {
            return false;
        }
        renderer.drawWorld(
            commandBuffer, colorTexture.get(), depthTexture.get(), simulation, world, viewProjection, cameraPosition,
            glm::vec3{0.0f, 1.0f, 0.0f}
        );
        auto* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
        if (copyPass == nullptr) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
            return false;
        }
        SDL_GPUTextureRegion source{};
        source.texture = colorTexture.get();
        source.w = imageWidth;
        source.h = imageHeight;
        source.d = 1U;
        SDL_GPUTextureTransferInfo destination{};
        destination.transfer_buffer = downloadBuffer.get();
        destination.pixels_per_row = imageWidth;
        destination.rows_per_layer = imageHeight;
        SDL_DownloadFromGPUTexture(copyPass, &source, &destination);
        SDL_EndGPUCopyPass(copyPass);
        auto* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        if (fence == nullptr) {
            return false;
        }
        const bool finished = SDL_WaitForGPUFences(device, true, &fence, 1U);
        SDL_ReleaseGPUFence(device, fence);
        if (!finished) {
            return false;
        }
        const auto* pixels = static_cast<const std::uint8_t*>(SDL_MapGPUTransferBuffer(device, downloadBuffer.get(), false));
        if (pixels == nullptr) {
            return false;
        }
        std::copy_n(pixels, imageBytes, image.begin());
        SDL_UnmapGPUTransferBuffer(device, downloadBuffer.get());
        return true;
    };

    struct MapView {
        const char* name;
        float zoom;
        float centerLongitudeRadians;
        float centerLatitudeRadians;
    };
    constexpr float polarZoom = 8.0f;
    constexpr float polarPanLimit = static_cast<float>(quarterTurn) * (1.0f - 1.0f / polarZoom);
    constexpr std::array views{
        MapView{"north", polarZoom, 0.0f, polarPanLimit},
        MapView{"south across dateline", polarZoom, static_cast<float>(halfTurn), -polarPanLimit},
        MapView{"wrap strips", 1.0f, static_cast<float>(halfTurn * 0.8), 0.0f},
    };
    std::vector<std::uint8_t> thermalImage(imageBytes);
    std::vector<std::uint8_t> crustImage(imageBytes);
    bool passed = true;
    for (const auto& view : views) {
        world.cameraState.orbitalFlatZoom = view.zoom;
        world.cameraState.orbitalFlatCenterLonRadians = view.centerLongitudeRadians;
        world.cameraState.orbitalFlatCenterLatRadians = view.centerLatitudeRadians;
        if (!capture(OrbitalDiagnosticOverlayMode::ThermalState, thermalImage) ||
            !capture(OrbitalDiagnosticOverlayMode::CrustAndLithosphereThickness, crustImage)) {
            std::fprintf(stderr, "[test-gpu] flat map capture failed for %s: %s\n", view.name, SDL_GetError());
            return false;
        }

        const auto scale = engine::globe::computeOrbitalFlatMapScale(viewportAspect, view.zoom);
        // The outermost row beyond the visible pole (or above the map at 1x) gives the clear color.
        // The spawn marker has the same color in both overlays, but it still covers real map pixels.
        const auto backgroundOffset = view.centerLatitudeRadians < 0.0f
            ? static_cast<std::size_t>(imageHeight - 1U) * imageWidth * bytesPerPixel
            : 0U;
        std::uint32_t expectedSurfacePixels = 0U;
        std::uint32_t missingSurfacePixels = 0U;
        std::uint32_t unexpectedSurfacePixels = 0U;
        std::uint32_t wrongDirectionPixels = 0U;
        for (std::uint32_t row = 0U; row < imageHeight; ++row) {
            const float screenY = (static_cast<float>(row) + 0.5f) / imageHeight;
            const double latitude = view.centerLatitudeRadians + (1.0 - 2.0 * screenY) * quarterTurn / scale.y;
            for (std::uint32_t column = 0U; column < imageWidth; ++column) {
                const float screenX = (static_cast<float>(column) + 0.5f) / imageWidth;
                const double relativeLongitude = (2.0 * screenX - 1.0) * halfTurn / scale.x;
                const bool expectedSurface = std::abs(latitude) < quarterTurn && std::abs(relativeLongitude) < halfTurn;
                const auto offset = (static_cast<std::size_t>(row) * imageWidth + column) * bytesPerPixel;
                const bool hasSurface = !std::equal(
                    thermalImage.data() + offset, thermalImage.data() + offset + 3U, thermalImage.data() + backgroundOffset
                ) || !std::equal(
                    crustImage.data() + offset, crustImage.data() + offset + 3U, crustImage.data() + backgroundOffset
                );
                expectedSurfacePixels += expectedSurface;
                missingSurfacePixels += expectedSurface && !hasSurface;
                unexpectedSurfacePixels += !expectedSurface && hasSurface;

                const auto hit = engine::globe::raycastOrbitalFlatMap(
                    screenX, screenY, viewportAspect, view.centerLongitudeRadians, view.centerLatitudeRadians, view.zoom
                );
                if (!expectedSurface || !hit.hasValidHit) {
                    wrongDirectionPixels += hit.hasValidHit != expectedSurface;
                    continue;
                }
                const double longitude = relativeLongitude + view.centerLongitudeRadians;
                constexpr double directionTolerance = 1.0e-12;
                wrongDirectionPixels +=
                    std::abs(hit.unitDirection.coordinateX - std::cos(latitude) * std::cos(longitude)) > directionTolerance ||
                    std::abs(hit.unitDirection.coordinateY - std::sin(latitude)) > directionTolerance ||
                    std::abs(hit.unitDirection.coordinateZ + std::cos(latitude) * std::sin(longitude)) > directionTolerance;
            }
        }
        std::printf(
            "[test-gpu] flat map %s: missing=%u/%u outside=%u wrong direction=%u\n",
            view.name, missingSurfacePixels, expectedSurfacePixels, unexpectedSurfacePixels, wrongDirectionPixels
        );
        passed &= expectedSurfacePixels > 0U && missingSurfacePixels == 0U &&
            unexpectedSurfacePixels == 0U && wrongDirectionPixels == 0U;
    }
    // This pixel lies inside the supplemental north-pole triangle, away from its original meridian.
    // Moving the landing marker to the picked direction should paint its center at the same pixel.
    constexpr std::uint32_t markerColumn = 1213U;
    constexpr std::uint32_t markerRow = 71U;
    const auto& northView = views.front();
    world.cameraState.orbitalFlatZoom = northView.zoom;
    world.cameraState.orbitalFlatCenterLonRadians = northView.centerLongitudeRadians;
    world.cameraState.orbitalFlatCenterLatRadians = northView.centerLatitudeRadians;
    const auto markerHit = engine::globe::raycastOrbitalFlatMap(
        (static_cast<float>(markerColumn) + 0.5f) / imageWidth,
        (static_cast<float>(markerRow) + 0.5f) / imageHeight,
        viewportAspect, northView.centerLongitudeRadians, northView.centerLatitudeRadians, northView.zoom
    );
    if (!markerHit.hasValidHit || !capture(OrbitalDiagnosticOverlayMode::ThermalState, thermalImage)) {
        std::fprintf(stderr, "[test-gpu] flat map polar marker baseline failed: %s\n", SDL_GetError());
        return false;
    }
    world.surfaceAnchor.anchorDirection = markerHit.unitDirection;
    if (!capture(OrbitalDiagnosticOverlayMode::ThermalState, crustImage)) {
        std::fprintf(stderr, "[test-gpu] flat map polar marker capture failed: %s\n", SDL_GetError());
        return false;
    }
    const auto markerOffset = (static_cast<std::size_t>(markerRow) * imageWidth + markerColumn) * bytesPerPixel;
    int markerColorDifference = 0;
    for (std::size_t channelIndex = 0U; channelIndex < 3U; ++channelIndex) {
        markerColorDifference += std::abs(crustImage[markerOffset + channelIndex] - thermalImage[markerOffset + channelIndex]);
    }
    // Coverage alone passes when the marker is displaced. The center must change visibly.
    std::printf("[test-gpu] flat map picked polar marker: color difference=%d\n", markerColorDifference);
    const bool playerArrowPassed = verifyOrbitalPlayerArrow(
        world, imageWidth, imageHeight,
        [&](auto& image) { return capture(OrbitalDiagnosticOverlayMode::ThermalState, image); }
    );
    const bool signedGeothermalPassed = verifySignedGeothermalOverlay(
        graphicsDevice, simulation, world, imageWidth, imageHeight,
        [&](auto& image) { return capture(OrbitalDiagnosticOverlayMode::GeothermalFlux, image); }
    );
    return passed && markerColorDifference >= 80 && playerArrowPassed && signedGeothermalPassed;
}

} // namespace derivean::application::test
