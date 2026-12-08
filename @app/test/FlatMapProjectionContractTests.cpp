#include "FlatMapProjectionContractTests.hpp"
#include "FlatMapNavigationContractTests.hpp"
#include "OrbitalFrameCapture.hpp"
#include "OrbitalPlayerArrowContractTests.hpp"
#include "SignedGeothermalOverlayContractTests.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "globe/fn/RaycastPlanetGlobe.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/service/WorldRenderer.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <numbers>
#include <vector>

namespace derivean::application::test {

bool verifyFlatMapProjection(const render::device::GraphicsDevice& graphicsDevice) {
    constexpr float invalidCoordinate = std::numeric_limits<float>::quiet_NaN();
    constexpr float infiniteCoordinate = std::numeric_limits<float>::infinity();
    constexpr std::array outsideCoordinates{
        glm::vec2{-0.01f, 0.5f}, glm::vec2{0.5f, -0.01f},
        glm::vec2{1.0f, 0.5f}, glm::vec2{0.5f, 1.0f},
        glm::vec2{invalidCoordinate, 0.5f}, glm::vec2{0.5f, invalidCoordinate},
        glm::vec2{infiniteCoordinate, 0.5f}, glm::vec2{0.5f, -infiniteCoordinate},
    };
    const auto mapHasHit = [](const glm::vec2& pointer) {
        return engine::globe::raycastOrbitalFlatMap(pointer.x, pointer.y, 1.6f, 0.0f, 0.0f, 5.0f).hasValidHit;
    };
    const float lastIncludedCoordinate = std::nextafter(1.0f, 0.0f);
    if (!mapHasHit({0.0f, 0.0f}) || !mapHasHit({lastIncludedCoordinate, lastIncludedCoordinate}) ||
        std::any_of(outsideCoordinates.begin(), outsideCoordinates.end(), mapHasHit)) {
        std::fprintf(stderr, "[test-gpu] #359 flat map viewport bounds: FAIL\n");
        return false;
    }
    std::printf("[test-gpu] #359 flat map viewport bounds: PASS\n");

    constexpr std::uint32_t imageWidth = 1280U;
    constexpr std::uint32_t imageHeight = 720U;
    constexpr float viewportAspect = static_cast<float>(imageWidth) / imageHeight;
    constexpr std::uint32_t bytesPerPixel = 4U;
    constexpr std::uint32_t imageBytes = imageWidth * imageHeight * bytesPerPixel;
    constexpr double halfTurn = std::numbers::pi;
    constexpr double quarterTurn = halfTurn * 0.5;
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

    const OrbitalFrameCapture frame(graphicsDevice, imageWidth, imageHeight);
    if (!frame.isReady()) {
        std::fprintf(stderr, "[test-gpu] flat map render targets failed: %s\n", SDL_GetError());
        return false;
    }
    using engine::camera::OrbitalDiagnosticOverlayMode;
    const auto capture = [&](OrbitalDiagnosticOverlayMode overlayMode, std::vector<std::uint8_t>& image) {
        world.cameraState.orbitalDiagnosticOverlayMode = overlayMode;
        return frame.capture(renderer, simulation, world, glm::vec3{0.0f, 1.0f, 0.0f}, 1.0f, image);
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
    const bool navigationPassed = verifyFlatMapNavigation(graphicsDevice, simulation, renderer, world);
    return passed && markerColorDifference >= 80 && playerArrowPassed && signedGeothermalPassed && navigationPassed;
}

} // namespace derivean::application::test
