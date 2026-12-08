#include "OrbitalPlayerCompassContractTests.hpp"

#include "OrbitalFrameCapture.hpp"
#include "OrbitalPolarCompassTests.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "globe/fn/RaycastPlanetGlobe.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/service/WorldRenderer.hpp"

#include <SDL3/SDL_stdinc.h>
#include <SDL3/SDL_surface.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <string>

namespace derivean::application::test {
namespace {

using engine::camera::OrbitalDiagnosticOverlayMode;

struct CompassScene {
    const char* name;
    bool flatMap;
    OrbitalDiagnosticOverlayMode overlay;
    float zoom;
    float longitudeDegrees;
    float mapCenterDegrees;
    int headingEast;
    int headingDown;
    float sunlight;
};

constexpr double radiansPerDegree = std::numbers::pi / 180.0;
constexpr int logicalWidth = 1280;
constexpr int logicalHeight = 720;
constexpr int visibilityThreshold = 70;
constexpr int stableBackgroundThreshold = 12;

bool saveFrame(
    std::vector<std::uint8_t>& image, SDL_PixelFormat format, int width, int height, const std::string& path
) {
    auto* surface = SDL_CreateSurfaceFrom(width, height, format, image.data(), width * 4);
    if (surface == nullptr) {
        return false;
    }
    const bool saved = SDL_SaveBMP(surface, path.c_str());
    SDL_DestroySurface(surface);
    return saved;
}

struct CompassFootprint {
    double logicalArea;
    double logicalWidthPixels;
    double logicalHeightPixels;
    int backgroundBrightness;
    bool hasCompassSilhouette;
};

CompassFootprint inspectFrame(
    const CompassScene& scene,
    int width,
    int height,
    int pixelScale,
    const std::vector<std::uint8_t>& image,
    const std::vector<std::uint8_t>& reference
) {
    const auto flatScale = engine::globe::computeOrbitalFlatMapScale(static_cast<float>(width) / height, scene.zoom);
    const double longitudeOffsetRadians =
        std::remainder(scene.longitudeDegrees - scene.mapCenterDegrees, 360.0) * radiansPerDegree;
    const int centerColumn = width / 2 + (scene.flatMap
        ? static_cast<int>(std::lround(flatScale.x * longitudeOffsetRadians * width / (2.0 * std::numbers::pi))) : 0);
    const int centerRow = height / 2;
    const auto pixelOffset = [&](int across, int forward) {
        const int column = centerColumn + across * -scene.headingDown + forward * scene.headingEast;
        const int row = centerRow + across * scene.headingEast + forward * scene.headingDown;
        return (static_cast<std::size_t>(row) * width + static_cast<unsigned>(column)) * 4U;
    };
    const auto colorDifference = [&](std::size_t offset, std::size_t referenceOffset, const auto& against) {
        return std::abs(image[offset] - against[referenceOffset]) +
            std::abs(image[offset + 1U] - against[referenceOffset + 1U]) +
            std::abs(image[offset + 2U] - against[referenceOffset + 2U]);
    };
    const auto differenceAt = [&](int acrossLogical, int forwardLogical) {
        const auto offset = pixelOffset(acrossLogical * pixelScale, forwardLogical * pixelScale);
        return colorDifference(offset, offset, reference);
    };
    const auto center = pixelOffset(0, 0);
    const bool hasCompassSilhouette =
        differenceAt(0, 0) >= visibilityThreshold &&
        differenceAt(0, 13) >= visibilityThreshold &&
        differenceAt(8, -8) >= visibilityThreshold &&
        differenceAt(-8, -8) >= visibilityThreshold &&
        differenceAt(0, -9) <= stableBackgroundThreshold &&
        differenceAt(5, 14) <= stableBackgroundThreshold;

    const int inspectRadius = 24 * pixelScale;
    int fillPixels = 0;
    int left = inspectRadius;
    int right = -inspectRadius;
    int rear = inspectRadius;
    int tip = -inspectRadius;
    for (int forward = -inspectRadius; forward <= inspectRadius; ++forward) {
        for (int across = -inspectRadius; across <= inspectRadius; ++across) {
            const auto offset = pixelOffset(across, forward);
            if (colorDifference(offset, offset, reference) >= visibilityThreshold &&
                colorDifference(offset, center, image) <= 24) {
                ++fillPixels;
                left = std::min(left, across);
                right = std::max(right, across);
                rear = std::min(rear, forward);
                tip = std::max(tip, forward);
            }
        }
    }

    return {
        static_cast<double>(fillPixels) / (pixelScale * pixelScale),
        static_cast<double>(std::max(0, right - left + 1)) / pixelScale,
        static_cast<double>(std::max(0, tip - rear + 1)) / pixelScale,
        (reference[center] + reference[center + 1U] + reference[center + 2U]) / 3,
        hasCompassSilhouette,
    };
}

} // namespace

bool verifyOrbitalPlayerCompassMarker(const render::device::GraphicsDevice& graphicsDevice) {
    constexpr std::array scenes{
        CompassScene{"flat-day", true, OrbitalDiagnosticOverlayMode::NaturalSurface, 2.0f, 0.0f, 0.0f, 0, -1, 1.0f},
        CompassScene{"globe-night", false, OrbitalDiagnosticOverlayMode::NaturalSurface, 26.0f, 0.0f, 0.0f, 0, -1, -1.0f},
        CompassScene{"flat-date-line", true, OrbitalDiagnosticOverlayMode::ThermalState, 8.0f, -179.7f, 179.8f, 1, 0, 1.0f},
        CompassScene{"globe-turned", false, OrbitalDiagnosticOverlayMode::CrustAndLithosphereThickness, 45.0f,
            0.0f, 0.0f, 0, 1, 1.0f},
    };
    auto world = engine::world::createInitialSimulationWorld(42ULL);
    world.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
    // Controlled cold surface isolates daylight contrast. No live physics is advanced in this capture.
    auto& planet = world.initialPlanetState;
    for (std::size_t index = 0U; index < planet.temperatureKelvin.size(); ++index) {
        planet.temperatureKelvin[index] = 300.0;
        planet.depthTemperatureProduct[index] = planet.fluidDepthMeters[index] * planet.temperatureKelvin[index];
        planet.solidFraction[index] = 1.0;
        planet.cellMaterialIdentifiers[index] = simulation::material::MaterialIdentifier::Granite;
    }
    world.currentPlanetState = planet;
    render::simulation::GpuSimulationEngine simulation;
    render::world::WorldRenderer renderer;
    if (!simulation.initialize(graphicsDevice, world) || !renderer.initialize(graphicsDevice)) {
        std::fprintf(stderr, "[test-gpu] #278 compass setup: %s\n", SDL_GetError());
        return false;
    }

    const auto setAnchor = [&](double longitudeDegrees) {
        world.surfaceAnchor = engine::voxel::buildSurfaceAnchorAtDirection(
            world.planetGrid, derivean::simulation::sphere::computeDirectionFromGeographicDegrees(0.0, longitudeDegrees)
        );
    };
    const char* captureDirectory = SDL_getenv("DERIVEAN_COMPASS_CAPTURE_DIRECTORY");
    const auto captureFormat = SDL_GetPixelFormatFromGPUTextureFormat(graphicsDevice.swapchainFormat());
    std::array<CompassFootprint, scenes.size()> originalDensity{};
    bool passed = true;
    for (const int pixelScale : {1, 2}) {
        const int width = logicalWidth * pixelScale;
        const int height = logicalHeight * pixelScale;
        const OrbitalFrameCapture frame(graphicsDevice, width, height);
        if (!frame.isReady()) {
            std::fprintf(stderr, "[test-gpu] #278 render targets: %s\n", SDL_GetError());
            return false;
        }
        std::vector<std::uint8_t> reference;
        std::vector<std::uint8_t> image;
        for (std::size_t index = 0U; index < scenes.size(); ++index) {
            const auto& scene = scenes[index];
            auto& camera = world.cameraState;
            camera.orbitalFlatMapEnabled = scene.flatMap;
            camera.orbitalDiagnosticOverlayMode = scene.overlay;
            camera.orbitalFlatCenterLonRadians = static_cast<float>(scene.mapCenterDegrees * radiansPerDegree);
            camera.orbitalFlatZoom = scene.flatMap ? scene.zoom : 1.0f;
            camera.orbitalDistanceUnits = scene.flatMap ? 26.0f : scene.zoom;
            camera.orbitalAzimuthRadians = 0.0f;
            camera.orbitalElevationRadians = 0.0f;
            camera.surfaceYawRadians = std::atan2(static_cast<float>(scene.headingEast), -static_cast<float>(scene.headingDown));
            camera.surfacePitchRadians = 1.5f;
            camera.isWalkModeEnabled = false;
            const glm::vec3 sunlight{scene.sunlight, 0.0f, 0.0f};
            setAnchor(scene.longitudeDegrees + 180.0);
            if (!frame.capture(renderer, simulation, world, sunlight, static_cast<float>(pixelScale), reference)) {
                return false;
            }
            setAnchor(scene.longitudeDegrees);
            if (!frame.capture(renderer, simulation, world, sunlight, static_cast<float>(pixelScale), image)) {
                return false;
            }
            if (captureDirectory != nullptr && !saveFrame(image, captureFormat, width, height,
                    std::string(captureDirectory) + "/" + scene.name + "-" + std::to_string(pixelScale) + "x.bmp")) {
                std::fprintf(stderr, "[test-gpu] #278 screenshot: %s\n", SDL_GetError());
                return false;
            }

            const auto footprint = inspectFrame(scene, width, height, pixelScale, image, reference);
            if (pixelScale == 1) {
                originalDensity[index] = footprint;
            }
            const auto standardArea = originalDensity[index].logicalArea;
            const bool consistentDensity = footprint.logicalArea >= 0.88 * standardArea &&
                footprint.logicalArea <= 1.12 * standardArea;
            const bool valid = consistentDensity && footprint.hasCompassSilhouette &&
                footprint.logicalArea >= 220.0 &&
                footprint.logicalWidthPixels >= 21.0 && footprint.logicalHeightPixels >= 24.0;
            std::printf(
                "[test-gpu] #278 %s %dx: fill=%.2f logical pixels, %.1fx%.1f, background=%d, silhouette=%d (%s)\n",
                scene.name, pixelScale, footprint.logicalArea, footprint.logicalWidthPixels, footprint.logicalHeightPixels,
                footprint.backgroundBrightness, footprint.hasCompassSilhouette, valid ? "PASS" : "FAIL"
            );
            passed &= valid;
        }
        passed &= verifyPolarCompassSilhouettes(frame, renderer, simulation, world, width, height, pixelScale);
    }
    const auto [smallest, largest] = std::minmax_element(originalDensity.begin(), originalDensity.end(),
        [](const CompassFootprint& left, const CompassFootprint& right) { return left.logicalArea < right.logicalArea; });
    const bool consistentVisualWeight = largest->logicalArea <= 1.15 * smallest->logicalArea;
    const bool lightAndDark = originalDensity[0].backgroundBrightness > originalDensity[1].backgroundBrightness + 30;
    std::printf("[test-gpu] #278 projection and contrast: consistent weight=%d, daylight and night=%d\n",
        consistentVisualWeight, lightAndDark);
    return passed && consistentVisualWeight && lightAndDark;
}

} // namespace derivean::application::test
