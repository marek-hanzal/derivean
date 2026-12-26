#pragma once

#include "OffscreenGpuReadbackTarget.hpp"
#include "camera/fn/OrbitalGlobeConstants.hpp"
#include "camera/fn/OrbitalOrientationOperations.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "thermal-globe/fn/DrawThermalGlobe.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <SDL3/SDL.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <optional>

namespace derivean::application::test {

[[nodiscard]] inline bool verifyPrimeMeridianOverlayOnGlobeAndFlatMap() {
    render::device::GraphicsDevice headless;
    if (!headless.initialize(nullptr)) {
        return false;
    }
    bool passed = false;
    {
        render::world::SpaceSkyTextures skyTextures;
        render::world::ThermalGlobeStorageBuffers globeBuffers;
        OffscreenGpuReadbackTarget readbackTarget;
        constexpr std::uint32_t targetWidth = 256U;
        constexpr std::uint32_t targetHeight = 256U;
        auto* pipeline = render::world::acquireThermalGlobePipeline(headless, headless.swapchainFormat());
        if (skyTextures.initialize(headless) && globeBuffers.initialize(headless) &&
            readbackTarget.initialize(headless, targetWidth, targetHeight) && pipeline != nullptr) {
            const auto grid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(1U, 6'371'000.0);
            render::world::PlanetSurfaceMap uniformMap{};
            uniformMap.visualRevision = 1U;
            uniformMap.buildSerial = 1U;
            uniformMap.grid = grid;
            uniformMap.meanSurfaceRadiusMeters = 6'371'000.0;
            uniformMap.meanSurfaceTemperatureKelvin = 285.0;
            uniformMap.naturalAlbedoAndTemperature.assign(grid->totalCellCount, glm::vec4{0.10f, 0.22f, 0.38f, 285.0f});
            uniformMap.surfaceReliefGradientsAndElevations.assign(grid->totalCellCount, glm::vec4{0.0f});

            render::world::SpaceSkyLayout skyLayout{};
            skyLayout.sunDirectionAndIrradianceScale = glm::vec4{0.0f, 1.0f, 0.0f, 1.0f};

            struct MeridianSample {
                double maximumColorChannelDelta = -1.0;
                double maximumWarmExcess = -255.0;
            };

            const auto sampleMeridianStrip = [&](bool flatMap, double longitudeRadians) -> MeridianSample {
                engine::camera::CameraState camera{};
                camera.orbitalAzimuthRadians = longitudeRadians;
                camera.orbitalElevationRadians = 0.0f;
                camera.orbitalOrientation = engine::camera::orbitalOrientationFromSpherical(longitudeRadians, 0.0);
                // Keep altitude < 0.55 R so GlobeAxis fades out completely and only the Prime Meridian is sampled.
                camera.orbitalDistanceUnits = engine::camera::orbitalGlobeRenderRadius * 1.45f;
                camera.verticalFieldOfViewRadians = 0.80f;
                camera.orbitalDaylightEnabled = false;
                camera.orbitalFlatMapEnabled = flatMap;
                camera.orbitalFlatZoom = 1.0f;
                camera.orbitalFlatCenterLongitudeRadians = static_cast<float>(longitudeRadians);
                camera.orbitalFlatCenterLatitudeRadians = 0.0f;

                auto* commands = SDL_AcquireGPUCommandBuffer(headless.deviceHandle());
                if (commands == nullptr) {
                    return {};
                }
                const bool drew = render::world::drawThermalGlobe(
                    commands, readbackTarget.colorTexture(), pipeline, skyTextures, globeBuffers, camera, 1.0f, 285.0f,
                    0.94f, skyLayout, std::nullopt, &uniformMap,
                    engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface, false,
                    engine::camera::VectorOverlayMode::None, false);
                if (!drew || !readbackTarget.recordDownload(commands)) {
                    SDL_CancelGPUCommandBuffer(commands);
                    globeBuffers.finishSubmission(false);
                    return {};
                }
                bool submitted = false;
                const bool completed = readbackTarget.submitAndWait(commands, nullptr, &submitted);
                globeBuffers.finishSubmission(submitted);
                if (!completed) {
                    return {};
                }
                const auto* pixels = readbackTarget.mapPixels();
                if (pixels == nullptr) {
                    return {};
                }
                MeridianSample result{};
                for (std::uint32_t row = 96U; row < 160U; ++row) {
                    const auto adjacent = readbackTarget.readRgb(pixels, targetWidth / 2U + 12U, row);
                    for (std::uint32_t column = targetWidth / 2U - 1U; column <= targetWidth / 2U + 1U; ++column) {
                        const auto center = readbackTarget.readRgb(pixels, column, row);
                        const double redDelta = static_cast<double>(center[0] - adjacent[0]);
                        const double greenDelta = static_cast<double>(center[1] - adjacent[1]);
                        const double blueDelta = static_cast<double>(center[2] - adjacent[2]);
                        result.maximumColorChannelDelta =
                            std::max(result.maximumColorChannelDelta,
                                     std::abs(redDelta) + std::abs(greenDelta) + std::abs(blueDelta));
                        result.maximumWarmExcess = std::max(result.maximumWarmExcess, redDelta - blueDelta);
                    }
                }
                readbackTarget.unmapPixels();
                return result;
            };

            const auto globePrime = sampleMeridianStrip(false, 0.0);
            const auto globeAntimeridian = sampleMeridianStrip(false, std::numbers::pi);
            const auto flatPrime = sampleMeridianStrip(true, 0.0);
            const auto flatAntimeridian = sampleMeridianStrip(true, std::numbers::pi);
            std::printf("[prime-meridian-gpu] globePrime=(delta=%.1f warm=%.1f) globeAntimeridian=(delta=%.1f "
                        "warm=%.1f) flatPrime=(delta=%.1f warm=%.1f) flatAntimeridian=(delta=%.1f warm=%.1f)\n",
                        globePrime.maximumColorChannelDelta, globePrime.maximumWarmExcess,
                        globeAntimeridian.maximumColorChannelDelta, globeAntimeridian.maximumWarmExcess,
                        flatPrime.maximumColorChannelDelta, flatPrime.maximumWarmExcess,
                        flatAntimeridian.maximumColorChannelDelta, flatAntimeridian.maximumWarmExcess);
            passed = globePrime.maximumColorChannelDelta > 100.0 && globePrime.maximumWarmExcess > 60.0 &&
                     globeAntimeridian.maximumColorChannelDelta < 12.0 && flatPrime.maximumColorChannelDelta > 100.0 &&
                     flatPrime.maximumWarmExcess > 60.0 && flatAntimeridian.maximumWarmExcess < 20.0 &&
                     flatPrime.maximumWarmExcess > flatAntimeridian.maximumWarmExcess * 5.0;
        }
    }
    headless.shutdown();
    return passed;
}

} // namespace derivean::application::test
