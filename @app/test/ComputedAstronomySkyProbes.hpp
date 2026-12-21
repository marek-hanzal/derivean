#pragma once

#include "SolarOpticsCapture.hpp"
#include "SolarOpticsSampling.hpp"

#include "astronomy/constant/SolarSystemOrbitalElements.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "runner/fn/ReadGpuImage.hpp"
#include "surface-chunk-stream/fn/UpdateSurfaceChunkStream.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"

#include <SDL3/SDL.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::application::test {

inline bool verifyComputedMilkyWayAndSolarSystemSky(render::device::GraphicsDevice& headless,
                                                    SDL_GPUGraphicsPipeline* orbitalPipeline,
                                                    const render::world::SpaceSkyTextures& skyTextures,
                                                    render::world::ThermalGlobeStorageBuffers& storageBuffers,
                                                    const render::world::SpaceSkyLayout& modernLayout,
                                                    const char* captureDirectory) {
    using namespace simulation::astronomy;
    constexpr std::uint32_t probeWidth = 640U;
    constexpr std::uint32_t probeHeight = 360U;
    const int centerX = static_cast<int>(probeWidth / 2U);
    const int centerY = static_cast<int>(probeHeight / 2U);

    // 1. Computed 3D Milky Way probe: galactic river (Scutum/Sagittarius arm clear of Sun) vs North Galactic Pole.
    const glm::dvec3 galacticCenter{modernLayout.galacticAxisCenter.x, modernLayout.galacticAxisCenter.y,
                                    modernLayout.galacticAxisCenter.z};
    const glm::dvec3 galacticEast{modernLayout.galacticAxisEast.x, modernLayout.galacticAxisEast.y,
                                  modernLayout.galacticAxisEast.z};
    const glm::dvec3 galacticNorth{modernLayout.galacticAxisNorth.x, modernLayout.galacticAxisNorth.y,
                                   modernLayout.galacticAxisNorth.z};
    const glm::dvec3 galacticPlaneDirection = glm::normalize(galacticCenter * 0.88 + galacticEast * 0.47);
    const auto planeCamera =
        makeSpaceCameraLookingAt(galacticPlaneDirection, 58.0f * std::numbers::pi_v<float> / 180.0f);
    const auto poleCamera = makeSpaceCameraLookingAt(galacticNorth, 58.0f * std::numbers::pi_v<float> / 180.0f);
    const auto planeSurface = renderSpaceSkyImage(headless, orbitalPipeline, skyTextures, storageBuffers, planeCamera,
                                                  modernLayout, probeWidth, probeHeight);
    const auto poleSurface = renderSpaceSkyImage(headless, orbitalPipeline, skyTextures, storageBuffers, poleCamera,
                                                 modernLayout, probeWidth, probeHeight);
    if (!planeSurface || !poleSurface) {
        std::fprintf(stderr, "[computed-astronomy-probe] Failed rendering Milky Way plane/pole images.\n");
        return false;
    }
    const PixelRgbSample planeBand = sampleBoxRgb(*planeSurface, centerX, centerY, 56);
    const PixelRgbSample poleRegion = sampleBoxRgb(*poleSurface, centerX, centerY, 56);
    const bool milkyWayContrastPassed = (planeBand.luminance > poleRegion.luminance + 6.0) &&
                                        (poleRegion.luminance < 10.0) && (planeBand.blue >= planeBand.red * 0.72) &&
                                        (planeBand.red < 120.0);
    std::printf("[computed-astronomy-probe] milkyWay plane=(R=%.1f,G=%.1f,B=%.1f,L=%.1f) poleL=%.2f pass=%d\n",
                planeBand.red, planeBand.green, planeBand.blue, planeBand.luminance, poleRegion.luminance,
                milkyWayContrastPassed ? 1 : 0);

    // 2. Solar System planet beacons in orbital globe sky (Venus, Jupiter, Mars, Saturn) + active Great Comet.
    const auto measureOrbitalBeacon = [&](const glm::vec4& directionAndRadius, const char* label,
                                          double minimumPeakLuminance, double minimumContrastLift,
                                          bool requireWarmRed) {
        const glm::dvec3 targetDirection =
            glm::normalize(glm::dvec3{directionAndRadius.x, directionAndRadius.y, directionAndRadius.z});
        const auto targetCamera = makeSpaceCameraLookingAt(targetDirection, 22.0f * std::numbers::pi_v<float> / 180.0f);
        const auto surface = renderSpaceSkyImage(headless, orbitalPipeline, skyTextures, storageBuffers, targetCamera,
                                                 modernLayout, probeWidth, probeHeight);
        if (!surface) {
            return false;
        }
        const PixelRgbSample core = sampleBoxRgb(*surface, centerX, centerY, 1);
        const double surroundingAnnulus = sampleAnnulusMeanLuminance(*surface, centerX, centerY, 14.0, 26.0);
        const double contrastLift = core.luminance - surroundingAnnulus;
        const bool colorCheck = !requireWarmRed || (core.red > core.blue + 15.0);
        const bool beaconPassed =
            (core.luminance >= minimumPeakLuminance) && (contrastLift >= minimumContrastLift) && colorCheck;
        std::printf("[computed-astronomy-probe] orbital %s core=(R=%.1f,G=%.1f,B=%.1f,L=%.1f) ring=%.1f lift=+%.1f "
                    "pass=%d\n",
                    label, core.red, core.green, core.blue, core.luminance, surroundingAnnulus, contrastLift,
                    beaconPassed ? 1 : 0);
        if (captureDirectory && *captureDirectory != '\0') {
            std::filesystem::create_directories(captureDirectory);
            SDL_SavePNG(surface.get(),
                        (std::filesystem::path(captureDirectory) / (std::string("probe_orbital_") + label + ".png"))
                            .string()
                            .c_str());
        }
        return beaconPassed;
    };

    const bool venusOrbitalPassed = measureOrbitalBeacon(
        modernLayout.solarSystem.planetDirectionAndAngularRadius[venusPlanetIndex], "venus", 150.0, 60.0, false);
    const bool jupiterOrbitalPassed = measureOrbitalBeacon(
        modernLayout.solarSystem.planetDirectionAndAngularRadius[jupiterPlanetIndex], "jupiter", 130.0, 50.0, false);
    const bool marsOrbitalPassed = measureOrbitalBeacon(
        modernLayout.solarSystem.planetDirectionAndAngularRadius[marsPlanetIndex], "mars", 80.0, 30.0, true);
    const bool saturnOrbitalPassed = measureOrbitalBeacon(
        modernLayout.solarSystem.planetDirectionAndAngularRadius[saturnPlanetIndex], "saturn", 90.0, 35.0, false);
    const bool cometOrbitalPassed =
        measureOrbitalBeacon(modernLayout.solarSystem.cometDirectionAndComaRadius, "comet", 80.0, 30.0, false);

    // 3. 3D Planet Surface Night Sky probe: verify Jupiter renders unmistakably in PlanetSurfaceSky.frag.slang too!
    bool surfacePlanetPassed = false;
    {
        render::world::PlanetSurfaceRenderer surfaceRenderer;
        if (surfaceRenderer.initialize(headless)) {
            const glm::vec4 jupiterPack = modernLayout.solarSystem.planetDirectionAndAngularRadius[jupiterPlanetIndex];
            const glm::dvec3 jupiterDirection = glm::normalize(glm::dvec3{jupiterPack.x, jupiterPack.y, jupiterPack.z});
            const glm::dvec3 referenceAxis =
                std::abs(jupiterDirection.y) < 0.9 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{1.0, 0.0, 0.0};
            const glm::dvec3 eastAxis = glm::normalize(glm::cross(referenceAxis, jupiterDirection));
            const glm::dvec3 perpendicularUp = glm::normalize(glm::cross(eastAxis, jupiterDirection));
            constexpr double pitchRadians = 0.52;
            const glm::dvec3 surfaceUp =
                glm::normalize(jupiterDirection * std::sin(pitchRadians) + perpendicularUp * std::cos(pitchRadians));
            const glm::dvec3 surfaceSouth = glm::normalize(glm::cross(eastAxis, surfaceUp));

            engine::surfaceExplorer::SurfaceExplorer explorer{};
            explorer.east = eastAxis;
            explorer.up = surfaceUp;
            explorer.south = surfaceSouth;
            explorer.flying = true;
            explorer.altitudeMeters = 8.0;
            explorer.yawRadians = 0.0;
            explorer.pitchRadians = pitchRadians;

            constexpr double planetRadiusMeters = 6'371'000.0;
            constexpr std::uint32_t surfaceWidth = 320U;
            constexpr std::uint32_t surfaceHeight = 200U;
            engine::surfaceExplorer::SurfaceChunkStream stream{};
            engine::surfaceExplorer::updateSurfaceChunkStream(stream, explorer.chartMeters, explorer.altitudeMeters);
            render::world::PlanetSurfaceDrawOptions options{};
            options.daylightEnabled = true;
            options.surfaceAtmosphericPressureScale = 0.0f;
            options.exposureAdaptationDeltaSeconds = 0.0f;

            SDL_GPUTexture* depthTarget = headless.prepareDepthTarget(surfaceWidth, surfaceHeight);
            const float aspectRatio = static_cast<float>(surfaceWidth) / static_cast<float>(surfaceHeight);
            const auto surfaceImage =
                depthTarget
                    ? readGpuImage(headless, surfaceWidth, surfaceHeight, {0.0f, 0.0f, 0.0f, 1.0f},
                                   [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                                       return surfaceRenderer.draw(commands, colorTarget, depthTarget, skyTextures,
                                                                   explorer, stream, planetRadiusMeters, aspectRatio,
                                                                   modernLayout, nullptr, options);
                                   })
                    : PresentedFrame::Surface{nullptr, SDL_DestroySurface};
            surfaceRenderer.finishSubmission(static_cast<bool>(surfaceImage));
            if (surfaceImage) {
                const PixelRgbSample surfaceCore = sampleBoxRgb(*surfaceImage, static_cast<int>(surfaceWidth / 2U),
                                                                static_cast<int>(surfaceHeight / 2U), 1);
                const double surfaceAnnulus =
                    sampleAnnulusMeanLuminance(*surfaceImage, static_cast<int>(surfaceWidth / 2U),
                                               static_cast<int>(surfaceHeight / 2U), 12.0, 22.0);
                const double surfaceLift = surfaceCore.luminance - surfaceAnnulus;
                surfacePlanetPassed = (surfaceCore.luminance > 85.0) && (surfaceLift > 40.0);
                std::printf("[computed-astronomy-probe] surface-3d jupiter core=(R=%.1f,G=%.1f,B=%.1f,L=%.1f) "
                            "ring=%.1f lift=+%.1f pass=%d\n",
                            surfaceCore.red, surfaceCore.green, surfaceCore.blue, surfaceCore.luminance, surfaceAnnulus,
                            surfaceLift, surfacePlanetPassed ? 1 : 0);
                if (captureDirectory && *captureDirectory != '\0') {
                    std::filesystem::create_directories(captureDirectory);
                    SDL_SavePNG(
                        surfaceImage.get(),
                        (std::filesystem::path(captureDirectory) / "probe_surface_jupiter.png").string().c_str());
                }
            }
            surfaceRenderer.release();
        }
    }

    if (captureDirectory && *captureDirectory != '\0') {
        std::filesystem::create_directories(captureDirectory);
        const auto wideMilkyWayCamera =
            makeSpaceCameraLookingAt(galacticPlaneDirection, 68.0f * std::numbers::pi_v<float> / 180.0f);
        if (const auto wideSurface = renderSpaceSkyImage(headless, orbitalPipeline, skyTextures, storageBuffers,
                                                         wideMilkyWayCamera, modernLayout, 1280U, 720U)) {
            SDL_SavePNG(wideSurface.get(),
                        (std::filesystem::path(captureDirectory) / "05_milkyway_galactic_river.png").string().c_str());
        }
        const glm::vec4 cometPack = modernLayout.solarSystem.cometDirectionAndComaRadius;
        const auto wideCometCamera =
            makeSpaceCameraLookingAt(glm::normalize(glm::dvec3{cometPack.x, cometPack.y, cometPack.z}),
                                     28.0f * std::numbers::pi_v<float> / 180.0f);
        if (const auto cometSurface = renderSpaceSkyImage(headless, orbitalPipeline, skyTextures, storageBuffers,
                                                          wideCometCamera, modernLayout, 1280U, 720U)) {
            SDL_SavePNG(cometSurface.get(),
                        (std::filesystem::path(captureDirectory) / "06_great_comet.png").string().c_str());
        }
        const glm::dvec3 andromedaWorld =
            glm::normalize(galacticCenter * -0.481381 + galacticEast * 0.795660 + galacticNorth * -0.367691);
        const auto andromedaCamera =
            makeSpaceCameraLookingAt(andromedaWorld, 18.0f * std::numbers::pi_v<float> / 180.0f);
        if (const auto andromedaSurface = renderSpaceSkyImage(headless, orbitalPipeline, skyTextures, storageBuffers,
                                                              andromedaCamera, modernLayout, 640U, 360U)) {
            SDL_SavePNG(andromedaSurface.get(),
                        (std::filesystem::path(captureDirectory) / "07_andromeda_m31.png").string().c_str());
        }
        const glm::dvec3 pleiadesWorld =
            glm::normalize(galacticCenter * -0.891842 + galacticEast * 0.212949 + galacticNorth * -0.399088);
        const auto pleiadesCamera = makeSpaceCameraLookingAt(pleiadesWorld, 10.0f * std::numbers::pi_v<float> / 180.0f);
        if (const auto pleiadesSurface = renderSpaceSkyImage(headless, orbitalPipeline, skyTextures, storageBuffers,
                                                             pleiadesCamera, modernLayout, 640U, 360U)) {
            SDL_SavePNG(pleiadesSurface.get(),
                        (std::filesystem::path(captureDirectory) / "08_pleiades_m45.png").string().c_str());
        }
    }

    return milkyWayContrastPassed && venusOrbitalPassed && jupiterOrbitalPassed && marsOrbitalPassed &&
           saturnOrbitalPassed && cometOrbitalPassed && surfacePlanetPassed;
}

} // namespace derivean::application::test
