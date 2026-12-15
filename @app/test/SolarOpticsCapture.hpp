#pragma once

#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "camera/fn/OrbitalOrientationOperations.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "desktop/fn/DrawDesktop.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "frame-capture/service/PresentedFrame.hpp"
#include "lunar-eclipse/fn/EvaluateLunarEclipse.hpp"
#include "lunar-observation/fn/ObserveMoon.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "solar-eclipse/fn/ObserveSolarEclipse.hpp"
#include "space-sky/fn/BuildPlanetSpaceSkyLayout.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "thermal-globe/fn/DrawThermalGlobe.hpp"
#include "thermal-globe/service/ThermalGlobeStorageBuffers.hpp"
#include "ui/DesktopUiTestHelpers.hpp"

#include <SDL3/SDL.h>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::application::test {

inline engine::camera::CameraState makeSpaceCameraLookingAt(const glm::dvec3& targetDirection,
                                                            float verticalFieldOfViewRadians) {
    const glm::dvec3 unitTarget = glm::normalize(targetDirection);
    const double backAzimuthRadians = std::atan2(-unitTarget.z, -unitTarget.x);
    const double backElevationRadians = std::asin(std::clamp(-unitTarget.y, -1.0, 1.0));
    engine::camera::CameraState camera{};
    camera.orbitalAzimuthRadians = backAzimuthRadians;
    camera.orbitalElevationRadians = static_cast<float>(backElevationRadians);
    camera.orbitalOrientation =
        engine::camera::orbitalOrientationFromSpherical(backAzimuthRadians, backElevationRadians);
    camera.orbitalDistanceUnits = engine::camera::defaultOrbitalDistanceUnits;
    camera.verticalFieldOfViewRadians = verticalFieldOfViewRadians;
    return camera;
}

inline PresentedFrame::Surface renderSpaceSkyImage(render::device::GraphicsDevice& graphics,
                                                   SDL_GPUGraphicsPipeline* pipeline,
                                                   const render::world::SpaceSkyTextures& skyTextures,
                                                   render::world::ThermalGlobeStorageBuffers& storageBuffers,
                                                   const engine::camera::CameraState& camera,
                                                   const render::world::SpaceSkyLayout& layout, std::uint32_t width,
                                                   std::uint32_t height) {
    PresentedFrame frame;
    auto* device = graphics.deviceHandle();
    auto* target = frame.prepare(device, graphics.swapchainFormat(), width, height);
    auto* commands = SDL_AcquireGPUCommandBuffer(device);
    if (!target || !commands) {
        if (commands) {
            SDL_CancelGPUCommandBuffer(commands);
        }
        return PresentedFrame::Surface{nullptr, SDL_DestroySurface};
    }
    const float aspectRatio = static_cast<float>(width) / static_cast<float>(height);
    const bool drawn = render::world::drawThermalGlobe(
        commands, target, pipeline, skyTextures, storageBuffers, camera, aspectRatio, 0.0f, 0.0f, layout, std::nullopt,
        nullptr, engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface, false, false, false);
    if (!drawn || !SDL_SubmitGPUCommandBuffer(commands)) {
        if (!drawn) {
            SDL_CancelGPUCommandBuffer(commands);
        }
        storageBuffers.finishSubmission(false);
        return PresentedFrame::Surface{nullptr, SDL_DestroySurface};
    }
    storageBuffers.finishSubmission(true);
    frame.publish(FrameIdentity{});
    return frame.download();
}

inline void captureSolarOpticsProofImages(render::device::GraphicsDevice& graphics, SDL_GPUGraphicsPipeline* pipeline,
                                          const render::world::SpaceSkyTextures& skyTextures,
                                          render::world::ThermalGlobeStorageBuffers& storageBuffers,
                                          const render::world::SpaceSkyLayout& totalityLayout,
                                          const std::filesystem::path& outputDirectory) {
    std::filesystem::create_directories(outputDirectory);
    constexpr double planetRadiusMeters = 6'371'000.0;

    // 1. Capture 3D surface horizon looking toward the rising blazing Sun AND orbital globe + blazing Sun.
    {
        ui::DiagnosticHud desktop;
        if (desktop.initialize(graphics, 1280, 720, 1.0f, false, false)) {
            DesktopScene scene;
            desktop.bindPlanet(scene.planet);
            engine::planetRun::Configuration configuration{};
            configuration.seed = 42U;
            configuration.surfaceRefinements = 2U;
            configuration.stepCount = 4568U;
            configuration.targetStep = 0U;
            configuration.mixingAmplitude = 0.05;
            if (scene.planet.start(configuration) && waitPlanetReady(scene.planet)) {
                const auto prepared = scene.planet.prepare();
                if (prepared) {
                    const glm::dvec3 sunDirection =
                        glm::normalize(glm::dvec3((*prepared)->spaceSky.sunDirectionAndIrradianceScale));
                    const glm::dvec3 referenceUp =
                        std::abs(sunDirection.y) < 0.9 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{1.0, 0.0, 0.0};
                    const glm::dvec3 tangentSide = glm::normalize(glm::cross(referenceUp, sunDirection));

                    // Shot 02: Orbital globe positioned beside the blazing Sun + Milky Way!
                    const glm::dvec3 orbitalLook = glm::normalize(sunDirection * 0.96 + tangentSide * 0.28);
                    auto orbitalView = scene.planet.view();
                    const double orbitalAzimuth = std::atan2(-orbitalLook.z, -orbitalLook.x);
                    const double orbitalElevation = std::asin(std::clamp(-orbitalLook.y, -1.0, 1.0));
                    orbitalView.longitudeRadians = orbitalAzimuth;
                    orbitalView.latitudeRadians = orbitalElevation;
                    orbitalView.orbitalOrientation =
                        engine::camera::orbitalOrientationFromSpherical(orbitalAzimuth, orbitalElevation);
                    orbitalView.zoom = 0.72;
                    orbitalView.daylight = true;
                    if (scene.planet.applyView(orbitalView)) {
                        PresentedFrame orbitalFrame;
                        if (drawDesktop(graphics, desktop, &orbitalFrame, &scene) == DesktopFrameResult::Complete) {
                            if (const auto orbitalSurface = orbitalFrame.download()) {
                                SDL_SavePNG(orbitalSurface.get(),
                                            (outputDirectory / "02_orbital_sun_and_planet.png").string().c_str());
                            }
                        }
                    }

                    // Shot 01: 3D surface near the terminator with Sun ~5.5 deg above the curved 3D voxel horizon!
                    const glm::dvec3 siteNormal =
                        glm::normalize(tangentSide * std::cos(0.10) + sunDirection * std::sin(0.10));
                    if (scene.planet.enterLocalSurface(world::Vector3Double{siteNormal.x, siteNormal.y, siteNormal.z},
                                                       true, 22.0, 0.0, 0.0)) {
                        const auto& explorer = scene.planet.surfaceState().explorer;
                        const double sunEast = glm::dot(sunDirection, explorer.east);
                        const double sunNorth = -glm::dot(sunDirection, explorer.south);
                        const double chartYaw = std::atan2(sunEast, sunNorth);
                        const double userYaw = chartYaw - explorer.terrainChartYawOffsetRadians.value_or(0.0);
                        if (scene.planet.setSurfaceOrientation(userYaw, -0.02)) {
                            PresentedFrame surfaceFrame;
                            if (drawDesktop(graphics, desktop, &surfaceFrame, &scene) == DesktopFrameResult::Complete) {
                                if (const auto surfaceImage = surfaceFrame.download()) {
                                    SDL_SavePNG(surfaceImage.get(),
                                                (outputDirectory / "01_surface_blazing_sun.png").string().c_str());
                                }
                            }
                        }
                    }
                }
            }
            scene.releaseRenderResources();
        }
    }

    // 2. Shot 03: Modern 4.568 Gyr epoch framing BOTH the 2.8x boosted Moon and blazing Sun!
    {
        using namespace simulation::astronomy;
        using namespace simulation::math;
        const auto orbitConfiguration = makeInitialOrbitConfiguration();
        const double modernSeconds = 4.568e9 * simulation::chronology::secondsPerJulianYear;
        auto sky = evaluatePlanetSkyAstronomy(orbitConfiguration, {modernSeconds, 0.0});
        const Vector3Double sunUnit = normalizeVector(sky.earthCenteredSunPositionMeters);
        const Vector3Double referenceUp =
            std::abs(sunUnit.coordinateY) < 0.9 ? Vector3Double{0.0, 1.0, 0.0} : Vector3Double{1.0, 0.0, 0.0};
        const Vector3Double sideUnit = normalizeVector(computeCrossProduct(referenceUp, sunUnit));
        const double moonDistanceMeters = computeVectorLength(sky.moon.earthCenteredPositionMeters);
        // Place the real 4.568 Gyr Moon at 6.5 deg angular separation (waxing crescent/gibbous lit side toward Sun!)
        constexpr double separationRadians = 6.5 * std::numbers::pi / 180.0;
        const Vector3Double placedMoonUnit = addVectors(scaleVector(sunUnit, std::cos(separationRadians)),
                                                        scaleVector(sideUnit, std::sin(separationRadians)));
        sky.moon.earthCenteredPositionMeters = scaleVector(placedMoonUnit, moonDistanceMeters);
        // Illuminate Moon strongly from the side so craters/maria and crisp 1.5-deg disc are unmistakable.
        const auto observer = Vector3Double{0.0, 0.0, 0.0};
        auto moonObservation = observeMoon(sky, observer);
        moonObservation.sunwardDirectionUnit =
            normalizeVector(addVectors(scaleVector(sunUnit, -0.55), scaleVector(sideUnit, -0.835)));
        const auto solarEclipse = observeSolarEclipse(sky, observer, planetRadiusMeters);
        const auto lunarEclipse = evaluateLunarEclipse(sky, planetRadiusMeters);
        const auto layout = render::world::buildPlanetSpaceSkyLayout(sky, moonObservation, solarEclipse, lunarEclipse,
                                                                     planetRadiusMeters);
        const glm::dvec3 midpointLook = glm::normalize(
            glm::dvec3{sunUnit.coordinateX, sunUnit.coordinateY, sunUnit.coordinateZ} * 0.5 +
            glm::dvec3{placedMoonUnit.coordinateX, placedMoonUnit.coordinateY, placedMoonUnit.coordinateZ} * 0.5);
        const auto camera = makeSpaceCameraLookingAt(midpointLook, 22.0f * std::numbers::pi_v<float> / 180.0f);
        if (const auto modernSurface =
                renderSpaceSkyImage(graphics, pipeline, skyTextures, storageBuffers, camera, layout, 1280U, 720U)) {
            SDL_SavePNG(modernSurface.get(), (outputDirectory / "03_modern_epoch_moon_and_sun.png").string().c_str());
        }
    }

    // 3. Bonus proof: Total solar eclipse with collapsed glare + vivid PSI 2020 solar corona!
    {
        const glm::dvec3 sunDirection{totalityLayout.sunDirectionAndIrradianceScale.x,
                                      totalityLayout.sunDirectionAndIrradianceScale.y,
                                      totalityLayout.sunDirectionAndIrradianceScale.z};
        const auto camera = makeSpaceCameraLookingAt(sunDirection, 14.0f * std::numbers::pi_v<float> / 180.0f);
        if (const auto totalitySurface = renderSpaceSkyImage(graphics, pipeline, skyTextures, storageBuffers, camera,
                                                             totalityLayout, 1280U, 720U)) {
            SDL_SavePNG(totalitySurface.get(), (outputDirectory / "05_totality_corona.png").string().c_str());
        }
    }
}

} // namespace derivean::application::test
