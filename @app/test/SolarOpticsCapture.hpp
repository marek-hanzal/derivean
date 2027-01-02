#pragma once

#include "SolarOpticsSampling.hpp"

#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "camera/fn/CameraOperations.hpp"
#include "camera/fn/OrbitalOrientationOperations.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "frame-capture/service/PresentedFrame.hpp"
#include "lunar-eclipse/fn/EvaluateLunarEclipse.hpp"
#include "lunar-observation/fn/ObserveMoon.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "solar-eclipse/fn/ObserveSolarEclipse.hpp"
#include "space-sky/fn/BuildPlanetSpaceSkyLayout.hpp"
#include "space-sky/fn/ComputeSolarLunarDisplayScale.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "thermal-globe/fn/DrawThermalGlobe.hpp"
#include "thermal-globe/service/ThermalGlobeStorageBuffers.hpp"

#include <SDL3/SDL.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::application::test {

struct SpaceCameraBasis {
    glm::dvec3 rightDirection;
    glm::dvec3 upDirection;
    glm::dvec3 forwardDirection;
};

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

inline SpaceCameraBasis extractSpaceCameraBasis(const engine::camera::CameraState& camera) {
    const glm::mat4 viewMatrix = engine::camera::computeCameraViewMatrix(camera);
    return {
        .rightDirection = glm::normalize(glm::dvec3{viewMatrix[0][0], viewMatrix[1][0], viewMatrix[2][0]}),
        .upDirection = glm::normalize(glm::dvec3{viewMatrix[0][1], viewMatrix[1][1], viewMatrix[2][1]}),
        .forwardDirection = glm::normalize(glm::dvec3{-viewMatrix[0][2], -viewMatrix[1][2], -viewMatrix[2][2]}),
    };
}

inline int projectHorizontalOffsetToColumn(double offsetRadians, float verticalFieldOfViewRadians, std::uint32_t width,
                                           std::uint32_t height) {
    const double aspectRatio = static_cast<double>(width) / static_cast<double>(height);
    const double tangentHalfVertical = std::tan(0.5 * static_cast<double>(verticalFieldOfViewRadians));
    const double normalizedX = std::tan(offsetRadians) / (aspectRatio * tangentHalfVertical);
    return static_cast<int>(std::lround(0.5 * (normalizedX + 1.0) * static_cast<double>(width)));
}

inline render::world::SpaceSkyLayout buildModernPartialEclipseLayout(
    const simulation::astronomy::PlanetSkyAstronomyState& baseSky, const glm::dvec3& moonOffsetAxisUnit,
    double separationInDisplaySolarRadii, double lunarDistanceMeters, double planetRadiusMeters) {
    using namespace simulation::astronomy;
    using namespace simulation::math;
    const Vector3Double sunUnit = normalizeVector(baseSky.earthCenteredSunPositionMeters);
    const auto solarReference = observeSolarEclipse(baseSky, {}, planetRadiusMeters);
    auto placedSky = baseSky;
    placedSky.moon.earthCenteredPositionMeters = scaleVector(sunUnit, lunarDistanceMeters);
    const auto lunarReference = observeMoon(placedSky, {});
    const auto displayRadii = render::world::computeSolarLunarDisplayRadii(solarReference.solarAngularRadiusRadians,
                                                                           lunarReference.angularRadiusRadians);
    const double separationRadians = separationInDisplaySolarRadii * displayRadii.displaySolarAngularRadiusRadians;
    const Vector3Double offsetAxis{moonOffsetAxisUnit.x, moonOffsetAxisUnit.y, moonOffsetAxisUnit.z};
    const Vector3Double moonUnit = normalizeVector(addVectors(scaleVector(sunUnit, std::cos(separationRadians)),
                                                              scaleVector(offsetAxis, std::sin(separationRadians))));
    placedSky.moon.earthCenteredPositionMeters = scaleVector(moonUnit, lunarDistanceMeters);
    const auto moonObservation = observeMoon(placedSky, {});
    const auto solarObservation = observeSolarEclipse(placedSky, {}, planetRadiusMeters);
    const auto lunarObservation = evaluateLunarEclipse(placedSky, planetRadiusMeters);
    return render::world::buildPlanetSpaceSkyLayout(placedSky, moonObservation, solarObservation, lunarObservation,
                                                    planetRadiusMeters);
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
    const bool drawn = render::world::drawThermalGlobe(commands, target, pipeline, skyTextures, storageBuffers, camera,
                                                       aspectRatio, 0.0f, 0.0f, layout, std::nullopt, nullptr,
                                                       engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface,
                                                       false, engine::camera::VectorOverlayMode::None, false);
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

inline bool verifyPartialEclipseContinuity(render::device::GraphicsDevice& headless, SDL_GPUGraphicsPipeline* pipeline,
                                           const render::world::SpaceSkyTextures& skyTextures,
                                           render::world::ThermalGlobeStorageBuffers& storageBuffers,
                                           const engine::camera::CameraState& camera,
                                           const render::world::SpaceSkyLayout& partialLayout,
                                           double displaySolarRadiusRadians, double outsideSolarRadii,
                                           double overlapNearRimRadii, double overlapNearCrescentRadii,
                                           double crescentRadii, const char* label) {
    constexpr std::uint32_t width = 640U;
    constexpr std::uint32_t height = 360U;
    const auto surface =
        renderSpaceSkyImage(headless, pipeline, skyTextures, storageBuffers, camera, partialLayout, width, height);
    if (!surface) {
        return false;
    }
    const int centerRow = static_cast<int>(height / 2U);
    const auto columnAt = [&](double solarRadii) {
        return projectHorizontalOffsetToColumn(solarRadii * displaySolarRadiusRadians,
                                               camera.verticalFieldOfViewRadians, width, height);
    };
    const PixelRgbSample outsideSunOnMoon = sampleBoxRgb(*surface, columnAt(outsideSolarRadii), centerRow, 1);
    const PixelRgbSample overlapNearRim = sampleBoxRgb(*surface, columnAt(overlapNearRimRadii), centerRow, 1);
    const PixelRgbSample overlapNearCrescent = sampleBoxRgb(*surface, columnAt(overlapNearCrescentRadii), centerRow, 1);
    const PixelRgbSample exposedCrescent = sampleBoxRgb(*surface, columnAt(crescentRadii), centerRow, 1);
    std::printf("[solar-optics-test] %s moonOut=%.1f overlapRim=%.1f overlapCrescent=%.1f crescent=%.1f\n", label,
                outsideSunOnMoon.luminance, overlapNearRim.luminance, overlapNearCrescent.luminance,
                exposedCrescent.luminance);
    return (overlapNearRim.luminance + 0.5 >= outsideSunOnMoon.luminance) &&
           (overlapNearCrescent.luminance > overlapNearRim.luminance + 3.0) && (outsideSunOnMoon.luminance < 75.0) &&
           (exposedCrescent.luminance > 200.0);
}

inline void captureSolarOpticsProofImages(render::device::GraphicsDevice& graphics, SDL_GPUGraphicsPipeline* pipeline,
                                          const render::world::SpaceSkyTextures& skyTextures,
                                          render::world::ThermalGlobeStorageBuffers& storageBuffers,
                                          const render::world::SpaceSkyLayout& fullSunLayout,
                                          const render::world::SpaceSkyLayout& partialFiftyLayout,
                                          const render::world::SpaceSkyLayout& partialNinetyLayout,
                                          const render::world::SpaceSkyLayout& totalityLayout,
                                          const std::filesystem::path& outputDirectory) {
    std::filesystem::create_directories(outputDirectory);
    constexpr std::uint32_t captureWidth = 1280U;
    constexpr std::uint32_t captureHeight = 720U;
    const glm::dvec3 sunDirection = glm::normalize(glm::dvec3{fullSunLayout.sunDirectionAndIrradianceScale.x,
                                                              fullSunLayout.sunDirectionAndIrradianceScale.y,
                                                              fullSunLayout.sunDirectionAndIrradianceScale.z});

    // 1. ~50% partial lunar eclipse: zero black Sun-shaped hole inside the Moon, continuous optical veil.
    const auto eclipseCamera = makeSpaceCameraLookingAt(sunDirection, 10.0f * std::numbers::pi_v<float> / 180.0f);
    if (const auto partialFiftySurface =
            renderSpaceSkyImage(graphics, pipeline, skyTextures, storageBuffers, eclipseCamera, partialFiftyLayout,
                                captureWidth, captureHeight)) {
        SDL_SavePNG(partialFiftySurface.get(), (outputDirectory / "01_partial_eclipse_50pct.png").string().c_str());
    }

    // 2. ~90% deep partial eclipse (diamond-ring crescent): glowing crescent, zero dark cutout hole inside Moon.
    if (const auto partialNinetySurface =
            renderSpaceSkyImage(graphics, pipeline, skyTextures, storageBuffers, eclipseCamera, partialNinetyLayout,
                                captureWidth, captureHeight)) {
        SDL_SavePNG(partialNinetySurface.get(), (outputDirectory / "02_partial_eclipse_90pct.png").string().c_str());
    }

    // 3. Sun resting at the top screen edge against deep pitch-black starfield (high galactic latitude, +0.25 yr):
    // tighter ~10-12 deg warm halo + sub-bit IGN dithering against 8-bit concentric banding.
    {
        using namespace simulation::astronomy;
        using namespace simulation::math;
        constexpr double planetRadiusMeters = 6'371'000.0;
        const auto orbitConfiguration = makeInitialOrbitConfiguration();
        const double darkFieldSeconds = (4.568e9 + 0.25) * simulation::chronology::secondsPerJulianYear;
        auto darkFieldSky = evaluatePlanetSkyAstronomy(orbitConfiguration, {darkFieldSeconds, 0.0});
        const Vector3Double darkSunUnit = normalizeVector(darkFieldSky.earthCenteredSunPositionMeters);
        darkFieldSky.moon.earthCenteredPositionMeters = scaleVector(darkSunUnit, -384'400'000.0);
        const auto darkFieldLayout = render::world::buildPlanetSpaceSkyLayout(
            darkFieldSky, observeMoon(darkFieldSky, {}), observeSolarEclipse(darkFieldSky, {}, planetRadiusMeters),
            evaluateLunarEclipse(darkFieldSky, planetRadiusMeters), planetRadiusMeters);
        const glm::dvec3 darkSunDirection{darkSunUnit.coordinateX, darkSunUnit.coordinateY, darkSunUnit.coordinateZ};
        const auto referenceCamera =
            makeSpaceCameraLookingAt(darkSunDirection, 32.0f * std::numbers::pi_v<float> / 180.0f);
        const SpaceCameraBasis referenceBasis = extractSpaceCameraBasis(referenceCamera);
        constexpr double topEdgePitchRadians = 15.6 * std::numbers::pi / 180.0;
        const glm::dvec3 topEdgeLookDirection =
            glm::normalize(darkSunDirection * std::cos(topEdgePitchRadians) -
                           referenceBasis.upDirection * std::sin(topEdgePitchRadians));
        const auto topEdgeCamera =
            makeSpaceCameraLookingAt(topEdgeLookDirection, 32.0f * std::numbers::pi_v<float> / 180.0f);
        if (const auto topEdgeSurface =
                renderSpaceSkyImage(graphics, pipeline, skyTextures, storageBuffers, topEdgeCamera, darkFieldLayout,
                                    captureWidth, captureHeight)) {
            SDL_SavePNG(topEdgeSurface.get(), (outputDirectory / "03_sun_top_edge_dithered.png").string().c_str());
        }
    }

    // 4. Full totality: zero daytime glare bleed and vivid analytical solar K-corona around pitch-black Moon.
    const auto totalityCamera = makeSpaceCameraLookingAt(sunDirection, 14.0f * std::numbers::pi_v<float> / 180.0f);
    if (const auto totalitySurface = renderSpaceSkyImage(graphics, pipeline, skyTextures, storageBuffers,
                                                         totalityCamera, totalityLayout, captureWidth, captureHeight)) {
        SDL_SavePNG(totalitySurface.get(), (outputDirectory / "04_totality_corona.png").string().c_str());
    }
}

} // namespace derivean::application::test
