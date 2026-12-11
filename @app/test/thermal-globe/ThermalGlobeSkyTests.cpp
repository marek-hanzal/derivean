#include "GpuContractTests.hpp"
#include "LunarDiscChecks.hpp"
#include "OffscreenGpuReadbackTarget.hpp"
#include "ThermalGlobeMapChecks.hpp"
#include "ThermalGlobeMarkerChecks.hpp"
#include "eclipse/CenteredSolarShadow.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "astronomy/schema/PlanetaryOrbitConfiguration.hpp"
#include "camera/fn/CameraOperations.hpp"
#include "globe/constant/OrbitalGlobeRenderRadius.hpp"
#include "lunar-observation/schema/LunarObservation.hpp"
#include "planet-surface-astronomy/fn/ObserveSurfaceSky.hpp"
#include "space-sky/fn/BuildPlanetSpaceSkyLayout.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "thermal-globe/PreviewSpaceSkyFixture.hpp"
#include "thermal-globe/fn/DrawThermalGlobe.hpp"
#include "thermal-globe/service/ThermalGlobeStorageBuffers.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <optional>

namespace derivean::application::test {

bool verifyThermalGlobeSky(const render::device::GraphicsDevice& graphicsDevice) {
    constexpr std::uint32_t width = 1440U;
    constexpr std::uint32_t height = 900U;
    auto* const device = graphicsDevice.deviceHandle();
    auto* const pipeline = render::world::acquireThermalGlobePipeline(graphicsDevice);
    render::world::SpaceSkyTextures textures;
    render::world::ThermalGlobeStorageBuffers storageBuffers;
    OffscreenGpuReadbackTarget readbackTarget;
    if (pipeline == nullptr || !textures.initialize(graphicsDevice) || !storageBuffers.initialize(graphicsDevice) ||
        !readbackTarget.initialize(graphicsDevice, width, height)) {
        std::fprintf(stderr, "[thermal-globe-sky] Initialization failed: %s\n", SDL_GetError());
        return false;
    }

    const auto previewSkyLayout = buildPreviewSpaceSkyLayout();
    double elapsedMilliseconds = 0.0;
    const std::uint8_t* pixels = nullptr;
    const auto renderFrame = [&](const engine::camera::CameraState& camera, float temperatureKelvin = 181.0f,
                                 const render::world::PlanetSurfaceMap* map = nullptr, bool showGrid = false,
                                 std::optional<render::world::SurfaceLocationMarker> playerMarker = std::nullopt,
                                 engine::camera::OrbitalDiagnosticOverlayMode mapMode =
                                     engine::camera::OrbitalDiagnosticOverlayMode::ThermalState,
                                 const render::world::SpaceSkyLayout* planetSky = nullptr) {
        auto* drawCommands = SDL_AcquireGPUCommandBuffer(device);
        if (drawCommands == nullptr) {
            return false;
        }
        if (!render::world::drawThermalGlobe(drawCommands, readbackTarget.colorTexture(), pipeline, textures,
                                             storageBuffers, camera, static_cast<float>(width) / height,
                                             temperatureKelvin, 1.0f, planetSky ? *planetSky : previewSkyLayout,
                                             playerMarker, map, mapMode, showGrid)) {
            SDL_CancelGPUCommandBuffer(drawCommands);
            storageBuffers.finishSubmission(false);
            return false;
        }
        bool wasSubmitted = false;
        const bool drawn = readbackTarget.submitAndWait(drawCommands, &elapsedMilliseconds, &wasSubmitted);
        storageBuffers.finishSubmission(wasSubmitted);
        if (!drawn) {
            return false;
        }
        pixels = readbackTarget.downloadAndMapPixels();
        return pixels != nullptr;
    };
    const auto unmapPixels = [&] {
        readbackTarget.unmapPixels();
    };
    const auto brightness = [&](float horizontal, float vertical, std::uint32_t radius = 4U) {
        const auto centerX = static_cast<std::uint32_t>(horizontal * width);
        const auto centerY = static_cast<std::uint32_t>(vertical * height);
        double total = 0.0;
        for (auto row = centerY - radius; row <= centerY + radius; ++row) {
            for (auto column = centerX - radius; column <= centerX + radius; ++column) {
                const auto* pixel = pixels + (row * width + column) * 4U;
                total += pixel[0] + pixel[1] + pixel[2];
            }
        }
        const auto patchWidth = 2U * radius + 1U;
        return total / (3.0 * patchWidth * patchWidth);
    };
    const engine::camera::CameraState camera{};
    if (!renderFrame(camera)) {
        return false;
    }
    const double litRim = brightness(0.291f, 0.43f, 1U);
    const double nightSide = brightness(0.65f, 0.49f);
    const double sun = brightness(0.123f, 0.28f, 1U);
    const double moon = brightness(0.854f, 0.185f, 2U);
    const double ribbon = brightness(0.84f, 0.69f, 14U);
    const double darkSky = brightness(0.70f, 0.095f, 14U);
    const double initialFrameMilliseconds = elapsedMilliseconds;
    unmapPixels();

    auto zoomedCamera = camera;
    zoomedCamera.orbitalDistanceUnits = 65.0f;
    if (!renderFrame(zoomedCamera)) {
        return false;
    }
    const double zoomedSun = brightness(0.123f, 0.28f, 1U);
    const double zoomedMoon = brightness(0.854f, 0.185f, 2U);
    unmapPixels();

    const auto lookAlong = [&](glm::vec3 direction) {
        const glm::vec3 towardObserver = -glm::normalize(direction);
        auto oriented = camera;
        oriented.orbitalAzimuthRadians = std::atan2(towardObserver.z, towardObserver.x);
        oriented.orbitalElevationRadians = std::asin(towardObserver.y);
        return oriented;
    };
    const auto directionalBrightness = [&](const engine::camera::CameraState& observer, glm::vec3 direction) {
        const auto projection = engine::camera::computeReversedZProjectionMatrix(
            observer.verticalFieldOfViewRadians, static_cast<float>(width) / height, 0.08f, 100.0f);
        const auto clip = projection * engine::camera::computeCameraViewMatrix(observer) * glm::vec4{direction, 0.0f};
        return brightness(0.5f + 0.5f * clip.x / clip.w, 0.5f - 0.5f * clip.y / clip.w, 0U);
    };
    const auto layout = buildPreviewSpaceSkyLayout();
    const glm::vec3 solarDirection(layout.sunDirectionAndIrradianceScale);
    const glm::vec3 lunarDirection(layout.moonDirectionAndAngularRadius);
    const glm::vec3 illuminatedMoonDirection =
        glm::normalize(solarDirection - lunarDirection * glm::dot(lunarDirection, solarDirection));
    const auto testLimb = [&](glm::vec3 body, glm::vec3 outwardTangent, float sampleAngle, double& inside,
                              double& outside) {
        if (!renderFrame(lookAlong(body))) {
            return false;
        }
        const double hidden = brightness(0.5f, 0.5f, 2U);
        unmapPixels();

        const float planetRadiusRadians =
            std::asin(engine::globe::orbitalGlobeRenderRadius / camera.orbitalDistanceUnits);
        const auto limbCamera =
            lookAlong(std::cos(planetRadiusRadians) * body - std::sin(planetRadiusRadians) * outwardTangent);
        if (!renderFrame(limbCamera)) {
            return false;
        }
        const glm::vec3 insideDirection = glm::normalize(body - std::tan(sampleAngle) * outwardTangent);
        const glm::vec3 outsideDirection = glm::normalize(body + std::tan(sampleAngle) * outwardTangent);
        inside = directionalBrightness(limbCamera, insideDirection);
        outside = directionalBrightness(limbCamera, outsideDirection);
        unmapPixels();

        auto unobscuredCamera = limbCamera;
        unobscuredCamera.orbitalDistanceUnits = zoomedCamera.orbitalDistanceUnits;
        if (!renderFrame(unobscuredCamera)) {
            return false;
        }
        const double unobscuredInside = directionalBrightness(unobscuredCamera, insideDirection);
        const double unobscuredOutside = directionalBrightness(unobscuredCamera, outsideDirection);
        unmapPixels();
        return hidden >= 30.0 && hidden < 75.0 && std::abs(inside - unobscuredInside) > 25.0 &&
               std::abs(outside - unobscuredOutside) <= 3.0;
    };
    const glm::vec3 solarTangent = glm::normalize(glm::cross(glm::vec3{0.0f, 1.0f, 0.0f}, solarDirection));
    double coveredSun = 0.0;
    double visibleSun = 0.0;
    double coveredMoon = 0.0;
    double visibleMoon = 0.0;
    const bool solarOcclusion = testLimb(solarDirection, solarTangent, 0.0032f, coveredSun, visibleSun);
    const bool lunarOcclusion = testLimb(lunarDirection, illuminatedMoonDirection, 0.020f, coveredMoon, visibleMoon);
    const bool lunarPhases =
        verifyLunarDiscRendering(camera, layout, renderFrame, lookAlong, directionalBrightness, unmapPixels);

    const auto readCenterPixel = [&](int horizontalOffset, int verticalOffset) -> std::array<int, 3> {
        return readbackTarget.readRgb(pixels,
                                      static_cast<std::uint32_t>(static_cast<int>(width / 2U) + horizontalOffset),
                                      static_cast<std::uint32_t>(static_cast<int>(height / 2U) + verticalOffset));
    };
    const auto surfaceColor = [&](float temperatureKelvin) -> std::array<int, 3> {
        if (!renderFrame(camera, temperatureKelvin)) {
            return {};
        }
        const auto rgb = readCenterPixel(0, 0);
        unmapPixels();
        return rgb;
    };
    const auto yearZero = surfaceColor(4000.0f);
    const auto convectingSurface = surfaceColor(2340.0f);
    const auto bareSurfaceAfterOneDay = surfaceColor(862.0f);
    const auto coldSurface = surfaceColor(181.0f);
    const bool regionalMap = verifyThermalGlobeMapLayers(camera, static_cast<float>(width) / height, renderFrame,
                                                         readCenterPixel, unmapPixels);
    const bool globeAxis = verifyThermalGlobeAxis(height, renderFrame, readCenterPixel, unmapPixels);
    const bool playerMarker = verifyThermalGlobePlayerMarker(height, renderFrame, readCenterPixel, unmapPixels);

    engine::camera::CameraState equatorialView{};
    equatorialView.orbitalAzimuthRadians = 0.0f;
    equatorialView.orbitalElevationRadians = 0.0f;
    const auto postImpactNoon = simulation::astronomy::evaluatePlanetSkyAstronomy({}, {});
    const auto postImpactNight =
        simulation::astronomy::evaluatePlanetSkyAstronomy({}, {postImpactNoon.planet.solarDaySeconds / 2.0});
    constexpr double planetRadiusMeters = 6'371'000.0;
    const auto buildGlobeSky = [](const simulation::astronomy::PlanetSkyAstronomyState& sky) {
        const auto observation = observeSurfaceSky(sky, {}, planetRadiusMeters);
        return render::world::buildPlanetSpaceSkyLayout(sky, {}, observation.solarEclipse, observation.lunarEclipse,
                                                        planetRadiusMeters);
    };
    const auto daySky = buildGlobeSky(postImpactNoon);
    const auto nightSky = buildGlobeSky(postImpactNight);
    const auto measurePlanetCenter = [&](const render::world::SpaceSkyLayout& sky) {
        if (!renderFrame(equatorialView, 181.0f, nullptr, false, std::nullopt,
                         engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface, &sky)) {
            return -1;
        }
        const int redChannel = readCenterPixel(0, 0)[0];
        unmapPixels();
        return redChannel;
    };
    const int noonRed = measurePlanetCenter(daySky);
    const int midnightRed = measurePlanetCenter(nightSky);
    auto eclipseSky = daySky;
    eclipseSky.solarDiscAndEclipseModes.w = 1.0f;
    eclipseSky.eclipseGeometry =
        centerSolarShadowOn({1.0f, 0.0f, 0.0f}, glm::vec3(daySky.sunDirectionAndIrradianceScale));
    const int eclipseRed = measurePlanetCenter(eclipseSky);
    const bool eclipseBlocksSun = eclipseRed >= 0 && std::abs(eclipseRed - midnightRed) <= 1;
    std::printf("[thermal-globe-eclipse] Greenwich daylight %d, eclipse %d, night %d (%s).\n", noonRed, eclipseRed,
                midnightRed, eclipseBlocksSun ? "PASS" : "FAIL");
    const bool daylightMoves = midnightRed >= 0 && noonRed > midnightRed + 30;
    std::printf("[thermal-globe-daylight] Greenwich at noon %d, midnight %d (%s).\n", noonRed, midnightRed,
                daylightMoves ? "PASS" : "FAIL");
    const bool hotSurfaceKeepsColor =
        yearZero[0] > 180 && yearZero[0] < 252 && yearZero[0] > yearZero[1] + 8 && yearZero[1] > yearZero[2] + 8 &&
        convectingSurface[0] > convectingSurface[1] + 25 && convectingSurface[1] > convectingSurface[2] + 25;
    const bool surfaceGlowFades = coldSurface[0] > 20 && std::abs(bareSurfaceAfterOneDay[0] - coldSurface[0]) <= 2 &&
                                  std::abs(bareSurfaceAfterOneDay[1] - coldSurface[1]) <= 2 &&
                                  std::abs(bareSurfaceAfterOneDay[2] - coldSurface[2]) <= 2;
    std::printf("[thermal-globe-exposure] 4000 K RGB %d/%d/%d, 2340 K RGB %d/%d/%d, 862 K RGB %d/%d/%d (%s).\n",
                yearZero[0], yearZero[1], yearZero[2], convectingSurface[0], convectingSurface[1], convectingSurface[2],
                bareSurfaceAfterOneDay[0], bareSurfaceAfterOneDay[1], bareSurfaceAfterOneDay[2],
                hotSurfaceKeepsColor && surfaceGlowFades ? "PASS" : "FAIL");

    const bool passed = litRim > nightSide + 7.0 && nightSide > darkSky + 6.0 && sun > 220.0 && moon > darkSky + 35.0 &&
                        ribbon > darkSky + 14.0 && std::abs(sun - zoomedSun) <= 2.0 &&
                        std::abs(moon - zoomedMoon) <= 2.0 && solarOcclusion && coveredSun < 90.0 &&
                        visibleSun > 220.0 && lunarOcclusion && visibleMoon > darkSky + 15.0;
    std::printf(
        "[thermal-globe-sky] Lit rim %.1f, night %.1f, Sun %.1f/%.1f, Moon %.1f/%.1f, Milky Way %.1f, dark sky %.1f | "
        "limb Sun %.1f/%.1f and Moon %.1f/%.1f | 1440x900 submit-to-fence %.2f ms (%s).\n",
        litRim, nightSide, sun, zoomedSun, moon, zoomedMoon, ribbon, darkSky, coveredSun, visibleSun, coveredMoon,
        visibleMoon, initialFrameMilliseconds, passed ? "PASS" : "FAIL");
    return verifyGlobeCameraMoonClearance() && passed && lunarPhases && daylightMoves && eclipseBlocksSun &&
           hotSurfaceKeepsColor && surfaceGlowFades && regionalMap && globeAxis && playerMarker;
}

} // namespace derivean::application::test
