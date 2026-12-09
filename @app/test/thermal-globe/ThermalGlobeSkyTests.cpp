#include "GpuContractTests.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "globe/constant/OrbitalGlobeRenderRadius.hpp"
#include "planet-temperature-map/fn/BuildPlanetTemperatureMap.hpp"
#include "post-impact-planet/fn/EvaluatePostImpactPlanetCooling.hpp"
#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "space-sky/fn/BuildPreviewSpaceSkyLayout.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "thermal-globe/fn/DrawThermalGlobe.hpp"

#include <array>
#include <chrono>
#include <cmath>
#include <glm/geometric.hpp>
#include <cstdio>
#include <memory>

namespace derivean::application::test {

bool verifyThermalGlobeSky(const render::device::GraphicsDevice& graphicsDevice) {
    constexpr std::uint32_t width = 1440U;
    constexpr std::uint32_t height = 900U;
    auto* const device = graphicsDevice.deviceHandle();
    auto* const pipeline = render::world::acquireThermalGlobePipeline(graphicsDevice);
    render::world::SpaceSkyTextures textures;
    if (pipeline == nullptr || !textures.initialize(graphicsDevice)) {
        std::fprintf(stderr, "[thermal-globe-sky] Initialization failed: %s\n", SDL_GetError());
        return false;
    }
    const SDL_GPUTextureCreateInfo colorInformation{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = graphicsDevice.swapchainFormat(),
        .usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET,
        .width = width,
        .height = height,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
    };
    const auto releaseTexture = [device](SDL_GPUTexture* texture) { SDL_ReleaseGPUTexture(device, texture); };
    const std::unique_ptr<SDL_GPUTexture, decltype(releaseTexture)> color(SDL_CreateGPUTexture(device, &colorInformation), releaseTexture);
    const SDL_GPUTransferBufferCreateInfo transferInformation{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, width * height * 4U, 0U};
    const auto releaseBuffer = [device](SDL_GPUTransferBuffer* transfer) { SDL_ReleaseGPUTransferBuffer(device, transfer); };
    const std::unique_ptr<SDL_GPUTransferBuffer, decltype(releaseBuffer)> download(
        SDL_CreateGPUTransferBuffer(device, &transferInformation), releaseBuffer);
    if (!color || !download) {
        return false;
    }

    double elapsedMilliseconds = 0.0;
    const std::uint8_t* pixels = nullptr;
    const auto renderFrame = [&](const engine::camera::CameraState& camera, float temperatureKelvin = 181.0f,
        const render::world::PlanetTemperatureMap* map = nullptr) {
        auto* drawCommands = SDL_AcquireGPUCommandBuffer(device);
        if (drawCommands == nullptr) {
            return false;
        }
        if (!render::world::drawThermalGlobe(drawCommands, color.get(), pipeline, textures, camera,
                static_cast<float>(width) / height, temperatureKelvin, 1.0f, std::nullopt, map, map != nullptr)) {
            SDL_CancelGPUCommandBuffer(drawCommands);
            return false;
        }
        const auto started = std::chrono::steady_clock::now();
        auto* drawFence = SDL_SubmitGPUCommandBufferAndAcquireFence(drawCommands);
        if (drawFence == nullptr) {
            return false;
        }
        const bool drawn = SDL_WaitForGPUFences(device, true, &drawFence, 1U);
        elapsedMilliseconds = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
        SDL_ReleaseGPUFence(device, drawFence);
        if (!drawn) {
            return false;
        }

        auto* copyCommands = SDL_AcquireGPUCommandBuffer(device);
        auto* copyPass = copyCommands == nullptr ? nullptr : SDL_BeginGPUCopyPass(copyCommands);
        if (copyPass == nullptr) {
            if (copyCommands != nullptr) {
                SDL_CancelGPUCommandBuffer(copyCommands);
            }
            return false;
        }
        const SDL_GPUTextureRegion source{.texture = color.get(), .w = width, .h = height, .d = 1U};
        const SDL_GPUTextureTransferInfo destination{.transfer_buffer = download.get(), .pixels_per_row = width, .rows_per_layer = height};
        SDL_DownloadFromGPUTexture(copyPass, &source, &destination);
        SDL_EndGPUCopyPass(copyPass);
        auto* copyFence = SDL_SubmitGPUCommandBufferAndAcquireFence(copyCommands);
        if (copyFence == nullptr) {
            return false;
        }
        const bool copied = SDL_WaitForGPUFences(device, true, &copyFence, 1U);
        SDL_ReleaseGPUFence(device, copyFence);
        pixels = copied ? static_cast<const std::uint8_t*>(SDL_MapGPUTransferBuffer(device, download.get(), false)) : nullptr;
        return pixels != nullptr;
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
    SDL_UnmapGPUTransferBuffer(device, download.get());

    auto zoomedCamera = camera;
    zoomedCamera.orbitalDistanceUnits = 65.0f;
    if (!renderFrame(zoomedCamera)) {
        return false;
    }
    const double zoomedSun = brightness(0.123f, 0.28f, 1U);
    const double zoomedMoon = brightness(0.854f, 0.185f, 2U);
    SDL_UnmapGPUTransferBuffer(device, download.get());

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
    const auto layout = render::world::buildPreviewSpaceSkyLayout();
    const glm::vec3 solarDirection(layout.sunDirection);
    const glm::vec3 lunarDirection(layout.moonDirectionAndAngularRadius);
    const glm::vec3 illuminatedMoonDirection = glm::normalize(solarDirection - lunarDirection * glm::dot(lunarDirection, solarDirection));
    const auto testLimb = [&](glm::vec3 body, glm::vec3 outwardTangent, float sampleAngle, double& inside, double& outside) {
        const auto hiddenCamera = lookAlong(body);
        if (!renderFrame(hiddenCamera)) {
            return false;
        }
        const double hidden = brightness(0.5f, 0.5f, 2U);
        SDL_UnmapGPUTransferBuffer(device, download.get());

        // Position the body's center at the planet's tangent ray. Sample each side of the silhouette.
        const float planetRadiusRadians = std::asin(engine::globe::orbitalGlobeRenderRadius / camera.orbitalDistanceUnits);
        const auto limbCamera = lookAlong(std::cos(planetRadiusRadians) * body - std::sin(planetRadiusRadians) * outwardTangent);
        if (!renderFrame(limbCamera)) {
            return false;
        }
        const glm::vec3 insideDirection = glm::normalize(body - std::tan(sampleAngle) * outwardTangent);
        const glm::vec3 outsideDirection = glm::normalize(body + std::tan(sampleAngle) * outwardTangent);
        inside = directionalBrightness(limbCamera, insideDirection);
        outside = directionalBrightness(limbCamera, outsideDirection);
        SDL_UnmapGPUTransferBuffer(device, download.get());

        // Shrink the planet around the same view axis to reveal both rays with identical sky projection.
        auto unobscuredCamera = limbCamera;
        unobscuredCamera.orbitalDistanceUnits = zoomedCamera.orbitalDistanceUnits;
        if (!renderFrame(unobscuredCamera)) {
            return false;
        }
        const double unobscuredInside = directionalBrightness(unobscuredCamera, insideDirection);
        const double unobscuredOutside = directionalBrightness(unobscuredCamera, outsideDirection);
        SDL_UnmapGPUTransferBuffer(device, download.get());
        return hidden >= 30.0 && hidden < 75.0 &&
            std::abs(inside - unobscuredInside) > 25.0 && std::abs(outside - unobscuredOutside) <= 3.0;
    };
    const glm::vec3 solarTangent = glm::normalize(glm::cross(glm::vec3{0.0f, 1.0f, 0.0f}, solarDirection));
    double coveredSun = 0.0;
    double visibleSun = 0.0;
    double coveredMoon = 0.0;
    double visibleMoon = 0.0;
    const bool solarOcclusion = testLimb(solarDirection, solarTangent, 0.0032f, coveredSun, visibleSun);
    const bool lunarOcclusion = testLimb(lunarDirection, illuminatedMoonDirection, 0.020f, coveredMoon, visibleMoon);

    const bool blueFirst = graphicsDevice.swapchainFormat() == SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM ||
        graphicsDevice.swapchainFormat() == SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM_SRGB;
    const auto surfaceColor = [&](float temperatureKelvin) -> std::array<int, 3> {
        if (!renderFrame(camera, temperatureKelvin)) {
            return {};
        }
        const auto* center = pixels + ((height / 2U) * width + width / 2U) * 4U;
        const std::array<int, 3> rgb{center[blueFirst ? 2 : 0], center[1], center[blueFirst ? 0 : 2]};
        SDL_UnmapGPUTransferBuffer(device, download.get());
        return rgb;
    };
    const auto yearZero = surfaceColor(4000.0f);
    const auto convectingSurface = surfaceColor(2340.0f);
    const auto bareSurfaceAfterOneDay = surfaceColor(862.0f);
    const auto coldSurface = surfaceColor(181.0f);
    using namespace simulation::postImpact;
    const auto direction = glm::normalize(engine::camera::computeActiveCameraPosition(camera));
    const auto regionalCooling = evaluatePostImpactPlanetCooling(0.0);
    if (!regionalCooling) return false;
    const auto map = render::world::buildPlanetTemperatureMap(*regionalCooling);
    const auto readsLandingRegion = [&](const engine::camera::CameraState& view) {
        const auto landing = engine::surfaceExplorer::pickSurfaceDestination(view, {0.5f, 0.5f}, static_cast<float>(width) / height);
        if (!landing) return false;
        if (!renderFrame(view, 100.0f, &map)) return false;
        const auto region = locatePostImpactPlanetRegion({landing->x, landing->y, landing->z});
        const auto expected = map.temperatureColors[region] * 255.0f;
        const auto* center = pixels + ((height / 2U) * width + width / 2U) * 4U;
        const bool matches = std::abs(center[blueFirst ? 2 : 0] - expected.r) < 2.0f &&
            std::abs(center[1] - expected.g) < 2.0f && std::abs(center[blueFirst ? 0 : 2] - expected.b) < 2.0f;
        SDL_UnmapGPUTransferBuffer(device, download.get());
        return matches;
    };
    auto flatCamera = camera;
    flatCamera.orbitalFlatMapEnabled = true;
    flatCamera.orbitalFlatCenterLonRadians = std::atan2(-direction.z, direction.x);
    flatCamera.orbitalFlatCenterLatRadians = std::asin(direction.y);
    const bool regionalMap = readsLandingRegion(camera) && readsLandingRegion(flatCamera);
    const bool hotSurfaceKeepsColor = yearZero[0] > 180 && yearZero[0] < 252 && yearZero[0] > yearZero[1] + 8 &&
        yearZero[1] > yearZero[2] + 8 && convectingSurface[0] > convectingSurface[1] + 25 &&
        convectingSurface[1] > convectingSurface[2] + 25;
    const bool surfaceGlowFades = coldSurface[0] > 20 && std::abs(bareSurfaceAfterOneDay[0] - coldSurface[0]) <= 2 &&
        std::abs(bareSurfaceAfterOneDay[1] - coldSurface[1]) <= 2 && std::abs(bareSurfaceAfterOneDay[2] - coldSurface[2]) <= 2;
    std::printf("[thermal-globe-exposure] 4000 K RGB %d/%d/%d, 2340 K RGB %d/%d/%d, 862 K RGB %d/%d/%d (%s).\n",
        yearZero[0], yearZero[1], yearZero[2], convectingSurface[0], convectingSurface[1], convectingSurface[2],
        bareSurfaceAfterOneDay[0], bareSurfaceAfterOneDay[1], bareSurfaceAfterOneDay[2],
        hotSurfaceKeepsColor && surfaceGlowFades ? "PASS" : "FAIL");

    const bool passed = litRim > nightSide + 7.0 && nightSide > darkSky + 6.0 &&
        sun > 220.0 && moon > darkSky + 35.0 && ribbon > darkSky + 14.0 &&
        std::abs(sun - zoomedSun) <= 2.0 && std::abs(moon - zoomedMoon) <= 2.0 &&
        solarOcclusion && coveredSun < 90.0 && visibleSun > 220.0 &&
        lunarOcclusion && visibleMoon > darkSky + 15.0;
    std::printf("[thermal-globe-sky] Lit rim %.1f, night %.1f, Sun %.1f/%.1f, Moon %.1f/%.1f, Milky Way %.1f, dark sky %.1f | "
        "limb Sun %.1f/%.1f and Moon %.1f/%.1f | 1440x900 submit-to-fence %.2f ms (%s).\n",
        litRim, nightSide, sun, zoomedSun, moon, zoomedMoon, ribbon, darkSky, coveredSun, visibleSun, coveredMoon, visibleMoon,
        initialFrameMilliseconds, passed ? "PASS" : "FAIL");
    std::printf("[thermal-globe-legend] CPU region matches sphere and flat temperature layer: %s\n", regionalMap ? "PASS" : "FAIL");
    return passed && hotSurfaceKeepsColor && surfaceGlowFades && regionalMap;
}

} // namespace derivean::application::test
