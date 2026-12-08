// Cohesive Metal GPU verification of unified Kasten-Young + Bennett + Rayleigh/Mie/Ozone lighting,
// texel-derived 4-cascade rotated Poisson PCF cast terrain shadows (zero acne & bounded cliff attachment),
// Planck (1901) + Wyman-Sloan-Shirley (2013) CIE 1931 blackbody accuracy & 700 K continuity against
// BlackbodyRadiation.cpp, orbital-to-surface transition parity across midday/golden-hour/twilight,
// and watertight globe / flat map rendering, including cardinal voxel-wall illumination and horizon lithology (1169 lines).
#include "GpuContractTests.hpp"
#include "HorizonLithologyContractTests.hpp"
#include "ShadowCascadeBasisTests.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "globe/constant/OrbitalGlobeRenderRadius.hpp"
#include "globe/fn/RaycastPlanetGlobe.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuPlanetCellState.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "lighting/fn/AtmosphericOpticalDepth.hpp"
#include "lighting/fn/CoolSurfaceForLightingFixture.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "world/service/WorldRenderer.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <glm/geometric.hpp>
#include <glm/gtc/matrix_transform.hpp>
#include <string>
#include <vector>

namespace derivean::application::test {

namespace {

struct PixelStats {
    double meanR = 0.0;
    double meanG = 0.0;
    double meanB = 0.0;
    double meanLuma = 0.0;
    std::uint32_t sampleCount = 0U;
};

PixelStats measureRectRgb(
    const std::uint8_t* pixels,
    std::uint32_t width,
    std::uint32_t height,
    bool isBgra,
    std::uint32_t x0,
    std::uint32_t y0,
    std::uint32_t x1,
    std::uint32_t y1
) noexcept {
    PixelStats out{};
    const std::uint32_t cx0 = std::min(x0, width);
    const std::uint32_t cx1 = std::min(x1, width);
    const std::uint32_t cy0 = std::min(y0, height);
    const std::uint32_t cy1 = std::min(y1, height);
    for (std::uint32_t y = cy0; y < cy1; ++y) {
        for (std::uint32_t x = cx0; x < cx1; ++x) {
            const std::size_t idx = (static_cast<std::size_t>(y) * width + x) * 4U;
            const double r = static_cast<double>(isBgra ? pixels[idx + 2U] : pixels[idx + 0U]);
            const double g = static_cast<double>(pixels[idx + 1U]);
            const double b = static_cast<double>(isBgra ? pixels[idx + 0U] : pixels[idx + 2U]);
            out.meanR += r;
            out.meanG += g;
            out.meanB += b;
            out.meanLuma += 0.2126 * r + 0.7152 * g + 0.0722 * b;
            ++out.sampleCount;
        }
    }
    if (out.sampleCount > 0U) {
        const double inv = 1.0 / static_cast<double>(out.sampleCount);
        out.meanR *= inv;
        out.meanG *= inv;
        out.meanB *= inv;
        out.meanLuma *= inv;
    }
    return out;
}

void maybeWritePreviewPpm(
    const char* fileName,
    const std::uint8_t* pixels,
    std::uint32_t width,
    std::uint32_t height,
    bool isBgra
) {
    const char* dir = std::getenv("DERIVEAN_PREVIEW_DIR");
    if (dir == nullptr || dir[0] == '\0') {
        return;
    }
    const std::string fullPath = std::string(dir) + "/" + fileName;
    std::ofstream out(fullPath, std::ios::binary);
    if (!out) {
        return;
    }
    out << "P6\n" << width << ' ' << height << "\n255\n";
    for (std::uint32_t i = 0U; i < width * height; ++i) {
        const std::size_t idx = static_cast<std::size_t>(i) * 4U;
        const char rgb[3] = {
            static_cast<char>(isBgra ? pixels[idx + 2U] : pixels[idx + 0U]),
            static_cast<char>(pixels[idx + 1U]),
            static_cast<char>(isBgra ? pixels[idx + 0U] : pixels[idx + 2U]),
        };
        out.write(rgb, 3);
    }
}

// Reference AgX 16.5 EV tone map and IEC 61966-2-1 linear-to-sRGB transform matching ContinuumSurface.frag.slang
// so CPU BlackbodyRadiation.cpp and rendered GPU pixels are compared in the exact same color space & exposure.
glm::dvec3 applyReferenceAgxToneMapAndSrgb(const glm::dvec3& linearRadiance, double exposure) noexcept {
    constexpr double srgbToRec2020[3][3] = {
        {0.6274, 0.3293, 0.0433},
        {0.0691, 0.9195, 0.0113},
        {0.0164, 0.0880, 0.8956},
    };
    constexpr double rec2020ToSrgb[3][3] = {
        {1.6605, -0.5876, -0.0728},
        {-0.1246, 1.1329, -0.0083},
        {-0.0182, -0.1006, 1.1187},
    };
    constexpr double agxInset[3][3] = {
        {0.856627153315983, 0.0951212405381588, 0.0482516061458583},
        {0.137318972929847, 0.761241990602591, 0.101439036467562},
        {0.11189821299995, 0.0767994186031903, 0.811302368396859},
    };
    constexpr double agxOutset[3][3] = {
        {1.1271005818144368, -0.11060664309660323, -0.016493938717834573},
        {-0.1413297634984383, 1.157823702216272, -0.016493938717834257},
        {-0.14132976349843826, -0.11060664309660294, 1.2519364065950405},
    };
    const auto multiplyMatrix = [](const double matrix[3][3], const glm::dvec3& vector) noexcept -> glm::dvec3 {
        return glm::dvec3{
            matrix[0][0] * vector.x + matrix[0][1] * vector.y + matrix[0][2] * vector.z,
            matrix[1][0] * vector.x + matrix[1][1] * vector.y + matrix[1][2] * vector.z,
            matrix[2][0] * vector.x + matrix[2][1] * vector.y + matrix[2][2] * vector.z,
        };
    };

    glm::dvec3 color{
        std::max(linearRadiance.x * exposure, 0.0),
        std::max(linearRadiance.y * exposure, 0.0),
        std::max(linearRadiance.z * exposure, 0.0),
    };
    color = multiplyMatrix(agxInset, multiplyMatrix(srgbToRec2020, color));
    for (int channel = 0; channel < 3; ++channel) {
        const double clamped = std::max(color[channel], 1.0e-10);
        const double normalized = std::clamp((std::log2(clamped) - (-12.47393)) / (4.026069 - (-12.47393)), 0.0, 1.0);
        const double x2 = normalized * normalized;
        const double x4 = x2 * x2;
        color[channel] =
            15.5 * x4 * x2 - 40.14 * x4 * normalized + 31.96 * x4 - 6.868 * x2 * normalized +
            0.4298 * x2 + 0.1191 * normalized - 0.00232;
    }
    color = multiplyMatrix(agxOutset, color);
    for (int channel = 0; channel < 3; ++channel) {
        color[channel] = std::pow(std::max(color[channel], 0.0), 2.2);
    }
    color = multiplyMatrix(rec2020ToSrgb, color);
    glm::dvec3 srgbBytes{};
    for (int channel = 0; channel < 3; ++channel) {
        const double linear = std::clamp(color[channel], 0.0, 1.0);
        const double encoded =
            (linear <= 0.0031308) ? (linear * 12.92) : (1.055 * std::pow(linear, 1.0 / 2.4) - 0.055);
        srgbBytes[channel] = std::clamp(encoded, 0.0, 1.0) * 255.0;
    }
    return srgbBytes;
}

std::uint32_t countDarkAcnePixels(
    const std::uint8_t* pixels,
    std::uint32_t width,
    std::uint32_t height,
    bool isBgra,
    std::uint32_t x0,
    std::uint32_t y0,
    std::uint32_t x1,
    std::uint32_t y1,
    double minimumAllowedLuma
) noexcept {
    std::uint32_t darkCount = 0U;
    const std::uint32_t cx0 = std::min(x0, width);
    const std::uint32_t cx1 = std::min(x1, width);
    const std::uint32_t cy0 = std::min(y0, height);
    const std::uint32_t cy1 = std::min(y1, height);
    for (std::uint32_t y = cy0; y < cy1; ++y) {
        for (std::uint32_t x = cx0; x < cx1; ++x) {
            const std::size_t index = (static_cast<std::size_t>(y) * width + x) * 4U;
            const double red = static_cast<double>(isBgra ? pixels[index + 2U] : pixels[index + 0U]);
            const double green = static_cast<double>(pixels[index + 1U]);
            const double blue = static_cast<double>(isBgra ? pixels[index + 0U] : pixels[index + 2U]);
            const double luma = 0.2126 * red + 0.7152 * green + 0.0722 * blue;
            if (luma < minimumAllowedLuma) {
                ++darkCount;
            }
        }
    }
    return darkCount;
}

} // namespace

bool verifySurfaceLightingAndCastShadows(const render::device::GraphicsDevice& graphicsDevice) {
    if (!verifyShadowCascadeBasis()) {
        return false;
    }

    engine::world::SimulationWorldState world = engine::world::createInitialSimulationWorld(42ULL);
    world.isSimulationPaused = true;
    // Configure a 1-bar Earth-like atmosphere so this suite verifies 1-bar Rayleigh blue sky bounce in
    // cast shadows, Kasten-Young/Bennett/Ozone orbit-to-surface parity across midday/golden-hour/twilight,
    // and CIE 1931 blackbody emission over the calibrated 1-bar midnight sky ambient (vacuum 0 Pa vs 1 bar
    // pressure coupling is verified in SkyAndSunContractTests.cpp).
    world.currentPlanetState.surfaceAtmosphericPressurePascals = 101325.0;
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::SurfaceVoxels);

    render::simulation::GpuSimulationEngine engine;
    render::world::WorldRenderer renderer;
    if (!engine.initialize(graphicsDevice, world) || !renderer.initialize(graphicsDevice)) {
        renderer.shutdown();
        engine.shutdown();
        return false;
    }

    // Cool the crust until solar and sky lighting can be measured without volcanic emission.
    if (!coolSurfaceForLightingFixture(graphicsDevice.deviceHandle(), engine, world)) {
        return false;
    }

    constexpr std::uint32_t kW = 640U;
    constexpr std::uint32_t kH = 360U;
    SDL_GPUTextureCreateInfo ci{};
    ci.type = SDL_GPU_TEXTURETYPE_2D;
    ci.format = graphicsDevice.swapchainFormat();
    ci.usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET;
    ci.width = kW;
    ci.height = kH;
    ci.layer_count_or_depth = 1U;
    ci.num_levels = 1U;
    ci.sample_count = SDL_GPU_SAMPLECOUNT_1;
    SDL_GPUTextureCreateInfo di = ci;
    di.format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
    di.usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET;
    SDL_GPUTexture* colorTex = SDL_CreateGPUTexture(graphicsDevice.deviceHandle(), &ci);
    SDL_GPUTexture* depthTex = SDL_CreateGPUTexture(graphicsDevice.deviceHandle(), &di);
    SDL_GPUTransferBufferCreateInfo ti{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, kW * kH * 4U, 0U};
    SDL_GPUTransferBuffer* downloadBuf = SDL_CreateGPUTransferBuffer(graphicsDevice.deviceHandle(), &ti);
    if (colorTex == nullptr || depthTex == nullptr || downloadBuf == nullptr) {
        if (downloadBuf != nullptr) SDL_ReleaseGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuf);
        if (depthTex != nullptr) SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), depthTex);
        if (colorTex != nullptr) SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), colorTex);
        renderer.shutdown();
        engine.shutdown();
        return false;
    }

    const bool isBgra = (graphicsDevice.swapchainFormat() == SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM ||
                         graphicsDevice.swapchainFormat() == SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM_SRGB);

    std::vector<engine::gpu::GpuSurfaceCellState> states;
    if (!engine.downloadActiveSurfaceStates(states) || states.size() != 4U * 512U * 512U) {
        SDL_ReleaseGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuf);
        SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), depthTex);
        SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), colorTex);
        renderer.shutdown();
        engine.shutdown();
        return false;
    }

    const float basaltIdx = static_cast<float>(
        derivean::simulation::material::computeGpuMaterialTableIndex(
            derivean::simulation::material::MaterialIdentifier::Basalt
        )
    );
    const float graniteIdx = static_cast<float>(
        derivean::simulation::material::computeGpuMaterialTableIndex(
            derivean::simulation::material::MaterialIdentifier::Granite
        )
    );
    const float planetRefDepth = static_cast<float>(world.planetConfiguration.referenceFluidDepthMeters);

    auto renderFrame = [&](const glm::mat4& vp, const glm::vec3& eye, const glm::vec3& sun,
                           const char* previewPath, std::vector<std::uint8_t>& outPixels) -> bool {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (cmd == nullptr) {
            return false;
        }
        renderer.drawWorld(cmd, colorTex, depthTex, {kW, kH}, engine, world, vp, eye, sun);
        SDL_GPUCopyPass* cp = SDL_BeginGPUCopyPass(cmd);
        if (cp == nullptr) {
            SDL_CancelGPUCommandBuffer(cmd);
            renderer.resolveHorizonSubmission(cmd, false);
            return false;
        }
        SDL_GPUTextureRegion sr{colorTex, 0U, 0U, 0U, 0U, 0U, kW, kH, 1U};
        SDL_GPUTextureTransferInfo dst{downloadBuf, 0U, kW, kH};
        SDL_DownloadFromGPUTexture(cp, &sr, &dst);
        SDL_EndGPUCopyPass(cp);
        const bool submitted = SDL_SubmitGPUCommandBuffer(cmd);
        renderer.resolveHorizonSubmission(cmd, submitted);
        if (!submitted || !SDL_WaitForGPUIdle(graphicsDevice.deviceHandle())) {
            return false;
        }
        const auto* mapped = static_cast<const std::uint8_t*>(
            SDL_MapGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuf, false)
        );
        if (mapped == nullptr) {
            return false;
        }
        outPixels.assign(mapped, mapped + kW * kH * 4U);
        if (previewPath != nullptr) {
            maybeWritePreviewPpm(previewPath, mapped, kW, kH, isBgra);
        }
        SDL_UnmapGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuf);
        return true;
    };

    // Part A: Sculpt a deterministic 14 m vertical ridge along East = +4..+16 m over a flat 0 m plain across D0..D3,
    // illuminated from East at ~17.5 deg elevation so East = -14..-4 m (behind ridge) is a flat plain in CAST SHADOW
    // while East = +19..+27 m (in front of ridge) is an identical flat plain in DIRECT SUNLIGHT.
    std::vector<engine::gpu::GpuSurfaceCellState> ridgeStates = states;
    for (std::uint32_t d = 0U; d < 4U; ++d) {
        const float dx = engine::gpu::gpuSurfaceDomainSpacingMeters[d];
        const float refDepth = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[d];
        const float halfSpan = 256.0f * dx;
        for (std::uint32_t n = 0U; n < 512U; ++n) {
            const float northM = (float(n) + 0.5f) * dx - halfSpan;
            for (std::uint32_t e = 0U; e < 512U; ++e) {
                const float eastM = (float(e) + 0.5f) * dx - halfSpan;
                auto& cell = ridgeStates[d * 512U * 512U + n * 512U + e];
                float ridgeH = 0.0f;
                if (eastM >= 4.0f && eastM <= 16.0f && std::abs(northM) <= 180.0f) {
                    const float u = 1.0f - std::abs(eastM - 10.0f) / 6.0f;
                    ridgeH = 14.0f * std::clamp(u * u * (3.0f - 2.0f * u), 0.0f, 1.0f);
                }
                cell.fluidDepthMeters = refDepth;
                cell.bedrockElevationMeters = ridgeH;
                cell.thermalColumnDepthMeters = planetRefDepth;
                cell.temperatureKelvin = 320.0f;
                cell.solidFraction = 1.0f;
                cell.gpuMaterialIndex = graniteIdx;
            }
        }
    }
    if (!engine.uploadSurfaceStatesBlocking(ridgeStates)) {
        SDL_ReleaseGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuf);
        SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), depthTex);
        SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), colorTex);
        renderer.shutdown();
        engine.shutdown();
        return false;
    }

    const glm::vec3 lowSun = glm::normalize(glm::vec3{0.95f, 0.30f, 0.05f});
    const glm::mat4 orthoProj = glm::orthoRH_ZO(-30.0f, 30.0f, -18.0f, 18.0f, 120.0f, 1.0f);
    const glm::mat4 topView = glm::lookAtRH(
        glm::vec3{0.0f, 80.0f, 0.0f},
        glm::vec3{0.0f, 0.0f, 0.0f},
        glm::vec3{0.0f, 0.0f, -1.0f}
    );
    const glm::mat4 ridgeViewProjection = orthoProj * topView;
    const glm::vec3 ridgeObserver{0.0f, 80.0f, 0.0f};
    const double daytimePressure = world.currentPlanetState.surfaceAtmosphericPressurePascals;
    auto& solarInsolationEnabled = world.planetConfiguration.astronomyConfiguration.enableSolarInsolation;
    world.currentPlanetState.surfaceAtmosphericPressurePascals = 0.0;
    solarInsolationEnabled = false;
    bool cancelledFirstDraw = false;
    if (SDL_GPUCommandBuffer* cancelledFrame = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle())) {
        renderer.drawWorld(
            cancelledFrame, colorTex, depthTex, {kW, kH}, engine, world, ridgeViewProjection, ridgeObserver, lowSun
        );
        cancelledFirstDraw = SDL_CancelGPUCommandBuffer(cancelledFrame);
        renderer.resolveHorizonSubmission(cancelledFrame, false);
    }
    std::vector<std::uint8_t> coldUnlitPixels;
    const bool coldUnlitRendered = renderFrame(
        ridgeViewProjection, ridgeObserver, lowSun, "lighting_cold_unlit.ppm", coldUnlitPixels
    );
    solarInsolationEnabled = true;
    std::vector<std::uint8_t> belowHorizonPixels;
    const float belowHorizonAngle = glm::radians(0.6f);
    const bool belowHorizonRendered = renderFrame(
        ridgeViewProjection, ridgeObserver, {std::cos(belowHorizonAngle), -std::sin(belowHorizonAngle), 0.0f},
        "lighting_vacuum_below_horizon.ppm", belowHorizonPixels
    );
    world.currentPlanetState.surfaceAtmosphericPressurePascals = daytimePressure;
    std::vector<std::uint8_t> ridgePixels;
    const bool ridgeRendered = renderFrame(
        ridgeViewProjection, ridgeObserver, lowSun, "lighting_ridge_top.ppm", ridgePixels
    );

    world.currentPlanetState.surfaceAtmosphericPressurePascals = 0.0;
    solarInsolationEnabled = false;
    std::vector<std::uint8_t> warmUnlitPixels;
    const bool warmUnlitRendered = renderFrame(
        ridgeViewProjection, ridgeObserver, lowSun, "lighting_warm_unlit.ppm", warmUnlitPixels
    );
    solarInsolationEnabled = true;
    world.currentPlanetState.surfaceAtmosphericPressurePascals = daytimePressure;
    std::vector<std::uint8_t> restoredLightPixels;
    const bool restoredLightRendered = renderFrame(
        ridgeViewProjection, ridgeObserver, lowSun, "lighting_restored_sun.ppm", restoredLightPixels
    );
    // Retaining the previously lit maps must leave the unlit image identical to the cold start.
    const bool shadowLightingTransitionsVerified =
        cancelledFirstDraw && coldUnlitRendered && warmUnlitRendered && belowHorizonRendered &&
        ridgeRendered && restoredLightRendered && coldUnlitPixels == warmUnlitPixels &&
        coldUnlitPixels == belowHorizonPixels && ridgePixels == restoredLightPixels;
    std::printf(
        "[test-gpu] #293 cancelled first draw, zero direct light, and restored sun: %s\n",
        shadowLightingTransitionsVerified ? "PASS" : "FAIL"
    );
    if (!shadowLightingTransitionsVerified) {
        SDL_ReleaseGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuf);
        SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), depthTex);
        SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), colorTex);
        renderer.shutdown();
        engine.shutdown();
        return false;
    }

    const PixelStats shadowPlain = measureRectRgb(ridgePixels.data(), kW, kH, isBgra, 170U, 120U, 275U, 240U);
    const PixelStats sunlitPlain = measureRectRgb(ridgePixels.data(), kW, kH, isBgra, 525U, 120U, 608U, 240U);
    const double shadowToSunRatio = shadowPlain.meanLuma / std::max(sunlitPlain.meanLuma, 1.0);
    const double shadowBlueToRed = shadowPlain.meanB / std::max(shadowPlain.meanR, 1.0);
    const double sunlitBlueToRed = sunlitPlain.meanB / std::max(sunlitPlain.meanR, 1.0);
    const std::uint32_t cascade1SunlitAcnePixels = countDarkAcnePixels(
        ridgePixels.data(), kW, kH, isBgra, 525U, 120U, 608U, 240U, sunlitPlain.meanLuma * 0.72
    );

    // Part A2: Cascade 0 (viewRange < 36 m) sharp vertical 14 m cliff step at East = +4.0 m verifying
    // zero self-shadow acne on the flat sunlit plain AND bounded shadow attachment (zero peter-panning).
    std::vector<engine::gpu::GpuSurfaceCellState> cliffStates = states;
    for (std::uint32_t domainIndex = 0U; domainIndex < 4U; ++domainIndex) {
        const float spacingMeters = engine::gpu::gpuSurfaceDomainSpacingMeters[domainIndex];
        const float referenceDepthMeters = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex];
        const float halfSpanMeters = 256.0f * spacingMeters;
        for (std::uint32_t northCell = 0U; northCell < 512U; ++northCell) {
            const float northMeters = (static_cast<float>(northCell) + 0.5f) * spacingMeters - halfSpanMeters;
            for (std::uint32_t eastCell = 0U; eastCell < 512U; ++eastCell) {
                const float eastMeters = (static_cast<float>(eastCell) + 0.5f) * spacingMeters - halfSpanMeters;
                auto& cell = cliffStates[domainIndex * 512U * 512U + northCell * 512U + eastCell];
                const bool onCliffPlateau = (eastMeters >= 4.0f && eastMeters <= 12.0f && std::abs(northMeters) <= 120.0f);
                cell.fluidDepthMeters = referenceDepthMeters;
                cell.bedrockElevationMeters = onCliffPlateau ? 14.0f : 0.0f;
                cell.thermalColumnDepthMeters = planetRefDepth;
                cell.temperatureKelvin = 320.0f;
                cell.solidFraction = 1.0f;
                cell.gpuMaterialIndex = graniteIdx;
            }
        }
    }
    engine.uploadSurfaceStatesBlocking(cliffStates);
    const glm::mat4 cascade0OrthoProjection = glm::orthoRH_ZO(-12.0f, 12.0f, -6.75f, 6.75f, 80.0f, 0.5f);
    const glm::mat4 cascade0TopView = glm::lookAtRH(
        glm::vec3{4.0f, 22.0f, 0.0f},
        glm::vec3{4.0f, 0.0f, 0.0f},
        glm::vec3{0.0f, 0.0f, -1.0f}
    );
    std::vector<std::uint8_t> cascade0CliffPixels;
    const bool cascade0Rendered = renderFrame(
        cascade0OrthoProjection * cascade0TopView,
        glm::vec3{4.0f, 22.0f, 0.0f},
        lowSun,
        "lighting_cliff_cascade0.ppm",
        cascade0CliffPixels
    );
    // East = +4.0 m maps to x = 320 (world width 24 m -> 0.0375 m/pixel).
    // Flat sunlit cliff top sits at East = +6.0..+10.5 m (x = 374..493); flat shaded plain immediately west
    // of the cliff base starts at East = +3.9 m (x = 317) moving westward.
    const PixelStats cascade0SunlitTop = measureRectRgb(
        cascade0CliffPixels.data(), kW, kH, isBgra, 390U, 120U, 480U, 240U
    );
    const std::uint32_t cascade0SunlitAcnePixels = countDarkAcnePixels(
        cascade0CliffPixels.data(), kW, kH, isBgra, 390U, 120U, 480U, 240U, cascade0SunlitTop.meanLuma * 0.72
    );
    double cascade0ShadowDetachmentMeters = 12.0;
    for (std::uint32_t pixelOffsetWest = 0U; pixelOffsetWest < 240U; ++pixelOffsetWest) {
        const std::uint32_t sampleX = 319U - pixelOffsetWest;
        const PixelStats columnStats = measureRectRgb(
            cascade0CliffPixels.data(), kW, kH, isBgra, sampleX, 130U, sampleX + 1U, 230U
        );
        if (columnStats.meanLuma < cascade0SunlitTop.meanLuma * 0.72) {
            cascade0ShadowDetachmentMeters = static_cast<double>(pixelOffsetWest) * (24.0 / static_cast<double>(kW));
            break;
        }
    }

    const bool voxelWallLightingVerified = [&] {
        // A 2 m high granite platform occupies the northwest side of the origin. Its east and south
        // faces belong to adjacent D0 columns and share an exposed corner in the camera view.
        constexpr float platformHeightMeters = 2.0f;
        constexpr std::uint32_t platformWidthInColumns = 16U;
        constexpr std::uint32_t centerColumn = engine::gpu::gpuSurfaceDomainHalfDimension;
        constexpr std::uint32_t domainWidth = engine::gpu::gpuSurfaceDomainDimension;
        for (auto& cell : ridgeStates) {
            cell.bedrockElevationMeters = 0.0f;
        }
        for (std::uint32_t northColumn = centerColumn; northColumn < centerColumn + platformWidthInColumns; ++northColumn) {
            for (std::uint32_t eastColumn = centerColumn - platformWidthInColumns; eastColumn < centerColumn; ++eastColumn) {
                ridgeStates[northColumn * domainWidth + eastColumn].bedrockElevationMeters = platformHeightMeters;
            }
        }
        if (!engine.uploadSurfaceStatesBlocking(ridgeStates)) {
            std::fprintf(stderr, "[test-gpu] FAILED (#312 upload granite fixture): %s\n", SDL_GetError());
            return false;
        }

        const glm::vec3 eye{2.25f, 2.65f, 2.25f};
        const glm::mat4 viewProjection = glm::orthoRH_ZO(-1.85f, 1.85f, -1.04f, 1.04f, 40.0f, 0.08f) *
            glm::lookAtRH(eye, glm::vec3{-0.32f, 1.17f, -0.32f}, glm::vec3{0.0f, 1.0f, 0.0f});
        const float sideSunUp = 0.60f;
        const double savedPressure = world.currentPlanetState.surfaceAtmosphericPressurePascals;
        world.currentPlanetState.surfaceAtmosphericPressurePascals = 0.0;
        std::vector<std::uint8_t> zenithPixels;
        std::vector<std::uint8_t> eastPixels;
        std::vector<std::uint8_t> southPixels;
        const bool rendered = renderFrame(
            viewProjection, eye, {0.0f, 1.0f, 0.0f}, "wall_zenith.ppm", zenithPixels
        ) && renderFrame(
            viewProjection, eye, glm::normalize(glm::vec3{1.0f, sideSunUp, 0.0f}), "wall_east.ppm", eastPixels
        ) && renderFrame(
            viewProjection, eye, glm::normalize(glm::vec3{0.0f, sideSunUp, 1.0f}), "wall_south.ppm", southPixels
        );
        world.currentPlanetState.surfaceAtmosphericPressurePascals = savedPressure;
        if (!rendered) {
            std::fprintf(stderr, "[test-gpu] FAILED (#312 granite fixture readback): %s\n", SDL_GetError());
            return false;
        }

        const auto luminanceAt = [&](const std::vector<std::uint8_t>& pixels, const glm::vec3& surfacePoint) {
            const glm::vec4 clip = viewProjection * glm::vec4(surfacePoint, 1.0f);
            const auto column = static_cast<std::uint32_t>((0.5f + 0.5f * clip.x / clip.w) * kW);
            const auto row = static_cast<std::uint32_t>((0.5f - 0.5f * clip.y / clip.w) * kH);
            // Average an interior patch to tolerate texture grain and subpixel rasterization.
            return measureRectRgb(pixels.data(), kW, kH, isBgra, column - 3U, row - 3U, column + 4U, row + 4U).meanLuma;
        };
        const glm::vec3 eastFace{0.0f, 1.0f, -0.8f};
        const glm::vec3 southFace{-0.8f, 1.0f, 0.0f};
        const glm::vec3 eastNearCorner{0.0f, 1.0f, -0.09f};
        const glm::vec3 southNearCorner{-0.09f, 1.0f, 0.0f};
        const double zenithEast = luminanceAt(zenithPixels, eastFace);
        const double zenithSouth = luminanceAt(zenithPixels, southFace);
        const double zenithNearTop = luminanceAt(zenithPixels, {0.0f, 1.88f, -0.65f});
        const double zenithTop = luminanceAt(zenithPixels, {-0.45f, platformHeightMeters, -0.45f});
        const double eastFacing = luminanceAt(eastPixels, eastFace);
        const double eastTangent = luminanceAt(eastPixels, southFace);
        const double southFacing = luminanceAt(southPixels, southFace);
        const double southTangent = luminanceAt(southPixels, eastFace);
        const double eastCornerContrast = luminanceAt(eastPixels, eastNearCorner) -
            luminanceAt(eastPixels, southNearCorner);
        const double southCornerContrast = luminanceAt(southPixels, southNearCorner) -
            luminanceAt(southPixels, eastNearCorner);

        // A vertical face receives ground bounce in vacuum. Preserve a clear brightness separation
        // between that indirect fill, the directly illuminated top, and the face turned toward the Sun.
        const bool passed = std::max({zenithEast, zenithSouth, zenithNearTop}) < 40.0 &&
            zenithTop > 90.0 && eastFacing > eastTangent + 50.0 && southFacing > southTangent + 50.0 &&
            std::max(eastTangent, southTangent) < 40.0 &&
            eastCornerContrast > 50.0 && southCornerContrast > 50.0;
        std::printf(
            "[test-gpu] #312 vacuum granite luma: zenith E/S/upper/top %.1f/%.1f/%.1f/%.1f"
            " | East facing/tangent %.1f/%.1f | South facing/tangent %.1f/%.1f"
            " | corner contrast E/S %.1f/%.1f (%s)\n",
            zenithEast, zenithSouth, zenithNearTop, zenithTop, eastFacing, eastTangent,
            southFacing, southTangent, eastCornerContrast, southCornerContrast, passed ? "PASS" : "FAIL"
        );
        return passed;
    }();

    // Part B: Optional visual preview of sculpted rocky mountains & hills across D0..D3 under raking sunlight.
    if (std::getenv("DERIVEAN_PREVIEW_DIR") != nullptr) {
        std::vector<engine::gpu::GpuSurfaceCellState> scenicStates = states;
        const float peridotiteIdx = static_cast<float>(
            derivean::simulation::material::computeGpuMaterialTableIndex(
                derivean::simulation::material::MaterialIdentifier::Peridotite
            )
        );
        for (std::uint32_t d = 0U; d < 4U; ++d) {
            const float dx = engine::gpu::gpuSurfaceDomainSpacingMeters[d];
            const float refDepth = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[d];
            const float halfSpan = 256.0f * dx;
            for (std::uint32_t n = 0U; n < 512U; ++n) {
                const float northM = (float(n) + 0.5f) * dx - halfSpan;
                for (std::uint32_t e = 0U; e < 512U; ++e) {
                    const float eastM = (float(e) + 0.5f) * dx - halfSpan;
                    const float m1 = 160.0f * std::sin(eastM * 0.0028f + 0.5f) * std::cos(northM * 0.0024f);
                    const float m2 = 42.0f * std::sin(eastM * 0.011f - northM * 0.009f);
                    const float m3 = 7.5f * std::sin(eastM * 0.055f + northM * 0.045f);
                    const float ridge = std::max(0.0f, 180.0f * (1.0f - std::abs(eastM - 420.0f) / 260.0f));
                    const float elev = m1 + m2 + m3 + ridge;
                    auto& cell = scenicStates[d * 512U * 512U + n * 512U + e];
                    cell.fluidDepthMeters = refDepth;
                    cell.bedrockElevationMeters = elev;
                    cell.thermalColumnDepthMeters = planetRefDepth;
                    cell.temperatureKelvin = 320.0f;
                    cell.solidFraction = 1.0f;
                    cell.gpuMaterialIndex = (elev > 130.0f) ? graniteIdx : ((elev > 45.0f) ? peridotiteIdx : basaltIdx);
                }
            }
        }
        engine.uploadSurfaceStatesBlocking(scenicStates);
        const glm::mat4 perspProj =
            engine::camera::computeReversedZProjectionMatrix(0.95f, float(kW) / float(kH), 0.12f, 20000000.0f);
        const glm::vec3 eye{-40.0f, 120.0f, 220.0f};
        const glm::vec3 target{240.0f, 35.0f, -650.0f};
        const glm::mat4 view = glm::lookAtRH(eye, target, glm::vec3{0.0f, 1.0f, 0.0f});
        std::vector<std::uint8_t> scenicPixels;
        renderFrame(
            perspProj * view, eye, glm::normalize(glm::vec3{0.88f, 0.28f, 0.25f}),
            "lighting_mountains.ppm", scenicPixels
        );
    }

    // A diagonal D0 ridge casts a measurable edge as the Sun crosses the audited direction.
    const float finestSpacingMeters = engine::gpu::gpuSurfaceDomainSpacingMeters[0];
    for (std::uint32_t northCell = 0U; northCell < 512U; ++northCell) {
        const float northMeters = (static_cast<float>(northCell) + 0.5f - 256.0f) * finestSpacingMeters;
        for (std::uint32_t eastCell = 0U; eastCell < 512U; ++eastCell) {
            const float eastMeters = (static_cast<float>(eastCell) + 0.5f - 256.0f) * finestSpacingMeters;
            const bool insideRidge = std::abs(northMeters - eastMeters) < 0.75f &&
                std::abs(northMeters + eastMeters) < 5.0f;
            cliffStates[northCell * 512U + eastCell].bedrockElevationMeters = insideRidge ? 1.5f : 0.0f;
        }
    }

    const double lightingAtmospherePascals = world.currentPlanetState.surfaceAtmosphericPressurePascals;
    world.currentPlanetState.surfaceAtmosphericPressurePascals = 0.0;
    const glm::vec3 shadowEdgeEye{0.0f, 4.0f, 0.0f};
    const glm::mat4 shadowEdgeProjection =
        glm::orthoRH_ZO(-6.0f, 6.0f, -3.375f, 3.375f, 80.0f, 0.5f) *
        glm::lookAtRH(shadowEdgeEye, glm::vec3{0.0f}, glm::vec3{0.0f, 0.0f, -1.0f});
    std::vector<std::uint8_t> firstShadowEdgePixels;
    std::vector<std::uint8_t> secondShadowEdgePixels;
    const bool shadowEdgeRendered = engine.uploadSurfaceStatesBlocking(cliffStates) &&
        renderFrame(shadowEdgeProjection, shadowEdgeEye, shadowBasisBoundaryDirections.front(),
            "lighting_shadow_basis_before.ppm", firstShadowEdgePixels) &&
        renderFrame(shadowEdgeProjection, shadowEdgeEye, shadowBasisBoundaryDirections.back(),
            "lighting_shadow_basis_after.ppm", secondShadowEdgePixels);
    world.currentPlanetState.surfaceAtmosphericPressurePascals = lightingAtmospherePascals;
    const auto findShadowEdgeRow = [&](const std::vector<std::uint8_t>& shadowPixels) {
        const auto sunlit = measureRectRgb(shadowPixels.data(), kW, kH, isBgra, 316U, 65U, 324U, 80U);
        for (std::uint32_t row = 90U; row < 136U; ++row) {
            const auto receiver = measureRectRgb(shadowPixels.data(), kW, kH, isBgra, 316U, row, 324U, row + 1U);
            if (sunlit.meanLuma > 40.0 && receiver.meanLuma < sunlit.meanLuma * 0.65) {
                return static_cast<int>(row);
            }
        }
        return -1;
    };
    const int firstShadowEdgeRow = shadowEdgeRendered ? findShadowEdgeRow(firstShadowEdgePixels) : -1;
    const int secondShadowEdgeRow = shadowEdgeRendered ? findShadowEdgeRow(secondShadowEdgePixels) : -1;
    // The projected width of a C0 texel at this camera is 2.3 pixels.
    const bool shadowEdgeContinuous = firstShadowEdgeRow >= 0 && secondShadowEdgeRow >= 0 &&
        std::abs(firstShadowEdgeRow - secondShadowEdgeRow) <= 3;
    std::printf(
        "[test-gpu] #306 diagonal D0 shadow edge: rows %d and %d (%s)\n",
        firstShadowEdgeRow, secondShadowEdgeRow, shadowEdgeContinuous ? "PASS" : "FAIL"
    );

    // Part C: Match the short foreground paths for the surface and globe lighting comparison on identical
    // Peridotite crust. The orbital atmospheric column at gameplay zoom is verified separately in #295.
    const float peridotiteIdx = static_cast<float>(
        derivean::simulation::material::computeGpuMaterialTableIndex(
            derivean::simulation::material::MaterialIdentifier::Peridotite
        )
    );
    std::vector<engine::gpu::GpuSurfaceCellState> flatStates = states;
    for (std::uint32_t d = 0U; d < 4U; ++d) {
        const float refDepth = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[d];
        for (std::uint32_t i = 0U; i < 512U * 512U; ++i) {
            auto& cell = flatStates[d * 512U * 512U + i];
            cell.fluidDepthMeters = refDepth;
            cell.bedrockElevationMeters = 0.0f;
            cell.thermalColumnDepthMeters = planetRefDepth;
            cell.temperatureKelvin = 320.0f;
            cell.solidFraction = 1.0f;
            cell.gpuMaterialIndex = peridotiteIdx;
        }
    }
    engine.uploadSurfaceStatesBlocking(flatStates);

    const auto up = world.surfaceAnchor.upAxis;
    const auto east = world.surfaceAnchor.eastAxis;
    const auto north = world.surfaceAnchor.northAxis;
    const glm::vec3 anchorUpF{float(up.coordinateX), float(up.coordinateY), float(up.coordinateZ)};
    const glm::vec3 anchorEastF{float(east.coordinateX), float(east.coordinateY), float(east.coordinateZ)};
    const glm::vec3 anchorNorthF{float(north.coordinateX), float(north.coordinateY), float(north.coordinateZ)};

    const glm::mat4 flatProj =
        engine::camera::computeReversedZProjectionMatrix(0.95f, float(kW) / float(kH), 0.12f, 20000000.0f);
    constexpr float parityCameraHeightMeters = 40.0f;
    const glm::vec3 paritySurfaceEye{0.0f, parityCameraHeightMeters, 0.0f};
    const glm::mat4 flatView = glm::lookAtRH(
        paritySurfaceEye, glm::vec3{0.0f, 0.0f, -2.0f}, glm::vec3{0.0f, 0.0f, -1.0f}
    );
    const float orbitalUnitsPerMeter = static_cast<float>(
        engine::globe::orbitalGlobeRenderRadius / world.planetConfiguration.planetRadiusMeters
    );
    const glm::vec3 parityOrbitEye = anchorUpF *
        (engine::globe::orbitalGlobeRenderRadius + parityCameraHeightMeters * orbitalUnitsPerMeter);
    const glm::mat4 parityOrbitViewProjection = engine::camera::computeReversedZProjectionMatrix(
        0.95f, static_cast<float>(kW) / kH, 0.12f * orbitalUnitsPerMeter, 20000000.0f * orbitalUnitsPerMeter
    ) * glm::lookAtRH(parityOrbitEye, glm::vec3{0.0f}, anchorNorthF);
    const glm::vec3 orbitEye = anchorUpF * 18.0f;
    const glm::mat4 orbitView = glm::lookAtRH(orbitEye, glm::vec3{0.0f}, anchorNorthF);

    // Ensure the planet globe buffer also has flat cool 320 K Peridotite for clean orbit-to-surface comparison.
    const std::size_t planetCellCount = world.planetGrid.totalCellCount;
    const std::size_t planetBufferBytes = planetCellCount * sizeof(engine::gpu::GpuPlanetCellState);
    SDL_GPUTransferBufferCreateInfo planetUploadInfo{
        SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
        static_cast<Uint32>(planetBufferBytes),
        0U,
    };
    SDL_GPUTransferBuffer* planetUploadTransfer =
        SDL_CreateGPUTransferBuffer(graphicsDevice.deviceHandle(), &planetUploadInfo);
    auto uploadUniformPlanetCells = [&](float temperatureKelvin, float materialTableIndex) -> bool {
        if (planetUploadTransfer == nullptr || engine.activePlanetCellStateBuffer() == nullptr) {
            return false;
        }
        auto* mapped = static_cast<engine::gpu::GpuPlanetCellState*>(
            SDL_MapGPUTransferBuffer(graphicsDevice.deviceHandle(), planetUploadTransfer, true)
        );
        if (mapped == nullptr) {
            return false;
        }
        engine::gpu::GpuPlanetCellState uniformCell{};
        uniformCell.fluidDepthMeters = planetRefDepth;
        uniformCell.depthTemperatureProduct = planetRefDepth * temperatureKelvin;
        uniformCell.temperatureKelvin = temperatureKelvin;
        uniformCell.bedrockElevationMeters = 0.0f;
        uniformCell.solidFraction = (temperatureKelvin < 1400.0f) ? 1.0f : 0.0f;
        uniformCell.gpuMaterialIndex = materialTableIndex;
        for (std::size_t cellIndex = 0U; cellIndex < planetCellCount; ++cellIndex) {
            mapped[cellIndex] = uniformCell;
        }
        SDL_UnmapGPUTransferBuffer(graphicsDevice.deviceHandle(), planetUploadTransfer);
        SDL_GPUCommandBuffer* uploadCommand = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(uploadCommand);
        SDL_GPUTransferBufferLocation sourceLocation{planetUploadTransfer, 0U};
        SDL_GPUBufferRegion destinationRegion{
            engine.activePlanetCellStateBuffer(),
            0U,
            static_cast<Uint32>(planetBufferBytes),
        };
        SDL_UploadToGPUBuffer(copyPass, &sourceLocation, &destinationRegion, false);
        SDL_EndGPUCopyPass(copyPass);
        SDL_SubmitGPUCommandBuffer(uploadCommand);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        return true;
    };

    const bool flatPlanetUploaded = uploadUniformPlanetCells(320.0f, peridotiteIdx);

    auto compareOrbitAndSurfaceAtSun = [&](const glm::vec3& sunEnu,
                                           const char* surfacePreview,
                                           const char* orbitPreview,
                                           PixelStats& outSurfaceStats,
                                           PixelStats& outOrbitStats) -> bool {
        const glm::vec3 unitSunEnu = glm::normalize(sunEnu);
        const glm::vec3 unitSunEcef = glm::normalize(
            anchorEastF * unitSunEnu.x + anchorUpF * unitSunEnu.y - anchorNorthF * unitSunEnu.z
        );
        engine::world::switchActiveViewMode(world, engine::camera::ViewMode::SurfaceVoxels);
        std::vector<std::uint8_t> surfacePixels;
        const bool surfaceOk = renderFrame(
            flatProj * flatView, paritySurfaceEye, unitSunEnu, surfacePreview, surfacePixels
        );
        outSurfaceStats = measureRectRgb(surfacePixels.data(), kW, kH, isBgra, 260U, 140U, 380U, 220U);

        engine::world::switchActiveViewMode(world, engine::camera::ViewMode::OrbitalGlobe);
        world.cameraState.orbitalUnlitEnabled = false;
        world.cameraState.orbitalFlatMapEnabled = false;
        std::vector<std::uint8_t> orbitPixels;
        const bool orbitOk = renderFrame(parityOrbitViewProjection, parityOrbitEye, unitSunEcef, orbitPreview, orbitPixels);
        // Sample south of the marker. Mirroring across the landing site keeps the same
        // solar zenith for this east-only sun azimuth without sampling the north-facing compass tip.
        outOrbitStats = measureRectRgb(orbitPixels.data(), kW, kH, isBgra, 315U, kH - 166U, 325U, kH - 148U);
        return surfaceOk && orbitOk;
    };

    PixelStats surfaceDayStats{};
    PixelStats orbitDayStats{};
    const bool dayPairOk = compareOrbitAndSurfaceAtSun(
        glm::vec3{0.694f, 0.72f, 0.0f}, "parity_day_surface.ppm", "parity_day_orbit.ppm",
        surfaceDayStats, orbitDayStats
    );
    PixelStats surfaceGoldenStats{};
    PixelStats orbitGoldenStats{};
    const bool goldenPairOk = compareOrbitAndSurfaceAtSun(
        glm::vec3{0.984f, 0.18f, 0.0f}, "parity_golden_surface.ppm", "parity_golden_orbit.ppm",
        surfaceGoldenStats, orbitGoldenStats
    );
    PixelStats surfaceTwilightStats{};
    PixelStats orbitTwilightStats{};
    const bool twilightPairOk = compareOrbitAndSurfaceAtSun(
        glm::vec3{0.9998f, -0.02f, 0.0f}, "parity_twilight_surface.ppm", "parity_twilight_orbit.ppm",
        surfaceTwilightStats, orbitTwilightStats
    );

    // Part D: Verify watertight 3D Orbital Globe (Lit vs Unlit 'U') and 2:1 Flat Map ('F')
    // (zero detached-hexagon cracks, bright night side under Unlit, full coverage & raycast roundtrip on Flat Map).
    const glm::vec3 sideSunEcef = glm::normalize(anchorEastF); // Half day (right), half night (left) on globe!
    world.cameraState.orbitalUnlitEnabled = false;
    world.cameraState.orbitalFlatMapEnabled = false;
    std::vector<std::uint8_t> globeLitPixels;
    const bool globeLitOk = renderFrame(flatProj * orbitView, orbitEye, sideSunEcef, "preview_globe_lit.ppm", globeLitPixels);

    world.cameraState.orbitalUnlitEnabled = true;
    std::vector<std::uint8_t> globeUnlitPixels;
    const bool globeUnlitOk = renderFrame(flatProj * orbitView, orbitEye, sideSunEcef, "preview_globe_unlit.ppm", globeUnlitPixels);

    world.cameraState.orbitalFlatMapEnabled = true;
    world.cameraState.orbitalFlatCenterLonRadians = 0.0f;
    world.cameraState.orbitalFlatCenterLatRadians = 0.0f;
    world.cameraState.orbitalFlatZoom = 1.0f;
    std::vector<std::uint8_t> flatUnlitPixels;
    const bool flatUnlitOk = renderFrame(flatProj * orbitView, orbitEye, sideSunEcef, "preview_flat_unlit.ppm", flatUnlitPixels);

    // Measure night hemisphere (left of globe center) in Lit vs Unlit, plus zero-hole coverage on Flat Map center.
    const PixelStats globeNightLit = measureRectRgb(globeLitPixels.data(), kW, kH, isBgra, 210U, 150U, 275U, 210U);
    const PixelStats globeNightUnlit = measureRectRgb(globeUnlitPixels.data(), kW, kH, isBgra, 210U, 150U, 275U, 210U);
    std::uint32_t flatInteriorHoles = 0U;
    for (std::uint32_t y = 80U; y < kH - 80U; ++y) {
        for (std::uint32_t x = 140U; x < kW - 140U; ++x) {
            const std::size_t idx = (static_cast<std::size_t>(y) * kW + x) * 4U;
            if (flatUnlitPixels[idx + 0U] <= 12U && flatUnlitPixels[idx + 1U] <= 12U && flatUnlitPixels[idx + 2U] <= 12U) {
                ++flatInteriorHoles;
            }
        }
    }
    const auto flatHit = engine::globe::raycastOrbitalFlatMap(0.5f, 0.5f, float(kW) / float(kH), 0.0f, 0.0f, 1.0f);
    const bool flatRaycastValid =
        flatHit.hasValidHit && std::abs(flatHit.unitDirection.coordinateX - 1.0) < 1.0e-4 &&
        std::abs(flatHit.unitDirection.coordinateY) < 1.0e-4;
    const bool unlitBrightensNight = (globeNightUnlit.meanLuma > globeNightLit.meanLuma * 2.0) && (globeNightUnlit.meanLuma > 60.0);

    // Part E: Quantitative GPU-vs-CPU verification of Planck (1901) + Wyman-Sloan-Shirley (2013) CIE 1931
    // blackbody emission in the identical linear sRGB -> AgX 16.5 EV -> sRGB display transform, plus
    // exact smoothness across 695 K / 700 K / 705 K and hot-globe frame timing for Pass 1 vs Pass 2 profiling.
    world.cameraState.orbitalUnlitEnabled = false;
    world.cameraState.orbitalFlatMapEnabled = false;
    const auto peridotiteProperties = derivean::simulation::material::getMaterialProperties(
        derivean::simulation::material::MaterialIdentifier::Peridotite
    );
    const std::uint32_t peridotiteHex = peridotiteProperties.drySurfaceColorHex;
    const glm::dvec3 peridotiteAlbedo{
        std::pow(static_cast<double>((peridotiteHex >> 16U) & 0xFFU) / 255.0, 2.2),
        std::pow(static_cast<double>((peridotiteHex >> 8U) & 0xFFU) / 255.0, 2.2),
        std::pow(static_cast<double>(peridotiteHex & 0xFFU) / 255.0, 2.2),
    };
    const double peridotiteEmissivity = peridotiteProperties.thermalEmissivity;
    constexpr double kPiDouble = 3.14159265358979323846;
    // Exact midnight orbital sky ambient from EvaluateSkyLight.cpp / ContinuumSurface.frag.slang:
    // raw = kNightAirglow * pi * 0.52; floorFade = exp(-luma(raw) / 0.08); skyAmb = raw + kNightFloor * floorFade.
    const glm::dvec3 midnightRawIrradiance = glm::dvec3{0.0028, 0.0044, 0.0082} * (kPiDouble * 0.52);
    const double midnightRawLuminance =
        0.2126 * midnightRawIrradiance.x + 0.7152 * midnightRawIrradiance.y + 0.0722 * midnightRawIrradiance.z;
    const glm::dvec3 midnightSkyAmbient =
        midnightRawIrradiance + glm::dvec3{0.036, 0.048, 0.072} * std::exp(-midnightRawLuminance / 0.08);
    const glm::dvec3 midnightReflectedRadiance = peridotiteAlbedo * midnightSkyAmbient / kPiDouble;
    const auto reference1800 = derivean::simulation::material::computeBlackbodyLinearRgb(1800.0);
    const double reference1800Luminance =
        0.2126 * reference1800.redChannel +
        0.7152 * reference1800.greenChannel +
        0.0722 * reference1800.blueChannel;
    constexpr double kBlackbodyExposureAt1800K = 0.54;
    constexpr double nightCameraExposure = 1.48;

    // These near-nadir midnight rays have no solar in-scattering. Use the independent analytic
    // vertical Beer–Lambert limit to compare the transmitted Planck spectrum before AgX.
    const double opticalDepthScale = render::world::computeSurfaceAtmosphericOpticalDepthScale(
        world.currentPlanetState.surfaceAtmosphericPressurePascals
    );
    glm::dvec3 nearNadirTransmittance{1.0};
    for (glm::length_t channel = 0; channel < nearNadirTransmittance.length(); ++channel) {
        const double verticalOpticalDepth =
            render::world::seaLevelRayleighScatteringPerMeter[channel] * render::world::referenceAtmosphericScaleHeightMeters +
            render::world::baselineAerosolOpticalDepthAtOneBar * render::world::aerosolSpectralScaling[channel] +
            render::world::ozoneChappuisOpticalDepthAtOneBar[channel];
        nearNadirTransmittance[channel] = std::exp(-opticalDepthScale * verticalOpticalDepth);
    }

    const glm::vec3 midnightSunEcef = -anchorUpF;
    constexpr std::array<double, 10> kBlackbodyTestTemperaturesKelvin = {
        550.0, 695.0, 700.0, 705.0, 1200.0, 1500.0, 1800.0, 2200.0, 2600.0, 3000.0
    };
    std::array<PixelStats, 10> gpuBlackbodyStats{};
    double maxBlackbodySrgbChannelError = 0.0;
    double worstErrorTemperatureKelvin = 0.0;
    bool blackbodyRenderedAll = true;
    for (std::size_t sampleIndex = 0U; sampleIndex < kBlackbodyTestTemperaturesKelvin.size(); ++sampleIndex) {
        const double temperatureKelvin = kBlackbodyTestTemperaturesKelvin[sampleIndex];
        if (!uploadUniformPlanetCells(static_cast<float>(temperatureKelvin), peridotiteIdx)) {
            blackbodyRenderedAll = false;
            break;
        }
        std::vector<std::uint8_t> blackbodyPixels;
        if (!renderFrame(flatProj * orbitView, orbitEye, midnightSunEcef, nullptr, blackbodyPixels)) {
            blackbodyRenderedAll = false;
            break;
        }
        const PixelStats measured = measureRectRgb(blackbodyPixels.data(), kW, kH, isBgra, 355U, 155U, 405U, 205U);
        gpuBlackbodyStats[sampleIndex] = measured;

        const auto referenceLinear = derivean::simulation::material::computeBlackbodyLinearRgb(temperatureKelvin);
        const double scaleFactor = (kBlackbodyExposureAt1800K / reference1800Luminance) * peridotiteEmissivity;
        const glm::dvec3 expectedEmission{
            referenceLinear.redChannel * scaleFactor,
            referenceLinear.greenChannel * scaleFactor,
            referenceLinear.blueChannel * scaleFactor,
        };
        const glm::dvec3 expectedSrgb =
            applyReferenceAgxToneMapAndSrgb(
                (midnightReflectedRadiance + expectedEmission) * nearNadirTransmittance, nightCameraExposure
            );
        const double channelError = std::max({
            std::abs(measured.meanR - expectedSrgb.x),
            std::abs(measured.meanG - expectedSrgb.y),
            std::abs(measured.meanB - expectedSrgb.z),
        });
        if (channelError > maxBlackbodySrgbChannelError) {
            maxBlackbodySrgbChannelError = channelError;
            worstErrorTemperatureKelvin = temperatureKelvin;
        }
    }
    // Check exact smoothness around 700 K (indices 1=695 K, 2=700 K, 3=705 K) on rendered GPU pixels.
    const double deltaAround700K = std::max({
        std::abs(gpuBlackbodyStats[2].meanR - gpuBlackbodyStats[1].meanR),
        std::abs(gpuBlackbodyStats[3].meanR - gpuBlackbodyStats[2].meanR),
        std::abs(gpuBlackbodyStats[2].meanG - gpuBlackbodyStats[1].meanG),
        std::abs(gpuBlackbodyStats[3].meanG - gpuBlackbodyStats[2].meanG),
    });

    // Benchmark 80 hot-magma (2200 K) full-viewport GPU draws (camera just outside R=10 globe at R=14.5)
    // to profile Pass 1 vs Pass 2 blackbody shader cost.
    double hotGlobeAvgFrameMilliseconds = 0.0;
    if (uploadUniformPlanetCells(2200.0f, peridotiteIdx)) {
        const glm::vec3 closeHotOrbitEye = anchorUpF * 14.5f;
        const glm::mat4 closeHotOrbitView = glm::lookAtRH(closeHotOrbitEye, glm::vec3{0.0f}, anchorNorthF);
        constexpr int kProfileIterations = 80;
        const auto profileStart = std::chrono::steady_clock::now();
        for (int iteration = 0; iteration < kProfileIterations; ++iteration) {
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            renderer.drawWorld(
                commandBuffer, colorTex, depthTex, {kW, kH}, engine, world,
                flatProj * closeHotOrbitView, closeHotOrbitEye, midnightSunEcef
            );
            renderer.resolveHorizonSubmission(commandBuffer, SDL_SubmitGPUCommandBuffer(commandBuffer));
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        const auto profileEnd = std::chrono::steady_clock::now();
        hotGlobeAvgFrameMilliseconds =
            std::chrono::duration<double, std::milli>(profileEnd - profileStart).count() /
            static_cast<double>(kProfileIterations);
    }

    // With no incoming radiation, changing the Sun direction leaves a fixed emitter unchanged.
    world.currentPlanetState.surfaceAtmosphericPressurePascals = 0.0;
    world.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
    const auto maximumColorDifference = [](const PixelStats& measured, const glm::dvec3& expected) {
        return std::max({
            std::abs(measured.meanR - expected.x),
            std::abs(measured.meanG - expected.y),
            std::abs(measured.meanB - expected.z),
        });
    };
    const auto verifyEmitter = [&](const char* emitterName,
                                   const glm::mat4& viewProjection,
                                   const glm::vec3& cameraPosition,
                                   const glm::vec3& firstSunDirection,
                                   const glm::vec3& secondSunDirection,
                                   std::uint32_t sampleLeft,
                                   std::uint32_t sampleRight,
                                   PixelStats& firstSample) {
        std::vector<std::uint8_t> firstPixels;
        std::vector<std::uint8_t> secondPixels;
        if (!renderFrame(viewProjection, cameraPosition, firstSunDirection, nullptr, firstPixels) ||
            !renderFrame(viewProjection, cameraPosition, secondSunDirection, nullptr, secondPixels)) {
            return false;
        }
        firstSample = measureRectRgb(
            firstPixels.data(), kW, kH, isBgra, sampleLeft, 155U, sampleRight, 205U
        );
        const PixelStats secondSample = measureRectRgb(
            secondPixels.data(), kW, kH, isBgra, sampleLeft, 155U, sampleRight, 205U
        );
        const double maximumChannelDifference =
            maximumColorDifference(firstSample, {secondSample.meanR, secondSample.meanG, secondSample.meanB});
        std::printf(
            "[test-gpu] Airless %s with zero solar irradiance: first=(%.1f,%.1f,%.1f), "
            "second=(%.1f,%.1f,%.1f), maxDelta=%.2f/255\n",
            emitterName, firstSample.meanR, firstSample.meanG, firstSample.meanB,
            secondSample.meanR, secondSample.meanG, secondSample.meanB,
            maximumChannelDifference
        );
        return firstSample.meanR > 75.0 && maximumChannelDifference <= 1.0;
    };
    // At the same temperature, peridotite is rheologically locked and granite is fully molten.
    constexpr float emitterTemperatureKelvin = 1500.0f;
    PixelStats orbitalEmission{};
    const bool orbitEmissionIndependentOfSun = uploadUniformPlanetCells(emitterTemperatureKelvin, peridotiteIdx) &&
        verifyEmitter(
            "1500 K orbit", flatProj * orbitView, orbitEye, anchorUpF, -anchorUpF, 355U, 405U, orbitalEmission
        );

    const float peridotiteSolidFraction = static_cast<float>(
        (peridotiteProperties.liquidusTemperatureKelvin - emitterTemperatureKelvin) /
        (peridotiteProperties.liquidusTemperatureKelvin - peridotiteProperties.solidusTemperatureKelvin)
    );
    for (auto& cell : flatStates) {
        cell.temperatureKelvin = emitterTemperatureKelvin;
        cell.solidFraction = peridotiteSolidFraction;
    }
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::SurfaceVoxels);
    const glm::vec3 emitterSurfaceEye{0.0f, world.cameraState.eyeHeightAboveSurfaceMeters, 0.0f};
    const glm::mat4 emitterSurfaceView = glm::lookAtRH(
        emitterSurfaceEye, glm::vec3{0.0f}, glm::vec3{0.0f, 0.0f, -1.0f}
    );
    const glm::mat4 emitterSurfaceViewProjection = flatProj * emitterSurfaceView;
    const glm::vec3 eastSunDirection{0.8f, 0.6f, 0.0f};
    const glm::vec3 westSunDirection{-0.8f, 0.6f, 0.0f};
    PixelStats solidSurfaceEmission{};
    const bool solidEmissionIndependentOfSun = engine.uploadSurfaceStatesBlocking(flatStates) &&
        verifyEmitter(
            "1500 K solid surface", emitterSurfaceViewProjection, emitterSurfaceEye,
            eastSunDirection, westSunDirection, 295U, 345U, solidSurfaceEmission
        );
    // In vacuum, orbital rendering supplies an unmodulated Planck reference with the same exposure and emissivity.
    // Allow three display codes for the local voxel-edge attenuation and 8-bit quantization.
    const double solidEmissionError = maximumColorDifference(
        solidSurfaceEmission, {orbitalEmission.meanR, orbitalEmission.meanG, orbitalEmission.meanB}
    );

    world.planetConfiguration.astronomyConfiguration.enableSolarInsolation = true;
    std::vector<std::uint8_t> illuminatedSolidPixels;
    const bool illuminatedSolidRendered = renderFrame(
        emitterSurfaceViewProjection, emitterSurfaceEye, eastSunDirection, nullptr, illuminatedSolidPixels
    );
    const PixelStats illuminatedSolid = illuminatedSolidRendered
        ? measureRectRgb(illuminatedSolidPixels.data(), kW, kH, isBgra, 295U, 155U, 345U, 205U)
        : PixelStats{};
    const double reflectedLightLuma = illuminatedSolid.meanLuma - solidSurfaceEmission.meanLuma;
    world.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;

    const auto moltenGranite = derivean::simulation::material::makeMoltenMaterial(
        derivean::simulation::material::MaterialIdentifier::Granite
    );
    const float moltenMaterialIndex = static_cast<float>(
        derivean::simulation::material::computeGpuMaterialTableIndex(moltenGranite)
    );
    for (auto& cell : flatStates) {
        cell.solidFraction = 0.0f;
        cell.gpuMaterialIndex = moltenMaterialIndex;
    }
    PixelStats moltenSurfaceEmission{};
    // Cross the terminator so any modulation by the solar incidence angle is visible.
    const bool moltenEmissionIndependentOfSun = engine.uploadSurfaceStatesBlocking(flatStates) &&
        verifyEmitter(
            "1500 K molten granite", emitterSurfaceViewProjection, emitterSurfaceEye,
            eastSunDirection, -eastSunDirection, 295U, 345U, moltenSurfaceEmission
        );
    PixelStats moltenOrbitalEmission{};
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::OrbitalGlobe);
    const bool moltenOrbitRendered = uploadUniformPlanetCells(emitterTemperatureKelvin, moltenMaterialIndex) &&
        verifyEmitter(
            "1500 K molten granite in orbit", flatProj * orbitView, orbitEye, anchorUpF, -anchorUpF, 355U, 405U,
            moltenOrbitalEmission
        );
    const double moltenContrast = maximumColorDifference(
        moltenSurfaceEmission, {moltenOrbitalEmission.meanR, moltenOrbitalEmission.meanG, moltenOrbitalEmission.meanB}
    );
    const bool surfaceEmissionIndependentOfSun = solidEmissionIndependentOfSun && solidEmissionError <= 3.0 &&
        illuminatedSolidRendered && reflectedLightLuma > 3.0 &&
        moltenEmissionIndependentOfSun && moltenOrbitRendered && moltenContrast > 5.0;
    std::printf(
        "[test-gpu] #276 solid Planck error %.2f/255, reflected luma %.2f/255, molten contrast %.2f/255: %s\n",
        solidEmissionError, reflectedLightLuma, moltenContrast, surfaceEmissionIndependentOfSun ? "PASS" : "FAIL"
    );

    if (planetUploadTransfer != nullptr) {
        SDL_ReleaseGPUTransferBuffer(graphicsDevice.deviceHandle(), planetUploadTransfer);
    }
    SDL_ReleaseGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuf);
    SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), depthTex);
    SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), colorTex);
    renderer.shutdown();
    engine.shutdown();

    const bool castShadowStrong = (shadowToSunRatio < 0.62) && (sunlitPlain.meanLuma > shadowPlain.meanLuma + 35.0);
    const bool coolShadowTint = (shadowBlueToRed > sunlitBlueToRed * 1.15);
    const bool noSunlitAcne =
        (sunlitPlain.meanLuma > 80.0) && (cascade1SunlitAcnePixels == 0U) && (cascade0SunlitAcnePixels == 0U);
    const bool noCliffPeterPanning = cascade0Rendered && (cascade0ShadowDetachmentMeters < 1.0);
    const double orbitSurfaceDayDiff =
        std::abs(surfaceDayStats.meanLuma - orbitDayStats.meanLuma) / std::max(orbitDayStats.meanLuma, 1.0);
    const double orbitSurfaceGoldenDiff =
        std::abs(surfaceGoldenStats.meanLuma - orbitGoldenStats.meanLuma) / std::max(orbitGoldenStats.meanLuma, 1.0);
    const double orbitSurfaceTwilightAbsDiff =
        std::abs(surfaceTwilightStats.meanLuma - orbitTwilightStats.meanLuma);
    const bool landingBrightnessContinuous =
        (orbitDayStats.meanLuma > 35.0) && (surfaceDayStats.meanLuma > 35.0) &&
        (orbitSurfaceDayDiff < 0.12) &&
        (orbitSurfaceGoldenDiff < 0.12) &&
        (orbitSurfaceTwilightAbsDiff < 3.0);
    const bool blackbodyMatchesReference =
        blackbodyRenderedAll && (maxBlackbodySrgbChannelError <= 2.5) && (deltaAround700K <= 1.0) &&
        (gpuBlackbodyStats[6].meanR > 160.0) && (gpuBlackbodyStats[9].meanB > 150.0);

    if (!cascade0Rendered || !flatPlanetUploaded || !dayPairOk || !goldenPairOk ||
        !twilightPairOk || !globeLitOk || !globeUnlitOk || !flatUnlitOk ||
        !castShadowStrong || !coolShadowTint || !noSunlitAcne || !noCliffPeterPanning ||
        !landingBrightnessContinuous || !unlitBrightensNight || flatInteriorHoles > 0U ||
        !flatRaycastValid || !blackbodyMatchesReference || !orbitEmissionIndependentOfSun ||
        !surfaceEmissionIndependentOfSun || !voxelWallLightingVerified) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (lighting/shadows/blackbody): shadowLuma=%.1f sunlitLuma=%.1f (ratio=%.2fx) "
            "| acne(C0=%u,C1=%u) detachC0=%.3fm | shadowB/R=%.2f sunlitB/R=%.2f "
            "| parity(day=%.1f/%.1f diff=%.1f%%, golden=%.1f/%.1f diff=%.1f%%, twilight=%.1f/%.1f absDiff=%.2f/255) "
            "| blackbodyMaxErr=%.2f/255@%.0fK delta700K=%.2f (1800K=%.1f,%.1f,%.1f 3000K=%.1f,%.1f,%.1f) "
            "| nightLit=%.1f nightUnlit=%.1f flatHoles=%u flatRay=%d\n",
            shadowPlain.meanLuma, sunlitPlain.meanLuma, shadowToSunRatio,
            cascade0SunlitAcnePixels, cascade1SunlitAcnePixels, cascade0ShadowDetachmentMeters,
            shadowBlueToRed, sunlitBlueToRed,
            surfaceDayStats.meanLuma, orbitDayStats.meanLuma, orbitSurfaceDayDiff * 100.0,
            surfaceGoldenStats.meanLuma, orbitGoldenStats.meanLuma, orbitSurfaceGoldenDiff * 100.0,
            surfaceTwilightStats.meanLuma, orbitTwilightStats.meanLuma, orbitSurfaceTwilightAbsDiff,
            maxBlackbodySrgbChannelError, worstErrorTemperatureKelvin, deltaAround700K,
            gpuBlackbodyStats[6].meanR, gpuBlackbodyStats[6].meanG, gpuBlackbodyStats[6].meanB,
            gpuBlackbodyStats[9].meanR, gpuBlackbodyStats[9].meanG, gpuBlackbodyStats[9].meanB,
            globeNightLit.meanLuma, globeNightUnlit.meanLuma,
            flatInteriorHoles, flatRaycastValid ? 1 : 0
        );
        return false;
    }

    std::printf(
        "[test-gpu] Lighting, CSM shadows, Blackbody CIE 1931 & Orbit/Surface Parity: "
        "shadowPlain=%.1f sunlitPlain=%.1f (ratio=%.2fx) | acne(C0=%u,C1=%u) cliffDetachC0=%.3fm "
        "| shadowB/R=%.2f > sunlitB/R=%.2f | parity(day=%.1f/%.1f %.1f%%, golden=%.1f/%.1f %.1f%%, twilight=%.1f/%.1f abs=%.2f/255) "
        "| blackbodyMaxErr=%.2f/255@%.0fK delta700K=%.2f (1800K=%.1f,%.1f,%.1f) hotGlobeMs=%.3f "
        "| nightLit=%.1f -> unlit=%.1f | flatHoles=%u\n",
        shadowPlain.meanLuma, sunlitPlain.meanLuma, shadowToSunRatio,
        cascade0SunlitAcnePixels, cascade1SunlitAcnePixels, cascade0ShadowDetachmentMeters,
        shadowBlueToRed, sunlitBlueToRed,
        surfaceDayStats.meanLuma, orbitDayStats.meanLuma, orbitSurfaceDayDiff * 100.0,
        surfaceGoldenStats.meanLuma, orbitGoldenStats.meanLuma, orbitSurfaceGoldenDiff * 100.0,
        surfaceTwilightStats.meanLuma, orbitTwilightStats.meanLuma, orbitSurfaceTwilightAbsDiff,
        maxBlackbodySrgbChannelError, worstErrorTemperatureKelvin, deltaAround700K,
        gpuBlackbodyStats[6].meanR, gpuBlackbodyStats[6].meanG, gpuBlackbodyStats[6].meanB,
        hotGlobeAvgFrameMilliseconds,
        globeNightLit.meanLuma, globeNightUnlit.meanLuma, flatInteriorHoles
    );
    return shadowEdgeContinuous && verifyHorizonLithology(graphicsDevice);
}

} // namespace derivean::application::test
