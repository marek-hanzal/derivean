// Cohesive Metal GPU verification of Kasten-Young solar + 3-lobe hemisphere + ground-bounce lighting,
// 4-cascade rotated Poisson PCF cast terrain shadows, warm-sun vs cool-blue shadow color separation,
// and orbital-to-surface landing brightness continuity + watertight 3D globe / Unlit / 2:1 Flat Map (426 lines).
#include "GpuContractTests.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "globe/fn/RaycastPlanetGlobe.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"
#include "world/service/WorldRenderer.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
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

} // namespace

bool verifySurfaceLightingAndCastShadows(const render::device::GraphicsDevice& graphicsDevice) {
    engine::world::SimulationWorldState world = engine::world::createInitialSimulationWorld(42ULL);
    world.isSimulationPaused = true;
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::SurfaceVoxels);

    render::simulation::GpuSimulationEngine engine;
    render::world::WorldRenderer renderer;
    if (!engine.initialize(graphicsDevice, world) || !renderer.initialize(graphicsDevice)) {
        renderer.shutdown();
        engine.shutdown();
        return false;
    }

    // Cool crust solidly so thermal emission is zero and pure solar + shadow + sky shading is measured.
    {
        SDL_GPUCommandBuffer* coolCmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        engine.dispatchRadiativeTimeJump(coolCmd, world, 150.0 * 365.25 * 86400.0);
        SDL_SubmitGPUCommandBuffer(coolCmd);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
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
        renderer.drawWorld(cmd, colorTex, depthTex, engine, world, vp, eye, sun);
        SDL_GPUCopyPass* cp = SDL_BeginGPUCopyPass(cmd);
        SDL_GPUTextureRegion sr{colorTex, 0U, 0U, 0U, 0U, 0U, kW, kH, 1U};
        SDL_GPUTextureTransferInfo dst{downloadBuf, 0U, kW, kH};
        SDL_DownloadFromGPUTexture(cp, &sr, &dst);
        SDL_EndGPUCopyPass(cp);
        SDL_SubmitGPUCommandBuffer(cmd);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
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
    std::vector<std::uint8_t> ridgePixels;
    const bool ridgeRendered = renderFrame(
        orthoProj * topView, glm::vec3{0.0f, 80.0f, 0.0f}, lowSun, "lighting_ridge_top.ppm", ridgePixels
    );

    const PixelStats shadowPlain = measureRectRgb(ridgePixels.data(), kW, kH, isBgra, 170U, 120U, 275U, 240U);
    const PixelStats sunlitPlain = measureRectRgb(ridgePixels.data(), kW, kH, isBgra, 525U, 120U, 608U, 240U);
    const double shadowToSunRatio = shadowPlain.meanLuma / std::max(sunlitPlain.meanLuma, 1.0);
    const double shadowBlueToRed = shadowPlain.meanB / std::max(shadowPlain.meanR, 1.0);
    const double sunlitBlueToRed = sunlitPlain.meanB / std::max(sunlitPlain.meanR, 1.0);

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

    // Part C: Verify orbital <-> surface landing brightness continuity on identical Peridotite crust at sunY = 0.72.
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
    const glm::vec3 daySunEnu = glm::normalize(glm::vec3{0.55f, 0.72f, 0.42f});
    const glm::mat4 flatProj =
        engine::camera::computeReversedZProjectionMatrix(0.95f, float(kW) / float(kH), 0.12f, 20000000.0f);
    const glm::mat4 flatView = glm::lookAtRH(
        glm::vec3{0.0f, 40.0f, 0.0f}, glm::vec3{0.0f, 0.0f, -2.0f}, glm::vec3{0.0f, 0.0f, -1.0f}
    );
    std::vector<std::uint8_t> surfaceDayPixels;
    const bool surfaceDayOk = renderFrame(
        flatProj * flatView, glm::vec3{0.0f, 40.0f, 0.0f}, daySunEnu, nullptr, surfaceDayPixels
    );
    const PixelStats surfaceDayStats = measureRectRgb(surfaceDayPixels.data(), kW, kH, isBgra, 260U, 140U, 380U, 220U);

    const auto up = world.surfaceAnchor.upAxis;
    const auto east = world.surfaceAnchor.eastAxis;
    const auto north = world.surfaceAnchor.northAxis;
    const glm::vec3 anchorUpF{float(up.coordinateX), float(up.coordinateY), float(up.coordinateZ)};
    const glm::vec3 anchorEastF{float(east.coordinateX), float(east.coordinateY), float(east.coordinateZ)};
    const glm::vec3 anchorNorthF{float(north.coordinateX), float(north.coordinateY), float(north.coordinateZ)};
    const glm::vec3 daySunEcef = glm::normalize(
        anchorEastF * daySunEnu.x + anchorUpF * daySunEnu.y - anchorNorthF * daySunEnu.z
    );
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::OrbitalGlobe);
    const glm::vec3 orbitEye = anchorUpF * 18.0f;
    const glm::mat4 orbitView = glm::lookAtRH(orbitEye, glm::vec3{0.0f}, anchorNorthF);
    std::vector<std::uint8_t> orbitDayPixels;
    const bool orbitDayOk = renderFrame(flatProj * orbitView, orbitEye, daySunEcef, nullptr, orbitDayPixels);
    const PixelStats orbitDayStats = measureRectRgb(orbitDayPixels.data(), kW, kH, isBgra, 350U, 150U, 410U, 210U);

    // Part D: Verify watertight 3D Orbital Globe (Lit vs Unlit 'U') and 2:1 Flat Map ('F') with +6 km mountains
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

    SDL_ReleaseGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuf);
    SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), depthTex);
    SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), colorTex);
    renderer.shutdown();
    engine.shutdown();

    const bool castShadowStrong = (shadowToSunRatio < 0.62) && (sunlitPlain.meanLuma > shadowPlain.meanLuma + 35.0);
    const bool coolShadowTint = (shadowBlueToRed > sunlitBlueToRed * 1.15);
    const bool noSunlitAcne = (sunlitPlain.meanLuma > 80.0);
    const double orbitSurfaceRelDiff =
        std::abs(surfaceDayStats.meanLuma - orbitDayStats.meanLuma) / std::max(orbitDayStats.meanLuma, 1.0);
    const bool landingBrightnessContinuous =
        (orbitDayStats.meanLuma > 35.0) && (surfaceDayStats.meanLuma > 35.0) && (orbitSurfaceRelDiff < 0.25);

    if (!ridgeRendered || !surfaceDayOk || !orbitDayOk || !globeLitOk || !globeUnlitOk || !flatUnlitOk ||
        !castShadowStrong || !coolShadowTint || !noSunlitAcne || !landingBrightnessContinuous ||
        !unlitBrightensNight || flatInteriorHoles > 0U || !flatRaycastValid) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (lighting/shadows/globe): shadowLuma=%.1f sunlitLuma=%.1f (ratio=%.2fx) | shadowB/R=%.2f sunlitB/R=%.2f | daySurface=%.1f dayOrbit=%.1f (diff=%.1f%%) | nightLit=%.1f nightUnlit=%.1f flatHoles=%u flatRay=%d\n",
            shadowPlain.meanLuma, sunlitPlain.meanLuma, shadowToSunRatio,
            shadowBlueToRed, sunlitBlueToRed, surfaceDayStats.meanLuma, orbitDayStats.meanLuma,
            orbitSurfaceRelDiff * 100.0, globeNightLit.meanLuma, globeNightUnlit.meanLuma,
            flatInteriorHoles, flatRaycastValid ? 1 : 0
        );
        return false;
    }

    std::printf(
        "[test-gpu] Lighting, CSM shadows & Orbital Globe/Unlit/Flat: shadowPlain=%.1f sunlitPlain=%.1f (ratio=%.2fx) | shadowB/R=%.2f > sunlitB/R=%.2f | daySurface=%.1f dayOrbit=%.1f (diff=%.1f%%) | nightLit=%.1f -> unlit=%.1f | flatHoles=%u\n",
        shadowPlain.meanLuma, sunlitPlain.meanLuma, shadowToSunRatio,
        shadowBlueToRed, sunlitBlueToRed, surfaceDayStats.meanLuma, orbitDayStats.meanLuma,
        orbitSurfaceRelDiff * 100.0, globeNightLit.meanLuma, globeNightUnlit.meanLuma, flatInteriorHoles
    );
    return true;
}

} // namespace derivean::application::test
