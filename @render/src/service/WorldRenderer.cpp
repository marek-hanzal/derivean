// Cohesive public `@render` frame orchestrator (live swapchain + deterministic offscreen PNG verification capture, 395 lines).
#include "service/WorldRenderer.hpp"
#include "planet/type/GlobeMesh.hpp"
#include "weather/fn/LavaLight.hpp"

#define STB_IMAGE_WRITE_IMPLEMENTATION
#include <stb_image_write.h>

#include <cstdio>
#include <cstring>
#include <vector>

namespace derivean::render {

bool WorldRenderer::init(SDL_Window* window) {
    if (!gpu_.init(window) || !sky_.init(gpu_) || !celestial_.init(gpu_) || !terrain_.init(gpu_) ||
        !horizon_.init(gpu_) || !overlay_.init(gpu_) || !atmosphere_.init(gpu_) || !stormFx_.init(gpu_) ||
        !volcanicFlows_.init(gpu_) || !globe_.init(gpu_) || !compose_.init(gpu_) || !waterFlow_.init(gpu_)) {
        destroy();
        return false;
    }
    diag_.gpuDriver = SDL_GetGPUDeviceDriver(gpu_.device());
    return true;
}

void WorldRenderer::setPlanet(const derivean::planet::World& world) {
    globe_.bakePlanet(gpu_.device(), world);
}

void WorldRenderer::setPlanetMesh(const derivean::planet::GlobeMeshData& mesh) {
    globe_.uploadPlanetMesh(gpu_.device(), mesh);
}

void WorldRenderer::resetWorld() {
    terrain_.resetWorld(gpu_.device());
    horizon_.reset(gpu_.device());
    overlay_.resetWorld();
    atmosphere_.reset();
    stormFx_.reset();
    volcanicFlows_.reset();
    celestial_.reset();
    globe_.reset(gpu_.device());
    waterFlow_.reset(gpu_.device());
    renderOrigin_ = {0.0, 0.0, 0.0};
    ocular_ = {};
    underwater_ = {};
}

void WorldRenderer::destroy() {
    SDL_GPUDevice* dev = gpu_.device();
    if (dev) {
        SDL_WaitForGPUIdle(dev);
        waterFlow_.destroy(dev);
        compose_.destroy(dev);
        globe_.destroy(dev);
        stormFx_.destroy(dev);
        volcanicFlows_.destroy(dev);
        atmosphere_.destroy(dev);
        overlay_.destroy(dev);
        horizon_.destroy(dev);
        terrain_.destroy(dev);
        celestial_.destroy(dev);
        sky_.destroy(dev);
    }
    gpu_.destroy();
}

void WorldRenderer::recordScene(SDL_GPUCommandBuffer* cmd, SDL_GPUTexture* outTarget, uint32_t w, uint32_t h,
                                const derivean::Frame* frame, const CameraInput& camIn,
                                const RenderOptions& opts, float dt,
                                std::vector<SDL_GPUTransferBuffer*>& frameStaging) {
    SDL_GPUDevice* dev = gpu_.device();
    if (opts.globeMode && (frame || globe_.hasMesh())) {
        const bool needMesh = globe_.needsMeshSync(opts.globeView.flatMap);
        const bool needWx = frame && frame->globalWeather && globe_.needsWeatherSync(*frame->globalWeather);
        if (needMesh || needWx) {
            SDL_GPUCopyPass* copy = SDL_BeginGPUCopyPass(cmd);
            if (needMesh) globe_.syncMesh(dev, copy, opts.globeView.flatMap);
            if (needWx) globe_.syncWeather(dev, copy, *frame->globalWeather);
            SDL_EndGPUCopyPass(copy);
        }
        stormFx_.reset();
        globe_.draw(cmd, outTarget, gpu_, sky_.milkyWayTexture(), frame, opts.globeView, float(w) / float(h), opts.elapsedSec);
        return;
    }

    if (!frame) {
        SDL_GPUColorTargetInfo clearTarget{};
        clearTarget.texture = outTarget;
        clearTarget.clear_color = {0.035f, 0.051f, 0.078f, 1.0f};
        clearTarget.load_op = SDL_GPU_LOADOP_CLEAR;
        clearTarget.store_op = SDL_GPU_STOREOP_STORE;
        SDL_GPURenderPass* p = SDL_BeginGPURenderPass(cmd, &clearTarget, 1, nullptr);
        SDL_EndGPURenderPass(p);
        return;
    }

    CameraInput adjustedCam = camIn;
    adjustedCam.aspect = float(w) / float(h);
    // Tactile seismic ground-motion camera shake (Joyner & Boore 1981 PGA), strongest near ground and damped in high flight.
    if (frame->geodynamics.shakeIntensity > 0.005) {
        const double groundY = frame->ground.value_or(adjustedCam.worldEye[1] - 1.7);
        const double altAgl = std::max(0.0, adjustedCam.worldEye[1] - groundY);
        const double s = std::clamp(frame->geodynamics.shakeIntensity, 0.0, 1.0) * std::exp(-altAgl / 45.0);
        if (s > 0.003) {
            const double t = double(opts.elapsedSec);
            const double jx = std::sin(t * 27.3) * 0.55 + std::cos(t * 49.7 + 1.1) * 0.45;
            const double jy = std::sin(t * 34.1 + 0.7) * 0.60 + std::sin(t * 63.2 + 2.3) * 0.40;
            const double jz = std::cos(t * 29.8 + 1.9) * 0.55 + std::sin(t * 53.4 + 0.4) * 0.45;
            adjustedCam.worldEye[0] += jx * 0.14 * s;
            adjustedCam.worldEye[1] += jy * 0.09 * s;
            adjustedCam.worldEye[2] += jz * 0.14 * s;
            adjustedCam.yaw += float(jx * 0.012 * s);
            adjustedCam.pitch = std::clamp(adjustedCam.pitch + float(jy * 0.015 * s), -1.52f, 1.52f);
        }
    }
    const CameraMatrices cam = buildCameraMatrices(adjustedCam, renderOrigin_);
    renderOrigin_ = cam.renderOrigin;

    // Lazily bake 3D cloud noise volumes once on the first landed world frame (never during globe startup/evolution).
    atmosphere_.ensureNoiseVolumes(dev);

    // Consolidate ALL per-frame GPU buffer & texture uploads into a single pre-pass copy pass (zero mid-frame command buffers).
    SDL_GPUCopyPass* copy = SDL_BeginGPUCopyPass(cmd);
    if (frame->globalWeather && globe_.needsWeatherSync(*frame->globalWeather)) {
        globe_.syncWeather(dev, copy, *frame->globalWeather);
    }
    terrain_.ingestFrame(*frame, cam, dev, copy, frameStaging);
    horizon_.syncMesh(dev, copy, *frame);
    overlay_.prepareFrame(*frame, cam, dev, copy, frameStaging);
    atmosphere_.syncCloudField(dev, copy, *frame, cam, opts.elapsedSec);
    volcanicFlows_.sync(dev, copy, frame->volcanicFlows);
    waterFlow_.sync(dev, copy, *frame);
    SDL_EndGPUCopyPass(copy);

    SkyBuildOptions skyOpts{opts.plain, opts.flashlight, opts.elapsedSec, 260000.0f};
    SkyLightResult skyRes = buildSkyUniforms(*frame, cam, skyOpts);
    const IceOpticsState iceOpt = opts.plain ? IceOpticsState{} : atmosphere_.iceOpticsFor(*frame, skyRes.uniforms);
    skyRes.uniforms.j2000X.w = iceOpt.haloStrength;
    skyRes.uniforms.j2000Y.w = iceOpt.parheliaStrength;
    volcanicFlows_.applyMeltGrid(skyRes.uniforms, cam);
    applyLavaLight(skyRes.uniforms, *frame, cam.renderOrigin, volcanicFlows_.lavaLights());

    // Step transient celestial (planets, comets, IMO meteors/fireballs), bolide airburst flash & 3D storm lightning.
    const float skyBright = skyRes.skyLuminance * skyRes.uniforms.skyZenithAndScale.w;
    const auto fireballLight = celestial_.update(*frame, skyBright, dt);
    const auto& stormOut = stormFx_.step(*frame, cam.renderOrigin, dt);
    std::optional<TransientSkyLight> bestFlash;
    if (fireballLight) bestFlash = fireballLight;
    if (stormOut.groundFlash && (!bestFlash || stormOut.groundFlash->strength > bestFlash->strength)) {
        bestFlash = stormOut.groundFlash;
    }
    if (frame->geodynamics.impactFlash > 0.02) {
        TransientSkyLight impLight{};
        impLight.dir = glm::normalize(glm::vec3(
            float(frame->geodynamics.impactDir[0]),
            std::max(0.08f, float(frame->geodynamics.impactDir[1])),
            float(frame->geodynamics.impactDir[2])));
        impLight.color = glm::vec3(0.76f, 0.90f, 1.0f);
        impLight.strength = float(std::clamp(frame->geodynamics.impactFlash * 2.6, 0.0, 2.8));
        if (!bestFlash || impLight.strength > bestFlash->strength) bestFlash = impLight;
    }
    if (bestFlash) {
        applyTransientSkyLight(skyRes.uniforms, *bestFlash);
    }

    ShadowFragUniforms shadowUniforms{};
    terrain_.drawShadows(cmd, gpu_, *frame, cam, skyRes.uniforms, shadowUniforms);
    atmosphere_.updateCloudShadows(cmd, gpu_, *frame, cam, skyRes.uniforms, opts.elapsedSec, shadowUniforms);

    WaveUniforms waveUniforms{};
    UnderwaterUniforms uwUniforms{};
    updateWaterAndUnderwater(underwater_, *frame, waterFlow_.active() ? &waterFlow_.grid() : nullptr,
                             cam, skyRes.uniforms, dt, w, h, waveUniforms, uwUniforms);
    if (!terrain_.hasVoxelWaveMesh()) waveUniforms.voxelWaveBox.w = 0.0f;
    if (!terrain_.hasOuterWaveMesh()) waveUniforms.outerWaveBox.w = 0.0f;
    // Gate underwater aurora rays & caustics by actual overhead cloud transmittance (hidden behind overcast clouds!).
    uwUniforms.auroraUnder.w *= std::clamp(shadowUniforms.cloudBeyond.z, 0.0f, 1.0f);

    // Populate coastal wet-sand / wet-rock shoreline uniforms for Cube.frag (in render space).
    const bool hasOceanShore = frame->waves.seaLevel > -50000.0;
    if (hasOceanShore && waterFlow_.active()) {
        const auto& fg = waterFlow_.grid();
        const float span = float(fg.cell * double(fg.size));
        shadowUniforms.shoreGrid = glm::vec4(
            float(fg.originX - cam.renderOrigin[0]),
            float(fg.originZ - cam.renderOrigin[2]),
            1.0f / std::max(span, 1.0f),
            1.0f);
        // `waves.tideHeight` already includes `barometricSurge`.
        shadowUniforms.shoreWave = glm::vec4(
            float(frame->waves.seaLevel + frame->waves.tideHeight - cam.renderOrigin[1]),
            float(frame->waves.significantHeight),
            float(frame->waves.time),
            float(frame->waves.windSpeed));
    } else {
        shadowUniforms.shoreGrid = glm::vec4(0.0f);
        shadowUniforms.shoreWave = glm::vec4(0.0f);
    }

    // Main Pass 1: Opaque terrain, debris/particles/brush highlight, and sky dome.
    SDL_GPUColorTargetInfo colorTarget{};
    colorTarget.texture = gpu_.hdrColor();
    colorTarget.clear_color = {0.0f, 0.0f, 0.0f, 1.0f};
    colorTarget.load_op = SDL_GPU_LOADOP_CLEAR;
    colorTarget.store_op = SDL_GPU_STOREOP_STORE;

    SDL_GPUDepthStencilTargetInfo depthTarget{};
    depthTarget.texture = gpu_.sceneDepth();
    depthTarget.clear_depth = 0.0f; // Reversed-Z: 0.0 = infinity.
    depthTarget.load_op = SDL_GPU_LOADOP_CLEAR;
    depthTarget.store_op = SDL_GPU_STOREOP_STORE;

    SDL_GPURenderPass* mainPass = SDL_BeginGPURenderPass(cmd, &colorTarget, 1, &depthTarget);
    terrain_.drawTerrain(cmd, mainPass, gpu_, atmosphere_.snowTexture(), waterFlow_.texture(), volcanicFlows_.meltTexture(),
                         *frame, cam, skyRes.uniforms, shadowUniforms, opts.elapsedSec);
    const bool drewHorizon = horizon_.draw(cmd, mainPass, gpu_, *frame, cam, skyRes.uniforms, shadowUniforms, opts.elapsedSec);
    volcanicFlows_.drawLava(cmd, mainPass, cam, skyRes.uniforms, opts.elapsedSec);
    overlay_.draw(cmd, mainPass, cam, skyRes.uniforms);
    sky_.draw(cmd, mainPass, gpu_, *frame, cam, skyRes.uniforms, opts.pixelScale, opts.elapsedSec);
    celestial_.draw(cmd, mainPass, gpu_, cam, skyRes.uniforms, opts.pixelScale);
    SDL_EndGPURenderPass(mainPass);

    // Run opaque half-res GTAO + 1-bounce SSGI before water & precipitation so snowflakes never flash SSGI
    // and water glints/foam never bleed into adjacent terrain AO.
    atmosphere_.drawOpaqueAo(cmd, gpu_, cam, skyRes.uniforms);

    const bool hasWaterFaces = terrain_.stats().waterFaces > 0;
    // Snapshot reversed-Z depth ONLY when water is present (hardware alpha-blending removes the entire bedColor blit).
    if (hasWaterFaces) {
        SDL_GPUCopyPass* bedCopy = SDL_BeginGPUCopyPass(cmd);
        SDL_GPUTextureLocation dSrc{gpu_.sceneDepth(), 0, 0, 0, 0, 0};
        SDL_GPUTextureLocation dDst{gpu_.bedDepth(), 0, 0, 0, 0, 0};
        SDL_CopyGPUTextureToTexture(bedCopy, &dSrc, &dDst, w, h, 1, false);
        SDL_EndGPUCopyPass(bedCopy);
    }

    // Main Pass 2: 3D Ocean/Lake/Voxel water (depth-write ON + Snell's Window) & above-water precipitation/lightning.
    colorTarget.load_op = SDL_GPU_LOADOP_LOAD;
    depthTarget.load_op = SDL_GPU_LOADOP_LOAD;
    SDL_GPURenderPass* waterPass = SDL_BeginGPURenderPass(cmd, &colorTarget, 1, &depthTarget);
    if (hasWaterFaces) {
        terrain_.drawWater(cmd, waterPass, gpu_, waterFlow_.texture(),
                           *frame, cam, skyRes.uniforms, waveUniforms, shadowUniforms, opts.elapsedSec);
    }
    atmosphere_.drawPrecipitation(cmd, waterPass, *frame, cam, skyRes.uniforms, opts.elapsedSec, underwater_.eyeDepth);
    if (underwater_.eyeDepth <= 0.08f) {
        stormFx_.drawLightning(cmd, waterPass, cam, skyRes.uniforms);
    }
    SDL_EndGPURenderPass(waterPass);

    atmosphere_.drawHalfResAtmosphere(cmd, gpu_, *frame, cam, skyRes.uniforms, shadowUniforms,
                                     stormFx_, volcanicFlows_, opts.elapsedSec, hasWaterFaces);

    // Physical underwater optics pass (3D curved waterline, dive/emerge blur, caustics, god-rays, Beer-Lambert).
    if (underwater_.waterMode > 0 || underwater_.emergeBlur > 0.005f) {
        SDL_GPUCopyPass* uwCopy = SDL_BeginGPUCopyPass(cmd);
        SDL_GPUTextureLocation uSrc{gpu_.hdrColor(), 0, 0, 0, 0, 0};
        SDL_GPUTextureLocation uDst{gpu_.bedColor(), 0, 0, 0, 0, 0};
        SDL_CopyGPUTextureToTexture(uwCopy, &uSrc, &uDst, w, h, 1, false);
        SDL_EndGPUCopyPass(uwCopy);
        compose_.drawUnderwater(cmd, gpu_, uwUniforms, skyRes.uniforms, waveUniforms, shadowUniforms);
    }

    const bool deepUnderwater = underwater_.eyeDepth > 0.08f;
    ComposeUniforms compUniforms{};
    updateOcularState(ocular_, cam, skyRes, dt, deepUnderwater, atmosphere_.overheadSunTrans(), compUniforms, w, h);
    compUniforms.sunColorAndSize.w = std::max(underwater_.eyeDepth, 0.0f);
    compUniforms.screenSize.w = opts.elapsedSec;
    compUniforms.depthParams = glm::vec4(cam.nearPlane, float(gpu_.halfWidth()), float(gpu_.halfHeight()),
                                         (atmosphere_.cloudsActive() && !deepUnderwater) ? 1.0f : 0.0f);
    const float refLum = std::max(0.2126f * skyRes.uniforms.skyAmbientAndSea.x
                                + 0.7152f * skyRes.uniforms.skyAmbientAndSea.y
                                + 0.0722f * skyRes.uniforms.skyAmbientAndSea.z
                                + (0.2126f * skyRes.uniforms.sunLightAndExp.x
                                 + 0.7152f * skyRes.uniforms.sunLightAndExp.y
                                 + 0.0722f * skyRes.uniforms.sunLightAndExp.z)
                                  * std::max(skyRes.uniforms.sunDirAndEclipse.y, 0.0f) * 0.4f, 0.012f);
    compUniforms.giParams = glm::vec4(refLum, opts.plain ? 1.0f : 0.0f, deepUnderwater ? 0.0f : 1.0f, 0.0f);
    compose_.draw(cmd, outTarget, gpu_, atmosphere_.resolvedCloudsTexture(gpu_), compUniforms);

    const auto st = terrain_.stats();
    diag_.terrainFaces = st.terrainFaces;
    diag_.waterFaces = st.waterFaces;
    diag_.drawCalls = st.drawCalls + (drewHorizon ? 1u : 0u);
    diag_.batchFillRatio = st.batchFillRatio;
    diag_.exposure = skyRes.exposure;
    diag_.skyLuminance = skyRes.skyLuminance;
}

bool WorldRenderer::renderFrame(const derivean::Frame* frame, const CameraInput& camIn,
                                const RenderOptions& opts, float dt, const UiDrawCallback& drawUi) {
    SDL_GPUDevice* dev = gpu_.device();
    if (!dev) return false;

    SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(dev);
    if (!cmd) return false;

    SDL_GPUTexture* swapchain = nullptr;
    uint32_t sw = 0, sh = 0;
    if (!SDL_WaitAndAcquireGPUSwapchainTexture(cmd, gpu_.window(), &swapchain, &sw, &sh)) {
        SDL_CancelGPUCommandBuffer(cmd);
        return false;
    }
    if (!swapchain || sw == 0 || sh == 0) {
        SDL_SubmitGPUCommandBuffer(cmd);
        return true;
    }

    gpu_.ensureTargets(sw, sh);
    std::vector<SDL_GPUTransferBuffer*> frameStaging;
    recordScene(cmd, swapchain, sw, sh, frame, camIn, opts, dt, frameStaging);

    if (drawUi) drawUi(cmd, swapchain, sw, sh);

    SDL_SubmitGPUCommandBuffer(cmd);
    for (auto* tb : frameStaging) SDL_ReleaseGPUTransferBuffer(dev, tb);
    return true;
}

bool WorldRenderer::captureFramePng(const char* pngPath, uint32_t width, uint32_t height,
                                    const derivean::Frame* frame, const CameraInput& camIn,
                                    const RenderOptions& opts, float dt, const UiDrawCallback& drawUi) {
    SDL_GPUDevice* dev = gpu_.device();
    if (!dev || !pngPath || width == 0 || height == 0) return false;

    gpu_.ensureTargets(width, height);

    SDL_GPUTextureCreateInfo tinfo{};
    tinfo.type = SDL_GPU_TEXTURETYPE_2D;
    tinfo.format = gpu_.swapchainFormat();
    tinfo.usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET;
    tinfo.width = width;
    tinfo.height = height;
    tinfo.layer_count_or_depth = 1;
    tinfo.num_levels = 1;
    tinfo.sample_count = SDL_GPU_SAMPLECOUNT_1;
    SDL_GPUTexture* outTex = SDL_CreateGPUTexture(dev, &tinfo);
    if (!outTex) return false;

    const uint32_t byteSize = width * height * 4u;
    SDL_GPUTransferBufferCreateInfo tbinfo{};
    tbinfo.usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD;
    tbinfo.size = byteSize;
    SDL_GPUTransferBuffer* readback = SDL_CreateGPUTransferBuffer(dev, &tbinfo);
    if (!readback) {
        SDL_ReleaseGPUTexture(dev, outTex);
        return false;
    }

    SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(dev);
    if (!cmd) {
        SDL_ReleaseGPUTransferBuffer(dev, readback);
        SDL_ReleaseGPUTexture(dev, outTex);
        return false;
    }

    std::vector<SDL_GPUTransferBuffer*> frameStaging;
    recordScene(cmd, outTex, width, height, frame, camIn, opts, dt, frameStaging);
    if (drawUi) drawUi(cmd, outTex, width, height);

    SDL_GPUCopyPass* dl = SDL_BeginGPUCopyPass(cmd);
    SDL_GPUTextureRegion src{};
    src.texture = outTex;
    src.w = width;
    src.h = height;
    src.d = 1;
    SDL_GPUTextureTransferInfo dst{};
    dst.transfer_buffer = readback;
    dst.pixels_per_row = width;
    dst.rows_per_layer = height;
    SDL_DownloadFromGPUTexture(dl, &src, &dst);
    SDL_EndGPUCopyPass(dl);

    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(cmd);
    bool ok = false;
    if (fence) {
        SDL_WaitForGPUFences(dev, true, &fence, 1);
        SDL_ReleaseGPUFence(dev, fence);

        if (const auto* mapped = static_cast<const uint8_t*>(SDL_MapGPUTransferBuffer(dev, readback, false))) {
            std::vector<uint8_t> rgba(byteSize);
            const bool isBgra = (gpu_.swapchainFormat() == SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM ||
                                 gpu_.swapchainFormat() == SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM_SRGB);
            if (isBgra) {
                for (size_t i = 0; i < byteSize; i += 4) {
                    rgba[i + 0] = mapped[i + 2];
                    rgba[i + 1] = mapped[i + 1];
                    rgba[i + 2] = mapped[i + 0];
                    rgba[i + 3] = 255;
                }
            } else {
                std::memcpy(rgba.data(), mapped, byteSize);
            }
            SDL_UnmapGPUTransferBuffer(dev, readback);
            ok = stbi_write_png(pngPath, int(width), int(height), 4, rgba.data(), int(width * 4)) != 0;
        }
    }

    for (auto* tb : frameStaging) SDL_ReleaseGPUTransferBuffer(dev, tb);
    SDL_ReleaseGPUTransferBuffer(dev, readback);
    SDL_ReleaseGPUTexture(dev, outTex);
    return ok;
}

} // namespace derivean::render
