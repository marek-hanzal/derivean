// Cohesive public `@render` frame orchestrator (live swapchain + deterministic offscreen PNG verification capture, ~257 lines).
#include "service/WorldRenderer.hpp"

#define STB_IMAGE_WRITE_IMPLEMENTATION
#include <stb_image_write.h>

#include <cstdio>
#include <cstring>
#include <vector>

namespace derivean::render {

bool WorldRenderer::init(SDL_Window* window) {
    if (!gpu_.init(window)) return false;
    if (!sky_.init(gpu_)) return false;
    if (!terrain_.init(gpu_)) return false;
    if (!atmosphere_.init(gpu_)) return false;
    if (!globe_.init(gpu_)) return false;
    if (!compose_.init(gpu_)) return false;
    diag_.gpuDriver = SDL_GetGPUDeviceDriver(gpu_.device());
    return true;
}

void WorldRenderer::setPlanet(const derivean::sim::SpherePlanet& planet) {
    globe_.bakePlanet(gpu_.device(), planet);
}

void WorldRenderer::resetWorld() {
    terrain_.resetWorld();
    renderOrigin_ = {0.0, 0.0, 0.0};
    ocular_ = {};
}

void WorldRenderer::destroy() {
    SDL_GPUDevice* dev = gpu_.device();
    if (dev) {
        SDL_WaitForGPUIdle(dev);
        compose_.destroy(dev);
        globe_.destroy(dev);
        atmosphere_.destroy(dev);
        terrain_.destroy(dev);
        sky_.destroy(dev);
    }
    gpu_.destroy();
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

    if (frame) {
        if (frame->globalWeather) {
            globe_.syncWeather(dev, *frame->globalWeather);
        }
        if (opts.globeMode) {
            globe_.draw(cmd, swapchain, gpu_, sky_.milkyWayTexture(), *frame, opts.globeView, float(sw) / float(sh), opts.elapsedSec);
        } else {
            CameraInput adjustedCam = camIn;
            adjustedCam.aspect = float(sw) / float(sh);
            const CameraMatrices cam = buildCameraMatrices(adjustedCam, renderOrigin_);
            renderOrigin_ = cam.renderOrigin;

            // 1. Upload incremental terrain & water deltas + cloud field texture.
            atmosphere_.syncCloudField(dev, *frame);
            SDL_GPUCopyPass* copy = SDL_BeginGPUCopyPass(cmd);
            terrain_.ingestFrame(*frame, cam, dev, copy, frameStaging);
            SDL_EndGPUCopyPass(copy);

            // 2. Compute physically-based sky & exposure uniforms.
            SkyBuildOptions skyOpts{};
            skyOpts.plain = opts.plain;
            skyOpts.flashlight = opts.flashlight;
            skyOpts.elapsedSec = opts.elapsedSec;
            const SkyLightResult skyRes = buildSkyUniforms(*frame, cam, skyOpts);

            // 3. Render 4-cascade Sun shadow maps.
            ShadowFragUniforms shadowUniforms{};
            terrain_.drawShadows(cmd, gpu_, *frame, cam, skyRes.uniforms, shadowUniforms);

            // 4. Main HDR16F + Reversed-Z D32F pass: Terrain (Early-Z) -> Sky + Stars -> Water -> Precipitation.
            SDL_GPUColorTargetInfo colorTarget{};
            colorTarget.texture = gpu_.hdrColor();
            colorTarget.clear_color = {0.0f, 0.0f, 0.0f, 1.0f};
            colorTarget.load_op = SDL_GPU_LOADOP_CLEAR;
            colorTarget.store_op = SDL_GPU_STOREOP_STORE;

            SDL_GPUDepthStencilTargetInfo depthTarget{};
            depthTarget.texture = gpu_.sceneDepth();
            depthTarget.clear_depth = 0.0f; // Reversed-Z: 0.0 = infinity!
            depthTarget.load_op = SDL_GPU_LOADOP_CLEAR;
            depthTarget.store_op = SDL_GPU_STOREOP_STORE;

            SDL_GPURenderPass* mainPass = SDL_BeginGPURenderPass(cmd, &colorTarget, 1, &depthTarget);
            terrain_.drawTerrain(cmd, mainPass, gpu_, *frame, cam, skyRes.uniforms, shadowUniforms, opts.elapsedSec);
            sky_.draw(cmd, mainPass, gpu_, cam, skyRes.uniforms, opts.pixelScale);
            terrain_.drawWater(cmd, mainPass, *frame, cam, skyRes.uniforms, opts.elapsedSec);
            atmosphere_.drawPrecipitation(cmd, mainPass, *frame, cam, skyRes.uniforms, opts.elapsedSec);
            SDL_EndGPURenderPass(mainPass);

            // 4b. Half-res 3D Volumetric Clouds + Heterogeneous Valley Fog & Rainbows.
            atmosphere_.drawHalfResAtmosphere(cmd, gpu_, *frame, cam, skyRes.uniforms, opts.elapsedSec);

            // 5. Post-process: Clouds + Fog + Underwater + Human-eye glare & afterimages + AgX -> swapchain.
            const bool underwater = frame->waterDepth.has_value() && (*frame->waterDepth > 0.02f);
            ComposeUniforms compUniforms{};
            updateOcularState(ocular_, cam, skyRes, dt, underwater, compUniforms, sw, sh);
            compUniforms.sunColorAndSize.w = frame->waterDepth.value_or(0.0f);
            compUniforms.screenSize.w = opts.elapsedSec;
            compose_.draw(cmd, swapchain, gpu_, compUniforms);

            const auto st = terrain_.stats();
            diag_.terrainFaces = st.terrainFaces;
            diag_.waterFaces = st.waterFaces;
            diag_.drawCalls = st.drawCalls;
            diag_.exposure = skyRes.exposure;
            diag_.skyLuminance = skyRes.skyLuminance;
        }
    } else {
        // Loading / boot screen: clear swapchain to sleek dark slate so UI renders immediately on frame 1.
        SDL_GPUColorTargetInfo clearTarget{};
        clearTarget.texture = swapchain;
        clearTarget.clear_color = {0.035f, 0.051f, 0.078f, 1.0f};
        clearTarget.load_op = SDL_GPU_LOADOP_CLEAR;
        clearTarget.store_op = SDL_GPU_STOREOP_STORE;
        SDL_GPURenderPass* p = SDL_BeginGPURenderPass(cmd, &clearTarget, 1, nullptr);
        SDL_EndGPURenderPass(p);
    }

    // 6. Overlay RmlUi directly onto swapchain.
    if (drawUi) {
        drawUi(cmd, swapchain, sw, sh);
    }

    SDL_SubmitGPUCommandBuffer(cmd);
    for (auto* tb : frameStaging) {
        SDL_ReleaseGPUTransferBuffer(dev, tb);
    }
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
    std::vector<SDL_GPUTransferBuffer*> frameStaging;

    if (frame) {
        if (frame->globalWeather) {
            globe_.syncWeather(dev, *frame->globalWeather);
        }
        if (opts.globeMode) {
            globe_.draw(cmd, outTex, gpu_, sky_.milkyWayTexture(), *frame, opts.globeView, float(width) / float(height), opts.elapsedSec);
        } else {
            CameraInput adjustedCam = camIn;
            adjustedCam.aspect = float(width) / float(height);
            const CameraMatrices cam = buildCameraMatrices(adjustedCam, renderOrigin_);
            renderOrigin_ = cam.renderOrigin;

            atmosphere_.syncCloudField(dev, *frame);
            SDL_GPUCopyPass* copy = SDL_BeginGPUCopyPass(cmd);
            terrain_.ingestFrame(*frame, cam, dev, copy, frameStaging);
            SDL_EndGPUCopyPass(copy);

            SkyBuildOptions skyOpts{opts.plain, opts.flashlight, opts.elapsedSec, 260000.0f};
            const SkyLightResult skyRes = buildSkyUniforms(*frame, cam, skyOpts);

            ShadowFragUniforms shadowUniforms{};
            terrain_.drawShadows(cmd, gpu_, *frame, cam, skyRes.uniforms, shadowUniforms);

            SDL_GPUColorTargetInfo colorTarget{};
            colorTarget.texture = gpu_.hdrColor();
            colorTarget.clear_color = {0.0f, 0.0f, 0.0f, 1.0f};
            colorTarget.load_op = SDL_GPU_LOADOP_CLEAR;
            colorTarget.store_op = SDL_GPU_STOREOP_STORE;

            SDL_GPUDepthStencilTargetInfo depthTarget{};
            depthTarget.texture = gpu_.sceneDepth();
            depthTarget.clear_depth = 0.0f;
            depthTarget.load_op = SDL_GPU_LOADOP_CLEAR;
            depthTarget.store_op = SDL_GPU_STOREOP_STORE;

            SDL_GPURenderPass* mainPass = SDL_BeginGPURenderPass(cmd, &colorTarget, 1, &depthTarget);
            terrain_.drawTerrain(cmd, mainPass, gpu_, *frame, cam, skyRes.uniforms, shadowUniforms, opts.elapsedSec);
            sky_.draw(cmd, mainPass, gpu_, cam, skyRes.uniforms, opts.pixelScale);
            terrain_.drawWater(cmd, mainPass, *frame, cam, skyRes.uniforms, opts.elapsedSec);
            atmosphere_.drawPrecipitation(cmd, mainPass, *frame, cam, skyRes.uniforms, opts.elapsedSec);
            SDL_EndGPURenderPass(mainPass);

            atmosphere_.drawHalfResAtmosphere(cmd, gpu_, *frame, cam, skyRes.uniforms, opts.elapsedSec);

            const bool underwater = frame->waterDepth.has_value() && (*frame->waterDepth > 0.02f);
            ComposeUniforms compUniforms{};
            updateOcularState(ocular_, cam, skyRes, dt, underwater, compUniforms, width, height);
            compUniforms.sunColorAndSize.w = frame->waterDepth.value_or(0.0f);
            compUniforms.screenSize.w = opts.elapsedSec;
            compose_.draw(cmd, outTex, gpu_, compUniforms);
        }
    }

    if (drawUi) {
        drawUi(cmd, outTex, width, height);
    }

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
    SDL_WaitForGPUFences(dev, true, &fence, 1);
    SDL_ReleaseGPUFence(dev, fence);

    bool ok = false;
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

    for (auto* tb : frameStaging) SDL_ReleaseGPUTransferBuffer(dev, tb);
    SDL_ReleaseGPUTransferBuffer(dev, readback);
    SDL_ReleaseGPUTexture(dev, outTex);
    return ok;
}

} // namespace derivean::render
