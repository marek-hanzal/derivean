// Cohesive half-res 3D volumetric cloud raymarch, heterogeneous valley fog & rainbow, and 3D rain/snow pass (~265 lines).
#include "atmosphere/service/AtmospherePass.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

namespace derivean::render {
namespace {

struct alignas(16) CloudVertUniforms {
    glm::mat4 invViewProj{1.0f};
};

struct alignas(16) CloudFragUniforms {
    glm::vec4 eyeWorldAndTime{};
    glm::vec4 fieldOriginAndSpan{};
    glm::vec4 bandLow{};
    glm::vec4 bandMid{};
    glm::vec4 bandHigh{};
    glm::vec4 cameraParams{};
    glm::vec4 camForward{};
    glm::mat4 invViewProj{1.0f};
};

struct alignas(16) FogFragUniforms {
    glm::vec4 eyeWorldAndTime{};
    glm::vec4 fogParams{};
    glm::vec4 weatherParams{};
    glm::vec4 camForward{};
};

struct alignas(16) PrecipUniforms {
    glm::mat4 viewProj{1.0f};
    glm::vec4 eyeAndTime{};
    glm::vec4 camRightAndBox{};
    glm::vec4 windAndRates{};
};

uint8_t toU8(float v) {
    return uint8_t(std::clamp(std::lround(std::clamp(v, 0.0f, 1.0f) * 255.0f), 0L, 255L));
}

} // namespace

bool AtmospherePass::init(GpuContext& gpu) {
    SDL_GPUDevice* dev = gpu.device();

    const uint8_t fallback[4] = {90, 60, 70, 40};
    cloudFieldTex_ = createTextureRgba8(dev, fallback, 1, 1, false);

    SDL_GPUColorTargetDescription hdrTarget{};
    hdrTarget.format = gpu.hdrFormat();

    // 1. Volumetric Clouds pipeline (half-res RGBA16F).
    SDL_GPUShader* cVs = loadEmbeddedShader(dev, {"shader/clouds/Clouds.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 0, 1});
    SDL_GPUShader* cFs = loadEmbeddedShader(dev, {"shader/clouds/Clouds.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 2, 0, 0, 2});
    if (!cVs || !cFs) {
        if (cVs) SDL_ReleaseGPUShader(dev, cVs);
        if (cFs) SDL_ReleaseGPUShader(dev, cFs);
        return false;
    }
    SDL_GPUGraphicsPipelineCreateInfo cp{};
    cp.vertex_shader = cVs;
    cp.fragment_shader = cFs;
    cp.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
    cp.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
    cp.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
    cp.target_info.color_target_descriptions = &hdrTarget;
    cp.target_info.num_color_targets = 1;
    cloudPipeline_ = SDL_CreateGPUGraphicsPipeline(dev, &cp);
    SDL_ReleaseGPUShader(dev, cVs);
    SDL_ReleaseGPUShader(dev, cFs);
    if (!cloudPipeline_) return false;

    // 2. Volumetric Valley Fog & Rainbow pipeline (half-res RGBA16F).
    SDL_GPUShader* fVs = loadEmbeddedShader(dev, {"shader/post/Fog.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 0, 1});
    SDL_GPUShader* fFs = loadEmbeddedShader(dev, {"shader/post/Fog.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 1, 0, 0, 2});
    if (!fVs || !fFs) {
        if (fVs) SDL_ReleaseGPUShader(dev, fVs);
        if (fFs) SDL_ReleaseGPUShader(dev, fFs);
        return false;
    }
    SDL_GPUGraphicsPipelineCreateInfo fp = cp;
    fp.vertex_shader = fVs;
    fp.fragment_shader = fFs;
    fogPipeline_ = SDL_CreateGPUGraphicsPipeline(dev, &fp);
    SDL_ReleaseGPUShader(dev, fVs);
    SDL_ReleaseGPUShader(dev, fFs);
    if (!fogPipeline_) return false;

    // 3. Rain & Snow streaks pipeline (alpha-blended in main HDR+Depth pass).
    SDL_GPUShader* pVs = loadEmbeddedShader(dev, {"shader/fx/WeatherFx.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 0, 1});
    SDL_GPUShader* pFs = loadEmbeddedShader(dev, {"shader/fx/WeatherFx.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 0, 0, 0, 1});
    if (!pVs || !pFs) {
        if (pVs) SDL_ReleaseGPUShader(dev, pVs);
        if (pFs) SDL_ReleaseGPUShader(dev, pFs);
        return false;
    }

    SDL_GPUColorTargetDescription blendTarget{};
    blendTarget.format = gpu.hdrFormat();
    blendTarget.blend_state.enable_blend = true;
    blendTarget.blend_state.src_color_blendfactor = SDL_GPU_BLENDFACTOR_SRC_ALPHA;
    blendTarget.blend_state.dst_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE_MINUS_SRC_ALPHA;
    blendTarget.blend_state.color_blend_op = SDL_GPU_BLENDOP_ADD;
    blendTarget.blend_state.src_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
    blendTarget.blend_state.dst_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE_MINUS_SRC_ALPHA;
    blendTarget.blend_state.alpha_blend_op = SDL_GPU_BLENDOP_ADD;

    SDL_GPUGraphicsPipelineCreateInfo pp{};
    pp.vertex_shader = pVs;
    pp.fragment_shader = pFs;
    pp.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
    pp.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
    pp.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
    pp.depth_stencil_state.enable_depth_test = true;
    pp.depth_stencil_state.enable_depth_write = false;
    pp.depth_stencil_state.compare_op = SDL_GPU_COMPAREOP_GREATER;
    pp.target_info.color_target_descriptions = &blendTarget;
    pp.target_info.num_color_targets = 1;
    pp.target_info.depth_stencil_format = gpu.depthFormat();
    pp.target_info.has_depth_stencil_target = true;
    precipPipeline_ = SDL_CreateGPUGraphicsPipeline(dev, &pp);
    SDL_ReleaseGPUShader(dev, pVs);
    SDL_ReleaseGPUShader(dev, pFs);
    return precipPipeline_ != nullptr;
}

void AtmospherePass::reset() {
    hasCloudField_ = false;
}

void AtmospherePass::destroy(SDL_GPUDevice* device) {
    if (!device) return;
    if (cloudPipeline_) { SDL_ReleaseGPUGraphicsPipeline(device, cloudPipeline_); cloudPipeline_ = nullptr; }
    if (fogPipeline_) { SDL_ReleaseGPUGraphicsPipeline(device, fogPipeline_); fogPipeline_ = nullptr; }
    if (precipPipeline_) { SDL_ReleaseGPUGraphicsPipeline(device, precipPipeline_); precipPipeline_ = nullptr; }
    if (cloudFieldTex_) { SDL_ReleaseGPUTexture(device, cloudFieldTex_); cloudFieldTex_ = nullptr; }
}

void AtmospherePass::syncCloudField(SDL_GPUDevice* device, const derivean::Frame& frame) {
    if (!frame.clouds) return;
    const auto& cf = frame.clouds->field;
    const int n = cf.size;
    if (n <= 0) return;

    const size_t total = size_t(n) * size_t(n);
    std::vector<uint8_t> rgba(total * 4u, 0);
    const auto& b0 = cf.band[0].cover;
    const auto& b1 = cf.band[1].cover;
    const auto& b2 = cf.band[2].cover;
    const auto& heap = cf.heaping;

    for (size_t i = 0; i < total; ++i) {
        rgba[i * 4 + 0] = (i < b0.size()) ? toU8(b0[i]) : 0;
        rgba[i * 4 + 1] = (i < b1.size()) ? toU8(b1[i]) : 0;
        rgba[i * 4 + 2] = (i < b2.size()) ? toU8(b2[i]) : 0;
        rgba[i * 4 + 3] = (i < heap.size()) ? toU8(heap[i]) : 0;
    }

    SDL_GPUTexture* next = createTextureRgba8(device, rgba.data(), uint32_t(n), uint32_t(n), false);
    if (next) {
        if (cloudFieldTex_) SDL_ReleaseGPUTexture(device, cloudFieldTex_);
        cloudFieldTex_ = next;
        hasCloudField_ = true;
        fieldOriginX_ = float(frame.clouds->origin[0]);
        fieldOriginZ_ = float(frame.clouds->origin[1]);
        fieldSpan_ = float(std::max(cf.span, 1000.0));
    }
}

void AtmospherePass::drawHalfResAtmosphere(SDL_GPUCommandBuffer* cmd, const GpuContext& gpu,
                                           const derivean::Frame& frame, const CameraMatrices& cam,
                                           const SkyUniforms& sky, float elapsedSec) {
    ++frameIdx_;
    const float cover = float(std::clamp(frame.weather.cloudCover, 0.0, 1.0));
    const float windX = float(frame.weather.windX);
    const float windZ = float(frame.weather.windZ);

    // 1. Half-res 3D Volumetric Clouds pass.
    {
        SDL_GPUColorTargetInfo target{};
        target.texture = gpu.cloudColor();
        target.load_op = SDL_GPU_LOADOP_DONT_CARE;
        target.store_op = SDL_GPU_STOREOP_STORE;

        SDL_GPURenderPass* pass = SDL_BeginGPURenderPass(cmd, &target, 1, nullptr);
        SDL_BindGPUGraphicsPipeline(pass, cloudPipeline_);

        CloudVertUniforms cv{cam.invViewProjRotOnly};
        CloudFragUniforms cf{};
        cf.eyeWorldAndTime = glm::vec4(float(frame.eye[0]), float(frame.eye[1]), float(frame.eye[2]), elapsedSec);
        cf.fieldOriginAndSpan = glm::vec4(fieldOriginX_, fieldOriginZ_, fieldSpan_, hasCloudField_ ? 1.0f : 0.0f);
        cf.bandLow = glm::vec4(1250.0f, 2550.0f, std::clamp(cover * 0.92f, 0.08f, 0.95f), windX);
        cf.bandMid = glm::vec4(3800.0f, 5100.0f, std::clamp(cover * 0.65f, 0.04f, 0.85f), windZ);
        cf.bandHigh = glm::vec4(8600.0f, 9900.0f, std::clamp(0.22f + cover * 0.55f, 0.12f, 0.85f), 0.45f);
        cf.cameraParams = glm::vec4(cam.nearPlane, cam.tanHalfFovY, cam.aspect, float(frameIdx_));
        cf.camForward = glm::vec4(cam.forward, 0.0f);
        cf.invViewProj = cam.invViewProjRotOnly;

        SDL_PushGPUVertexUniformData(cmd, 0, &cv, sizeof(cv));
        SDL_PushGPUFragmentUniformData(cmd, 0, &cf, sizeof(cf));
        SDL_PushGPUFragmentUniformData(cmd, 1, &sky, sizeof(sky));

        SDL_GPUTextureSamplerBinding tex[2] = {
            {cloudFieldTex_, gpu.linearWrap()},
            {gpu.sceneDepth(), gpu.nearestClamp()},
        };
        SDL_BindGPUFragmentSamplers(pass, 0, tex, 2);
        SDL_DrawGPUPrimitives(pass, 3, 1, 0, 0);
        SDL_EndGPURenderPass(pass);
    }

    // 2. Half-res Heterogeneous Wispy Valley Fog & Rainbow pass.
    {
        SDL_GPUColorTargetInfo target{};
        target.texture = gpu.fogColor();
        target.load_op = SDL_GPU_LOADOP_DONT_CARE;
        target.store_op = SDL_GPU_STOREOP_STORE;

        SDL_GPURenderPass* pass = SDL_BeginGPURenderPass(cmd, &target, 1, nullptr);
        SDL_BindGPUGraphicsPipeline(pass, fogPipeline_);

        CloudVertUniforms fv{cam.invViewProjRotOnly};
        const float hum = float(std::clamp(frame.weather.humidity, 0.0, 1.0));
        const float rainNorm = float(std::clamp(frame.weather.rain / 6.0, 0.0, 1.0));
        const float mistDrive = std::clamp((hum - 0.52f) / 0.42f, 0.0f, 1.0f);
        const float fogDensity = (mistDrive * mistDrive * 0.00055f) + rainNorm * 0.00042f;
        const float baseH = float(frame.ground.value_or(frame.sphere.seaLevel)) - 6.0f;

        FogFragUniforms ff{};
        ff.eyeWorldAndTime = glm::vec4(float(frame.eye[0]), float(frame.eye[1]), float(frame.eye[2]), elapsedSec);
        ff.fogParams = glm::vec4(fogDensity, 55.0f + rainNorm * 65.0f, baseH, cam.nearPlane);
        ff.weatherParams = glm::vec4(rainNorm, hum, windX, windZ);
        ff.camForward = glm::vec4(cam.forward, 0.0f);

        SDL_PushGPUVertexUniformData(cmd, 0, &fv, sizeof(fv));
        SDL_PushGPUFragmentUniformData(cmd, 0, &ff, sizeof(ff));
        SDL_PushGPUFragmentUniformData(cmd, 1, &sky, sizeof(sky));

        SDL_GPUTextureSamplerBinding tex[1] = {
            {gpu.sceneDepth(), gpu.nearestClamp()},
        };
        SDL_BindGPUFragmentSamplers(pass, 0, tex, 1);
        SDL_DrawGPUPrimitives(pass, 3, 1, 0, 0);
        SDL_EndGPURenderPass(pass);
    }
}

void AtmospherePass::drawPrecipitation(SDL_GPUCommandBuffer* cmd, SDL_GPURenderPass* pass,
                                       const derivean::Frame& frame, const CameraMatrices& cam,
                                       const SkyUniforms& sky, float elapsedSec) {
    const float rainRate = float(std::clamp(frame.weather.rain / 4.5, 0.0, 1.0));
    const float snowRate = float(std::clamp(frame.weather.snow / 2.5, 0.0, 1.0));
    if (rainRate <= 0.01f && snowRate <= 0.01f) return;

    SDL_BindGPUGraphicsPipeline(pass, precipPipeline_);
    PrecipUniforms pu{};
    pu.viewProj = cam.viewProj;
    pu.eyeAndTime = glm::vec4(cam.eyeRender, elapsedSec);
    pu.camRightAndBox = glm::vec4(cam.right, 16.0f);
    pu.windAndRates = glm::vec4(float(frame.weather.windX), float(frame.weather.windZ), rainRate, snowRate);

    SDL_PushGPUVertexUniformData(cmd, 0, &pu, sizeof(pu));
    SDL_PushGPUFragmentUniformData(cmd, 0, &sky, sizeof(sky));
    constexpr uint32_t kDropCount = 1400;
    SDL_DrawGPUPrimitives(pass, kDropCount * 6u, 1, 0, 0);
}

} // namespace derivean::render
