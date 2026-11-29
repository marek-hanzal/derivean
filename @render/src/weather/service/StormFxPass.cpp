// Cohesive GPU storm effects pass (~300 lines). It owns the lightning, tornado, and volcano pipelines.
#include "weather/service/StormFxPass.hpp"
#include "weather/fn/VolcanoFx.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::render {
namespace {

struct alignas(16) LightningVertUniforms {
    glm::mat4 viewProj{1.0f};
    glm::vec4 eyeRender{};
    std::array<LightningSegGpu, MaxLightningSegmentsGpu> segs{};
};

struct alignas(16) TornadoVertUniforms {
    glm::mat4 invViewProj{1.0f};
};

struct alignas(16) TornadoFragUniforms {
    CloudSkyGpu sky{};
    glm::vec4 eyeRenderAndClouds{};
    glm::vec4 camForwardAndNear{};
    glm::vec4 basePosAndBoundR{};
    glm::vec4 funnelMeta{};
    glm::vec4 spinMeta{};
    glm::vec4 lifeMeta{};
    glm::vec4 tornadoVortex{};
    glm::vec4 skySide{};
    glm::vec4 groundAmbient{};
};

struct alignas(16) VolcanoPlumeFragUniforms {
    CloudSkyGpu sky{};
    glm::vec4 eyeAndClouds{};
    glm::vec4 camAndTime{};
    glm::vec4 flash{};
};

static_assert(sizeof(LightningVertUniforms) <= 4096, "LightningVertUniforms must fit Metal 4 KB push-constant limit");
static_assert(sizeof(TornadoFragUniforms) <= 4096, "TornadoFragUniforms must fit Metal 4 KB push-constant limit");
static_assert(sizeof(VolcanoPlumeFragUniforms) <= 4096, "VolcanoPlumeFragUniforms must fit Metal 4 KB push-constant limit");

} // namespace

bool StormFxPass::init(GpuContext& gpu) {
    SDL_GPUDevice* dev = gpu.device();

    // 1. 3D Additive HDR Lightning pipeline (depth-tested against reversed-Z terrain).
    {
        SDL_GPUShader* vs = loadEmbeddedShader(dev, {"shader/fx/Lightning.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 0, 1});
        SDL_GPUShader* fs = loadEmbeddedShader(dev, {"shader/fx/Lightning.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 0, 0, 0, 1});
        if (!vs || !fs) {
            if (vs) SDL_ReleaseGPUShader(dev, vs);
            if (fs) SDL_ReleaseGPUShader(dev, fs);
            return false;
        }
        SDL_GPUColorTargetDescription target{};
        target.format = gpu.hdrFormat();
        target.blend_state.enable_blend = true;
        target.blend_state.src_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
        target.blend_state.dst_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
        target.blend_state.color_blend_op = SDL_GPU_BLENDOP_ADD;
        target.blend_state.src_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
        target.blend_state.dst_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
        target.blend_state.alpha_blend_op = SDL_GPU_BLENDOP_ADD;

        SDL_GPUGraphicsPipelineCreateInfo info{};
        info.vertex_shader = vs;
        info.fragment_shader = fs;
        info.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
        info.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
        info.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
        info.depth_stencil_state.enable_depth_test = true;
        info.depth_stencil_state.enable_depth_write = false;
        info.depth_stencil_state.compare_op = SDL_GPU_COMPAREOP_GREATER_OR_EQUAL;
        info.target_info.color_target_descriptions = &target;
        info.target_info.num_color_targets = 1;
        info.target_info.depth_stencil_format = gpu.depthFormat();
        info.target_info.has_depth_stencil_target = true;

        lightningPipeline_ = SDL_CreateGPUGraphicsPipeline(dev, &info);
        SDL_ReleaseGPUShader(dev, vs);
        SDL_ReleaseGPUShader(dev, fs);
    }

    // 2. Half-res 3D Volumetric Supercell Tornado raymarch pipeline (outputs into gpu.fogColor()).
    {
        SDL_GPUShader* vs = loadEmbeddedShader(dev, {"shader/clouds/Clouds.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 0, 1});
        SDL_GPUShader* fs = loadEmbeddedShader(dev, {"shader/fx/Tornado.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 5, 0, 0, 2});
        if (!vs || !fs) {
            if (vs) SDL_ReleaseGPUShader(dev, vs);
            if (fs) SDL_ReleaseGPUShader(dev, fs);
            destroy(dev);
            return false;
        }
        SDL_GPUColorTargetDescription target{};
        target.format = gpu.hdrFormat();

        SDL_GPUGraphicsPipelineCreateInfo info{};
        info.vertex_shader = vs;
        info.fragment_shader = fs;
        info.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
        info.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
        info.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
        info.target_info.color_target_descriptions = &target;
        info.target_info.num_color_targets = 1;

        tornadoPipeline_ = SDL_CreateGPUGraphicsPipeline(dev, &info);
        SDL_ReleaseGPUShader(dev, vs);
        SDL_ReleaseGPUShader(dev, fs);
    }

    // 3. Half-res 3D Volumetric Plinian Volcanic Eruption Column pipelines (opaque + premultiplied alpha-over blend).
    {
        SDL_GPUShader* vs = loadEmbeddedShader(dev, {"shader/clouds/Clouds.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 0, 1});
        SDL_GPUShader* fs = loadEmbeddedShader(dev, {"shader/fx/VolcanoPlume.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 6, 0, 0, 2});
        if (!vs || !fs) {
            if (vs) SDL_ReleaseGPUShader(dev, vs);
            if (fs) SDL_ReleaseGPUShader(dev, fs);
            destroy(dev);
            return false;
        }
        SDL_GPUColorTargetDescription target{};
        target.format = gpu.hdrFormat();

        SDL_GPUGraphicsPipelineCreateInfo info{};
        info.vertex_shader = vs;
        info.fragment_shader = fs;
        info.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
        info.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
        info.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
        info.target_info.color_target_descriptions = &target;
        info.target_info.num_color_targets = 1;
        volcanoPipeline_ = SDL_CreateGPUGraphicsPipeline(dev, &info);

        // Premultiplied UNDER blend so distant volcano composites behind a nearby tornado already in gpu.fogColor():
        // out.rgb = dst.rgb + dst.a * src.rgb; out.a = dst.a * src.a.
        target.blend_state.enable_blend = true;
        target.blend_state.src_color_blendfactor = SDL_GPU_BLENDFACTOR_DST_ALPHA;
        target.blend_state.dst_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
        target.blend_state.color_blend_op = SDL_GPU_BLENDOP_ADD;
        target.blend_state.src_alpha_blendfactor = SDL_GPU_BLENDFACTOR_DST_ALPHA;
        target.blend_state.dst_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ZERO;
        target.blend_state.alpha_blend_op = SDL_GPU_BLENDOP_ADD;
        volcanoBlendPipeline_ = SDL_CreateGPUGraphicsPipeline(dev, &info);

        SDL_ReleaseGPUShader(dev, vs);
        SDL_ReleaseGPUShader(dev, fs);
    }

    if (!lightningPipeline_ || !tornadoPipeline_ || !volcanoPipeline_ || !volcanoBlendPipeline_) {
        std::fprintf(stderr, "[weather] Failed to create StormFx pipelines: %s\n", SDL_GetError());
        destroy(dev);
        return false;
    }
    return true;
}

void StormFxPass::reset() {
    state_.bolts.clear();
    lastOut_ = {};
}

void StormFxPass::destroy(SDL_GPUDevice* device) {
    if (!device) return;
    if (lightningPipeline_) { SDL_ReleaseGPUGraphicsPipeline(device, lightningPipeline_); lightningPipeline_ = nullptr; }
    if (tornadoPipeline_) { SDL_ReleaseGPUGraphicsPipeline(device, tornadoPipeline_); tornadoPipeline_ = nullptr; }
    if (volcanoPipeline_) { SDL_ReleaseGPUGraphicsPipeline(device, volcanoPipeline_); volcanoPipeline_ = nullptr; }
    if (volcanoBlendPipeline_) { SDL_ReleaseGPUGraphicsPipeline(device, volcanoBlendPipeline_); volcanoBlendPipeline_ = nullptr; }
    reset();
}

const LightningFrameOutput& StormFxPass::step(const derivean::Frame& frame,
                                              const std::array<double, 3>& renderOrigin, float dt) {
    lastOut_ = stepLightning(state_, frame, renderOrigin, dt);
    return lastOut_;
}

void StormFxPass::drawLightning(SDL_GPUCommandBuffer* cmd, SDL_GPURenderPass* pass,
                                const CameraMatrices& cam, const SkyUniforms& sky) const {
    if (!lightningPipeline_ || lastOut_.segmentCount == 0 || sky.sunDiscAndPlain.w > 0.5f) return;

    LightningVertUniforms lu{};
    lu.viewProj = cam.viewProj;
    lu.eyeRender = glm::vec4(cam.eyeRender, 0.0f);
    lu.segs = lastOut_.segments;

    SDL_BindGPUGraphicsPipeline(pass, lightningPipeline_);
    SDL_PushGPUVertexUniformData(cmd, 0, &lu, sizeof(lu));
    SDL_PushGPUFragmentUniformData(cmd, 0, &sky, sizeof(sky));
    SDL_DrawGPUPrimitives(pass, lastOut_.segmentCount * 6u, 1, 0, 0);
}

bool StormFxPass::drawTornado(SDL_GPUCommandBuffer* cmd, const GpuContext& gpu,
                              const derivean::Frame& frame, const CameraMatrices& cam,
                              const SkyUniforms& sky, const CloudSkyGpu& cloudSky,
                              bool cloudsActive, float elapsedSec,
                              SDL_GPUTexture* bandsTex, SDL_GPUTexture* shapesTex,
                              SDL_GPUTexture* detailsTex, SDL_GPUTexture* levelsTex) const {
    const double strength = frame.storm.tornadoStrength;
    if (!tornadoPipeline_ || strength <= 0.01 || sky.sunDiscAndPlain.w > 0.5f) return false;

    const float baseR = float(std::clamp(frame.storm.tornadoRadius, 16.0, 260.0));
    const float boundR = std::max(baseR * 6.5f, 340.0f);
    // Anchor funnel top into the low cloud deck base when active, otherwise ~1,550 m supercell wall-cloud base.
    const float lowBaseAgl = (cloudsActive && cloudSky.range[0].z > 0.5f)
        ? std::max(950.0f, cloudSky.range[0].x - float(frame.storm.tornadoPos[1]) + 280.0f)
        : 1550.0f;
    const float height = std::clamp(lowBaseAgl, 1050.0f, 2600.0f);
    const float tipNorm = std::clamp(baseR / boundR, 0.04f, 0.36f);
    const float spinSign = (frame.storm.vorticity < 0.0) ? -1.0f : 1.0f;
    const float touchdown = float(std::clamp(frame.storm.tornadoTouchdown, 0.0, 1.0));
    const float ropeOut = float(std::clamp(frame.storm.tornadoRopeOut, 0.0, 1.0));
    const float groundContact = std::clamp((touchdown - 0.50f) / 0.45f, 0.0f, 1.0f) * (1.0f - 0.72f * ropeOut);

    const glm::vec3 baseRender(
        float(frame.storm.tornadoPos[0] - cam.renderOrigin[0]),
        float(frame.storm.tornadoPos[1] - cam.renderOrigin[1]) - 12.0f,
        float(frame.storm.tornadoPos[2] - cam.renderOrigin[2]));

    SDL_GPUColorTargetInfo target{};
    target.texture = gpu.fogColor();
    target.load_op = SDL_GPU_LOADOP_DONT_CARE;
    target.store_op = SDL_GPU_STOREOP_STORE;

    SDL_GPURenderPass* pass = SDL_BeginGPURenderPass(cmd, &target, 1, nullptr);
    SDL_BindGPUGraphicsPipeline(pass, tornadoPipeline_);

    TornadoVertUniforms tv{cam.invViewProjRotOnly};
    TornadoFragUniforms tf{};
    tf.sky = cloudSky;
    tf.eyeRenderAndClouds = glm::vec4(cam.eyeRender, cloudsActive ? 1.0f : 0.0f);
    tf.camForwardAndNear = glm::vec4(cam.forward, cam.nearPlane);
    tf.basePosAndBoundR = glm::vec4(baseRender, boundR);
    tf.funnelMeta = glm::vec4(height, tipNorm, float(strength), 0.0f);
    tf.spinMeta = glm::vec4(elapsedSec, spinSign, std::min(lastOut_.cloudFlashPos.w, 1.6f),
                            float(std::clamp(frame.storm.dustStorm, 0.0, 1.0)));
    tf.lifeMeta = glm::vec4(touchdown, ropeOut, groundContact, 0.0f);
    tf.tornadoVortex = glm::vec4(baseRender.x, elapsedSec, baseRender.z, float(strength) * spinSign);
    tf.skySide = glm::vec4(glm::vec3(sky.skySideAndTime), 0.0f);
    tf.groundAmbient = glm::vec4(glm::vec3(sky.groundLightAndVeil), 0.0f);

    SDL_PushGPUVertexUniformData(cmd, 0, &tv, sizeof(tv));
    SDL_PushGPUFragmentUniformData(cmd, 0, &tf, sizeof(tf));
    SDL_PushGPUFragmentUniformData(cmd, 1, &sky, sizeof(sky));

    SDL_GPUTextureSamplerBinding tex[5] = {
        {bandsTex, gpu.nearestClamp()},
        {shapesTex, gpu.linearWrap()},
        {detailsTex, gpu.linearWrap()},
        {levelsTex, gpu.linearClamp()},
        {gpu.depthHalf(), gpu.nearestClamp()},
    };
    SDL_BindGPUFragmentSamplers(pass, 0, tex, 5);
    SDL_DrawGPUPrimitives(pass, 3, 1, 0, 0);
    SDL_EndGPURenderPass(pass);
    return true;
}

bool StormFxPass::drawVolcanoPlume(SDL_GPUCommandBuffer* cmd, const GpuContext& gpu,
                                   const CameraMatrices& cam, const SkyUniforms& sky, const CloudSkyGpu& cloudSky,
                                   bool cloudsActive, float elapsedSec, bool blendUnder,
                                   SDL_GPUTexture* bandsTex, SDL_GPUTexture* shapesTex,
                                   SDL_GPUTexture* detailsTex, SDL_GPUTexture* levelsTex,
                                   SDL_GPUTexture* cloudColor) const {
    const auto& volcano = sky.volcano;
    if (volcano.column.y <= 0.001f && glm::max(volcano.optics.y, volcano.optics.w) <= 0.001f
        && volcano.blast.y <= 0.001f) return false;
    SDL_GPUGraphicsPipeline* pipe = blendUnder ? volcanoBlendPipeline_ : volcanoPipeline_;
    if (!pipe) return false;
    const auto rect = volcanoScissor(volcano, cam, sky.skyGlowAndRadius.w, int(gpu.halfWidth()), int(gpu.halfHeight()));
    if (!rect) return false;

    SDL_GPUColorTargetInfo target{};
    target.texture = gpu.fogColor();
    target.load_op = blendUnder ? SDL_GPU_LOADOP_LOAD : SDL_GPU_LOADOP_CLEAR;
    target.clear_color = {0.0f, 0.0f, 0.0f, 1.0f};
    target.store_op = SDL_GPU_STOREOP_STORE;

    SDL_GPURenderPass* pass = SDL_BeginGPURenderPass(cmd, &target, 1, nullptr);
    SDL_BindGPUGraphicsPipeline(pass, pipe);
    SDL_SetGPUScissor(pass, &*rect);

    const TornadoVertUniforms tv{cam.invViewProjRotOnly};
    VolcanoPlumeFragUniforms vf{
        cloudSky, glm::vec4(cam.eyeRender, cloudsActive ? 1.0f : 0.0f),
        glm::vec4(cam.forward, elapsedSec), lastOut_.cloudFlashPos,
    };
    vf.sky.steerDatum.z = float(cam.renderOrigin[1]);
    SDL_PushGPUVertexUniformData(cmd, 0, &tv, sizeof(tv));
    SDL_PushGPUFragmentUniformData(cmd, 0, &vf, sizeof(vf));
    SDL_PushGPUFragmentUniformData(cmd, 1, &sky, sizeof(sky));

    SDL_GPUTextureSamplerBinding tex[6] = {
        {bandsTex, gpu.nearestClamp()},
        {shapesTex, gpu.linearWrap()},
        {detailsTex, gpu.linearWrap()},
        {levelsTex, gpu.linearClamp()},
        {gpu.depthHalf(), gpu.nearestClamp()},
        {cloudColor, gpu.linearClamp()},
    };
    SDL_BindGPUFragmentSamplers(pass, 0, tex, 6);
    SDL_DrawGPUPrimitives(pass, 3, 1, 0, 0);
    SDL_EndGPURenderPass(pass);
    return true;
}

} // namespace derivean::render
