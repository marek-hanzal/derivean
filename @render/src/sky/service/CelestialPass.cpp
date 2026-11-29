#include "sky/service/CelestialPass.hpp"

#include <cstdio>

namespace derivean::render {
namespace {

struct alignas(16) PlanetVertUniforms {
    glm::mat4 viewProj{1.0f};
    glm::vec4 viewportAndScale{};
    std::array<PlanetGpuData, MaxPlanetsGpu> planets{};
};

struct alignas(16) CometVertUniforms {
    glm::mat4 viewProj{1.0f};
    std::array<CometRibbonGpuData, MaxCometRibbonsGpu> ribbons{};
};

struct alignas(16) MeteorVertUniforms {
    glm::mat4 viewProj{1.0f};
    std::array<MeteorStreakGpuData, MaxMeteorsGpu> streaks{};
};

static_assert(sizeof(PlanetVertUniforms) <= 4096, "PlanetVertUniforms must fit Metal 4 KB push-constant limit");
static_assert(sizeof(CometVertUniforms) <= 4096, "CometVertUniforms must fit Metal 4 KB push-constant limit");
static_assert(sizeof(MeteorVertUniforms) <= 4096, "MeteorVertUniforms must fit Metal 4 KB push-constant limit");

SDL_GPUGraphicsPipeline* buildAdditiveSkyPipeline(GpuContext& gpu, const ShaderMeta& vsMeta, const ShaderMeta& fsMeta) {
    SDL_GPUDevice* dev = gpu.device();
    SDL_GPUShader* vs = loadEmbeddedShader(dev, vsMeta);
    SDL_GPUShader* fs = loadEmbeddedShader(dev, fsMeta);
    if (!vs || !fs) {
        if (vs) SDL_ReleaseGPUShader(dev, vs);
        if (fs) SDL_ReleaseGPUShader(dev, fs);
        return nullptr;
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

    SDL_GPUGraphicsPipelineCreateInfo p{};
    p.vertex_shader = vs;
    p.fragment_shader = fs;
    p.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
    p.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
    p.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
    p.depth_stencil_state.enable_depth_test = true;
    p.depth_stencil_state.enable_depth_write = false;
    p.depth_stencil_state.compare_op = SDL_GPU_COMPAREOP_GREATER_OR_EQUAL;
    p.target_info.color_target_descriptions = &target;
    p.target_info.num_color_targets = 1;
    p.target_info.depth_stencil_format = gpu.depthFormat();
    p.target_info.has_depth_stencil_target = true;

    SDL_GPUGraphicsPipeline* pipe = SDL_CreateGPUGraphicsPipeline(dev, &p);
    SDL_ReleaseGPUShader(dev, vs);
    SDL_ReleaseGPUShader(dev, fs);
    return pipe;
}

} // namespace

bool CelestialPass::init(GpuContext& gpu) {
    planetPipeline_ = buildAdditiveSkyPipeline(
        gpu,
        {"shader/sky/Planets.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 0, 1},
        {"shader/sky/Planets.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 0, 0, 0, 1});
    cometPipeline_ = buildAdditiveSkyPipeline(
        gpu,
        {"shader/sky/Comets.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 0, 1},
        {"shader/sky/Comets.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 0, 0, 0, 1});
    meteorPipeline_ = buildAdditiveSkyPipeline(
        gpu,
        {"shader/sky/Meteors.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 0, 1},
        {"shader/sky/Meteors.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 0, 0, 0, 1});
    if (!planetPipeline_ || !cometPipeline_ || !meteorPipeline_) {
        std::fprintf(stderr, "[sky] Failed to create celestial FX pipelines: %s\n", SDL_GetError());
        destroy(gpu.device());
        return false;
    }
    return true;
}

void CelestialPass::reset() {
    meteors_.active.clear();
    planetCount_ = 0;
    cometCount_ = 0;
    meteorCount_ = 0;
}

void CelestialPass::destroy(SDL_GPUDevice* device) {
    if (!device) return;
    auto rel = [&](SDL_GPUGraphicsPipeline*& p) {
        if (p) { SDL_ReleaseGPUGraphicsPipeline(device, p); p = nullptr; }
    };
    rel(planetPipeline_);
    rel(cometPipeline_);
    rel(meteorPipeline_);
    reset();
}

std::optional<TransientSkyLight> CelestialPass::update(const derivean::Frame& frame, float skyBrightness, float dt) {
    if (frame.sphere.recentered || frame.timeJumped) {
        meteors_.active.clear();
    }
    planetCount_ = packPlanets(frame.celestial, planetData_);
    cometCount_ = packComets(frame.celestial, cometData_);
    std::optional<TransientSkyLight> fireball;
    meteorCount_ = stepMeteors(meteors_, frame.celestial, skyBrightness, dt, meteorData_, fireball);
    return fireball;
}

void CelestialPass::draw(SDL_GPUCommandBuffer* cmd, SDL_GPURenderPass* pass, const GpuContext& gpu,
                         const CameraMatrices& cam, const SkyUniforms& sky, float pixelScale) const {
    if (sky.sunDiscAndPlain.w > 0.5f) return;

    // 1. Major planets (Mercury..Neptune) — Venus/Jupiter remain visible in twilight.
    if (planetPipeline_ && planetCount_ > 0) {
        PlanetVertUniforms pv{};
        pv.viewProj = cam.viewProjRotOnly;
        pv.viewportAndScale = glm::vec4(float(gpu.width()), float(gpu.height()), cam.tanHalfFovY, pixelScale);
        pv.planets = planetData_;
        SDL_BindGPUGraphicsPipeline(pass, planetPipeline_);
        SDL_PushGPUVertexUniformData(cmd, 0, &pv, sizeof(pv));
        SDL_PushGPUFragmentUniformData(cmd, 0, &sky, sizeof(sky));
        SDL_DrawGPUPrimitives(pass, planetCount_ * 6u, 1, 0, 0);
    }

    // 2. Periodic & statistical long-period comets (coma + blue CO+ ion tail + warm dust tail).
    const float skyBright = sky.skyAntiAndBright.w * sky.skyZenithAndScale.w;
    if (cometPipeline_ && cometCount_ > 0 && skyBright < 0.28f) {
        CometVertUniforms cv{};
        cv.viewProj = cam.viewProjRotOnly;
        cv.ribbons = cometData_;
        SDL_BindGPUGraphicsPipeline(pass, cometPipeline_);
        SDL_PushGPUVertexUniformData(cmd, 0, &cv, sizeof(cv));
        SDL_PushGPUFragmentUniformData(cmd, 0, &sky, sizeof(sky));
        SDL_DrawGPUPrimitives(pass, cometCount_ * 6u, 1, 0, 0);
    }

    // 3. Active IMO shower & sporadic meteor streaks / fireballs.
    if (meteorPipeline_ && meteorCount_ > 0) {
        MeteorVertUniforms mv{};
        mv.viewProj = cam.viewProjRotOnly;
        mv.streaks = meteorData_;
        SDL_BindGPUGraphicsPipeline(pass, meteorPipeline_);
        SDL_PushGPUVertexUniformData(cmd, 0, &mv, sizeof(mv));
        SDL_PushGPUFragmentUniformData(cmd, 0, &sky, sizeof(sky));
        SDL_DrawGPUPrimitives(pass, meteorCount_ * 6u, 1, 0, 0);
    }
}

} // namespace derivean::render
