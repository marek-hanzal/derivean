#include "sky/service/SkyRenderer.hpp"
#include "resource/fn/Resources.hpp"
#include "sky/fn/SkyLight.hpp"

#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>

namespace derivean::render {
namespace {

uint16_t readU16LE(const uint8_t* p) {
    return uint16_t(p[0]) | (uint16_t(p[1]) << 8);
}

int16_t readI16LE(const uint8_t* p) {
    return static_cast<int16_t>(readU16LE(p));
}

SDL_GPUTexture* makeFallbackTexture(SDL_GPUDevice* device) {
    const uint8_t px[4] = {0, 0, 0, 255};
    return createTextureRgba8(device, px, 1, 1, false);
}

} // namespace

bool SkyRenderer::init(GpuContext& gpu) {
    SDL_GPUDevice* dev = gpu.device();

    // 1. Sky dome pipeline (depth == 0.0 in reversed-Z -> full hardware Early-Z sky rejection behind terrain).
    SDL_GPUShader* skyVs = loadEmbeddedShader(dev, {"shader/sky/Sky.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 0, 1});
    SDL_GPUShader* skyFs = loadEmbeddedShader(dev, {"shader/sky/Sky.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 2, 0, 0, 1});
    if (!skyVs || !skyFs) {
        if (skyVs) SDL_ReleaseGPUShader(dev, skyVs);
        if (skyFs) SDL_ReleaseGPUShader(dev, skyFs);
        return false;
    }

    SDL_GPUColorTargetDescription hdrTarget{};
    hdrTarget.format = gpu.hdrFormat();

    SDL_GPUGraphicsPipelineCreateInfo sp{};
    sp.vertex_shader = skyVs;
    sp.fragment_shader = skyFs;
    sp.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
    sp.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
    sp.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
    sp.depth_stencil_state.enable_depth_test = true;
    sp.depth_stencil_state.enable_depth_write = false;
    sp.depth_stencil_state.compare_op = SDL_GPU_COMPAREOP_GREATER_OR_EQUAL;
    sp.target_info.color_target_descriptions = &hdrTarget;
    sp.target_info.num_color_targets = 1;
    sp.target_info.depth_stencil_format = gpu.depthFormat();
    sp.target_info.has_depth_stencil_target = true;

    skyPipeline_ = SDL_CreateGPUGraphicsPipeline(dev, &sp);
    SDL_ReleaseGPUShader(dev, skyVs);
    SDL_ReleaseGPUShader(dev, skyFs);
    if (!skyPipeline_) {
        std::fprintf(stderr, "[sky] Failed to create skyPipeline: %s\n", SDL_GetError());
        return false;
    }

    // 2. BSC5 9,096 star field pipeline (additive over sky dome at depth == 0.0).
    SDL_GPUShader* starVs = loadEmbeddedShader(dev, {"shader/sky/Stars.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 1, 1});
    SDL_GPUShader* starFs = loadEmbeddedShader(dev, {"shader/sky/Stars.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 0, 0, 0, 1});
    if (!starVs || !starFs) {
        if (starVs) SDL_ReleaseGPUShader(dev, starVs);
        if (starFs) SDL_ReleaseGPUShader(dev, starFs);
        return false;
    }

    SDL_GPUColorTargetDescription starTarget{};
    starTarget.format = gpu.hdrFormat();
    starTarget.blend_state.enable_blend = true;
    starTarget.blend_state.src_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
    starTarget.blend_state.dst_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
    starTarget.blend_state.color_blend_op = SDL_GPU_BLENDOP_ADD;
    starTarget.blend_state.src_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
    starTarget.blend_state.dst_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
    starTarget.blend_state.alpha_blend_op = SDL_GPU_BLENDOP_ADD;

    SDL_GPUGraphicsPipelineCreateInfo stp = sp;
    stp.vertex_shader = starVs;
    stp.fragment_shader = starFs;
    stp.target_info.color_target_descriptions = &starTarget;
    starPipeline_ = SDL_CreateGPUGraphicsPipeline(dev, &stp);
    SDL_ReleaseGPUShader(dev, starVs);
    SDL_ReleaseGPUShader(dev, starFs);
    if (!starPipeline_) {
        std::fprintf(stderr, "[sky] Failed to create starPipeline: %s\n", SDL_GetError());
        return false;
    }

    // 3. Load embedded 8K Milky Way (WebP) & Moon (JPG) directly from binary memory.
    milkyWayTex_ = loadEmbeddedTexture(dev, "assets/milkyway.webp", true);
    if (!milkyWayTex_) milkyWayTex_ = makeFallbackTexture(dev);
    moonTex_ = loadEmbeddedTexture(dev, "assets/moon.jpg", true);
    if (!moonTex_) moonTex_ = makeFallbackTexture(dev);

    // 4. Decode embedded Yale Bright Star Catalogue (9,096 J2000 stars) into GPU storage buffer.
    const ResourceView bsc = getResource("assets/bsc5.bin");
    if (!bsc.empty()) {
        const size_t count = bsc.size / 8;
        std::vector<StarGpuData> stars(count);
        constexpr double twoPi = 6.28318530717958647692;
        constexpr double halfPi = 1.57079632679489661923;
        for (size_t i = 0; i < count; ++i) {
            const uint8_t* p = bsc.data + i * 8;
            const double ra = (double(readU16LE(p)) / 65535.0) * twoPi;
            const double dec = (double(readI16LE(p + 2)) / 32767.0) * halfPi;
            const float vmag = float(readI16LE(p + 4)) * 0.01f;
            const float bv = float(readI16LE(p + 6)) * 0.01f;
            const double cd = std::cos(dec);
            const glm::vec3 dir(float(cd * std::cos(ra)), float(cd * std::sin(ra)), float(std::sin(dec)));
            const glm::vec3 col = bvToLinearRgb(bv);
            stars[i].dirAndMag = glm::vec4(dir, vmag);
            stars[i].colorAndSeed = glm::vec4(col, float((i * 131u) % 997u) * 0.0063f);
        }
        starCount_ = uint32_t(count);
        starBuffer_ = createBufferWithData(dev, SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
                                           stars.data(), uint32_t(stars.size() * sizeof(StarGpuData)));
    }
    return true;
}

void SkyRenderer::destroy(SDL_GPUDevice* device) {
    if (!device) return;
    if (skyPipeline_) { SDL_ReleaseGPUGraphicsPipeline(device, skyPipeline_); skyPipeline_ = nullptr; }
    if (starPipeline_) { SDL_ReleaseGPUGraphicsPipeline(device, starPipeline_); starPipeline_ = nullptr; }
    if (milkyWayTex_) { SDL_ReleaseGPUTexture(device, milkyWayTex_); milkyWayTex_ = nullptr; }
    if (moonTex_) { SDL_ReleaseGPUTexture(device, moonTex_); moonTex_ = nullptr; }
    if (starBuffer_) { SDL_ReleaseGPUBuffer(device, starBuffer_); starBuffer_ = nullptr; }
}

void SkyRenderer::draw(SDL_GPUCommandBuffer* cmd, SDL_GPURenderPass* pass, const GpuContext& gpu,
                       const CameraMatrices& cam, const SkyUniforms& sky, float pixelScale) {
    // 1. Sky dome + Sun + Moon + Milky Way + Aurora
    SDL_BindGPUGraphicsPipeline(pass, skyPipeline_);
    SkyVertUniforms sv{cam.invViewProjRotOnly};
    SDL_PushGPUVertexUniformData(cmd, 0, &sv, sizeof(sv));
    SDL_PushGPUFragmentUniformData(cmd, 0, &sky, sizeof(sky));
    SDL_GPUTextureSamplerBinding tex[2] = {
        {milkyWayTex_, gpu.linearWrap()},
        {moonTex_, gpu.linearClamp()},
    };
    SDL_BindGPUFragmentSamplers(pass, 0, tex, 2);
    SDL_DrawGPUPrimitives(pass, 3, 1, 0, 0);

    // 2. 9,096 BSC5 Stars (skipped in plain mode or very bright daylight sky)
    if (starBuffer_ && starCount_ > 0 && sky.sunDiscAndPlain.w < 0.5f && sky.skyAntiAndBright.w < 0.35f) {
        SDL_BindGPUGraphicsPipeline(pass, starPipeline_);
        StarVertUniforms stv{};
        stv.viewProj = cam.viewProjRotOnly;
        stv.viewportAndScale = glm::vec4(float(gpu.width()), float(gpu.height()), cam.tanHalfFovY, pixelScale);
        stv.j2000X = sky.j2000X;
        stv.j2000Y = sky.j2000Y;
        stv.j2000Z = sky.j2000Z;
        SDL_PushGPUVertexUniformData(cmd, 0, &stv, sizeof(stv));
        SDL_PushGPUFragmentUniformData(cmd, 0, &sky, sizeof(sky));
        SDL_BindGPUVertexStorageBuffers(pass, 0, &starBuffer_, 1);
        SDL_DrawGPUPrimitives(pass, starCount_ * 6u, 1, 0, 0);
    }
}

} // namespace derivean::render
