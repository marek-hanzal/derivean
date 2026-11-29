// 258 lines. One GPU lifecycle owns resources, uploads and draws for this frame's projected ground flows.
#include "weather/service/VolcanicFlowPass.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <utility>

namespace derivean::render {
namespace {

struct alignas(16) LavaVertUniforms {
    glm::mat4 viewProj;
    glm::vec4 eyeAndRadius, origin, grain;
};

struct alignas(16) CurrentFragUniforms {
    CloudSkyGpu sky;
    glm::vec4 eyeAndClouds, forwardAndTime, originAndCell, sizeAndReach, grainAndFlow, bounds;
};

glm::vec3 relative(const Position& p, const CameraMatrices& camera) {
    return {float(p[0] - camera.renderOrigin[0]), float(p[1] - camera.renderOrigin[1]),
            float(p[2] - camera.renderOrigin[2])};
}

bool sameFlow(const VolcanicFlowCell& a, const VolcanicFlowCell& b) {
    return a.floor == b.floor && a.kind == b.kind && a.depthM == b.depthM && a.radiusM == b.radiusM
        && a.temperatureK == b.temperatureK && a.velocityX == b.velocityX && a.velocityZ == b.velocityZ
        && a.opticalDepth == b.opticalDepth && a.coreTemperatureK == b.coreTemperatureK
        && a.baseTemperatureK == b.baseTemperatureK;
}

SDL_GPUGraphicsPipeline* pipeline(const GpuContext& gpu, const ShaderMeta& vertex,
                                  const ShaderMeta& fragment, bool depth, bool blend) {
    auto* device = gpu.device();
    auto* vs = loadEmbeddedShader(device, vertex);
    auto* fs = loadEmbeddedShader(device, fragment);
    SDL_GPUGraphicsPipeline* result = nullptr;
    if (vs && fs) {
        SDL_GPUColorTargetDescription target{};
        target.format = gpu.hdrFormat();
        target.blend_state.enable_blend = blend;
        target.blend_state.src_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
        target.blend_state.dst_color_blendfactor = SDL_GPU_BLENDFACTOR_SRC_ALPHA;
        target.blend_state.color_blend_op = SDL_GPU_BLENDOP_ADD;
        target.blend_state.src_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ZERO;
        target.blend_state.dst_alpha_blendfactor = SDL_GPU_BLENDFACTOR_SRC_ALPHA;
        target.blend_state.alpha_blend_op = SDL_GPU_BLENDOP_ADD;
        SDL_GPUGraphicsPipelineCreateInfo info{};
        info.vertex_shader = vs;
        info.fragment_shader = fs;
        info.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
        info.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
        info.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
        info.target_info.color_target_descriptions = &target;
        info.target_info.num_color_targets = 1;
        info.target_info.depth_stencil_format = gpu.depthFormat();
        info.target_info.has_depth_stencil_target = depth;
        info.depth_stencil_state.enable_depth_test = depth;
        info.depth_stencil_state.enable_depth_write = depth;
        info.depth_stencil_state.compare_op = SDL_GPU_COMPAREOP_GREATER_OR_EQUAL;
        result = SDL_CreateGPUGraphicsPipeline(device, &info);
    }
    if (vs) SDL_ReleaseGPUShader(device, vs);
    if (fs) SDL_ReleaseGPUShader(device, fs);
    return result;
}

} // namespace

bool VolcanicFlowPass::init(const GpuContext& gpu) {
    lavaPipeline_ = pipeline(gpu, {"shader/terrain/Lava.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 1, 1},
                             {"shader/terrain/Lava.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 0, 0, 0, 2}, true, false);
    const ShaderMeta vertex{"shader/clouds/Clouds.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 0, 1};
    const ShaderMeta fragment{"shader/fx/PyroclasticCurrent.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 4, 0, 0, 2};
    currentPipeline_ = pipeline(gpu, vertex, fragment, false, false);
    currentBlendPipeline_ = pipeline(gpu, vertex, fragment, false, true);
    constexpr float clear[4]{};
    emptyMelt_ = createTexture2dArrayRgba32f(gpu.device(), clear, 1, 1, 1);
    return lavaPipeline_ && currentPipeline_ && currentBlendPipeline_ && emptyMelt_;
}

void VolcanicFlowPass::reset() {
    lavaLights_.clear();
    previous_.clear();
    lavaCount_ = 0;
    current_.cell = melt_.cell = 0.0f;
}

void VolcanicFlowPass::destroy(SDL_GPUDevice* device) {
    reset();
    if (lavaPipeline_) SDL_ReleaseGPUGraphicsPipeline(device, lavaPipeline_);
    if (currentPipeline_) SDL_ReleaseGPUGraphicsPipeline(device, currentPipeline_);
    if (currentBlendPipeline_) SDL_ReleaseGPUGraphicsPipeline(device, currentBlendPipeline_);
    if (lava_) SDL_ReleaseGPUBuffer(device, lava_);
    if (lavaStage_) SDL_ReleaseGPUTransferBuffer(device, lavaStage_);
    releaseGrid(device, current_);
    releaseGrid(device, melt_);
    if (emptyMelt_) SDL_ReleaseGPUTexture(device, emptyMelt_);
    lavaPipeline_ = currentPipeline_ = currentBlendPipeline_ = nullptr;
    lava_ = nullptr;
    emptyMelt_ = nullptr;
    lavaStage_ = nullptr;
    lavaCapacity_ = 0;
}

bool VolcanicFlowPass::uploadLava(SDL_GPUDevice* device, SDL_GPUCopyPass* copy, const SurfaceFlows& flows) {
    lavaCount_ = 0;
    if (flows.lava.empty()) return true;
    const uint32_t bytes = uint32_t(flows.lava.size() * sizeof(LavaTile));
    if (bytes > lavaCapacity_ || !lava_ || !lavaStage_) {
        if (lava_) SDL_ReleaseGPUBuffer(device, lava_);
        if (lavaStage_) SDL_ReleaseGPUTransferBuffer(device, lavaStage_);
        lavaCapacity_ = std::max(bytes * 2, 4096u);
        const SDL_GPUBufferCreateInfo info{SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ, lavaCapacity_, 0};
        const SDL_GPUTransferBufferCreateInfo stage{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, lavaCapacity_, 0};
        lava_ = SDL_CreateGPUBuffer(device, &info);
        lavaStage_ = SDL_CreateGPUTransferBuffer(device, &stage);
    }
    if (!lava_ || !lavaStage_) return false;
    auto* mapped = SDL_MapGPUTransferBuffer(device, lavaStage_, true);
    if (!mapped) return false;
    std::memcpy(mapped, flows.lava.data(), bytes);
    SDL_UnmapGPUTransferBuffer(device, lavaStage_);
    const SDL_GPUTransferBufferLocation source{lavaStage_, 0};
    const SDL_GPUBufferRegion region{lava_, 0, bytes};
    SDL_UploadToGPUBuffer(copy, &source, &region, true);
    lavaOrigin_ = flows.lavaOrigin;
    lavaCount_ = uint32_t(flows.lava.size());
    return true;
}

void VolcanicFlowPass::releaseGrid(SDL_GPUDevice* device, GridGpu& grid) {
    if (grid.texture) SDL_ReleaseGPUTexture(device, grid.texture);
    if (grid.staging) SDL_ReleaseGPUTransferBuffer(device, grid.staging);
    grid = {};
}

bool VolcanicFlowPass::uploadGrid(SDL_GPUDevice* device, SDL_GPUCopyPass* copy,
                                  const SurfaceGrid& data, GridGpu& grid) {
    grid.cell = 0.0f;
    if (data.pixels.empty()) return true;
    if (!grid.texture || data.width != grid.width || data.height != grid.height) {
        if (grid.texture) SDL_ReleaseGPUTexture(device, grid.texture);
        SDL_GPUTextureCreateInfo info{};
        info.type = SDL_GPU_TEXTURETYPE_2D_ARRAY;
        info.format = SDL_GPU_TEXTUREFORMAT_R32G32B32A32_FLOAT;
        info.usage = SDL_GPU_TEXTUREUSAGE_SAMPLER;
        info.width = data.width;
        info.height = data.height;
        info.layer_count_or_depth = 2;
        info.num_levels = 1;
        info.sample_count = SDL_GPU_SAMPLECOUNT_1;
        grid.texture = SDL_CreateGPUTexture(device, &info);
        grid.width = data.width;
        grid.height = data.height;
    }
    if (!uploadTexture2dArrayRgba32f(device, copy, grid.staging, grid.stagingCapacity, grid.texture,
                                   data.pixels.data(), data.width, data.height, 2)) return false;
    grid.origin = data.origin;
    grid.cell = data.cell;
    grid.low = data.low;
    grid.depth = data.depth;
    grid.clipsFootprints = data.clipsFootprints;
    grid.velocity = data.velocity;
    return true;
}

void VolcanicFlowPass::sync(SDL_GPUDevice* device, SDL_GPUCopyPass* copy, std::span<const VolcanicFlowCell> flows) {
    if (flows.empty()) {
        reset();
        return;
    }
    if (std::equal(flows.begin(), flows.end(), previous_.begin(), previous_.end(), sameFlow)) return;
    auto data = surfaceFlows(flows);
    const bool lava = uploadLava(device, copy, data);
    const bool current = uploadGrid(device, copy, data.current, current_);
    const bool melt = uploadGrid(device, copy, data.melt, melt_);
    if (lava && current && melt) {
        previous_.assign(flows.begin(), flows.end());
        lavaLights_ = std::move(data.lavaLights);
    } else {
        previous_.clear();
        lavaLights_.clear();
    }
}

void VolcanicFlowPass::applyMeltGrid(SkyUniforms& sky, const CameraMatrices& camera) const {
    if (melt_.cell <= 0.0f || sky.sunDiscAndPlain.w > 0.5f) return;
    sky.meltPlace = glm::vec4(relative(melt_.origin, camera), melt_.cell);
    sky.meltShape = {float(melt_.width), float(melt_.height), melt_.velocity.x, melt_.velocity.y};
}

void VolcanicFlowPass::drawLava(SDL_GPUCommandBuffer* cmd, SDL_GPURenderPass* pass, const CameraMatrices& camera,
                              const SkyUniforms& sky, float elapsedSec) const {
    if (lavaCount_ == 0) return;
    SDL_BindGPUGraphicsPipeline(pass, lavaPipeline_);
    // Match the terrain shading chart so geometry and thin skin share the same fissures.
    const auto grain = [&](int axis) {
        return float(lavaOrigin_[axis] - std::floor(camera.renderOrigin[axis] / 20000.0) * 20000.0);
    };
    const LavaVertUniforms vertex{
        camera.viewProj, glm::vec4(camera.eyeRender, sky.skyGlowAndRadius.w),
        glm::vec4(relative(lavaOrigin_, camera), 0.0f),
        {grain(0), grain(1), grain(2), 0.0f},
    };
    const glm::vec4 fragment(camera.eyeRender, elapsedSec);
    SDL_PushGPUVertexUniformData(cmd, 0, &vertex, sizeof(vertex));
    SDL_PushGPUFragmentUniformData(cmd, 0, &fragment, sizeof(fragment));
    SDL_PushGPUFragmentUniformData(cmd, 1, &sky, sizeof(sky));
    SDL_BindGPUVertexStorageBuffers(pass, 0, &lava_, 1);
    SDL_DrawGPUPrimitives(pass, 72, lavaCount_, 0, 0);
}

bool VolcanicFlowPass::drawCurrent(SDL_GPUCommandBuffer* cmd, const GpuContext& gpu, const CameraMatrices& camera,
                                  const SkyUniforms& sky, const CloudSkyGpu& cloudSky, bool cloudsActive, bool blend,
                                  SDL_GPUTexture* shapes, SDL_GPUTexture* clouds, float elapsedSec) const {
    if (!(current_.cell > 0.0f) || sky.sunDiscAndPlain.w > 0.5f) return false;
    const glm::vec3 origin = relative(current_.origin, camera);
    const glm::vec2 span(float(current_.width) * current_.cell, float(current_.height) * current_.cell);
    const glm::vec2 eye(camera.eyeRender.x, camera.eyeRender.z);
    const glm::vec2 lo(origin.x, origin.z);
    const glm::vec2 hi = lo + span;
    const glm::vec2 displacement = glm::max(glm::abs(lo - eye), glm::abs(hi - eye));
    const float distanceSq = glm::dot(displacement, displacement);
    const float radius = sky.skyGlowAndRadius.w;
    const float drop = radius > 1000.0f ? distanceSq / (radius + std::sqrt(radius * radius + distanceSq)) : 0.0f;

    SDL_GPUColorTargetInfo target{};
    target.texture = gpu.fogColor();
    target.load_op = blend ? SDL_GPU_LOADOP_LOAD : SDL_GPU_LOADOP_DONT_CARE;
    target.store_op = SDL_GPU_STOREOP_STORE;
    auto* pass = SDL_BeginGPURenderPass(cmd, &target, 1, nullptr);
    SDL_BindGPUGraphicsPipeline(pass, blend ? currentBlendPipeline_ : currentPipeline_);

    const CurrentFragUniforms fragment{
        cloudSky, glm::vec4(camera.eyeRender, cloudsActive ? 1.0f : 0.0f),
        glm::vec4(camera.forward, elapsedSec), glm::vec4(origin, current_.cell),
        {float(current_.width), float(current_.height), float(camera.renderOrigin[1]), 56000.0f},
        {float(std::fmod(camera.renderOrigin[0], 185.0)), float(std::fmod(camera.renderOrigin[2], 185.0)),
         current_.velocity.x, current_.velocity.y}, {origin.y - drop + current_.low, origin.y + current_.depth,
                                                    current_.clipsFootprints ? 1.0f : 0.0f, 0.0f},
    };
    SDL_PushGPUVertexUniformData(cmd, 0, &camera.invViewProjRotOnly, sizeof(camera.invViewProjRotOnly));
    SDL_PushGPUFragmentUniformData(cmd, 0, &fragment, sizeof(fragment));
    SDL_PushGPUFragmentUniformData(cmd, 1, &sky, sizeof(sky));
    const SDL_GPUTextureSamplerBinding textures[4] = {
        {current_.texture, gpu.nearestClamp()}, {shapes, gpu.linearWrap()},
        {gpu.depthHalf(), gpu.nearestClamp()}, {clouds, gpu.linearClamp()},
    };
    SDL_BindGPUFragmentSamplers(pass, 0, textures, 4);
    SDL_DrawGPUPrimitives(pass, 3, 1, 0, 0);
    SDL_EndGPURenderPass(pass);
    return true;
}

} // namespace derivean::render
