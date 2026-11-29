#include "post/service/ComposePass.hpp"

#include <cstdio>

namespace derivean::render {

bool ComposePass::init(GpuContext& gpu) {
    SDL_GPUDevice* dev = gpu.device();
    SDL_GPUShader* vs = loadEmbeddedShader(dev, {"shader/post/Compose.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 0, 0});
    SDL_GPUShader* fs = loadEmbeddedShader(dev, {"shader/post/Compose.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 6, 0, 0, 1});
    if (!vs || !fs) {
        if (vs) SDL_ReleaseGPUShader(dev, vs);
        if (fs) SDL_ReleaseGPUShader(dev, fs);
        return false;
    }

    SDL_GPUColorTargetDescription target{};
    target.format = gpu.swapchainFormat();

    SDL_GPUGraphicsPipelineCreateInfo info{};
    info.vertex_shader = vs;
    info.fragment_shader = fs;
    info.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
    info.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
    info.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
    info.target_info.color_target_descriptions = &target;
    info.target_info.num_color_targets = 1;
    info.target_info.has_depth_stencil_target = false;

    pipeline_ = SDL_CreateGPUGraphicsPipeline(dev, &info);
    SDL_ReleaseGPUShader(dev, fs);
    if (!pipeline_) {
        SDL_ReleaseGPUShader(dev, vs);
        std::fprintf(stderr, "[post] Failed to create Compose pipeline: %s\n", SDL_GetError());
        return false;
    }

    SDL_GPUShader* uFs = loadEmbeddedShader(dev, {"shader/post/Underwater.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 8, 0, 0, 4});
    if (!uFs) {
        SDL_ReleaseGPUShader(dev, vs);
        return false;
    }
    SDL_GPUColorTargetDescription hdrTarget{};
    hdrTarget.format = gpu.hdrFormat();
    info.fragment_shader = uFs;
    info.target_info.color_target_descriptions = &hdrTarget;
    underwaterPipeline_ = SDL_CreateGPUGraphicsPipeline(dev, &info);
    SDL_ReleaseGPUShader(dev, vs);
    SDL_ReleaseGPUShader(dev, uFs);
    if (!underwaterPipeline_) {
        std::fprintf(stderr, "[post] Failed to create Underwater pipeline: %s\n", SDL_GetError());
        return false;
    }
    return true;
}

void ComposePass::destroy(SDL_GPUDevice* device) {
    if (!device) return;
    if (pipeline_) { SDL_ReleaseGPUGraphicsPipeline(device, pipeline_); pipeline_ = nullptr; }
    if (underwaterPipeline_) { SDL_ReleaseGPUGraphicsPipeline(device, underwaterPipeline_); underwaterPipeline_ = nullptr; }
}

void ComposePass::drawUnderwater(SDL_GPUCommandBuffer* cmd, const GpuContext& gpu,
                                 const UnderwaterUniforms& uw, const SkyUniforms& sky,
                                 const WaveUniforms& wave, const ShadowFragUniforms& shadow) {
    SDL_GPUColorTargetInfo target{};
    target.texture = gpu.hdrColor();
    target.load_op = SDL_GPU_LOADOP_DONT_CARE;
    target.store_op = SDL_GPU_STOREOP_STORE;

    SDL_GPURenderPass* pass = SDL_BeginGPURenderPass(cmd, &target, 1, nullptr);
    SDL_BindGPUGraphicsPipeline(pass, underwaterPipeline_);
    SDL_PushGPUFragmentUniformData(cmd, 0, &uw, sizeof(uw));
    SDL_PushGPUFragmentUniformData(cmd, 1, &sky, sizeof(sky));
    SDL_PushGPUFragmentUniformData(cmd, 2, &wave, sizeof(wave));
    SDL_PushGPUFragmentUniformData(cmd, 3, &shadow, sizeof(shadow));

    SDL_GPUTextureSamplerBinding tex[8] = {
        {gpu.bedColor(), gpu.linearClamp()},
        {gpu.sceneDepth(), gpu.nearestClamp()},
        {gpu.shadowMap(0), gpu.nearestClamp()},
        {gpu.shadowMap(1), gpu.nearestClamp()},
        {gpu.shadowMap(2), gpu.nearestClamp()},
        {gpu.shadowMap(3), gpu.nearestClamp()},
        {gpu.cloudShadowMap(0), gpu.linearClamp()},
        {gpu.cloudShadowMap(1), gpu.linearClamp()},
    };
    SDL_BindGPUFragmentSamplers(pass, 0, tex, 8);
    SDL_DrawGPUPrimitives(pass, 3, 1, 0, 0);
    SDL_EndGPURenderPass(pass);
}

void ComposePass::draw(SDL_GPUCommandBuffer* cmd, SDL_GPUTexture* swapchain, const GpuContext& gpu,
                       SDL_GPUTexture* resolvedClouds, const ComposeUniforms& uniforms) {
    SDL_GPUColorTargetInfo target{};
    target.texture = swapchain;
    target.load_op = SDL_GPU_LOADOP_DONT_CARE;
    target.store_op = SDL_GPU_STOREOP_STORE;

    SDL_GPURenderPass* pass = SDL_BeginGPURenderPass(cmd, &target, 1, nullptr);
    SDL_BindGPUGraphicsPipeline(pass, pipeline_);
    SDL_PushGPUFragmentUniformData(cmd, 0, &uniforms, sizeof(uniforms));

    SDL_GPUTextureSamplerBinding tex[6] = {
        {gpu.hdrColor(), gpu.linearClamp()},
        {gpu.sceneDepth(), gpu.nearestClamp()},
        {resolvedClouds ? resolvedClouds : gpu.cloudColor(), gpu.linearClamp()},
        {gpu.fogColor(), gpu.linearClamp()},
        {gpu.depthHalf(), gpu.nearestClamp()},
        {gpu.aoBlur(), gpu.nearestClamp()},
    };
    SDL_BindGPUFragmentSamplers(pass, 0, tex, 6);
    SDL_DrawGPUPrimitives(pass, 3, 1, 0, 0);
    SDL_EndGPURenderPass(pass);
}

} // namespace derivean::render
