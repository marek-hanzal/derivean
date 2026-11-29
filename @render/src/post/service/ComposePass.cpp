#include "post/service/ComposePass.hpp"

#include <cstdio>

namespace derivean::render {

bool ComposePass::init(GpuContext& gpu) {
    SDL_GPUDevice* dev = gpu.device();
    SDL_GPUShader* vs = loadEmbeddedShader(dev, {"shader/post/Compose.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 0, 0});
    SDL_GPUShader* fs = loadEmbeddedShader(dev, {"shader/post/Compose.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 5, 0, 0, 1});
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
    SDL_ReleaseGPUShader(dev, vs);
    SDL_ReleaseGPUShader(dev, fs);
    if (!pipeline_) {
        std::fprintf(stderr, "[post] Failed to create Compose pipeline: %s\n", SDL_GetError());
        return false;
    }
    return true;
}

void ComposePass::destroy(SDL_GPUDevice* device) {
    if (!device) return;
    if (pipeline_) { SDL_ReleaseGPUGraphicsPipeline(device, pipeline_); pipeline_ = nullptr; }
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

    SDL_GPUTextureSamplerBinding tex[5] = {
        {gpu.hdrColor(), gpu.linearClamp()},
        {gpu.sceneDepth(), gpu.nearestClamp()},
        {resolvedClouds ? resolvedClouds : gpu.cloudColor(), gpu.linearClamp()},
        {gpu.fogColor(), gpu.linearClamp()},
        {gpu.depthHalf(), gpu.nearestClamp()},
    };
    SDL_BindGPUFragmentSamplers(pass, 0, tex, 5);
    SDL_DrawGPUPrimitives(pass, 3, 1, 0, 0);
    SDL_EndGPURenderPass(pass);
}

} // namespace derivean::render
