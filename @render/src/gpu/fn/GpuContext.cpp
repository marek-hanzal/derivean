// Cohesive SDL_GPU device lifecycle, swapchain targets, embedded shader loader, and image/buffer upload helpers (538 lines).
#include "gpu/type/GpuContext.hpp"
#include "resource/fn/Resources.hpp"

#define STB_IMAGE_IMPLEMENTATION
#include <stb_image.h>
#include <webp/decode.h>

#include <algorithm>
#include <cstdio>
#include <cstring>

namespace derivean::render {

GpuContext::~GpuContext() {
    destroy();
}

bool GpuContext::init(SDL_Window* window) {
    window_ = window;
#if defined(__APPLE__)
    const SDL_GPUShaderFormat formats = SDL_GPU_SHADERFORMAT_MSL;
#else
    const SDL_GPUShaderFormat formats = SDL_GPU_SHADERFORMAT_DXIL;
#endif
    device_ = SDL_CreateGPUDevice(formats, false, nullptr);
    if (!device_) {
        std::fprintf(stderr, "[gpu] SDL_CreateGPUDevice failed: %s\n", SDL_GetError());
        return false;
    }
    if (!SDL_ClaimWindowForGPUDevice(device_, window_)) {
        std::fprintf(stderr, "[gpu] SDL_ClaimWindowForGPUDevice failed: %s\n", SDL_GetError());
        destroy();
        return false;
    }
    // Prefer SDR linear-safe swapchain with mailbox/vsync pacing.
    SDL_SetGPUSwapchainParameters(device_, window_, SDL_GPU_SWAPCHAINCOMPOSITION_SDR, SDL_GPU_PRESENTMODE_VSYNC);
    swapchainFormat_ = SDL_GetGPUSwapchainTextureFormat(device_, window_);

    auto makeSampler = [&](SDL_GPUFilter filter, SDL_GPUSamplerAddressMode mode) {
        SDL_GPUSamplerCreateInfo info{};
        info.min_filter = filter;
        info.mag_filter = filter;
        info.mipmap_mode = SDL_GPU_SAMPLERMIPMAPMODE_NEAREST;
        info.address_mode_u = mode;
        info.address_mode_v = mode;
        info.address_mode_w = mode;
        return SDL_CreateGPUSampler(device_, &info);
    };
    linearClamp_ = makeSampler(SDL_GPU_FILTER_LINEAR, SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE);
    linearWrap_ = makeSampler(SDL_GPU_FILTER_LINEAR, SDL_GPU_SAMPLERADDRESSMODE_REPEAT);
    nearestClamp_ = makeSampler(SDL_GPU_FILTER_NEAREST, SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE);
    if (!linearClamp_ || !linearWrap_ || !nearestClamp_) {
        destroy();
        return false;
    }

    for (int i = 0; i < ShadowCascadeCount; ++i) {
        SDL_GPUTextureCreateInfo sinfo{};
        sinfo.type = SDL_GPU_TEXTURETYPE_2D;
        sinfo.format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
        sinfo.usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
        sinfo.width = ShadowCascadeSizes[i];
        sinfo.height = ShadowCascadeSizes[i];
        sinfo.layer_count_or_depth = 1;
        sinfo.num_levels = 1;
        sinfo.sample_count = SDL_GPU_SAMPLECOUNT_1;
        shadowMaps_[i] = SDL_CreateGPUTexture(device_, &sinfo);
        if (!shadowMaps_[i]) {
            destroy();
            return false;
        }
    }

    for (int i = 0; i < CloudShadowCascadeCount; ++i) {
        SDL_GPUTextureCreateInfo csinfo{};
        csinfo.type = SDL_GPU_TEXTURETYPE_2D;
        csinfo.format = SDL_GPU_TEXTUREFORMAT_R8_UNORM;
        csinfo.usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
        csinfo.width = CloudShadowSize;
        csinfo.height = CloudShadowSize;
        csinfo.layer_count_or_depth = 1;
        csinfo.num_levels = 1;
        csinfo.sample_count = SDL_GPU_SAMPLECOUNT_1;
        cloudShadowMaps_[i] = SDL_CreateGPUTexture(device_, &csinfo);
        if (!cloudShadowMaps_[i]) {
            destroy();
            return false;
        }
    }

    int pw = 1280, ph = 720;
    SDL_GetWindowSizeInPixels(window_, &pw, &ph);
    ensureTargets(uint32_t(pw > 0 ? pw : 1280), uint32_t(ph > 0 ? ph : 720));
    if (!hdrColor_ || !bedColor_ || !bedColorHalf_ || !sceneDepth_ || !bedDepth_ || !depthHalf_ || !aoRaw_ || !aoBlur_ ||
        !cloudColor_ || !cloudHistory_[0] || !cloudHistory_[1] || !fogColor_) {
        destroy();
        return false;
    }
    return true;
}

void GpuContext::releaseTargets() {
    if (!device_) return;
    if (hdrColor_) { SDL_ReleaseGPUTexture(device_, hdrColor_); hdrColor_ = nullptr; }
    if (bedColor_) { SDL_ReleaseGPUTexture(device_, bedColor_); bedColor_ = nullptr; }
    if (bedColorHalf_) { SDL_ReleaseGPUTexture(device_, bedColorHalf_); bedColorHalf_ = nullptr; }
    if (sceneDepth_) { SDL_ReleaseGPUTexture(device_, sceneDepth_); sceneDepth_ = nullptr; }
    if (bedDepth_) { SDL_ReleaseGPUTexture(device_, bedDepth_); bedDepth_ = nullptr; }
    if (depthHalf_) { SDL_ReleaseGPUTexture(device_, depthHalf_); depthHalf_ = nullptr; }
    if (aoRaw_) { SDL_ReleaseGPUTexture(device_, aoRaw_); aoRaw_ = nullptr; }
    if (aoBlur_) { SDL_ReleaseGPUTexture(device_, aoBlur_); aoBlur_ = nullptr; }
    if (cloudColor_) { SDL_ReleaseGPUTexture(device_, cloudColor_); cloudColor_ = nullptr; }
    for (auto*& ch : cloudHistory_) {
        if (ch) { SDL_ReleaseGPUTexture(device_, ch); ch = nullptr; }
    }
    if (fogColor_) { SDL_ReleaseGPUTexture(device_, fogColor_); fogColor_ = nullptr; }
}

void GpuContext::ensureTargets(uint32_t width, uint32_t height) {
    if (!device_ || width == 0 || height == 0) return;
    if (width == width_ && height == height_ && hdrColor_ && bedColor_ && bedColorHalf_ && sceneDepth_ && bedDepth_ && depthHalf_ &&
        aoRaw_ && aoBlur_ && cloudColor_ && cloudHistory_[0] && cloudHistory_[1] && fogColor_) return;

    releaseTargets();
    width_ = width;
    height_ = height;

    SDL_GPUTextureCreateInfo cinfo{};
    cinfo.type = SDL_GPU_TEXTURETYPE_2D;
    cinfo.format = hdrFormat();
    cinfo.usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
    cinfo.width = width;
    cinfo.height = height;
    cinfo.layer_count_or_depth = 1;
    cinfo.num_levels = 1;
    cinfo.sample_count = SDL_GPU_SAMPLECOUNT_1;
    hdrColor_ = SDL_CreateGPUTexture(device_, &cinfo);
    bedColor_ = SDL_CreateGPUTexture(device_, &cinfo);

    SDL_GPUTextureCreateInfo halfInfo = cinfo;
    halfInfo.width = std::max(width / 2u, 1u);
    halfInfo.height = std::max(height / 2u, 1u);
    bedColorHalf_ = SDL_CreateGPUTexture(device_, &halfInfo);
    aoRaw_ = SDL_CreateGPUTexture(device_, &halfInfo);
    aoBlur_ = SDL_CreateGPUTexture(device_, &halfInfo);
    cloudColor_ = SDL_CreateGPUTexture(device_, &halfInfo);
    cloudHistory_[0] = SDL_CreateGPUTexture(device_, &halfInfo);
    cloudHistory_[1] = SDL_CreateGPUTexture(device_, &halfInfo);
    fogColor_ = SDL_CreateGPUTexture(device_, &halfInfo);

    SDL_GPUTextureCreateInfo halfDepthInfo = halfInfo;
    halfDepthInfo.format = SDL_GPU_TEXTUREFORMAT_R32_FLOAT;
    depthHalf_ = SDL_CreateGPUTexture(device_, &halfDepthInfo);

    SDL_GPUTextureCreateInfo dinfo{};
    dinfo.type = SDL_GPU_TEXTURETYPE_2D;
    dinfo.format = depthFormat();
    dinfo.usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
    dinfo.width = width;
    dinfo.height = height;
    dinfo.layer_count_or_depth = 1;
    dinfo.num_levels = 1;
    dinfo.sample_count = SDL_GPU_SAMPLECOUNT_1;
    sceneDepth_ = SDL_CreateGPUTexture(device_, &dinfo);
    bedDepth_ = SDL_CreateGPUTexture(device_, &dinfo);
}

void GpuContext::destroy() {
    if (!device_) return;
    SDL_WaitForGPUIdle(device_);
    releaseTargets();
    for (auto*& s : shadowMaps_) {
        if (s) { SDL_ReleaseGPUTexture(device_, s); s = nullptr; }
    }
    for (auto*& cs : cloudShadowMaps_) {
        if (cs) { SDL_ReleaseGPUTexture(device_, cs); cs = nullptr; }
    }
    if (linearClamp_) { SDL_ReleaseGPUSampler(device_, linearClamp_); linearClamp_ = nullptr; }
    if (linearWrap_) { SDL_ReleaseGPUSampler(device_, linearWrap_); linearWrap_ = nullptr; }
    if (nearestClamp_) { SDL_ReleaseGPUSampler(device_, nearestClamp_); nearestClamp_ = nullptr; }
    if (window_) {
        SDL_ReleaseWindowFromGPUDevice(device_, window_);
        window_ = nullptr;
    }
    SDL_DestroyGPUDevice(device_);
    device_ = nullptr;
}

SDL_GPUShader* loadEmbeddedShader(SDL_GPUDevice* device, const ShaderMeta& meta) {
    const ResourceView res = getResource(meta.resourcePath);
    if (res.empty()) {
        std::fprintf(stderr, "[gpu] Missing embedded shader resource: %.*s\n",
                     int(meta.resourcePath.size()), meta.resourcePath.data());
        return nullptr;
    }

    const SDL_GPUShaderFormat supported = SDL_GetGPUShaderFormats(device);
    SDL_GPUShaderCreateInfo info{};
    info.code = res.data;
    info.code_size = res.size;
    info.stage = meta.stage;
    info.num_samplers = meta.numSamplers;
    info.num_storage_textures = meta.numStorageTextures;
    info.num_storage_buffers = meta.numStorageBuffers;
    info.num_uniform_buffers = meta.numUniformBuffers;

    if (meta.stage == SDL_GPU_SHADERSTAGE_VERTEX) {
        info.entrypoint = "vsMain";
    } else {
        info.entrypoint = "fsMain";
    }
#if defined(__APPLE__)
    info.format = SDL_GPU_SHADERFORMAT_MSL;
#else
    info.format = SDL_GPU_SHADERFORMAT_DXIL;
#endif
    (void)supported;

    SDL_GPUShader* shader = SDL_CreateGPUShader(device, &info);
    if (!shader) {
        std::fprintf(stderr, "[gpu] SDL_CreateGPUShader failed for %.*s: %s\n",
                     int(meta.resourcePath.size()), meta.resourcePath.data(), SDL_GetError());
    }
    return shader;
}

SDL_GPUTexture* createTextureRgba8(SDL_GPUDevice* device, const uint8_t* rgba, uint32_t w, uint32_t h, bool srgb) {
    if (!device || !rgba || w == 0 || h == 0) return nullptr;
    SDL_GPUTextureCreateInfo tinfo{};
    tinfo.type = SDL_GPU_TEXTURETYPE_2D;
    tinfo.format = srgb ? SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM_SRGB : SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM;
    tinfo.usage = SDL_GPU_TEXTUREUSAGE_SAMPLER;
    tinfo.width = w;
    tinfo.height = h;
    tinfo.layer_count_or_depth = 1;
    tinfo.num_levels = 1;
    tinfo.sample_count = SDL_GPU_SAMPLECOUNT_1;

    SDL_GPUTexture* tex = SDL_CreateGPUTexture(device, &tinfo);
    if (!tex) return nullptr;

    const uint32_t byteSize = w * h * 4u;
    SDL_GPUTransferBufferCreateInfo tbinfo{};
    tbinfo.usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD;
    tbinfo.size = byteSize;
    SDL_GPUTransferBuffer* staging = SDL_CreateGPUTransferBuffer(device, &tbinfo);
    if (!staging) { SDL_ReleaseGPUTexture(device, tex); return nullptr; }

    void* dst = SDL_MapGPUTransferBuffer(device, staging, false);
    if (!dst) {
        SDL_ReleaseGPUTransferBuffer(device, staging);
        SDL_ReleaseGPUTexture(device, tex);
        return nullptr;
    }
    std::memcpy(dst, rgba, byteSize);
    SDL_UnmapGPUTransferBuffer(device, staging);

    SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(device);
    if (!cmd) {
        SDL_ReleaseGPUTransferBuffer(device, staging);
        SDL_ReleaseGPUTexture(device, tex);
        return nullptr;
    }
    SDL_GPUCopyPass* copy = SDL_BeginGPUCopyPass(cmd);
    SDL_GPUTextureTransferInfo src{};
    src.transfer_buffer = staging;
    src.offset = 0;
    src.pixels_per_row = w;
    src.rows_per_layer = h;
    SDL_GPUTextureRegion region{};
    region.texture = tex;
    region.w = w;
    region.h = h;
    region.d = 1;
    SDL_UploadToGPUTexture(copy, &src, &region, false);
    SDL_EndGPUCopyPass(copy);
    SDL_SubmitGPUCommandBuffer(cmd);
    SDL_ReleaseGPUTransferBuffer(device, staging);
    return tex;
}

SDL_GPUTexture* createTexture3dRgba8(SDL_GPUDevice* device, const uint8_t* rgba, uint32_t w, uint32_t h, uint32_t d) {
    if (!device || !rgba || w == 0 || h == 0 || d == 0) return nullptr;
    SDL_GPUTextureCreateInfo tinfo{};
    tinfo.type = SDL_GPU_TEXTURETYPE_3D;
    tinfo.format = SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM;
    tinfo.usage = SDL_GPU_TEXTUREUSAGE_SAMPLER;
    tinfo.width = w;
    tinfo.height = h;
    tinfo.layer_count_or_depth = d;
    tinfo.num_levels = 1;
    tinfo.sample_count = SDL_GPU_SAMPLECOUNT_1;

    SDL_GPUTexture* tex = SDL_CreateGPUTexture(device, &tinfo);
    if (!tex) return nullptr;

    const uint32_t byteSize = w * h * d * 4u;
    SDL_GPUTransferBufferCreateInfo tbinfo{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, byteSize, 0};
    SDL_GPUTransferBuffer* staging = SDL_CreateGPUTransferBuffer(device, &tbinfo);
    if (!staging) { SDL_ReleaseGPUTexture(device, tex); return nullptr; }

    void* dst = SDL_MapGPUTransferBuffer(device, staging, false);
    if (!dst) {
        SDL_ReleaseGPUTransferBuffer(device, staging);
        SDL_ReleaseGPUTexture(device, tex);
        return nullptr;
    }
    std::memcpy(dst, rgba, byteSize);
    SDL_UnmapGPUTransferBuffer(device, staging);

    SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(device);
    if (!cmd) {
        SDL_ReleaseGPUTransferBuffer(device, staging);
        SDL_ReleaseGPUTexture(device, tex);
        return nullptr;
    }
    SDL_GPUCopyPass* copy = SDL_BeginGPUCopyPass(cmd);
    SDL_GPUTextureTransferInfo src{};
    src.transfer_buffer = staging;
    src.pixels_per_row = w;
    src.rows_per_layer = h;
    SDL_GPUTextureRegion region{};
    region.texture = tex;
    region.w = w;
    region.h = h;
    region.d = d;
    SDL_UploadToGPUTexture(copy, &src, &region, false);
    SDL_EndGPUCopyPass(copy);
    SDL_SubmitGPUCommandBuffer(cmd);
    SDL_ReleaseGPUTransferBuffer(device, staging);
    return tex;
}

bool updateTexture2dArrayRgba32f(SDL_GPUDevice* device, SDL_GPUTexture* tex, const float* rgba32f,
                                 uint32_t w, uint32_t h, uint32_t layers) {
    if (!device || !tex || !rgba32f || w == 0 || h == 0 || layers == 0) return false;
    const uint32_t layerBytes = w * h * 4u * uint32_t(sizeof(float));
    const uint32_t totalBytes = layerBytes * layers;
    SDL_GPUTransferBufferCreateInfo tbinfo{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, totalBytes, 0};
    SDL_GPUTransferBuffer* staging = SDL_CreateGPUTransferBuffer(device, &tbinfo);
    if (!staging) return false;

    void* dst = SDL_MapGPUTransferBuffer(device, staging, false);
    if (!dst) {
        SDL_ReleaseGPUTransferBuffer(device, staging);
        return false;
    }
    std::memcpy(dst, rgba32f, totalBytes);
    SDL_UnmapGPUTransferBuffer(device, staging);

    SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(device);
    if (!cmd) {
        SDL_ReleaseGPUTransferBuffer(device, staging);
        return false;
    }
    SDL_GPUCopyPass* copy = SDL_BeginGPUCopyPass(cmd);
    for (uint32_t layer = 0; layer < layers; ++layer) {
        SDL_GPUTextureTransferInfo src{};
        src.transfer_buffer = staging;
        src.offset = layer * layerBytes;
        src.pixels_per_row = w;
        src.rows_per_layer = h;
        SDL_GPUTextureRegion region{};
        region.texture = tex;
        region.layer = layer;
        region.w = w;
        region.h = h;
        region.d = 1;
        SDL_UploadToGPUTexture(copy, &src, &region, false);
    }
    SDL_EndGPUCopyPass(copy);
    SDL_SubmitGPUCommandBuffer(cmd);
    SDL_ReleaseGPUTransferBuffer(device, staging);
    return true;
}

bool uploadTexture2dArrayRgba32f(SDL_GPUDevice* device, SDL_GPUCopyPass* copy,
                                 SDL_GPUTransferBuffer*& staging, uint32_t& stagingCap,
                                 SDL_GPUTexture* tex, const float* rgba32f,
                                 uint32_t w, uint32_t h, uint32_t layers) {
    if (!device || !copy || !tex || !rgba32f || w == 0 || h == 0 || layers == 0) return false;
    const uint32_t layerBytes = w * h * 4u * uint32_t(sizeof(float));
    const uint32_t totalBytes = layerBytes * layers;
    if (!staging || stagingCap < totalBytes) {
        if (staging) SDL_ReleaseGPUTransferBuffer(device, staging);
        SDL_GPUTransferBufferCreateInfo tbinfo{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, totalBytes, 0};
        staging = SDL_CreateGPUTransferBuffer(device, &tbinfo);
        stagingCap = staging ? totalBytes : 0u;
        if (!staging) return false;
    }
    void* dst = SDL_MapGPUTransferBuffer(device, staging, true);
    if (!dst) return false;
    std::memcpy(dst, rgba32f, totalBytes);
    SDL_UnmapGPUTransferBuffer(device, staging);
    for (uint32_t layer = 0; layer < layers; ++layer) {
        SDL_GPUTextureTransferInfo src{};
        src.transfer_buffer = staging;
        src.offset = layer * layerBytes;
        src.pixels_per_row = w;
        src.rows_per_layer = h;
        SDL_GPUTextureRegion region{};
        region.texture = tex;
        region.layer = layer;
        region.w = w;
        region.h = h;
        region.d = 1;
        SDL_UploadToGPUTexture(copy, &src, &region, layer == 0);
    }
    return true;
}

bool uploadTextureRgba8(SDL_GPUDevice* device, SDL_GPUCopyPass* copy,
                        SDL_GPUTransferBuffer*& staging, uint32_t& stagingCap,
                        SDL_GPUTexture* tex, const uint8_t* rgba, uint32_t w, uint32_t h) {
    if (!device || !copy || !tex || !rgba || w == 0 || h == 0) return false;
    const uint32_t totalBytes = w * h * 4u;
    if (!staging || stagingCap < totalBytes) {
        if (staging) SDL_ReleaseGPUTransferBuffer(device, staging);
        SDL_GPUTransferBufferCreateInfo tbinfo{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, totalBytes, 0};
        staging = SDL_CreateGPUTransferBuffer(device, &tbinfo);
        stagingCap = staging ? totalBytes : 0u;
        if (!staging) return false;
    }
    void* dst = SDL_MapGPUTransferBuffer(device, staging, true);
    if (!dst) return false;
    std::memcpy(dst, rgba, totalBytes);
    SDL_UnmapGPUTransferBuffer(device, staging);
    SDL_GPUTextureTransferInfo src{};
    src.transfer_buffer = staging;
    src.offset = 0;
    src.pixels_per_row = w;
    src.rows_per_layer = h;
    SDL_GPUTextureRegion region{};
    region.texture = tex;
    region.w = w;
    region.h = h;
    region.d = 1;
    SDL_UploadToGPUTexture(copy, &src, &region, true);
    return true;
}

SDL_GPUTexture* createTexture2dArrayRgba32f(SDL_GPUDevice* device, const float* rgba32f,
                                            uint32_t w, uint32_t h, uint32_t layers) {
    if (!device || !rgba32f || w == 0 || h == 0 || layers == 0) return nullptr;
    SDL_GPUTextureCreateInfo tinfo{};
    tinfo.type = SDL_GPU_TEXTURETYPE_2D_ARRAY;
    tinfo.format = SDL_GPU_TEXTUREFORMAT_R32G32B32A32_FLOAT;
    tinfo.usage = SDL_GPU_TEXTUREUSAGE_SAMPLER;
    tinfo.width = w;
    tinfo.height = h;
    tinfo.layer_count_or_depth = layers;
    tinfo.num_levels = 1;
    tinfo.sample_count = SDL_GPU_SAMPLECOUNT_1;

    SDL_GPUTexture* tex = SDL_CreateGPUTexture(device, &tinfo);
    if (!tex) return nullptr;
    if (!updateTexture2dArrayRgba32f(device, tex, rgba32f, w, h, layers)) {
        SDL_ReleaseGPUTexture(device, tex);
        return nullptr;
    }
    return tex;
}

SDL_GPUTexture* loadEmbeddedTexture(SDL_GPUDevice* device, std::string_view resourcePath, bool srgb) {
    const ResourceView res = getResource(resourcePath);
    if (res.empty()) {
        std::fprintf(stderr, "[gpu] Missing embedded texture resource: %.*s\n",
                     int(resourcePath.size()), resourcePath.data());
        return nullptr;
    }

    if (resourcePath.ends_with(".webp")) {
        int w = 0, h = 0;
        uint8_t* rgba = WebPDecodeRGBA(res.data, res.size, &w, &h);
        if (!rgba) {
            std::fprintf(stderr, "[gpu] WebPDecodeRGBA failed for %.*s\n",
                         int(resourcePath.size()), resourcePath.data());
            return nullptr;
        }
        SDL_GPUTexture* tex = createTextureRgba8(device, rgba, uint32_t(w), uint32_t(h), srgb);
        WebPFree(rgba);
        return tex;
    }

    int w = 0, h = 0, ch = 0;
    uint8_t* rgba = stbi_load_from_memory(res.data, int(res.size), &w, &h, &ch, 4);
    if (!rgba) {
        std::fprintf(stderr, "[gpu] stbi_load_from_memory failed for %.*s: %s\n",
                     int(resourcePath.size()), resourcePath.data(), stbi_failure_reason());
        return nullptr;
    }
    SDL_GPUTexture* tex = createTextureRgba8(device, rgba, uint32_t(w), uint32_t(h), srgb);
    stbi_image_free(rgba);
    return tex;
}

SDL_GPUBuffer* createBufferWithData(SDL_GPUDevice* device, SDL_GPUBufferUsageFlags usage, const void* data, uint32_t size) {
    if (!device || size == 0) return nullptr;
    SDL_GPUBufferCreateInfo binfo{};
    binfo.usage = usage;
    binfo.size = size;
    SDL_GPUBuffer* buf = SDL_CreateGPUBuffer(device, &binfo);
    if (!buf) return nullptr;
    if (!data) return buf;

    SDL_GPUTransferBufferCreateInfo tbinfo{};
    tbinfo.usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD;
    tbinfo.size = size;
    SDL_GPUTransferBuffer* staging = SDL_CreateGPUTransferBuffer(device, &tbinfo);
    if (!staging) { SDL_ReleaseGPUBuffer(device, buf); return nullptr; }

    void* dst = SDL_MapGPUTransferBuffer(device, staging, false);
    if (!dst) {
        SDL_ReleaseGPUTransferBuffer(device, staging);
        SDL_ReleaseGPUBuffer(device, buf);
        return nullptr;
    }
    std::memcpy(dst, data, size);
    SDL_UnmapGPUTransferBuffer(device, staging);

    SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(device);
    if (!cmd) {
        SDL_ReleaseGPUTransferBuffer(device, staging);
        SDL_ReleaseGPUBuffer(device, buf);
        return nullptr;
    }
    SDL_GPUCopyPass* copy = SDL_BeginGPUCopyPass(cmd);
    SDL_GPUTransferBufferLocation src{staging, 0};
    SDL_GPUBufferRegion region{buf, 0, size};
    SDL_UploadToGPUBuffer(copy, &src, &region, false);
    SDL_EndGPUCopyPass(copy);
    SDL_SubmitGPUCommandBuffer(cmd);
    SDL_ReleaseGPUTransferBuffer(device, staging);
    return buf;
}

} // namespace derivean::render
