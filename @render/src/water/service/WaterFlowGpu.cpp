#include "water/service/WaterFlowGpu.hpp"

#include <cstdio>
#include <vector>

namespace derivean::render {

bool WaterFlowGpu::init(GpuContext& gpu) {
    constexpr uint32_t N = uint32_t(derivean::sim::WaterFlowGridSize);
    std::vector<float> zeros(size_t(N) * N * 2u * 4u, 0.0f);
    // Default layer 0 bedDepth = 60 m so unpopulated coastal probes behave as open water.
    for (size_t i = 0; i < size_t(N) * N; ++i) {
        zeros[i * 4u + 0u] = 60.0f;
    }
    flowTex_ = createTexture2dArrayRgba32f(gpu.device(), zeros.data(), N, N, 2u);
    if (!flowTex_) {
        std::fprintf(stderr, "[water] Failed to create 64x64x2 RGBA32F water flow texture.\n");
        return false;
    }
    grid_ = {};
    uploadedVersion_ = 0;
    return true;
}

void WaterFlowGpu::sync(SDL_GPUDevice* device, const derivean::Frame& frame) {
    if (!device || !flowTex_ || !frame.waterFlow) return;
    if (frame.waterFlow->version == uploadedVersion_) return;
    const auto& g = frame.waterFlow->grid;
    const uint32_t N = uint32_t(derivean::sim::WaterFlowGridSize);
    const size_t cells = size_t(N) * N;
    if (g.size != derivean::sim::WaterFlowGridSize || g.bedDepth.size() != cells || g.slopeX.size() != cells
        || g.slopeZ.size() != cells || g.plumeTurbidity.size() != cells || g.velX.size() != cells
        || g.velZ.size() != cells || g.vorticity.size() != cells || g.rapids.size() != cells) {
        return;
    }
    std::vector<float> packed(cells * 2u * 4u, 0.0f);
    // Layer 0: (bedDepth, shoreSlopeX, shoreSlopeZ, plumeTurbidity)
    for (size_t i = 0; i < cells; ++i) {
        packed[i * 4u + 0u] = g.bedDepth[i];
        packed[i * 4u + 1u] = g.slopeX[i];
        packed[i * 4u + 2u] = g.slopeZ[i];
        packed[i * 4u + 3u] = g.plumeTurbidity[i];
    }
    // Layer 1: (velX, velZ, vorticity, rapids)
    const size_t off1 = cells * 4u;
    for (size_t i = 0; i < cells; ++i) {
        packed[off1 + i * 4u + 0u] = g.velX[i];
        packed[off1 + i * 4u + 1u] = g.velZ[i];
        packed[off1 + i * 4u + 2u] = g.vorticity[i];
        packed[off1 + i * 4u + 3u] = g.rapids[i];
    }
    if (updateTexture2dArrayRgba32f(device, flowTex_, packed.data(), N, N, 2u)) {
        grid_ = g;
        uploadedVersion_ = frame.waterFlow->version;
    }
}

void WaterFlowGpu::reset(SDL_GPUDevice* device) {
    grid_ = {};
    uploadedVersion_ = 0;
    if (!device || !flowTex_) return;
    constexpr uint32_t N = uint32_t(derivean::sim::WaterFlowGridSize);
    std::vector<float> zeros(size_t(N) * N * 2u * 4u, 0.0f);
    for (size_t i = 0; i < size_t(N) * N; ++i) {
        zeros[i * 4u + 0u] = 60.0f;
    }
    updateTexture2dArrayRgba32f(device, flowTex_, zeros.data(), N, N, 2u);
}

void WaterFlowGpu::destroy(SDL_GPUDevice* device) {
    if (device && flowTex_) {
        SDL_ReleaseGPUTexture(device, flowTex_);
        flowTex_ = nullptr;
    }
    grid_ = {};
    uploadedVersion_ = 0;
}

} // namespace derivean::render
