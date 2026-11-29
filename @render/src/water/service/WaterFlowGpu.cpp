#include "water/service/WaterFlowGpu.hpp"

#include <cstdio>
#include <vector>

namespace derivean::render {

bool WaterFlowGpu::init(GpuContext& gpu) {
    constexpr uint32_t N = uint32_t(derivean::sim::WaterFlowGridSize);
    std::vector<float> zeros(size_t(N) * N * 4u * 4u, 0.0f);
    // Default layer 0 bedDepth = 60 m so unpopulated coastal probes behave as open water.
    for (size_t i = 0; i < size_t(N) * N; ++i) {
        zeros[i * 4u + 0u] = 60.0f;
    }
    flowTex_ = createTexture2dArrayRgba32f(gpu.device(), zeros.data(), N, N, 4u);
    if (!flowTex_) {
        std::fprintf(stderr, "[water] Failed to create 64x64x4 RGBA32F water flow texture.\n");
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
    if (g.size != derivean::sim::WaterFlowGridSize || g.bedDepth.size() != cells || g.medium.size() != cells
        || g.slopeX.size() != cells || g.slopeZ.size() != cells || g.waterDepth.size() != cells
        || g.plumeTurbidity.size() != cells || g.velX.size() != cells
        || g.velZ.size() != cells || g.rapids.size() != cells
        || g.bankFoam.size() != cells || g.windFetch.size() != cells) {
        return;
    }
    std::vector<float> packed(cells * 4u * 4u, 0.0f);
    // Keep river and ocean vectors in separate channels so coastal interpolation
    // never rotates a river with a marine vector or adds rapids to a marine sheet.
    const size_t marineLayer = cells * 4u;
    const size_t freshLayer = cells * 8u;
    const size_t inlandLayer = cells * 12u;
    for (size_t i = 0; i < cells; ++i) {
        const size_t at = i * 4u;
        packed[at] = g.bedDepth[i];
        packed[at + 1] = g.slopeX[i];
        packed[at + 2] = g.slopeZ[i];
        packed[at + 3] = g.plumeTurbidity[i];
        if (g.medium[i] == derivean::sim::WaterMedium::Fresh) {
            packed[freshLayer + at] = g.velX[i];
            packed[freshLayer + at + 1] = g.velZ[i];
            packed[freshLayer + at + 2] = g.rapids[i];
            packed[freshLayer + at + 3] = g.waterDepth[i];
            packed[inlandLayer + at] = 1.0f;
            packed[inlandLayer + at + 1] = g.windFetch[i];
            packed[inlandLayer + at + 2] = g.bankFoam[i];
        } else if (g.medium[i] == derivean::sim::WaterMedium::Marine) {
            packed[marineLayer + at] = g.velX[i];
            packed[marineLayer + at + 1] = g.velZ[i];
            packed[marineLayer + at + 2] = 1.0f;
            packed[marineLayer + at + 3] = g.waterDepth[i];
        }
    }
    if (updateTexture2dArrayRgba32f(device, flowTex_, packed.data(), N, N, 4u)) {
        grid_ = g;
        uploadedVersion_ = frame.waterFlow->version;
    }
}

void WaterFlowGpu::reset(SDL_GPUDevice* device) {
    grid_ = {};
    uploadedVersion_ = 0;
    if (!device || !flowTex_) return;
    constexpr uint32_t N = uint32_t(derivean::sim::WaterFlowGridSize);
    std::vector<float> zeros(size_t(N) * N * 4u * 4u, 0.0f);
    for (size_t i = 0; i < size_t(N) * N; ++i) {
        zeros[i * 4u + 0u] = 60.0f;
    }
    updateTexture2dArrayRgba32f(device, flowTex_, zeros.data(), N, N, 4u);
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
