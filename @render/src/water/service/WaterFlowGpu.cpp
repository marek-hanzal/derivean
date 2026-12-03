#include "water/service/WaterFlowGpu.hpp"

#include <cstdio>
#include <vector>

namespace derivean::render {

bool WaterFlowGpu::init(GpuContext& gpu) {
    constexpr uint32_t N = uint32_t(derivean::water::WaterFlowGridSize);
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

void WaterFlowGpu::sync(SDL_GPUDevice* device, SDL_GPUCopyPass* copy, const derivean::Frame& frame) {
    if (!device || !flowTex_ || !frame.waterFlow) return;
    if (frame.waterFlow->version == uploadedVersion_) return;
    const auto& g = frame.waterFlow->grid;
    const uint32_t N = uint32_t(derivean::water::WaterFlowGridSize);
    const size_t cells = size_t(N) * N;
    if (g.size != derivean::water::WaterFlowGridSize || g.bedDepth.size() != cells || g.medium.size() != cells
        || g.slopeX.size() != cells || g.slopeZ.size() != cells || g.waterDepth.size() != cells
        || g.plumeTurbidity.size() != cells || g.velX.size() != cells
        || g.velZ.size() != cells || g.rapids.size() != cells
        || g.bankFoam.size() != cells || g.windFetch.size() != cells) {
        return;
    }
    packed_.assign(cells * 4u * 4u, 0.0f);
    // Keep river and ocean vectors in separate channels so coastal interpolation
    // never rotates a river with a marine vector or adds rapids to a marine sheet.
    const size_t marineLayer = cells * 4u;
    const size_t freshLayer = cells * 8u;
    const size_t inlandLayer = cells * 12u;
    for (size_t i = 0; i < cells; ++i) {
        const size_t at = i * 4u;
        packed_[at] = g.bedDepth[i];
        packed_[at + 1] = g.slopeX[i];
        packed_[at + 2] = g.slopeZ[i];
        packed_[at + 3] = g.plumeTurbidity[i];
        if (g.medium[i] == derivean::water::WaterMedium::Fresh) {
            packed_[freshLayer + at] = g.velX[i];
            packed_[freshLayer + at + 1] = g.velZ[i];
            packed_[freshLayer + at + 2] = g.rapids[i];
            packed_[freshLayer + at + 3] = g.waterDepth[i];
            packed_[inlandLayer + at] = 1.0f;
            packed_[inlandLayer + at + 1] = g.windFetch[i];
            packed_[inlandLayer + at + 2] = g.bankFoam[i];
            packed_[inlandLayer + at + 3] = (i < g.iceCover.size()) ? g.iceCover[i] : 0.0f;
        } else if (g.medium[i] == derivean::water::WaterMedium::Marine) {
            packed_[marineLayer + at] = g.velX[i];
            packed_[marineLayer + at + 1] = g.velZ[i];
            packed_[marineLayer + at + 2] = 1.0f;
            packed_[marineLayer + at + 3] = g.waterDepth[i];
        }
    }
    const bool ok = copy
        ? uploadTexture2dArrayRgba32f(device, copy, staging_, stagingCap_, flowTex_, packed_.data(), N, N, 4u)
        : updateTexture2dArrayRgba32f(device, flowTex_, packed_.data(), N, N, 4u);
    if (ok) {
        grid_ = g;
        uploadedVersion_ = frame.waterFlow->version;
    }
}

void WaterFlowGpu::reset(SDL_GPUDevice* device) {
    grid_ = {};
    uploadedVersion_ = 0;
    if (!device || !flowTex_) return;
    constexpr uint32_t N = uint32_t(derivean::water::WaterFlowGridSize);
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
    if (device && staging_) {
        SDL_ReleaseGPUTransferBuffer(device, staging_);
        staging_ = nullptr;
    }
    stagingCap_ = 0;
    packed_.clear();
    grid_ = {};
    uploadedVersion_ = 0;
}

} // namespace derivean::render
