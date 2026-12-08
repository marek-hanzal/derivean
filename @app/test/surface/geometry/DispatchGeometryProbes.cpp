#include "DispatchGeometryProbes.hpp"

#include "gpu/fn/TransferGpuBuffer.hpp"

#include <cstdio>
#include <fstream>
#include <iterator>
#include <limits>
#include <memory>

namespace derivean::application::test {

std::vector<GeometryProbeResult> dispatchGeometryProbes(
    const render::device::GraphicsDevice& graphicsDevice, SDL_GPUBuffer* planetTopology,
    std::vector<GeometryProbe> probes, const char* shaderPath
) {
    constexpr std::uint32_t threadCount = 32;
    const auto probeCount = probes.size();
    if (probes.empty() || probes.size() >= std::numeric_limits<std::uint32_t>::max() / sizeof(GeometryProbe) - threadCount) {
        return {};
    }
    const auto paddedCount = ((probeCount + threadCount - 1) / threadCount) * threadCount;
    const GeometryProbe padding = probes.front();
    probes.resize(paddedCount, padding);
    std::ifstream shaderStream(shaderPath, std::ios::binary);
    const std::vector<std::uint8_t> shaderBytes((std::istreambuf_iterator<char>(shaderStream)), {});
    if (shaderBytes.empty()) {
        std::fprintf(stderr, "Cannot read geometry compute probe %s\n", shaderPath);
        return {};
    }

    auto* device = graphicsDevice.deviceHandle();
    SDL_GPUComputePipelineCreateInfo pipelineInfo{};
    pipelineInfo.code = shaderBytes.data();
    pipelineInfo.code_size = shaderBytes.size();
    pipelineInfo.entrypoint = "csMain";
#if defined(__APPLE__)
    pipelineInfo.format = SDL_GPU_SHADERFORMAT_METALLIB;
#else
    pipelineInfo.format = SDL_GPU_SHADERFORMAT_DXIL;
#endif
    pipelineInfo.num_readonly_storage_buffers = 2;
    pipelineInfo.num_readwrite_storage_buffers = 1;
    pipelineInfo.threadcount_x = threadCount;
    pipelineInfo.threadcount_y = 1;
    pipelineInfo.threadcount_z = 1;
    const auto releasePipeline = [device](SDL_GPUComputePipeline* handle) { SDL_ReleaseGPUComputePipeline(device, handle); };
    const auto releaseBuffer = [device](SDL_GPUBuffer* handle) { SDL_ReleaseGPUBuffer(device, handle); };
    const auto releaseTransfer = [device](SDL_GPUTransferBuffer* handle) { SDL_ReleaseGPUTransferBuffer(device, handle); };
    const std::unique_ptr<SDL_GPUComputePipeline, decltype(releasePipeline)> pipeline(
        SDL_CreateGPUComputePipeline(device, &pipelineInfo), releasePipeline);
    const std::unique_ptr<SDL_GPUBuffer, decltype(releaseBuffer)> input(graphicsDevice.createInitializedStorageBuffer(
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, probes.data(), static_cast<std::uint32_t>(probes.size() * sizeof(GeometryProbe))
    ), releaseBuffer);
    const auto resultBytes = static_cast<std::uint32_t>(paddedCount * sizeof(GeometryProbeResult));
    const std::unique_ptr<SDL_GPUBuffer, decltype(releaseBuffer)> output(graphicsDevice.createInitializedStorageBuffer(
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE, nullptr, resultBytes
    ), releaseBuffer);
    const SDL_GPUTransferBufferCreateInfo transferInfo{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, resultBytes, 0};
    const std::unique_ptr<SDL_GPUTransferBuffer, decltype(releaseTransfer)> download(
        SDL_CreateGPUTransferBuffer(device, &transferInfo), releaseTransfer);
    if (!pipeline || !input || !output || !download) {
        return {};
    }

    auto* commandBuffer = SDL_AcquireGPUCommandBuffer(device);
    if (!commandBuffer) {
        return {};
    }
    const SDL_GPUStorageBufferReadWriteBinding outputBinding{output.get(), false};
    auto* computePass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0, &outputBinding, 1);
    if (!computePass) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        return {};
    }
    SDL_GPUBuffer* inputBindings[]{input.get(), planetTopology};
    SDL_BindGPUComputePipeline(computePass, pipeline.get());
    SDL_BindGPUComputeStorageBuffers(computePass, 0, inputBindings, 2);
    SDL_DispatchGPUCompute(computePass, static_cast<std::uint32_t>(paddedCount / threadCount), 1, 1);
    SDL_EndGPUComputePass(computePass);
    if (!SDL_SubmitGPUCommandBuffer(commandBuffer)) {
        return {};
    }
    std::vector<GeometryProbeResult> results(paddedCount);
    if (!render::simulation::downloadBufferBlocking(device, output.get(), download.get(), results.data(), resultBytes)) {
        return {};
    }
    results.resize(probeCount);
    return results;
}

} // namespace derivean::application::test
