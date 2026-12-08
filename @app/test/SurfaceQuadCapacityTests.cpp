#include "GpuContractTests.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/fn/BuildGpuMaterialTable.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "gpu/fn/TransferGpuBuffer.hpp"
#include "surface/visibility/fn/RecordSurfaceQuadDrawFinalization.hpp"
#include "surface/color/type/CameraSubmergenceState.hpp"
#include "surface/visibility/type/SurfaceCullUniforms.hpp"
#include "surface/visibility/type/SurfaceQuadDrawCommand.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <vector>

namespace derivean::application::test {
namespace {

using QuadWords = std::array<std::uint32_t, 16>;

using render::world::SurfaceQuadDrawCommand;

constexpr std::uint32_t domainDimension = 512U;
constexpr std::uint32_t verticesPerQuad = 6U;
constexpr std::uint32_t concurrentGroupCount = 4U;
constexpr std::uint32_t concurrentCapacity = 73U;
constexpr std::uint32_t fixtureQuadCapacity = 5U * 32U * 32U;
constexpr std::uint32_t sentinelWord = 0x7FC12345U;

struct QuadEmission {
    SurfaceQuadDrawCommand command;
    std::vector<QuadWords> quads;
};

bool matchesEmission(
    const QuadEmission& emission, std::uint32_t keptQuadCount, std::uint32_t droppedQuadCount, const QuadWords& sentinel
) {
    return emission.command.draw.num_vertices == keptQuadCount * verticesPerQuad &&
        emission.command.draw.num_instances == 1U && emission.command.draw.first_vertex == 0U &&
        emission.command.draw.first_instance == 0U && emission.command.droppedQuadCount == droppedQuadCount &&
        emission.command.requestedQuadCount == keptQuadCount + droppedQuadCount &&
        std::none_of(emission.quads.begin(), emission.quads.begin() + keptQuadCount,
            [&](const QuadWords& quad) { return quad == sentinel; }) &&
        std::all_of(emission.quads.begin() + keptQuadCount, emission.quads.end(),
            [&](const QuadWords& quad) { return quad == sentinel; });
}

} // namespace

bool verifySurfaceQuadCapacity(const render::device::GraphicsDevice& graphicsDevice) {
    using engine::gpu::GpuSurfaceCellState;
    using render::simulation::downloadBufferBlocking;
    using render::simulation::uploadBufferBlocking;
    using render::world::SurfaceCullUniforms;

    SDL_GPUDevice* gpuDevice = graphicsDevice.deviceHandle();
    SDL_GPUComputePipeline* emitPipeline = graphicsDevice.acquireCachedComputePipeline(
        render::world::surfaceQuadEmissionPipelineSpecification
    );
    SDL_GPUComputePipeline* finalizePipeline = graphicsDevice.acquireCachedComputePipeline(
        render::world::surfaceQuadFinalizationPipelineSpecification
    );
    if (emitPipeline == nullptr || finalizePipeline == nullptr) {
        return false;
    }

    const auto releaseBuffer = [gpuDevice](SDL_GPUBuffer* buffer) { SDL_ReleaseGPUBuffer(gpuDevice, buffer); };
    const auto releaseTransfer = [gpuDevice](SDL_GPUTransferBuffer* buffer) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice, buffer);
    };
    const auto createBuffer = [&](SDL_GPUBufferUsageFlags usage, std::uint32_t byteCount) {
        const SDL_GPUBufferCreateInfo info{usage, byteCount, 0U};
        return std::unique_ptr<SDL_GPUBuffer, decltype(releaseBuffer)>{SDL_CreateGPUBuffer(gpuDevice, &info), releaseBuffer};
    };
    const auto createTransfer = [&](SDL_GPUTransferBufferUsage usage, std::uint32_t byteCount) {
        const SDL_GPUTransferBufferCreateInfo info{usage, byteCount, 0U};
        return std::unique_ptr<SDL_GPUTransferBuffer, decltype(releaseTransfer)>{
            SDL_CreateGPUTransferBuffer(gpuDevice, &info), releaseTransfer
        };
    };

    // D0 is dispatched by the fixture, and its outer skirts also read the neighboring D1 representation.
    constexpr std::uint32_t cellsPerDomain = domainDimension * domainDimension;
    constexpr std::uint32_t surfaceByteCount = 2U * cellsPerDomain * sizeof(GpuSurfaceCellState);
    constexpr std::uint32_t quadByteCount = (fixtureQuadCapacity + 1U) * sizeof(QuadWords);
    auto surfaceBuffer = createBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, surfaceByteCount);
    auto unusedReadBuffer = createBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, 128U);
    const auto materials = engine::gpu::buildGpuMaterialParametersTable(simulation::planet::PlanetConfiguration{});
    const std::unique_ptr<SDL_GPUBuffer, decltype(releaseBuffer)> materialTable{
        graphicsDevice.createInitializedStorageBuffer(
            SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, materials.data(),
            static_cast<std::uint32_t>(materials.size() * sizeof(materials.front()))
        ), releaseBuffer
    };
    auto quadBuffer = createBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE, quadByteCount);
    auto indirectBuffer = createBuffer(
        SDL_GPU_BUFFERUSAGE_INDIRECT | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE, sizeof(SurfaceQuadDrawCommand)
    );
    auto submergenceBuffer = createBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE, sizeof(render::world::CameraSubmergenceState));
    auto uploadBuffer = createTransfer(SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, surfaceByteCount);
    auto downloadBuffer = createTransfer(SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, quadByteCount);
    if (!surfaceBuffer || !unusedReadBuffer || !quadBuffer || !indirectBuffer || !submergenceBuffer ||
        !uploadBuffer || !downloadBuffer || !materialTable) {
        return false;
    }

    std::vector<GpuSurfaceCellState> surfaceStates(cellsPerDomain * 2U);
    for (std::uint32_t north = 0; north < domainDimension; ++north) {
        for (std::uint32_t east = 0; east < domainDimension; ++east) {
            auto& cell = surfaceStates[north * domainDimension + east];
            cell.temperatureKelvin = 320.0f;
            cell.bedrockElevationMeters = ((east + north) % 2U == 0U) ? 4.0f : 0.0f;
        }
    }
    for (auto index = cellsPerDomain; index < surfaceStates.size(); ++index) {
        surfaceStates[index].fluidDepthMeters = 16.0f;
        surfaceStates[index].temperatureKelvin = 320.0f;
    }
    if (!uploadBufferBlocking(gpuDevice, surfaceBuffer.get(), uploadBuffer.get(), surfaceStates.data(), surfaceByteCount)) {
        return false;
    }

    QuadWords sentinel;
    sentinel.fill(sentinelWord);
    const std::vector<QuadWords> initialQuads(fixtureQuadCapacity + 1U, sentinel);

    const auto dispatch = [&](SurfaceCullUniforms uniforms, std::uint32_t groupCount, QuadEmission& emission) {
        const SurfaceQuadDrawCommand resetCommand{};
        if (!uploadBufferBlocking(gpuDevice, quadBuffer.get(), uploadBuffer.get(), initialQuads.data(), quadByteCount) ||
            !uploadBufferBlocking(gpuDevice, indirectBuffer.get(), uploadBuffer.get(), &resetCommand, sizeof(resetCommand))) {
            return false;
        }
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
        if (commandBuffer == nullptr) {
            return false;
        }
        SDL_GPUStorageBufferReadWriteBinding outputs[] = {
            {quadBuffer.get(), false}, {indirectBuffer.get(), false}, {submergenceBuffer.get(), false},
        };
        SDL_GPUComputePass* pass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, outputs, 3U);
        if (pass == nullptr) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
            return false;
        }
        SDL_BindGPUComputePipeline(pass, emitPipeline);
        SDL_GPUBuffer* inputs[] = {surfaceBuffer.get(), unusedReadBuffer.get(), unusedReadBuffer.get(), materialTable.get()};
        SDL_BindGPUComputeStorageBuffers(pass, 0U, inputs, 4U);
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &uniforms, sizeof(uniforms));
        SDL_DispatchGPUCompute(pass, groupCount, groupCount, 1U);
        SDL_EndGPUComputePass(pass);
        if (!render::world::recordSurfaceQuadDrawFinalization(
                commandBuffer, finalizePipeline, indirectBuffer.get(), uniforms.maximumQuadCapacity
            )) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
            return false;
        }
        if (!SDL_SubmitGPUCommandBuffer(commandBuffer)) {
            return false;
        }
        emission.quads.resize(initialQuads.size());
        return downloadBufferBlocking(gpuDevice, indirectBuffer.get(), downloadBuffer.get(),
                   &emission.command, sizeof(emission.command)) &&
            downloadBufferBlocking(gpuDevice, quadBuffer.get(), downloadBuffer.get(), emission.quads.data(), quadByteCount);
    };

    SurfaceCullUniforms columnUniforms{};
    columnUniforms.shadowLightDirectionAndMode = glm::vec4{-1.0f, 1.0f, 1.0f, 1.0f};
    // An inset frustum selects only the southwest D0 corner column. The light sees both of its rim walls.
    columnUniforms.frustumPlanes = {{
        {1.0f, 0.0f, 0.0f, 31.97f}, {-1.0f, 0.0f, 0.0f, -31.92f},
        {0.0f, 0.0f, 1.0f, -31.92f}, {0.0f, 0.0f, -1.0f, 31.97f}, {}, {},
    }};
    columnUniforms.maximumQuadCapacity = 8U;
    QuadEmission referenceColumn;
    QuadEmission cappedColumn;
    QuadEmission emptyBuffer;
    if (!dispatch(columnUniforms, 1U, referenceColumn)) {
        return false;
    }
    columnUniforms.maximumQuadCapacity = 2U;
    const bool partialDispatched = dispatch(columnUniforms, 1U, cappedColumn);
    columnUniforms.maximumQuadCapacity = 0U;
    const bool emptyDispatched = dispatch(columnUniforms, 1U, emptyBuffer);
    const bool partialValid = matchesEmission(referenceColumn, 3U, 0U, sentinel) && partialDispatched &&
        matchesEmission(cappedColumn, 2U, 1U, sentinel) &&
        std::equal(cappedColumn.quads.begin(), cappedColumn.quads.begin() + 2U, referenceColumn.quads.begin());
    const bool emptyValid = emptyDispatched && matchesEmission(emptyBuffer, 0U, 3U, sentinel);

    SurfaceCullUniforms concurrentUniforms{};
    concurrentUniforms.cameraPositionAndPlanetRadius = glm::vec4{0.0f, 100.0f, 0.0f, 6371000.0f};
    concurrentUniforms.maximumQuadCapacity = fixtureQuadCapacity;
    QuadEmission referenceConcurrent;
    QuadEmission cappedConcurrent;
    if (!dispatch(concurrentUniforms, concurrentGroupCount, referenceConcurrent)) {
        return false;
    }
    concurrentUniforms.maximumQuadCapacity = concurrentCapacity;
    const bool concurrentDispatched = dispatch(concurrentUniforms, concurrentGroupCount, cappedConcurrent);
    const std::uint32_t requestedQuadCount = referenceConcurrent.command.draw.num_vertices / verticesPerQuad;
    bool concurrentValid = requestedQuadCount > concurrentCapacity && requestedQuadCount <= fixtureQuadCapacity &&
        matchesEmission(referenceConcurrent, requestedQuadCount, 0U, sentinel) && concurrentDispatched &&
        matchesEmission(cappedConcurrent, concurrentCapacity, requestedQuadCount - concurrentCapacity, sentinel);
    if (concurrentValid) {
        const auto referenceEnd = referenceConcurrent.quads.begin() + requestedQuadCount;
        const auto cappedEnd = cappedConcurrent.quads.begin() + concurrentCapacity;
        std::sort(referenceConcurrent.quads.begin(), referenceEnd);
        std::sort(cappedConcurrent.quads.begin(), cappedEnd);
        concurrentValid = std::includes(
            referenceConcurrent.quads.begin(), referenceEnd, cappedConcurrent.quads.begin(), cappedEnd
        );
    }

    std::printf(
        "[test-gpu] #289 partial column: uncapped=%u vertices, capped=%u vertices, dropped=%u (%s)\n"
        "[test-gpu] #289 zero capacity: vertices=%u, dropped=%u (%s)\n"
        "[test-gpu] #289 concurrent: uncapped=%u vertices, capped=%u vertices, dropped=%u (%s)\n",
        referenceColumn.command.draw.num_vertices, cappedColumn.command.draw.num_vertices,
        cappedColumn.command.droppedQuadCount, partialValid ? "PASS" : "FAIL",
        emptyBuffer.command.draw.num_vertices, emptyBuffer.command.droppedQuadCount, emptyValid ? "PASS" : "FAIL",
        referenceConcurrent.command.draw.num_vertices, cappedConcurrent.command.draw.num_vertices,
        cappedConcurrent.command.droppedQuadCount, concurrentValid ? "PASS" : "FAIL"
    );
    return partialValid && emptyValid && concurrentValid;
}

} // namespace derivean::application::test
