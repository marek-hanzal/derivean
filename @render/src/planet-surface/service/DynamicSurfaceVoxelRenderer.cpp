#include "planet-surface/service/DynamicSurfaceVoxelRenderer.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "hdr-bloom/constant/HdrBloomSettings.hpp"
#include "planet-surface/fn/AcquireSurfaceDepthGraphicsPipeline.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"

#include <bit>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/gtc/quaternion.hpp>
#include <glm/mat3x3.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::world {
namespace {

constexpr std::uint32_t wordsPerDynamicVoxelInstance = 4U;
constexpr std::uint32_t verticesPerDynamicVoxelCube = 36U;

[[nodiscard]] SDL_GPUGraphicsPipeline* acquireDynamicSurfaceVoxelPipeline(const device::GraphicsDevice& graphicsDevice,
                                                                          SDL_GPUTextureFormat requestedColorFormat) {
    const device::ShaderLoadSpecification vertexShaderSpecification{
        .resourcePath = "shader/planet-surface/DynamicSurfaceVoxel.vert",
        .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
        .storageBufferCount = 1U,
        .uniformBufferCount = 1U,
    };
    const device::ShaderLoadSpecification fragmentShaderSpecification{
        .resourcePath = "shader/planet-surface/DynamicSurfaceVoxel.frag",
        .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
        .samplerCount = 0U,
        .uniformBufferCount = 1U,
    };
    return acquireSurfaceDepthGraphicsPipeline(graphicsDevice, "planet-surface-dynamic-voxels", requestedColorFormat,
                                               vertexShaderSpecification, fragmentShaderSpecification, true,
                                               SDL_GPU_COMPAREOP_GREATER);
}

} // namespace

DynamicSurfaceVoxelRenderer::~DynamicSurfaceVoxelRenderer() {
    release();
}

bool DynamicSurfaceVoxelRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (device_ != nullptr) {
        return true;
    }
    device_ = graphicsDevice.deviceHandle();
    if (device_ == nullptr) {
        return false;
    }
    hdrPipeline_ = acquireDynamicSurfaceVoxelPipeline(graphicsDevice, hdrSceneTextureFormat);
    sdrPipeline_ = acquireDynamicSurfaceVoxelPipeline(graphicsDevice, graphicsDevice.swapchainFormat());
    if (hdrPipeline_ == nullptr || sdrPipeline_ == nullptr) {
        release();
        return false;
    }
    return true;
}

void DynamicSurfaceVoxelRenderer::release() noexcept {
    if (device_ != nullptr) {
        if (transferBuffer_ != nullptr) {
            SDL_ReleaseGPUTransferBuffer(device_, transferBuffer_);
        }
        if (storageBuffer_ != nullptr) {
            SDL_ReleaseGPUBuffer(device_, storageBuffer_);
        }
    }
    device_ = nullptr;
    hdrPipeline_ = nullptr;
    sdrPipeline_ = nullptr;
    storageBuffer_ = nullptr;
    transferBuffer_ = nullptr;
    capacityBytes_ = 0U;
    uploadedInstanceCount_ = 0U;
}

bool DynamicSurfaceVoxelRenderer::ensureBufferCapacity(std::uint32_t requiredBytes) {
    if (capacityBytes_ >= requiredBytes) {
        return true;
    }
    const std::uint32_t nextCapacity = std::bit_ceil(std::max(requiredBytes, 4096U));
    const SDL_GPUBufferCreateInfo storageInformation{SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ, nextCapacity, 0U};
    const SDL_GPUTransferBufferCreateInfo transferInformation{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, nextCapacity, 0U};
    auto* storage = SDL_CreateGPUBuffer(device_, &storageInformation);
    if (storage == nullptr) {
        return false;
    }
    auto* transfer = SDL_CreateGPUTransferBuffer(device_, &transferInformation);
    if (transfer == nullptr) {
        SDL_ReleaseGPUBuffer(device_, storage);
        return false;
    }
    if (transferBuffer_ != nullptr) {
        SDL_ReleaseGPUTransferBuffer(device_, transferBuffer_);
    }
    if (storageBuffer_ != nullptr) {
        SDL_ReleaseGPUBuffer(device_, storageBuffer_);
    }
    storageBuffer_ = storage;
    transferBuffer_ = transfer;
    capacityBytes_ = nextCapacity;
    return true;
}

bool DynamicSurfaceVoxelRenderer::uploadInstances(
    SDL_GPUCommandBuffer* commands, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceExplorerView& view, double radiusMeters,
    std::span<const engine::surfaceBolides::DynamicSurfaceVoxelInstance> instances) {
    uploadedInstanceCount_ = 0U;
    if (device_ == nullptr || commands == nullptr || instances.empty()) {
        return true;
    }

    const std::uint32_t instanceCount = static_cast<std::uint32_t>(instances.size());
    const std::uint32_t byteCount =
        instanceCount * wordsPerDynamicVoxelInstance * static_cast<std::uint32_t>(sizeof(glm::vec4));
    if (!ensureBufferCapacity(byteCount)) {
        return false;
    }

    void* mappedMemory = SDL_MapGPUTransferBuffer(device_, transferBuffer_, true);
    if (mappedMemory == nullptr) {
        return false;
    }

    const glm::dvec3 observerWorldMeters =
        engine::surfaceExplorer::surfaceDirectionToWorld(explorer, view.eyeMeters + glm::dvec3{0.0, radiusMeters, 0.0});
    const glm::mat3 worldToChartMatrix =
        glm::transpose(glm::mat3(glm::vec3(explorer.east), glm::vec3(explorer.up), glm::vec3(explorer.south)));
    const glm::quat worldToChartQuaternion = glm::normalize(glm::quat_cast(worldToChartMatrix));

    auto* writeCursor = static_cast<glm::vec4*>(mappedMemory);
    for (const auto& instance : instances) {
        const glm::dvec3 deltaWorldMeters = instance.worldPositionMeters - observerWorldMeters;
        const glm::vec3 eyeRelativeChartMeters{
            static_cast<float>(glm::dot(deltaWorldMeters, explorer.east)),
            static_cast<float>(glm::dot(deltaWorldMeters, explorer.up)),
            static_cast<float>(glm::dot(deltaWorldMeters, explorer.south)),
        };
        const glm::quat chartOrientation = glm::normalize(worldToChartQuaternion * instance.worldOrientation);
        const float halfEdgeMeters = std::max(0.5f * instance.voxelEdgeMeters, 0.02f);

        writeCursor[0] = glm::vec4(eyeRelativeChartMeters, halfEdgeMeters);
        writeCursor[1] = glm::vec4(chartOrientation.x, chartOrientation.y, chartOrientation.z, chartOrientation.w);
        writeCursor[2] = glm::vec4(instance.matteAlbedoRgb, instance.temperatureKelvin);
        writeCursor[3] = glm::vec4(std::bit_cast<float>(instance.materialSeed), 0.0f, 0.0f, 0.0f);
        writeCursor += wordsPerDynamicVoxelInstance;
    }

    SDL_UnmapGPUTransferBuffer(device_, transferBuffer_);
    auto* copyPass = SDL_BeginGPUCopyPass(commands);
    if (copyPass == nullptr) {
        return false;
    }
    const SDL_GPUTransferBufferLocation source{transferBuffer_, 0U};
    const SDL_GPUBufferRegion destination{storageBuffer_, 0U, byteCount};
    SDL_UploadToGPUBuffer(copyPass, &source, &destination, true);
    SDL_EndGPUCopyPass(copyPass);
    uploadedInstanceCount_ = instanceCount;
    return true;
}

void DynamicSurfaceVoxelRenderer::draw(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commands,
                                       const PlanetSurfaceUniforms& uniforms,
                                       bool useLinearHdrPipeline) const noexcept {
    if (uploadedInstanceCount_ == 0U || storageBuffer_ == nullptr) {
        return;
    }
    SDL_GPUGraphicsPipeline* pipeline = useLinearHdrPipeline ? hdrPipeline_ : sdrPipeline_;
    if (pipeline == nullptr) {
        return;
    }
    SDL_BindGPUGraphicsPipeline(renderPass, pipeline);
    SDL_BindGPUVertexStorageBuffers(renderPass, 0U, &storageBuffer_, 1U);
    SDL_PushGPUVertexUniformData(commands, 0U, &uniforms, sizeof(uniforms));
    SDL_PushGPUFragmentUniformData(commands, 0U, &uniforms, sizeof(uniforms));
    SDL_DrawGPUPrimitives(renderPass, verticesPerDynamicVoxelCube, uploadedInstanceCount_, 0U, 0U);
}

} // namespace derivean::render::world
