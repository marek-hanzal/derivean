#include "planet-surface/service/PlanetSurfaceRenderer.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "planet-surface-heating/fn/ComputeSurfaceEmissionRadiance.hpp"
#include "planet-surface-picking/schema/SurfaceDepthProjection.hpp"
#include "planet-surface/fn/AcquirePlanetSurfacePipeline.hpp"
#include "planet-surface/fn/SelectVisibleSurfaceChunks.hpp"
#include "planet-surface/schema/PlanetSurfaceSkyUniforms.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "space-sky/schema/SpaceSkyLayout.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-voxel-mesh/fn/ConfigureSurfaceVoxelMesh.hpp"
#include "regional-surface-geometry/fn/BuildRegionalSurfaceGeometry.hpp"
#include "thermal-globe/fn/DrawThermalGlobe.hpp"

#include <array>
#include <bit>
#include <cmath>
#include <cstring>
#include <glm/geometric.hpp>
#include <glm/gtc/matrix_transform.hpp>
#include <numbers>

namespace derivean::render::world {

namespace {

using namespace engine::surfaceExplorer;
constexpr std::uint32_t verticesPerSide = cellsPerSurfaceChunkSide + 1U;
constexpr std::uint32_t surfaceIndicesCount = cellsPerSurfaceChunkSide * cellsPerSurfaceChunkSide * 6U;
constexpr std::uint32_t transitionVertexCount = surfaceIndicesCount + 4U * cellsPerSurfaceChunkSide * 3U;

[[nodiscard]] constexpr auto buildSurfaceIndexGrid() noexcept {
    std::array<std::uint16_t, surfaceIndicesCount> indices{};
    std::size_t index = 0;
    for (std::uint32_t row = 0; row < cellsPerSurfaceChunkSide; ++row) {
        for (std::uint32_t column = 0; column < cellsPerSurfaceChunkSide; ++column) {
            const auto corner = static_cast<std::uint16_t>(row * verticesPerSide + column);
            const auto nextRow = static_cast<std::uint16_t>(corner + verticesPerSide);
            indices[index++] = corner;
            indices[index++] = nextRow;
            indices[index++] = static_cast<std::uint16_t>(corner + 1U);
            indices[index++] = static_cast<std::uint16_t>(corner + 1U);
            indices[index++] = nextRow;
            indices[index++] = static_cast<std::uint16_t>(nextRow + 1U);
        }
    }
    return indices;
}


} // namespace

PlanetSurfaceRenderer::~PlanetSurfaceRenderer() {
    if (transfer_ != nullptr) SDL_ReleaseGPUTransferBuffer(device_, transfer_);
    if (chunks_ != nullptr) SDL_ReleaseGPUBuffer(device_, chunks_);
    if (indices_ != nullptr) SDL_ReleaseGPUBuffer(device_, indices_);
}

bool PlanetSurfaceRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (device_ != nullptr) {
        return SDL_SetError("The surface renderer is already initialized");
    }
    device_ = graphicsDevice.deviceHandle();
    surfacePipeline_ = acquirePlanetSurfacePipeline(graphicsDevice, false);
    skyPipeline_ = acquirePlanetSurfacePipeline(graphicsDevice, true);
    globePipeline_ = acquireThermalGlobePipeline(graphicsDevice);
    constexpr auto indices = buildSurfaceIndexGrid();
    indices_ = graphicsDevice.createInitializedStorageBuffer(SDL_GPU_BUFFERUSAGE_INDEX, indices.data(), sizeof(indices));
    return surfacePipeline_ != nullptr && skyPipeline_ != nullptr && globePipeline_ != nullptr && indices_ != nullptr && sky_.initialize(graphicsDevice);
}

bool PlanetSurfaceRenderer::uploadSurfaceGeometry(SDL_GPUCommandBuffer* commands) {
    if (regionalGeometry_.drawWords.empty()) {
        return true;
    }
    const auto byteCount = static_cast<std::uint32_t>(regionalGeometry_.drawWords.size() * sizeof(glm::vec4));
    if (chunkCapacityBytes_ < byteCount) {
        const auto capacity = std::bit_ceil(byteCount);
        const SDL_GPUBufferCreateInfo storageInformation{SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ, capacity, 0U};
        const SDL_GPUTransferBufferCreateInfo transferInformation{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, capacity, 0U};
        auto* storage = SDL_CreateGPUBuffer(device_, &storageInformation);
        if (storage == nullptr) return false;
        auto* transfer = SDL_CreateGPUTransferBuffer(device_, &transferInformation);
        if (transfer == nullptr) {
            SDL_ReleaseGPUBuffer(device_, storage);
            return false;
        }
        if (transfer_ != nullptr) SDL_ReleaseGPUTransferBuffer(device_, transfer_);
        if (chunks_ != nullptr) SDL_ReleaseGPUBuffer(device_, chunks_);
        chunks_ = storage;
        transfer_ = transfer;
        chunkCapacityBytes_ = capacity;
    }
    void* memory = SDL_MapGPUTransferBuffer(device_, transfer_, true);
    if (memory == nullptr) {
        return false;
    }
    std::memcpy(memory, regionalGeometry_.drawWords.data(), byteCount);
    SDL_UnmapGPUTransferBuffer(device_, transfer_);
    auto* copyPass = SDL_BeginGPUCopyPass(commands);
    if (copyPass == nullptr) {
        return false;
    }
    const SDL_GPUTransferBufferLocation source{transfer_, 0U};
    const SDL_GPUBufferRegion destination{chunks_, 0U, byteCount};
    SDL_UploadToGPUBuffer(copyPass, &source, &destination, true);
    SDL_EndGPUCopyPass(copyPass);
    return true;
}

bool PlanetSurfaceRenderer::draw(SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget, SDL_GPUTexture* depthTarget,
    const SurfaceExplorer& explorer, const SurfaceChunkStream& stream, double radiusMeters, float surfaceTemperatureKelvin, float aspectRatio,
    const SpaceSkyLayout& skyLayout, const SurfaceHeatingPatch* heatingPatch,
    SurfaceDepthProjection* depthProjection, bool showVoxelGrid) {
    constexpr float verticalFieldOfView = 62.0f * std::numbers::pi_v<float> / 180.0f;
    const float tangentHalfAngle = std::tan(0.5f * verticalFieldOfView);
    const auto* relief = heatingPatch != nullptr ? &heatingPatch->relief : nullptr;
    const auto view = readSurfaceExplorerView(explorer, radiusMeters, relief);
    selectVisibleSurfaceChunks(stream, view, radiusMeters, tangentHalfAngle, aspectRatio, visibleChunks_, relief);
    const auto viewUp = glm::cross(view.right, view.look);
    const glm::dvec3 sun(skyLayout.sunDirectionAndIrradianceScale);
    const glm::vec3 localSun(glm::dvec3{glm::dot(sun, explorer.east), glm::dot(sun, explorer.up), glm::dot(sun, explorer.south)});
    const auto projection = engine::camera::computeReversedZProjectionMatrix(
        verticalFieldOfView, aspectRatio, 0.06f, 4.0f * outerSurfaceChartExtentMeters);
    if (surfaceTemperatureKelvin != previousSurfaceTemperatureKelvin_) {
        previousSurfaceTemperatureKelvin_ = surfaceTemperatureKelvin;
        emissionRadiance_ = computeSurfaceEmissionRadiance(surfaceTemperatureKelvin);
    }
    PlanetSurfaceUniforms surface{
        projection * glm::lookAt(glm::vec3{0.0f}, glm::vec3(view.look), glm::vec3(viewUp)),
        {glm::vec3(view.eyeMeters), static_cast<float>(radiusMeters)}, {localSun, static_cast<float>(cellsPerSurfaceChunkSide)},
        {emissionRadiance_, skyLayout.sunDirectionAndIrradianceScale.w},
        {explorer.surfaceGridOriginCells, surfaceCellsPerMeter, 0U},
    };
    if (skyLayout.eclipseGeometry.sunCenterAndRadius.w > 0.0f) {
        const auto localSphere = [&explorer](glm::vec4 worldSphere) {
            const glm::dvec3 point(worldSphere);
            return glm::vec4(glm::dvec4{glm::dot(point, explorer.east), glm::dot(point, explorer.up),
                glm::dot(point, explorer.south), worldSphere.w});
        };
        surface.localEclipseGeometry = {localSphere(skyLayout.eclipseGeometry.sunCenterAndRadius),
            localSphere(skyLayout.eclipseGeometry.moonCenterAndRadius)};
    }
    surface.regionalGeometry.y = skyLayout.solarDiscAndEclipseModes.w > 0.5f ? 1U : 0U;
    surface.voxelGridVisible = showVoxelGrid;
    if (depthProjection) *depthProjection = {surface.viewProjection, view.eyeMeters};
    if (heatingPatch && (heatingPatch->fixtureFaces.size() > surface.voxelFaces.size() ||
        heatingPatch->fixtureCellEmissions.size() > surface.fixtureCellEmissions.size())) return false;
    const auto voxelFaceCount = heatingPatch != nullptr ?
        configureSurfaceVoxelMesh(surface, explorer, radiusMeters, *heatingPatch) : 0U;
    buildRegionalSurfaceGeometry(regionalGeometry_, surface, visibleChunks_, explorer, radiusMeters, relief);
    if (!uploadSurfaceGeometry(commands)) return false;
    const PlanetSurfaceSkyUniforms sky{
        {glm::vec3(surfaceDirectionToWorld(explorer, view.look)), 0.94f},
        {glm::vec3(surfaceDirectionToWorld(explorer, view.right)) * tangentHalfAngle * aspectRatio, 0.0f},
        {glm::vec3(surfaceDirectionToWorld(explorer, viewUp)) * tangentHalfAngle, 0.0f}, skyLayout,
    };

    const SDL_GPUColorTargetInfo color{.texture = colorTarget, .load_op = SDL_GPU_LOADOP_CLEAR, .store_op = SDL_GPU_STOREOP_STORE};
    const SDL_GPUDepthStencilTargetInfo depth{
        .texture = depthTarget, .clear_depth = 0.0f, .load_op = SDL_GPU_LOADOP_CLEAR,
        .store_op = depthProjection ? SDL_GPU_STOREOP_STORE : SDL_GPU_STOREOP_DONT_CARE,
        .stencil_load_op = SDL_GPU_LOADOP_DONT_CARE, .stencil_store_op = SDL_GPU_STOREOP_DONT_CARE,
    };
    auto* pass = SDL_BeginGPURenderPass(commands, &color, 1U, &depth);
    if (pass == nullptr) {
        return false;
    }
    if (!regionalGeometry_.drawWords.empty()) {
        SDL_BindGPUGraphicsPipeline(pass, surfacePipeline_);
        SDL_BindGPUVertexStorageBuffers(pass, 0U, &chunks_, 1U);
        const SDL_GPUBufferBinding indexBinding{indices_, 0U};
        SDL_BindGPUIndexBuffer(pass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);
        const auto uploadSurfaceUniforms = [&] {
            SDL_PushGPUVertexUniformData(commands, 0U, &surface, sizeof(surface));
            SDL_PushGPUFragmentUniformData(commands, 0U, &surface, sizeof(surface));
        };
        if (regionalGeometry_.chunkCount != 0U) {
            uploadSurfaceUniforms();
            SDL_DrawGPUIndexedPrimitives(pass, surfaceIndicesCount, regionalGeometry_.chunkCount, 0U, 0, 0U);
        }
        if (regionalGeometry_.transitionChunkCount != 0U) {
            surface.surfaceGrid.w = 4U;
            uploadSurfaceUniforms();
            SDL_DrawGPUPrimitives(pass, transitionVertexCount, regionalGeometry_.transitionChunkCount, 0U, 0U);
        }
        if (regionalGeometry_.mixedChunkCount != 0U) {
            surface.surfaceGrid.w = 3U;
            uploadSurfaceUniforms();
            SDL_DrawGPUPrimitives(pass, transitionVertexCount, regionalGeometry_.mixedChunkCount, 0U, 0U);
        }
        if (regionalGeometry_.wallCount != 0U) {
            surface.surfaceGrid.w = 2U;
            uploadSurfaceUniforms();
            SDL_DrawGPUPrimitives(pass, 6U, regionalGeometry_.wallCount, 0U, 0U);
        }
        if (voxelFaceCount != 0U) {
            surface.surfaceGrid.w = 1U;
            uploadSurfaceUniforms();
            SDL_DrawGPUIndexedPrimitives(pass, surfaceIndicesCount, voxelFaceCount, 0U, 0, 0U);
        }
    }
    SDL_BindGPUGraphicsPipeline(pass, skyPipeline_);
    sky_.bind(pass);
    SDL_PushGPUVertexUniformData(commands, 0U, &sky, sizeof(sky));
    SDL_PushGPUFragmentUniformData(commands, 0U, &sky, sizeof(sky));
    SDL_DrawGPUPrimitives(pass, 3U, 1U, 0U, 0U);
    SDL_EndGPURenderPass(pass);
    return true;
}

} // namespace derivean::render::world
