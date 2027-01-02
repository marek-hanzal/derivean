// Cohesive PrismaticColumnMeshletRenderer RAII service (280 lines): lazily allocates and dispatches the GPU
// 5-7-sided procedural cooling column pool, shadow-cascade depth draws, Reverse-Z Visibility Channel 2 rasterization,
// and analytical visibility compute resolve for Band A outcrops (zero GPU memory allocated on non-columnar worlds).
#include "prismatic-meshlets/service/PrismaticColumnMeshletRenderer.hpp"

#include "device/fn/GpuCommandCounters.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "gpu-meshlets/fn/ExtractFrustumPlanes.hpp"
#include "prismatic-meshlets/constant/PrismaticColumnMeshletConstants.hpp"
#include "prismatic-meshlets/schema/PrismaticColumnBuildUniforms.hpp"
#include "visibility-buffer/constant/VisibilityBufferConstants.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::prismaticMeshlets {
namespace {

using namespace terrain::prismaticMeshlets;

[[nodiscard]] float positiveFraction(float value) noexcept {
    return value - std::floor(value);
}

// Matches Slang computeWorldLockedCoolingPlaneUnits(grid, shearedChartXZ, cellSpacingMeters) for CPU grid centering.
[[nodiscard]] glm::vec2 computeWorldLockedCoolingPlaneUnitsOnHost(const terrain::sparseSdf::SparseSdfGridUniforms& grid,
                                                                  glm::vec2 shearedChartXZ,
                                                                  float cellSpacingMeters) noexcept {
    const float inverseSpacing = 1.0f / std::max(cellSpacingMeters, 0.20f);
    const glm::ivec3 anchorWhole{grid.anchorWorldWholeMetersAndSeedLow.x, grid.anchorWorldWholeMetersAndSeedLow.y,
                                 grid.anchorWorldWholeMetersAndSeedLow.z};
    const auto splitHighBlock = [](std::int32_t value) noexcept -> std::int32_t {
        return (value / 1024) * 1024;
    };
    const glm::ivec3 anchorHigh{splitHighBlock(anchorWhole.x), splitHighBlock(anchorWhole.y),
                                splitHighBlock(anchorWhole.z)};
    const glm::ivec3 anchorLow = anchorWhole - anchorHigh;

    const glm::vec3 eastAxis{grid.chartEastWorldAndRadius};
    const glm::vec3 southAxis{grid.chartSouthWorldAndBandAOuter};
    const glm::vec3 eastHigh = glm::round(eastAxis * 1024.0f) * (1.0f / 1024.0f);
    const glm::vec3 eastLow = eastAxis - eastHigh;
    const glm::vec3 southHigh = glm::round(southAxis * 1024.0f) * (1.0f / 1024.0f);
    const glm::vec3 southLow = southAxis - southHigh;

    const float anchorEastCycles =
        positiveFraction(glm::dot(glm::vec3(anchorHigh), eastHigh) * inverseSpacing) +
        positiveFraction((glm::dot(glm::vec3(anchorHigh), eastLow) + glm::dot(glm::vec3(anchorLow), eastAxis)) *
                         inverseSpacing);
    const float anchorSouthCycles =
        positiveFraction(glm::dot(glm::vec3(anchorHigh), southHigh) * inverseSpacing) +
        positiveFraction((glm::dot(glm::vec3(anchorHigh), southLow) + glm::dot(glm::vec3(anchorLow), southAxis)) *
                         inverseSpacing);

    const glm::vec3 anchorFraction{grid.anchorWorldFractionAndSeedHigh};
    const float localEastMeters = glm::dot(anchorFraction, eastAxis) + shearedChartXZ.x;
    const float localSouthMeters = glm::dot(anchorFraction, southAxis) + shearedChartXZ.y;
    return {anchorEastCycles + localEastMeters * inverseSpacing, anchorSouthCycles + localSouthMeters * inverseSpacing};
}

[[nodiscard]] bool findActiveColumnarSpacingMeters(const terrain::sparseSdf::ColumnContextClipmapState& clipmapState,
                                                   float& spacingMetersOut) noexcept {
    spacingMetersOut = 1.0f;
    for (const terrain::sparseSdf::GpuGeologicalStackRecipe& recipe : clipmapState.gpuRecipes) {
        if (recipe.pass4ColumnarCooling.x > 0.15f) {
            const float cellRadiusMeters = std::clamp(recipe.pass4ColumnarCooling.y, 0.25f, 1.10f);
            spacingMetersOut = cellRadiusMeters * 1.94f;
            return true;
        }
    }
    return false;
}

void populateGridOriginAndDimensions(const terrain::sparseSdf::SparseSdfGridUniforms& gridUniforms,
                                     const glm::vec2& observerHorizontalMeters, float referenceSpacingMeters,
                                     float searchRadiusMeters,
                                     PrismaticColumnBuildUniforms& buildUniformsInOut) noexcept {
    constexpr float hexagonalRowHeight = 0.8660254f;
    const glm::vec2 observerCoolingUnits =
        computeWorldLockedCoolingPlaneUnitsOnHost(gridUniforms, observerHorizontalMeters, referenceSpacingMeters);
    const float halfSpanUnits = (searchRadiusMeters + 12.0f) / std::max(referenceSpacingMeters, 0.40f);
    const int centerRow = static_cast<int>(std::floor(observerCoolingUnits.y / hexagonalRowHeight));
    const int centerColumn = static_cast<int>(std::floor(observerCoolingUnits.x));
    const int halfColumns = std::clamp(static_cast<int>(std::ceil(halfSpanUnits)) + 2, 8, 180);
    const int halfRows = std::clamp(static_cast<int>(std::ceil(halfSpanUnits / hexagonalRowHeight)) + 2, 8, 200);
    buildUniformsInOut.cellGridOriginAndDimensions = {
        centerColumn - halfColumns,
        centerRow - halfRows,
        halfColumns * 2 + 1,
        halfRows * 2 + 1,
    };
}

} // namespace

PrismaticColumnMeshletRenderer::~PrismaticColumnMeshletRenderer() {
    release();
}

bool PrismaticColumnMeshletRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (device_ != nullptr) {
        return true;
    }
    device_ = graphicsDevice.deviceHandle();
    if (device_ == nullptr) {
        return false;
    }
    pipelines_ = acquirePrismaticColumnMeshletPipelineSet(graphicsDevice);
    if (!pipelines_.isComplete()) {
        release();
        return false;
    }
    return true;
}

void PrismaticColumnMeshletRenderer::release() noexcept {
    releasePrismaticColumnBufferResources(device_, bufferResources_);
    device_ = nullptr;
    pipelines_ = {};
    staticIndexBufferUploaded_ = false;
    pendingStaticIndexUpload_ = false;
    activeForCurrentFrame_ = false;
    lastBuildEncodeMilliseconds_ = 0.0;
}

void PrismaticColumnMeshletRenderer::finishSubmission(bool wasSubmitted) noexcept {
    if (wasSubmitted && pendingStaticIndexUpload_) {
        staticIndexBufferUploaded_ = true;
    }
    pendingStaticIndexUpload_ = false;
}

bool PrismaticColumnMeshletRenderer::prepareAndBuildFrame(
    SDL_GPUCommandBuffer* commandBuffer, const terrain::sparseSdf::SparseSdfGridUniforms& gridUniforms,
    const terrain::sparseSdf::ColumnContextClipmapState& clipmapState, SDL_GPUBuffer* columnContextClipmapBuffer,
    SDL_GPUBuffer* stackRecipesBuffer, const world::PlanetSurfaceUniforms& surfaceUniforms, bool bandAActive) noexcept {
    activeForCurrentFrame_ = false;
    lastBuildEncodeMilliseconds_ = 0.0;
    if (device_ == nullptr || commandBuffer == nullptr || !pipelines_.isComplete() || !bandAActive ||
        columnContextClipmapBuffer == nullptr || stackRecipesBuffer == nullptr) {
        return true;
    }

    float referenceSpacingMeters = 1.0f;
    if (!findActiveColumnarSpacingMeters(clipmapState, referenceSpacingMeters)) {
        return true;
    }

    const auto started = std::chrono::steady_clock::now();
    if (bufferResources_.capacityColumnCount == 0U) {
        if (!createPrismaticColumnBufferResources(device_, productionPrismaticColumnMaximumCapacity,
                                                  bufferResources_)) {
            return false;
        }
        staticIndexBufferUploaded_ = false;
    }
    if (!staticIndexBufferUploaded_) {
        if (!uploadStaticPrismaticColumnIndexTable(device_, commandBuffer, bufferResources_)) {
            return false;
        }
        pendingStaticIndexUpload_ = true;
    }
    if (!resetPrismaticColumnIndirectDrawCommand(device_, commandBuffer, bufferResources_)) {
        return false;
    }

    const std::uint32_t planetSeed = static_cast<std::uint32_t>(gridUniforms.anchorWorldWholeMetersAndSeedLow.w) ^
                                     std::bit_cast<std::uint32_t>(gridUniforms.anchorWorldFractionAndSeedHigh.w);
    const glm::vec3 observerChart{gridUniforms.observerChartAndElapsedSeconds};
    const glm::vec2 observerHorizontal{observerChart.x, observerChart.z};

    PrismaticColumnBuildUniforms baseUniforms{};
    baseUniforms.frustumPlanes =
        gpuMeshlets::extractNormalizedFrustumPlanesZeroToOneDepth(surfaceUniforms.viewProjection);
    baseUniforms.observerChartAndMaximumRadiusMeters = {observerChart, productionPrismaticColumnOuterFadeEndMeters};
    baseUniforms.referenceSpacingAndInnerRadiusMeters = {
        referenceSpacingMeters, productionPrismaticColumnInnerRadiusMeters,
        productionPrismaticColumnOuterFadeStartMeters, productionPrismaticColumnOuterFadeEndMeters};
    baseUniforms.capacityAndPassFlags = {bufferResources_.capacityColumnCount, 0U, planetSeed, 0U};
    baseUniforms.eyeMetersAndRadius = surfaceUniforms.eyeMetersAndRadius;

    const std::array<SDL_GPUBuffer*, 2U> readOnlyBuffers{columnContextClipmapBuffer, stackRecipesBuffer};
    const auto dispatchBuildBand = [&](std::uint32_t passMode, float searchRadiusMeters, bool cycleOutput) noexcept {
        PrismaticColumnBuildUniforms passUniforms = baseUniforms;
        passUniforms.capacityAndPassFlags.y = passMode;
        populateGridOriginAndDimensions(gridUniforms, observerHorizontal, referenceSpacingMeters, searchRadiusMeters,
                                        passUniforms);

        const std::array<SDL_GPUStorageBufferReadWriteBinding, 3U> writeBindings{{
            {.buffer = bufferResources_.verticesBuffer, .cycle = cycleOutput},
            {.buffer = bufferResources_.instancesBuffer, .cycle = cycleOutput},
            {.buffer = bufferResources_.indirectCommandBuffer, .cycle = false},
        }};
        SDL_GPUComputePass* buildPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, writeBindings.data(), 3U);
        if (buildPass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(buildPass, pipelines_.buildColumnsPipeline);
        SDL_BindGPUComputeStorageBuffers(buildPass, 0U, readOnlyBuffers.data(), 2U);
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &gridUniforms, sizeof(gridUniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 1U, &passUniforms, sizeof(passUniforms));
        const auto groupCountX = static_cast<std::uint32_t>((passUniforms.cellGridOriginAndDimensions.z + 7) / 8);
        const auto groupCountY = static_cast<std::uint32_t>((passUniforms.cellGridOriginAndDimensions.w + 7) / 8);
        SDL_DispatchGPUCompute(buildPass, groupCountX, groupCountY, 1U);
        SDL_EndGPUComputePass(buildPass);
        return true;
    };

    // Pass 0: Inner omnidirectional band (0..36 m) ALWAYS gets first slots so foreground columns & shadows never
    // starve. Pass 1: Outer frustum-culled band (36..128 m) fills remaining slots out to the Band A carving envelope
    // fade.
    if (!dispatchBuildBand(0U, productionPrismaticColumnInnerRadiusMeters, true) ||
        !dispatchBuildBand(1U, productionPrismaticColumnOuterFadeEndMeters, false)) {
        return false;
    }

    activeForCurrentFrame_ = true;
    lastBuildEncodeMilliseconds_ =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    return true;
}

void PrismaticColumnMeshletRenderer::attachVisibilityChannelBindings(
    visibilityBuffer::VisibilityChannelBindings& bindingsInOut, SDL_GPUBuffer* columnContextClipmapBuffer,
    const terrain::sparseSdf::SparseSdfGridUniforms& gridUniforms) const noexcept {
    if (!activeForCurrentFrame_ || bufferResources_.verticesBuffer == nullptr ||
        bufferResources_.staticIndexBuffer == nullptr || bufferResources_.instancesBuffer == nullptr ||
        columnContextClipmapBuffer == nullptr) {
        return;
    }
    bindingsInOut.activeChannelMask |= visibilityBuffer::visibilityChannelBitMask(
        visibilityBuffer::VisibilityChannelIdentifier::ProceduralArchetypeMeshlet);
    bindingsInOut.prismaticColumnVertexBuffer = bufferResources_.verticesBuffer;
    bindingsInOut.prismaticColumnIndexBuffer = bufferResources_.staticIndexBuffer;
    bindingsInOut.prismaticColumnInstanceBuffer = bufferResources_.instancesBuffer;
    bindingsInOut.columnContextClipmapBuffer = columnContextClipmapBuffer;
    bindingsInOut.sparseSdfGridUniforms = &gridUniforms;
}

void PrismaticColumnMeshletRenderer::drawVisibility(
    SDL_GPURenderPass* visibilityRenderPass, SDL_GPUCommandBuffer* commandBuffer,
    const world::PlanetSurfaceUniforms& surfaceUniforms) const noexcept {
    if (!activeForCurrentFrame_ || visibilityRenderPass == nullptr || commandBuffer == nullptr ||
        pipelines_.visibilityPipeline == nullptr || bufferResources_.verticesBuffer == nullptr ||
        bufferResources_.staticIndexBuffer == nullptr || bufferResources_.indirectCommandBuffer == nullptr) {
        return;
    }
    SDL_BindGPUGraphicsPipeline(visibilityRenderPass, pipelines_.visibilityPipeline);
    SDL_BindGPUVertexStorageBuffers(visibilityRenderPass, 0U, &bufferResources_.verticesBuffer, 1U);
    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &surfaceUniforms, sizeof(surfaceUniforms));
    const SDL_GPUBufferBinding indexBinding{.buffer = bufferResources_.staticIndexBuffer, .offset = 0U};
    SDL_BindGPUIndexBuffer(visibilityRenderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);
    device::drawGpuIndexedPrimitivesIndirect(visibilityRenderPass, bufferResources_.indirectCommandBuffer, 0U, 1U);
}

void PrismaticColumnMeshletRenderer::drawShadowCascade(SDL_GPURenderPass* shadowRenderPass,
                                                       SDL_GPUCommandBuffer* commandBuffer,
                                                       const world::PlanetSurfaceUniforms& passUniforms,
                                                       std::uint32_t cascadeIndex) const noexcept {
    // Cascades 0 & 1 cover close/mid Band A (0..180 m); skip distant cascades 2 & 3 where columns are sub-pixel.
    if (!activeForCurrentFrame_ || cascadeIndex > 1U || shadowRenderPass == nullptr || commandBuffer == nullptr ||
        pipelines_.shadowDepthPipeline == nullptr || bufferResources_.verticesBuffer == nullptr ||
        bufferResources_.staticIndexBuffer == nullptr || bufferResources_.indirectCommandBuffer == nullptr) {
        return;
    }
    SDL_BindGPUGraphicsPipeline(shadowRenderPass, pipelines_.shadowDepthPipeline);
    SDL_BindGPUVertexStorageBuffers(shadowRenderPass, 0U, &bufferResources_.verticesBuffer, 1U);
    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &passUniforms, sizeof(passUniforms));
    const SDL_GPUBufferBinding indexBinding{.buffer = bufferResources_.staticIndexBuffer, .offset = 0U};
    SDL_BindGPUIndexBuffer(shadowRenderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);
    device::drawGpuIndexedPrimitivesIndirect(shadowRenderPass, bufferResources_.indirectCommandBuffer, 0U, 1U);
}

} // namespace derivean::render::prismaticMeshlets
