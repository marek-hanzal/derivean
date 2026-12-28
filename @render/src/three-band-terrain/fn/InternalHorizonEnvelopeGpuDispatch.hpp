#pragma once

#include "planet-surface/schema/AtmosphereLookupUniforms.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "planet-surface/service/AtmosphereLookupTextures.hpp"
#include "planet-surface/service/VolumetricCloudNoiseTextures.hpp"
#include "surface-clipmap/service/SurfaceLightingClipmap.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "three-band-terrain/constant/ThreeBandTerrainRenderConstants.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::world::detail {

[[nodiscard]] inline bool isBandCRingDriftExceeded(glm::dvec2 observerChartMeters,
                                                   glm::dvec2 ringCenterMeters) noexcept {
    return std::max(std::abs(observerChartMeters.x - ringCenterMeters.x),
                    std::abs(observerChartMeters.y - ringCenterMeters.y)) > bandCMaximumRingReanchorDriftMeters;
}

[[nodiscard]] inline glm::dvec3 normalizeSolarDirectionChartUnit(
    const PlanetSurfaceUniforms& surfaceUniforms) noexcept {
    const glm::dvec3 rawDirection{static_cast<double>(surfaceUniforms.localSunAndCellsPerSide.x),
                                  static_cast<double>(surfaceUniforms.localSunAndCellsPerSide.y),
                                  static_cast<double>(surfaceUniforms.localSunAndCellsPerSide.z)};
    const double squaredLength = glm::dot(rawDirection, rawDirection);
    return squaredLength > 1.0e-8 ? (rawDirection / std::sqrt(squaredLength)) : glm::dvec3{0.0, 1.0, 0.0};
}

[[nodiscard]] inline engine::surfaceExplorer::SurfaceRelief snapshotImmutableSurfaceReliefForAsyncBuild(
    const engine::surfaceExplorer::SurfaceRelief& relief) noexcept {
    engine::surfaceExplorer::SurfaceRelief snapshot{};
    snapshot.planetaryCells = relief.planetaryCells;
    snapshot.liveBolideCraters = relief.liveBolideCraters;
    snapshot.liveSeismicEdits = relief.liveSeismicEdits;
    snapshot.sourceRunIdentity = relief.sourceRunIdentity;
    snapshot.sourceMatterRevision = relief.sourceMatterRevision;
    snapshot.baseRevision = relief.baseRevision;
    snapshot.revision = relief.revision;
    return snapshot;
}

inline void issueHorizonEnvelopeDepthPrepassDraw(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                                 SDL_GPUGraphicsPipeline* prepassPipeline,
                                                 SDL_GPUBuffer* vertexStorageBuffer, SDL_GPUBuffer* indexBuffer,
                                                 std::uint32_t indexCount,
                                                 const PlanetSurfaceUniforms& passUniforms) noexcept {
    if (prepassPipeline == nullptr || vertexStorageBuffer == nullptr || indexBuffer == nullptr || indexCount < 3U) {
        return;
    }
    SDL_BindGPUGraphicsPipeline(renderPass, prepassPipeline);
    SDL_BindGPUVertexStorageBuffers(renderPass, 0U, &vertexStorageBuffer, 1U);
    const SDL_GPUBufferBinding indexBinding{indexBuffer, 0U};
    SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_32BIT);
    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &passUniforms, sizeof(passUniforms));
    SDL_DrawGPUIndexedPrimitives(renderPass, indexCount, 1U, 0U, 0, 0U);
}

inline void issueHorizonEnvelopeOpaqueDraw(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                           SDL_GPUGraphicsPipeline* pipeline, SDL_GPUBuffer* vertexStorageBuffer,
                                           SDL_GPUBuffer* indexBuffer, std::uint32_t indexCount,
                                           const PlanetSurfaceUniforms& surfaceUniforms,
                                           const AtmosphereLookupSamplingUniforms* atmosphereLookupUniforms,
                                           const SurfaceLightingClipmap* surfaceClipmap,
                                           const VolumetricCloudNoiseTextures* volumetricCloudNoise,
                                           const AtmosphereLookupTextures* atmosphereLookupTextures) noexcept {
    if (pipeline == nullptr || vertexStorageBuffer == nullptr || indexBuffer == nullptr || indexCount < 3U) {
        return;
    }
    SDL_BindGPUGraphicsPipeline(renderPass, pipeline);
    if (surfaceClipmap != nullptr) {
        surfaceClipmap->bind(renderPass);
    }
    if (volumetricCloudNoise != nullptr) {
        volumetricCloudNoise->bind(renderPass, 3U);
    }
    if (atmosphereLookupTextures != nullptr) {
        atmosphereLookupTextures->bind(renderPass, 5U);
    }
    const AtmosphereLookupSamplingUniforms resolvedLookup =
        atmosphereLookupUniforms != nullptr ? *atmosphereLookupUniforms : AtmosphereLookupSamplingUniforms{};
    SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &surfaceUniforms, sizeof(surfaceUniforms));
    SDL_PushGPUFragmentUniformData(commandBuffer, 1U, &resolvedLookup, sizeof(resolvedLookup));
    SDL_BindGPUVertexStorageBuffers(renderPass, 0U, &vertexStorageBuffer, 1U);
    const SDL_GPUBufferBinding indexBinding{indexBuffer, 0U};
    SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_32BIT);
    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &surfaceUniforms, sizeof(surfaceUniforms));
    SDL_DrawGPUIndexedPrimitives(renderPass, indexCount, 1U, 0U, 0, 0U);
}

} // namespace derivean::render::world::detail
