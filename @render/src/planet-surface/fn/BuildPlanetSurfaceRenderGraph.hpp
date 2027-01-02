#pragma once

#include "planet-surface/schema/PlanetSurfaceTransientResources.hpp"
#include "render-graph/schema/RenderGraphDefinition.hpp"
#include "render-graph/service/TransientGpuResourcePool.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>

namespace derivean::render::world {

// DRS-invariant native backing parameters defining the surface render-graph transient memory topology.
struct PlanetSurfaceRenderGraphTopologyInputs {
    std::uint32_t backingWidthPixels = 0U;
    std::uint32_t backingHeightPixels = 0U;
    std::uint32_t skyLayerWidthPixels = 0U;
    std::uint32_t skyLayerHeightPixels = 0U;
    bool hasAtmosphere = false;
    bool useLinearHdrPipeline = false;
    bool useTemporalSuperResolution = false;
    bool hdrSceneSupportsComputeStorageWrite = false;
    bool hasResolvedSurfaceBuffer = false;
    bool enableAliasing = true;
    bool enableAsyncComputeOverlap = true;
    bool enableAuxiliaryAsyncCommandBuffer = false;
};

[[nodiscard]] constexpr std::uint32_t toTransientResourceIdentifier(
    PlanetSurfaceTransientTextureIdentifier identifier) noexcept {
    return static_cast<std::uint32_t>(identifier);
}

[[nodiscard]] constexpr std::uint32_t toTransientResourceIdentifier(
    PlanetSurfaceTransientBufferIdentifier identifier) noexcept {
    return static_cast<std::uint32_t>(identifier);
}

[[nodiscard]] constexpr std::uint32_t toExternalResourceIdentifier(
    PlanetSurfaceExternalResourceIdentifier identifier) noexcept {
    return static_cast<std::uint32_t>(identifier);
}

[[nodiscard]] std::uint64_t computePlanetSurfaceRenderGraphTopologyHash(
    const PlanetSurfaceRenderGraphTopologyInputs& inputs) noexcept;

// Constructs the canonical Frostbite FrameGraph (O'Donnell GDC 2017; docs/credits.md) pass-and-lifetime declaration
// for one planetary surface frame at native backing resolution (strictly independent of DRS internal render scale).
[[nodiscard]] renderGraph::RenderGraphDefinition buildPlanetSurfaceRenderGraphDefinition(
    const PlanetSurfaceRenderGraphTopologyInputs& inputs);

[[nodiscard]] bool preparePlanetSurfaceTransientPoolHandles(
    renderGraph::TransientGpuResourcePool& transientPool, const PlanetSurfaceRenderGraphTopologyInputs& topologyInputs,
    SDL_GPUTexture* mainSceneDepthTarget, SDL_GPUTexture* filmicHdrSceneTarget, SDL_GPUBuffer* resolvedSurfaceBuffer,
    PlanetSurfaceTransientHandles& handlesOut) noexcept;

} // namespace derivean::render::world
