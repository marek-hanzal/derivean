#pragma once

#include "fluid-continuum/schema/FluidMaterialPropertyRow.hpp"
#include "fluid-continuum/schema/FluidParticleImpulseInjection.hpp"
#include "meso-evolution/schema/LiveMesoSurfaceTilePoolBindings.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "planet-surface/schema/SurfaceFrameIdentity.hpp"
#include "sparse-sdf/schema/ColumnContextClipmapState.hpp"
#include "sparse-sdf/schema/SparseSdfGridUniforms.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "visibility-buffer/schema/VisibilityFrameUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <cstdint>
#include <optional>
#include <span>

namespace derivean::render {
namespace world {
class AtmosphereLookupTextures;
class OceanWaveFieldTextures;
class SurfaceLightingClipmap;
} // namespace world

namespace unifiedFluid {

// Inputs for stepping Layer A (2D Shallow-Water Clipmap), #724 Shoreline Wavelets, and Layer B (3D PBF/MLS-MPM).
struct UnifiedFluidSimulationStepInputs {
    SDL_GPUCommandBuffer* commandBuffer = nullptr;
    const engine::surfaceExplorer::SurfaceExplorer* explorer = nullptr;
    const engine::surfaceExplorer::SurfaceExplorerView* explorerView = nullptr;
    const engine::surfaceExplorer::SurfaceRelief* relief = nullptr;
    const world::PlanetSurfaceUniforms* surfaceUniforms = nullptr;
    const terrain::sparseSdf::SparseSdfGridUniforms* sparseSdfGridUniforms = nullptr;
    SDL_GPUBuffer* columnContextClipmapBuffer = nullptr;
    const terrain::sparseSdf::ColumnContextClipmapState* clipmapState = nullptr;
    SDL_GPUTexture* sparseSdfBrickAtlasTexture = nullptr;
    SDL_GPUTexture* sparseSdfIndirectionClipmapTexture = nullptr;
    bool sparseSdfBandAActive = false;
    terrain::meso_evolution::LiveMesoSurfaceTilePoolBindings liveMesoTilePoolBindings{};
    world::SurfaceFrameIdentity frameIdentity{};
    double planetRadiusMeters = 6'371'000.0;
    double liveSurfaceElapsedSeconds = 0.0;
    float explicitStepDeltaSecondsOverride = -1.0f;
    bool enableShallowWaterClipmap = true;
    bool enableShorelineWavelets = true;
    bool enableThreeDimensionalParticles = true;
    bool enableRefractiveCaustics = true;
    bool enableUnderwaterGodRays = true;
    bool forceResetSimulationState = false;
    std::optional<engine::fluidContinuum::FluidMaterialPropertyRow> materialOverride{};
    std::span<const engine::fluidContinuum::FluidParticleImpulseInjection> impulseInjections{};
};

// Inputs for #730 Pre-Translucent Analytic Refractive Caustics pass over submerged VisBuffer seabed.
struct UnifiedFluidSubmergedCausticsPassInputs {
    SDL_GPUCommandBuffer* commandBuffer = nullptr;
    SDL_GPUTexture* activeSceneColorTarget = nullptr;
    SDL_GPUTextureFormat colorTargetFormat = SDL_GPU_TEXTUREFORMAT_INVALID;
    SDL_GPUBuffer* visibilityDepthBuffer = nullptr;
    SDL_GPUBuffer* resolvedSurfaceBuffer = nullptr;
    SDL_GPUBuffer* columnContextClipmapBuffer = nullptr;
    const terrain::sparseSdf::SparseSdfGridUniforms* sparseSdfGridUniforms = nullptr;
    const world::OceanWaveFieldTextures* oceanWaveFieldTextures = nullptr;
    const world::SurfaceLightingClipmap* surfaceClipmap = nullptr;
    const visibilityBuffer::VisibilityCameraFrameUniforms* cameraFrameUniforms = nullptr;
    const world::PlanetSurfaceUniforms* surfaceUniforms = nullptr;
    std::uint32_t backingWidthPixels = 0U;
    std::uint32_t backingHeightPixels = 0U;
    float nearPlaneMeters = 0.1f;
    float farPlaneMeters = 100000.0f;
    bool useLinearHdrPipeline = false;
    std::optional<SDL_Rect> activeSceneViewport{};
};

// Inputs for Layer C 3D Particle Splatting, 2-pass Truong & Yuksel Narrow-Range Bilateral Filter, and Composite.
struct UnifiedFluidNarrowRangePassInputs {
    SDL_GPUCommandBuffer* commandBuffer = nullptr;
    SDL_GPUTexture* activeSceneColorTarget = nullptr;
    SDL_GPUTextureFormat colorTargetFormat = SDL_GPU_TEXTUREFORMAT_INVALID;
    SDL_GPUTexture* sceneDepthTarget = nullptr;
    SDL_GPUBuffer* visibilityDepthBuffer = nullptr;
    SDL_GPUTexture* opaqueSceneColorCopyTexture = nullptr;
    const world::AtmosphereLookupTextures* atmosphereLookupTextures = nullptr;
    const world::SurfaceLightingClipmap* surfaceClipmap = nullptr;
    const visibilityBuffer::VisibilityCameraFrameUniforms* cameraFrameUniforms = nullptr;
    const world::PlanetSurfaceUniforms* surfaceUniforms = nullptr;
    float verticalFieldOfViewRadians = 1.04719755f;
    float aspectRatio = 16.0f / 9.0f;
    std::uint32_t backingWidthPixels = 0U;
    std::uint32_t backingHeightPixels = 0U;
    float nearPlaneMeters = 0.1f;
    float farPlaneMeters = 100000.0f;
    bool useLinearHdrPipeline = false;
    std::optional<SDL_Rect> activeSceneViewport{};
};

// Inputs for #730 Post-Translucent Underwater Spectral Extinction & Volumetric God-Rays (only when camera submerged).
struct UnifiedFluidUnderwaterGodRaysPassInputs {
    SDL_GPUCommandBuffer* commandBuffer = nullptr;
    SDL_GPUTexture* activeSceneColorTarget = nullptr;
    SDL_GPUTextureFormat colorTargetFormat = SDL_GPU_TEXTUREFORMAT_INVALID;
    SDL_GPUBuffer* visibilityDepthBuffer = nullptr;
    const world::OceanWaveFieldTextures* oceanWaveFieldTextures = nullptr;
    const world::SurfaceLightingClipmap* surfaceClipmap = nullptr;
    const visibilityBuffer::VisibilityCameraFrameUniforms* cameraFrameUniforms = nullptr;
    const world::PlanetSurfaceUniforms* surfaceUniforms = nullptr;
    std::uint32_t backingWidthPixels = 0U;
    std::uint32_t backingHeightPixels = 0U;
    float nearPlaneMeters = 0.1f;
    float farPlaneMeters = 100000.0f;
    bool useLinearHdrPipeline = false;
    std::optional<SDL_Rect> activeSceneViewport{};
};

} // namespace unifiedFluid
} // namespace derivean::render
