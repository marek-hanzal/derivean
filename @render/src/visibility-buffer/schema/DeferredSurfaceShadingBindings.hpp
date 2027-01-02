#pragma once

namespace derivean::render {
namespace auroraAirglow {
class AuroraAirglowRenderer;
} // namespace auroraAirglow

namespace contactShadows {
class ContactShadowsRenderer;
} // namespace contactShadows

namespace proceduralPbrCache {
class ProceduralPbrTextureCache;
} // namespace proceduralPbrCache

namespace radianceCascades {
class RadianceCascadesRenderer;
} // namespace radianceCascades

namespace sparseSdf {
class SparseSignedDistanceRenderer;
} // namespace sparseSdf

namespace virtualShadowMaps {
class VirtualShadowMapRenderer;
} // namespace virtualShadowMaps

namespace virtualTerrainTexturing {
class VirtualTerrainTexturingRenderer;
} // namespace virtualTerrainTexturing

namespace visibilityBitmaskOcclusion {
class VisibilityBitmaskOcclusionRenderer;
} // namespace visibilityBitmaskOcclusion

namespace volumetricShadows {
class VolumetricShadowMapRenderer;
} // namespace volumetricShadows

namespace world {
struct AtmosphereLookupSamplingUniforms;
class AtmosphereLookupTextures;
class SurfaceLightingClipmap;
class VolumetricCloudNoiseTextures;
} // namespace world

namespace visibilityBuffer {

// Non-owning read-only shading inputs shared by full-resolution and 2x2 coarse VRS deferred surface shading passes.
struct DeferredSurfaceShadingBindings {
    const world::AtmosphereLookupSamplingUniforms* atmosphereLookupUniforms = nullptr;
    const world::SurfaceLightingClipmap* surfaceClipmap = nullptr;
    const world::VolumetricCloudNoiseTextures* volumetricCloudNoise = nullptr;
    const world::AtmosphereLookupTextures* atmosphereLookupTextures = nullptr;
    const sparseSdf::SparseSignedDistanceRenderer* sparseSignedDistanceRenderer = nullptr;
    const proceduralPbrCache::ProceduralPbrTextureCache* proceduralPbrTextureCache = nullptr;
    const virtualShadowMaps::VirtualShadowMapRenderer* virtualShadowMapRenderer = nullptr;
    const contactShadows::ContactShadowsRenderer* contactShadowsRenderer = nullptr;
    const visibilityBitmaskOcclusion::VisibilityBitmaskOcclusionRenderer* visibilityBitmaskOcclusionRenderer = nullptr;
    const virtualTerrainTexturing::VirtualTerrainTexturingRenderer* virtualTerrainTexturingRenderer = nullptr;
    const radianceCascades::RadianceCascadesRenderer* radianceCascadesRenderer = nullptr;
    const auroraAirglow::AuroraAirglowRenderer* auroraAirglowRenderer = nullptr;
    const volumetricShadows::VolumetricShadowMapRenderer* volumetricShadowMapRenderer = nullptr;
};

} // namespace visibilityBuffer
} // namespace derivean::render
