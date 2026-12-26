#pragma once

namespace derivean::render::world {

// Float-precision baked texel attributes used at mip 0 and recursively downsampled through the Toksvig mip chain.
struct BakedSurfaceDetailTexel {
    float normalX = 0.0f;
    float normalY = 0.0f;
    float normalZ = 1.0f;
    float height = 0.5f;
    float cavityOcclusion = 1.0f;
    float albedoModulation = 0.5f;
    float roughnessOffset = 0.5f;
    float toksvigVariance = 0.0f;
    float edgeWear = 0.0f;
};

} // namespace derivean::render::world
