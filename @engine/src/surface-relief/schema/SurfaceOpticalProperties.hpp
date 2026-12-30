#pragma once

namespace derivean::engine::surfaceExplorer {

// Physical surface micro-optical attributes driving GPU micro-normal grain, stratigraphic rock bedding,
// moisture films, snow/ice reflectance, and dielectric GGX roughness without material-name branches.
struct SurfaceOpticalProperties {
    float roughness = 0.88f;           // [0.08, 0.98], default dry matte rock
    float wetness = 0.0f;              // [0.0, 1.0], coastal splash / riparian moisture
    float exposedBedrockStrata = 0.0f; // [0.0, 1.0], cliff/canyon/ridge strata exposure
    float snowIceCover = 0.0f;         // [0.0, 1.0], alpine/polar snowpack & glacial ice
    float mineralGrainScale = 0.34f;   // [0.0, 1.0], 0=fine sand/snow, 0.33=granite/sandstone, 0.67=basalt, 1=talus

    [[nodiscard]] bool operator==(const SurfaceOpticalProperties&) const noexcept = default;
};

} // namespace derivean::engine::surfaceExplorer
