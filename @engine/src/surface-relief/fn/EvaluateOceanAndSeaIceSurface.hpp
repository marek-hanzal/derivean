#pragma once

#include "surface-relief/schema/OceanAndSeaIceSurfaceDecomposition.hpp"
#include "surface-relief/schema/SurfaceHydrosphereReliefFields.hpp"

#include <array>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

// Deterministic salt separating sea-ice floe fracture geometry from solidified basalt crust geometry.
[[nodiscard]] constexpr std::uint64_t derivePlanetarySeaIceFloeSeed(std::uint64_t planetSeed) noexcept {
    return (planetSeed != 0U ? planetSeed : 0x53454149434530ULL) ^ 0x6A09E667F3BCC909ULL;
}

// Perovich (1996) CRREL Monograph 96-1 sea-ice top diffuse reflectance blending bare/melting ice (~0.50 Bond) toward
// cold snow-covered consolidated pack ice (~0.62 Bond) below 258.15 K.
[[nodiscard]] glm::vec3 evaluateSeaIceTopAlbedoRgb(double surfaceTemperatureKelvin) noexcept;

// Physical Pope & Fry (1997) two-way Beer-Lambert pure-water spectral transmittance over submerged seabed rock
// paired with deep-ocean pure-water volume backscatter in linear sRGB (docs/credits.md).
[[nodiscard]] glm::vec3 evaluatePopeFryWaterAlbedoRgb(const glm::vec3& seabedAlbedoRgb,
                                                      double waterDepthMeters) noexcept;

// Orbital and flat-map natural diffuse reflectance for authoritative column water and sea-ice cover (Pope & Fry 1997;
// Perovich 1996). Dry columns (including dry sub-zero depressions) return seabedAlbedoRgb untouched.
[[nodiscard]] glm::vec3 evaluateOrbitalWaterAndIceAlbedoRgb(const glm::vec3& seabedAlbedoRgb, double waterDepthMeters,
                                                            double surfaceIceFraction,
                                                            double surfaceTemperatureKelvin) noexcept;

// Evaluates seamless equipotential ocean shoreline intersection, Pope & Fry (1997) water depth optics, and 3D
// multi-scale polygonal Voronoi sea-ice floes with Archimedes freeboard (Feistel & Wagner 2006) across any Delaunay
// triangle. Dry surfaces (including dry sub-zero basins) return untouched.
void applyOceanAndSeaIceSurfaceOverlay(const SurfaceHydrosphereReliefFields& hydrosphere,
                                       const std::array<std::uint32_t, 3U>& vertexCellIndices,
                                       const std::array<double, 3U>& barycentricWeights,
                                       glm::dvec3 surfaceDirectionUnit, double planetRadiusMeters,
                                       std::uint64_t planetSeed, double surfaceTemperatureKelvin,
                                       double& elevationMetersInOut, glm::vec3* matteAlbedoRgbInOut,
                                       double filterWidthMeters = 0.25,
                                       OceanAndSeaIceSurfaceDecomposition* decompositionOut = nullptr) noexcept;

} // namespace derivean::engine::surfaceExplorer
