#pragma once

#include "surface-relief/schema/OceanAndSeaIceSurfaceDecomposition.hpp"
#include "surface-relief/schema/SurfaceHydrosphereReliefFields.hpp"
#include "surface-relief/schema/SurfaceOpticalProperties.hpp"

#include <algorithm>
#include <array>
#include <cmath>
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

// Physical Pope & Fry (1997) two-way Beer-Lambert pure-water spectral transmittance over Lekner & Dorf (1988) wetted
// submerged seabed rock paired with Case-1 pure-water subsurface water-leaving reflectance in linear sRGB (Morel &
// Prieur 1977; Gordon et al. 1988; Mobley 1994; docs/credits.md).
[[nodiscard]] glm::vec3 evaluatePopeFryWaterAlbedoRgb(const glm::vec3& seabedAlbedoRgb, double waterDepthMeters,
                                                      double seabedWetnessFraction = 1.0) noexcept;

// Lekner & Dorf (1988) Applied Optics 27(7) 1278-1280 internal-reflection wet diffuse rock reflectance
// R_wet = ((1 - R_l)(1 - p) R_dry) / (1 - p R_dry) blended by wetnessFraction in [0, 1] (docs/credits.md).
[[nodiscard]] glm::vec3 evaluateLeknerDorfWetRockAlbedoRgb(const glm::vec3& dryRockAlbedoRgb,
                                                           double wetnessFraction) noexcept;

// Koepke (1984) Applied Optics 23(11) 1816-1824 fresh aerated oceanic whitecap sea-foam linear reflectance (~0.55)
// blended onto breaking liquid wave crests by breakingFraction in [0, 1] (docs/credits.md).
[[nodiscard]] glm::vec3 evaluateKoepkeWhitecapFoamAlbedoRgb(const glm::vec3& waterAlbedoRgb,
                                                            double breakingFraction) noexcept;

// Applies coastal shoreline capillary and Stockdon et al. (2006) wave-swash run-up wet-rock darkening (Lekner & Dorf
// 1988) to dry coastal rock within [0, swashBandMeters] above the local liquid ocean waterline (docs/credits.md).
void applyCoastalSwashWetRockAlbedo(glm::vec3& dryRockAlbedoRgbInOut, double heightAboveWaterlineMeters,
                                    double localSignificantWaveHeightMeters, double shoreWetnessWeight,
                                    SurfaceOpticalProperties* opticalPropertiesInOut = nullptr) noexcept;

// Resolves band-limited polygonal sea-ice floe diffuse albedo and edge blend weight over liquid water (Perovich 1996).
void resolveSeaIceFloeSurfaceAlbedoRgb(double surfaceTemperatureKelvin, double combinedIceTaper, double albedoWeightSum,
                                       double totalCascadeAlbedoWeight, double resolvedAlbedoFloePresence,
                                       double combinedEdgeMask, double meanRoughness, const glm::vec3& waterAlbedoRgb,
                                       glm::vec3& matteAlbedoRgbInOut,
                                       OceanAndSeaIceSurfaceDecomposition* decompositionOut,
                                       SurfaceOpticalProperties* opticalPropertiesInOut = nullptr) noexcept;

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
                                       OceanAndSeaIceSurfaceDecomposition* decompositionOut = nullptr,
                                       SurfaceOpticalProperties* opticalPropertiesInOut = nullptr) noexcept;

// Computes post-crater/post-basalt ponded water depth from a strictly horizontal mesoscale lake water-surface elevation
// so raised crater rims emerge dry above the lake surface instead of wearing draped water sheets.
[[nodiscard]] inline double computeEffectiveRegionalPondedWaterDepthMeters(
    bool hasRegionalLakeSurface, double regionalLakeSurfaceElevationMeters,
    double postOverlaySolidBedElevationMeters) noexcept {
    if (!hasRegionalLakeSurface || !std::isfinite(regionalLakeSurfaceElevationMeters) ||
        !std::isfinite(postOverlaySolidBedElevationMeters)) {
        return 0.0;
    }
    return std::max(0.0, regionalLakeSurfaceElevationMeters - postOverlaySolidBedElevationMeters);
}

// Applies Priority-Flood mesoscale ponded surface water depth from the regional landscape solver when no macro
// hydrosphere water body already covers the point. Evaluates Pope & Fry (1997) water depth optics and freshwater ice
// cover below 273.15 K (Perovich 1996); dry terrain (regionalWaterDepthMeters <= 0) returns strictly untouched.
void applyRegionalPondedWaterSurfaceOverlay(double regionalWaterDepthMeters, double surfaceTemperatureKelvin,
                                            double& elevationMetersInOut, glm::vec3* matteAlbedoRgbInOut,
                                            OceanAndSeaIceSurfaceDecomposition* decompositionInOut = nullptr,
                                            SurfaceOpticalProperties* opticalPropertiesInOut = nullptr) noexcept;

inline constexpr double quantizedSubmergedBedMaximumDepthMeters = 64.0;
inline constexpr double quantizedSubmergedBedStepMeters = 8.0;

// Quantizes deep submerged proxy seabed floors in 8 m steps anchored to wave-free still-water elevation so 2.5D
// heightfields, Pass-2 translucent water, clipmaps, Jolt water collision, and 3D volumetric columns share identical
// submerged shoreline geometry across local-flow blend rings.
[[nodiscard]] inline double clampQuantizedSubmergedBedElevationMeters(double trueBedElevationMeters,
                                                                      double stillWaterReferenceElevationMeters,
                                                                      double liquidWaterElevationMeters) noexcept {
    const double quantizedFloor =
        std::round((stillWaterReferenceElevationMeters - quantizedSubmergedBedMaximumDepthMeters) /
                   quantizedSubmergedBedStepMeters) *
        quantizedSubmergedBedStepMeters;
    return std::max(trueBedElevationMeters, std::min(quantizedFloor, liquidWaterElevationMeters));
}

} // namespace derivean::engine::surfaceExplorer
