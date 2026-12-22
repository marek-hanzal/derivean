#pragma once

#include "surface-relief/constant/MagmaOceanCrustConstants.hpp"
#include "surface-relief/schema/MagmaOceanCrustQuery.hpp"
#include "surface-relief/schema/MagmaOceanCrustSample.hpp"
#include "surface-relief/schema/SolidifiedBasaltCrustSample.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <glm/vec3.hpp>
#include <span>

namespace derivean::engine::surfaceExplorer {

// Derives the persistent world-fixed basalt crust seed strictly from planetSeed so molten magma-ocean plates freeze
// in place at their exact spherical coordinates upon solidification without shifting across simulation revisions.
[[nodiscard]] inline std::uint64_t derivePlanetaryBasaltCrustSeed(std::uint64_t planetSeed) noexcept {
    return 0x4D41474D413031ULL ^ planetSeed;
}

[[nodiscard]] inline double magmaCrustSmoothRamp(double value, double edgeStart, double edgeEnd) noexcept {
    const double span = edgeEnd - edgeStart;
    if (!(span > 0.0)) {
        return value >= edgeEnd ? 1.0 : 0.0;
    }
    const double normalized = std::clamp((value - edgeStart) / span, 0.0, 1.0);
    return normalized * normalized * (3.0 - 2.0 * normalized);
}

// Recovers the authoritative molten silicate bulk temperature [K] for planetary samples whose 10 mm convective skin
// has cooled modestly below solidus above a genuinely molten column exceeding the percolation threshold.
[[nodiscard]] double resolveAuthoritativeMoltenBulkTemperatureKelvin(
    double surfaceTemperatureKelvin, double solidusTemperatureKelvin, double liquidusTemperatureKelvin,
    double mobileDepthMeters, double liquidMassFraction, double meltPercolationThreshold) noexcept;

// Fast O(1) gate returning true only when a planetary or flow sample represents genuinely molten silicate rock above
// the silicate solidus floor (strictly false for volatile water/ice oceans and cold solid rock).
[[nodiscard]] bool canEvaluateMagmaOceanCrust(double bulkTemperatureKelvin, double solidusTemperatureKelvin,
                                              double liquidusTemperatureKelvin, double mobileDepthMeters,
                                              bool hasNearbyMoltenFluid) noexcept;

// Evaluates the authoritative world-fixed 3D non-periodic warped Voronoi basaltic magma-ocean crust, buckled
// pressure-ridge relief (+0.15..+0.38 m slabs vs recessed incandescent rifts), dark chilled basaltic crust albedo
// (~0.045-0.064), and staggered cyclic Rayleigh-Taylor foundering windows (Hon et al. 1994; Solomatov 2000;
// Davies et al. 2006). Strictly 0.000000 m and unmodified temperature/albedo on cold solid rock.
[[nodiscard]] MagmaOceanCrustSample evaluateMagmaOceanCrust(const MagmaOceanCrustQuery& query,
                                                            glm::vec3 baseMatteAlbedoRgb) noexcept;

// Evaluates the solidified, non-glowing basaltic plate/raft microrelief inherited directly from frozen magma-ocean
// crust (buckled pressure ridges, recessed quenched contraction seams, and regional mare wrinkle ridges) using the
// exact same 3D warped Voronoi plate geometry frozen in place (zero animation, zero thermal glow, zero-mean elevation
// balance). Strictly 0.000000 m and unmodified albedo when solidifiedWeight <= 0.
[[nodiscard]] SolidifiedBasaltCrustSample evaluateSolidifiedBasaltCrust(
    glm::dvec3 surfaceDirectionUnit, double planetRadiusMeters, std::uint64_t worldCrustSeed, double solidifiedWeight,
    glm::vec3 baseMatteAlbedoRgb, double filterWidthMeters = 0.25, bool elevationOnly = false) noexcept;

// Single zero-drift helper applying solidified basalt crust relief across EvaluatePlanetaryCascadePoint,
// UnifiedAuthoritativeElevationSampler, and sampleAuthoritativeSurfaceDatum.
void applySolidifiedBasaltCrustOverlay(std::span<const float> cellSolidifiedBasaltCrustWeight,
                                       const std::array<std::uint32_t, 3U>& vertexCellIndices,
                                       const std::array<double, 3U>& barycentricWeights,
                                       glm::dvec3 surfaceDirectionUnit, double planetRadiusMeters,
                                       std::uint64_t planetSeed, double& elevationMetersInOut,
                                       glm::vec3* matteAlbedoRgbInOut = nullptr, double filterWidthMeters = 0.25,
                                       std::span<const float> cellLiquidMassFractions = {},
                                       std::span<const float> cellMeltPercolationThresholds = {}) noexcept;

} // namespace derivean::engine::surfaceExplorer
