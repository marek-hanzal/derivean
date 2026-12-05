#pragma once

#include "geometry/constant/Sphere.hpp"
#include "geometry/type/CubedSphere.hpp"
#include "geometry/type/Vec3.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::geomorphology {

// Hierarchical cascade tiers on the equiangular cubed-sphere quadtree (Sphere.hpp).
enum class CascadeTier : uint8_t {
    Region = 0, // RegionLevel (5)
    Local  = 1, // LocalLevel  (9)
    Site   = 2, // SiteLevel   (13)
};

inline constexpr uint8_t cascadeTierLevel(CascadeTier tier) noexcept {
    switch (tier) {
        case CascadeTier::Region: return uint8_t(geometry::RegionLevel);
        case CascadeTier::Local:  return uint8_t(geometry::LocalLevel);
        case CascadeTier::Site:   return uint8_t(geometry::SiteLevel);
    }
    return uint8_t(geometry::RegionLevel);
}

inline constexpr CascadeTier cascadeTierForLevel(uint8_t targetLevel) noexcept {
    if (targetLevel <= uint8_t(geometry::RegionLevel)) return CascadeTier::Region;
    if (targetLevel <= uint8_t(geometry::LocalLevel)) return CascadeTier::Local;
    return CascadeTier::Site;
}

// Four-channel conserved lithology simplex (mass fractions summing to 1.0):
// [0] felsic/granitic, [1] mafic/basaltic, [2] sedimentary cover/strata, [3] metamorphic/orogenic.
struct CascadeLithology {
    std::array<double, 4> shares{0.25, 0.25, 0.25, 0.25};
    constexpr bool operator==(const CascadeLithology&) const noexcept = default;
};

// Fixed parent river-crossing contract passed strictly top-down to child tiles (zero sibling reads).
struct CascadeRiverCrossing {
    uint64_t reachId{};
    uint64_t revision{};
    geometry::Vec3 crossingDir{};
    geometry::Vec3 downstreamDir{};
    double waterSurfaceElevationM{};
    double bedElevationM{};
    double dischargeM3Yr{};
    bool isMarineOutlet{};
    bool impounded{};
    bool isBoundaryInflow{};
    bool operator==(const CascadeRiverCrossing&) const noexcept = default;
};

// Point query returned by `sampleCascadeTile` and root parent sources.
struct CascadeSurfaceSample {
    double elevationM{};
    double bedrockM{};
    double sedimentM{};
    double waterDepthM{};
    double iceThicknessM{};
    double riverDischargeM3Yr{};
    double slope{};
    CascadeLithology lithology{};
    double seaLevelM{};
    bool valid{false};
};

// Root parent field source evaluated strictly in 3D ECEF unit direction space (decoupled from `planet/`
// so `geomorphology` stays acyclic in the 34-domain DAG).
using CascadeSampleFn = CascadeSurfaceSample (*)(const void* ctx, geometry::Vec3 unitDir) noexcept;

struct CascadeParentSource {
    uint64_t seed{};
    uint64_t snapshotRevision{};
    uint32_t physicsModelVersion{1u};
    double seaLevelM{};
    double planetRadiusM{geometry::PlanetRadius};
    double ageYears{};
    const void* sampleCtx{nullptr};
    CascadeSampleFn sampleFn{nullptr};
    std::vector<CascadeRiverCrossing> riverCrossings;
};

// Exact area-weighted conservation targets inherited from the parent field over the tile interior.
struct CascadeConservationBudget {
    double areaSum{};
    double elevationIntegral{};
    double bedrockIntegral{};
    double sedimentIntegral{};
    double waterIntegral{};
    double iceIntegral{};
    double dischargeIntegral{};
    std::array<double, 4> lithologyIntegral{};
    bool operator==(const CascadeConservationBudget&) const noexcept = default;
};

// Build parameters controlling tile resolution, apron width, and deterministic refinement amplitude.
struct CascadeBuildOptions {
    uint32_t intervals{16u}; // interior intervals per side -> (intervals + 1) interior nodes per side
    uint32_t apron{2u};      // 3D ECEF apron rings beyond [0..intervals] for seamless boundary stencils
    double reliefAmplitudeM{45.0};
    double fluvialIncisionM{18.0};
    double glacialReliefM{16.0};
    double coastalShelfM{8.0};
    double volcanicReliefM{14.0};
};

// In-place physical-field tile on the equiangular cubed-sphere quadtree.
// Grid layout: stride = intervals + 1 + 2 * apron, row-major index = gz * stride + gx where
// interior nodes occupy gx, gz in [apron, apron + intervals] and apron rings surround them.
struct CascadeTile {
    geometry::TileKey key{};
    CascadeTier tier{CascadeTier::Region};
    uint32_t intervals{16u};
    uint32_t apron{2u};
    uint64_t seed{};
    uint64_t snapshotRevision{};
    uint32_t physicsModelVersion{1u};
    double seaLevelM{};
    double planetRadiusM{geometry::PlanetRadius};
    double ageYears{};

    CascadeConservationBudget parentBudget{};
    std::vector<CascadeRiverCrossing> riverCrossings;

    std::vector<double> elevationM;
    std::vector<double> bedrockM;
    std::vector<double> sedimentM;
    std::vector<double> waterDepthM;
    std::vector<double> iceThicknessM;
    std::vector<double> riverDischargeM3Yr;
    std::vector<double> slope;
    std::vector<CascadeLithology> lithology;
    std::vector<double> nodeWeight; // spherical quadrature area on interior nodes, 0 on apron

    [[nodiscard]] uint32_t stride() const noexcept { return intervals + 1u + 2u * apron; }
    [[nodiscard]] size_t nodeCount() const noexcept {
        const size_t s = size_t(stride());
        return s * s;
    }
    [[nodiscard]] bool valid() const noexcept {
        const size_t n = nodeCount();
        return geometry::isValidTileKey(key) && intervals > 0u && n > 0u
            && elevationM.size() == n && bedrockM.size() == n && sedimentM.size() == n
            && waterDepthM.size() == n && iceThicknessM.size() == n
            && riverDischargeM3Yr.size() == n && slope.size() == n
            && lithology.size() == n && nodeWeight.size() == n;
    }
};

} // namespace derivean::geomorphology
