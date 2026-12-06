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

inline constexpr double CascadeDryHeadM = -1.0e5;

struct RollingHistoryWindow;

// Tectonic regime tag projected from Planet::StructuralContract (Neutral falls back to slope heuristic).
enum class CascadeTectonicRegime : uint8_t {
    Neutral = 0,
    Oceanic = 1,
    StableInterior = 2,
    PassiveMargin = 3,
    ActiveRift = 4,
    VolcanicArc = 5,
    CollisionalOrogen = 6,
    TransformBelt = 7,
};

// Authoritative structural, tectonic, and climate forcing projected top-down from Planet into CascadeTile.
struct CascadeStructuralForcing {
    geometry::Vec3 strikeAxis{};     // unit tangent strike vector on S^2 (orogenic/fault strike)
    double orogenIntensity{};        // 0..1 active orogenic mountain-building intensity
    double faultThrowM{};            // m signed cumulative dip-slip throw of nearest fault
    double faultSignedDistM{};       // m signed geodesic distance to nearest fault (+ hanging wall)
    double convergenceRate{};        // >0 compressive shortening, <0 extensional rifting
    double crustThicknessM{};        // m solid crust thickness (felsic + basalt)
    double exhumationM{};            // m cumulative tectonic exhumation
    double volcanicEdificeM{};       // m cumulative volcanic edifice footprint
    double groundTempK{288.15};      // K authoritative ground mean temperature
    double precipMYr{0.8};           // m/yr authoritative annual precipitation
    CascadeTectonicRegime regime{CascadeTectonicRegime::Neutral};
    bool valid{false};
};

// Point query returned by `sampleCascadeTile` and root parent sources.
struct CascadeSurfaceSample {
    double elevationM{};
    double bedrockM{};
    double sedimentM{};
    double waterDepthM{};
    double marineHeadM{CascadeDryHeadM};
    double freshwaterDepthM{};
    double riverHeadM{CascadeDryHeadM};
    bool isMarineConnected{false};
    bool hasWaterIdentity{false};
    double iceThicknessM{};
    double riverDischargeM3Yr{};
    double slope{};
    CascadeLithology lithology{};
    double topLayerCompetence{0.5};
    double subLayerCompetence{0.5};
    double contactDepthM{0.0};
    bool hasStratigraphy{false};
    CascadeStructuralForcing structural{};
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
    const RollingHistoryWindow* rollingHistory{nullptr};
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
    uint32_t intervals{0u};        // if > 0, overrides per-tier defaults below
    uint32_t regionIntervals{24u}; // ~13 km spacing on RegionLevel (5)
    uint32_t localIntervals{36u};  // ~540 m spacing on LocalLevel (9)
    uint32_t siteIntervals{48u};   // ~25 m spacing on SiteLevel (13)
    uint32_t apron{2u};            // 3D ECEF apron rings beyond [0..intervals] for seamless boundary stencils
    double reliefAmplitudeM{45.0};
    double fluvialIncisionM{18.0};
    double glacialReliefM{16.0};
    double coastalShelfM{8.0};
    double volcanicReliefM{14.0};

    [[nodiscard]] constexpr uint32_t intervalsForTier(CascadeTier tier) const noexcept {
        if (intervals > 0u) return intervals;
        switch (tier) {
            case CascadeTier::Region: return regionIntervals;
            case CascadeTier::Local:  return localIntervals;
            case CascadeTier::Site:   return siteIntervals;
        }
        return regionIntervals;
    }
};

// In-place physical-field tile on the equiangular cubed-sphere quadtree.
// Grid layout: stride = intervals + 1 + 2 * apron, row-major index = gz * stride + gx where
// interior nodes occupy gx, gz in [apron, apron + intervals] and apron rings surround them.
struct CascadeTile {
    geometry::TileKey key{};
    CascadeTier tier{CascadeTier::Region};
    uint32_t intervals{24u};
    uint32_t apron{2u};
    uint64_t seed{};
    uint64_t snapshotRevision{};
    uint32_t physicsModelVersion{1u};
    double seaLevelM{};
    double planetRadiusM{geometry::PlanetRadius};
    double ageYears{};
    double bedrockToSedimentIntegral{};
    uint32_t historyStepCount{};
    double historySeaLevelDeltaM{};
    bool hasWaterIdentity{false};
    bool hasStratigraphy{false};
    bool hasStructuralForcing{false};

    CascadeConservationBudget parentBudget{};
    std::vector<CascadeRiverCrossing> riverCrossings;

    std::vector<double> elevationM;
    std::vector<double> bedrockM;
    std::vector<double> sedimentM;
    std::vector<double> waterDepthM;
    std::vector<double> marineHeadM;
    std::vector<double> freshwaterDepthM;
    std::vector<double> riverDepthM;
    std::vector<uint8_t> isMarineConnected;
    std::vector<double> iceThicknessM;
    std::vector<double> riverDischargeM3Yr;
    std::vector<double> slope;
    std::vector<CascadeLithology> lithology;
    std::vector<double> topLayerCompetence;
    std::vector<double> subLayerCompetence;
    std::vector<double> contactDepthM;
    std::vector<CascadeStructuralForcing> structural;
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
            && waterDepthM.size() == n && marineHeadM.size() == n && freshwaterDepthM.size() == n
            && riverDepthM.size() == n && isMarineConnected.size() == n
            && iceThicknessM.size() == n && riverDischargeM3Yr.size() == n && slope.size() == n
            && lithology.size() == n && topLayerCompetence.size() == n
            && subLayerCompetence.size() == n && contactDepthM.size() == n
            && structural.size() == n && nodeWeight.size() == n;
    }
};

} // namespace derivean::geomorphology
