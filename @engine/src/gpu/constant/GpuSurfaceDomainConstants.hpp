#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace derivean::engine::gpu {

// Spatial configuration of the 4 two-way coupled 512 x 512 GPU compute surface domains.
// Exact 8:1 power-of-two nesting (inner 64 x 64 cells of domain D+1 == full 512 x 512 of domain D).
inline constexpr std::uint32_t gpuSurfaceDomainCount = 4U;
inline constexpr std::uint32_t gpuSurfaceDomainDimension = 512U;
inline constexpr std::uint32_t gpuSurfaceDomainHalfDimension = gpuSurfaceDomainDimension / 2U;
inline constexpr std::uint32_t gpuSurfaceCellsPerDomain = gpuSurfaceDomainDimension * gpuSurfaceDomainDimension;
inline constexpr std::uint32_t gpuSurfaceTotalCellCount = gpuSurfaceDomainCount * gpuSurfaceCellsPerDomain;

// Cell spacing [m]: 0.125 m (64 m span), 1.0 m (512 m span), 8.0 m (4.096 km span), 64.0 m (32.768 km span).
inline constexpr std::array<float, gpuSurfaceDomainCount> gpuSurfaceDomainSpacingMeters = {
    0.125f, 1.0f, 8.0f, 64.0f
};

// Effective Airy deep-fluid gravity wave depth [m] matching each domain's dominant wave regime (Airy 1845).
// All 4 domains share a unified physical surface elevation anomaly eta = depth - referenceDepth.
inline constexpr std::array<float, gpuSurfaceDomainCount> gpuSurfaceDomainReferenceDepthMeters = {
    4.0f, 16.0f, 64.0f, 256.0f
};

// Nominal half-extent [m] of domain D centered at (-domainShiftRemainderEast[D], -domainShiftRemainderNorth[D]).
constexpr double computeGpuSurfaceDomainHalfExtentMeters(std::uint32_t domainIndex) noexcept {
    return static_cast<double>(gpuSurfaceDomainHalfDimension) *
           static_cast<double>(gpuSurfaceDomainSpacingMeters[domainIndex]);
}

// Nominal Domain 3 half-extent [m]: 256 * 64.0 m = 16,384.0 m.
inline constexpr double gpuSurfaceDomain3HalfExtentMeters = computeGpuSurfaceDomainHalfExtentMeters(3U);

// Exact bound [m] on Domain 3's sub-cell shift remainder (SurfaceComputeDispatch rounds by llround(rem / spacing),
// keeping remainder strictly inside [-32.0, +32.0] m).
inline constexpr double gpuSurfaceDomain3MaxShiftRemainderMeters =
    0.5 * static_cast<double>(gpuSurfaceDomainSpacingMeters[3U]);

// Intentional 1-D3-cell (64.0 m) inward overlap of the planetary Delaunay horizon clip beneath D3's outer
// Delaunay-morphed cell ring (100% morphed by 16,384 - 2 * 64 = 16,256 m; SurfaceEmitVisibleQuads & SurfaceProbe).
// Shared by WorldRenderer (fragment discard box centered at (-remE3, -remN3)) and SimulationWorldFunctions
// (CPU horizon fallback D3 exclusion box) so neither rasterization cracks nor probe dead-zones occur across the seam.
inline constexpr double gpuSurfaceHorizonClipOverlapCells = 1.0;
inline constexpr double gpuSurfaceHorizonClipHalfExtentMeters =
    gpuSurfaceDomain3HalfExtentMeters -
    gpuSurfaceHorizonClipOverlapCells * static_cast<double>(gpuSurfaceDomainSpacingMeters[3U]); // 16,320.0 m

// Maximum camera altitude [m] above the reference sphere datum (0 m) at which local domains D0..D3 are rendered
// and probed as the authoritative near-field surface. Above this altitude WorldRenderer draws only the full
// planetary Delaunay sphere (clipHalfSpan = 0) and SimulationWorldFunctions disables the D3 exclusion box (#120).
inline constexpr double gpuSurfaceLocalDomainsMaxAltitudeMeters = 40000.0;

// Worst-case horizontal reach [m] from local origin to the furthest Domain 3 corner including
// sub-cell shift remainder (16,384 + 32 = 16,416 m per axis; diagonal = sqrt(2) * 16,416 ~= 23,216 m).
inline constexpr double gpuSurfaceDomain3MaxCornerAxisMeters =
    gpuSurfaceDomain3HalfExtentMeters + gpuSurfaceDomain3MaxShiftRemainderMeters;

// Conservative negative surface relief floor [m] for default Earth-scale configurations
// (below -maximumIsostaticReliefMeters - referenceFluidDepthMeters - D3 depth = -(9000 + 2000 + 256) = -11,256 m)
// plus spherical curvature drop headroom at the D3 corner (~42.3 m on Earth, ~80 m on Mars-scale radii).
inline constexpr double gpuSurfaceProbeDefaultNegativeReliefFloorMeters = -12000.0;
inline constexpr double gpuSurfaceProbeCurvatureMarginMeters = 100.0;

// Derived worst-case slant distance [m] from a camera at or below gpuSurfaceLocalDomainsMaxAltitudeMeters (40 km)
// to the furthest shifted Domain 3 corner at negative relief floor:
//   horizontal = sqrt((|camE| + 16,416)^2 + (|camN| + 16,416)^2)  (>= 23,216 m at origin)
//   vertical   = max(camY, 40,000) - (minRelief - horizontal^2 / (2 * R))  (>= 52,100 m default)
//   slant      = sqrt(horizontal^2 + vertical^2) ~= 57,038 m -> 58,000 m nominal baseline.
inline constexpr float gpuSurfaceProbeMaxDistanceMeters = 58000.0f;

// Matching raymarch budget in SurfaceProbe.comp.slang (384 adaptive steps * 256 m max step = 98,304 m),
// guaranteeing full diagonal D3 coverage even across deep negative basins and small-radius planets (#120).
inline constexpr std::uint32_t gpuSurfaceProbeMaxRaymarchSteps = 384U;
inline constexpr float gpuSurfaceProbeMaxAdaptiveStepMeters = 256.0f;

inline float computeDerivedGpuSurfaceProbeMaxDistanceMeters(
    double cameraHeightMeters,
    double cameraEastMeters,
    double cameraNorthMeters,
    double minimumSurfaceElevationMeters,
    double planetRadiusMeters
) noexcept {
    const double safePlanetRadius = std::max(planetRadiusMeters, 1000.0);
    const double maxEastSpan = std::abs(cameraEastMeters) + gpuSurfaceDomain3MaxCornerAxisMeters;
    const double maxNorthSpan = std::abs(cameraNorthMeters) + gpuSurfaceDomain3MaxCornerAxisMeters;
    const double diagonalHorizontalMeters = std::hypot(maxEastSpan, maxNorthSpan);
    const double curvatureDropMeters =
        (diagonalHorizontalMeters * diagonalHorizontalMeters) / (2.0 * safePlanetRadius);
    const double effectiveCameraAltitudeMeters = std::max(
        cameraHeightMeters,
        gpuSurfaceLocalDomainsMaxAltitudeMeters
    );
    const double effectiveFloorMeters = std::min(
        minimumSurfaceElevationMeters,
        gpuSurfaceProbeDefaultNegativeReliefFloorMeters
    );
    const double maxVerticalDropMeters =
        std::max(0.0, effectiveCameraAltitudeMeters - (effectiveFloorMeters - curvatureDropMeters)) +
        gpuSurfaceProbeCurvatureMarginMeters;
    const double derivedSlantMeters = std::hypot(diagonalHorizontalMeters, maxVerticalDropMeters);
    return static_cast<float>(std::max(
        static_cast<double>(gpuSurfaceProbeMaxDistanceMeters),
        std::ceil(derivedSlantMeters)
    ));
}

// Shared visibility predicate matching WorldRenderer's local-domain cutoff (cameraHeightMeters <= 40,000 m).
// Because the derived GPU probe reach (>= 58 km) intentionally exceeds gpuSurfaceLocalDomainsMaxAltitudeMeters (40 km)
// to cover oblique D3 diagonal corners and negative relief from <= 40 km altitude, rays from (40 km, 58 km] still
// record a raw local hit in VRAM even though WorldRenderer hides D0..D3 and renders only the planetary Delaunay mesh.
// HUD inspection and crosshair targeting MUST gate on this predicate so they always evaluate the rendered geometry (#120).
constexpr bool isLocalSurfaceDomainsVisibleAtCameraHeight(double cameraHeightMeters) noexcept {
    return cameraHeightMeters <= gpuSurfaceLocalDomainsMaxAltitudeMeters;
}

// Maximum supported SurfaceVoxels flight altitude [m] above local ground (30,000 km; matches WorldRenderer Tier-2
// full-sphere orbital horizon rendering and moveSurfaceCameraAndReanchor vertical ceiling).
inline constexpr double gpuSurfaceMaxFlyAltitudeMeters = 30000000.0;

// SurfaceVoxels Reversed-Z render far plane [m] (60,000 km): covers full planet limb distance from max flight altitude
// across Earth/Super-Earth planetary radii (e.g. R = 6,371 km + 30,000 km => horizon limb ~36,370 km < 60,000 km).
inline constexpr double gpuSurfaceRenderFarPlaneMeters = 60000000.0;

} // namespace derivean::engine::gpu
