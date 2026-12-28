#pragma once

#include "brittle-discontinuity/schema/TileStructuralShellCache.hpp"
#include "regional-landscape/constant/RegionalLandscapeConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <numbers>
#include <vector>

namespace derivean::engine::regionalLandscape {

struct CachedShellLatticeSite {
    glm::dvec3 positionMeters{0.0, 0.0, 0.0};
    std::uint64_t hashBits = 0U;
    double faultCrossSupportHalfWidthMeters = 0.0;
    double foldStrikeDispersionSignedUnit = 0.0;
    double foldAlongHalfLengthMeters = 0.0;
    double foldCubicRelayCurvature = 0.0;
    double foldSegmentWaveNumber = 0.0;
    double foldCrossHalfWidthMeters = 0.0;
    double foldSegmentSign = 1.0;
    bool onShell = false;
    bool dikeActive = false;
};

namespace detail {

[[nodiscard]] inline double regionalSmoothStep(double lowerEdge, double upperEdge, double value) noexcept {
    const double clamped = std::clamp((value - lowerEdge) / (upperEdge - lowerEdge), 0.0, 1.0);
    return clamped * clamped * (3.0 - 2.0 * clamped);
}

[[nodiscard]] inline std::uint64_t mixSplitMix64(std::uint64_t state) noexcept {
    state += 0x9E3779B97F4A7C15ULL;
    state = (state ^ (state >> 30U)) * 0xBF58476D1CE4E5B9ULL;
    state = (state ^ (state >> 27U)) * 0x94D049BB133111EBULL;
    return state ^ (state >> 31U);
}

[[nodiscard]] inline std::uint64_t hashShellLatticeCell(std::int64_t cellX, std::int64_t cellY, std::int64_t cellZ,
                                                        std::uint64_t seed) noexcept {
    std::uint64_t mixed = (static_cast<std::uint64_t>(cellX) * 0x9E3779B97F4A7C15ULL) ^
                          (static_cast<std::uint64_t>(cellY) * 0xBF58476D1CE4E5B9ULL) ^
                          (static_cast<std::uint64_t>(cellZ) * 0x94D049BB133111EBULL) ^ seed;
    mixed = (mixed ^ (mixed >> 30U)) * 0xBF58476D1CE4E5B9ULL;
    mixed = (mixed ^ (mixed >> 27U)) * 0x94D049BB133111EBULL;
    return mixed ^ (mixed >> 31U);
}

[[nodiscard]] inline double extractSixteenBitUnit(std::uint64_t hashBits, unsigned int shiftBits) noexcept {
    return static_cast<double>((hashBits >> shiftBits) & 0xFFFFU) * (1.0 / 65'536.0);
}

[[nodiscard]] inline double evaluateCompactQuinticWeight(double normalizedDistance) noexcept {
    if (normalizedDistance <= 0.0) {
        return 1.0;
    }
    if (normalizedDistance >= 1.0) {
        return 0.0;
    }
    const double squared = normalizedDistance * normalizedDistance;
    return 1.0 - squared * normalizedDistance * (normalizedDistance * (normalizedDistance * 6.0 - 15.0) + 10.0);
}

[[nodiscard]] inline CachedShellLatticeSite computeShellLatticeSite(std::int64_t cellX, std::int64_t cellY,
                                                                    std::int64_t cellZ, double spacingMeters,
                                                                    double planetRadiusMeters, std::uint64_t seed,
                                                                    bool filterActiveDikes = false) noexcept {
    const std::uint64_t cellHash = hashShellLatticeCell(cellX, cellY, cellZ, seed);
    const double upperSixteenUnit = extractSixteenBitUnit(cellHash, 48U);
    const bool dikeActive = upperSixteenUnit <= 0.28;
    if (filterActiveDikes && !dikeActive) {
        return {};
    }
    // Exact 3x3x3 shell-lattice containment: jitter in [0.25, 0.75] and shell half-thickness <= 0.45 * spacing
    // ensure every unvisited +-2 cell projects >= (1.25 - 0.45) * spacing = 0.80 * spacing away.
    const glm::dvec3 rawPosition{
        (static_cast<double>(cellX) + shellLatticeJitterMinimum +
         shellLatticeJitterSpan * extractSixteenBitUnit(cellHash, 0U)) *
            spacingMeters,
        (static_cast<double>(cellY) + shellLatticeJitterMinimum +
         shellLatticeJitterSpan * extractSixteenBitUnit(cellHash, 16U)) *
            spacingMeters,
        (static_cast<double>(cellZ) + shellLatticeJitterMinimum +
         shellLatticeJitterSpan * extractSixteenBitUnit(cellHash, 32U)) *
            spacingMeters,
    };
    const double radialLength = glm::length(rawPosition);
    if (!(radialLength > 1.0) ||
        std::abs(radialLength - planetRadiusMeters) > spacingMeters * shellLatticeHalfThicknessRatio) {
        return {};
    }
    constexpr double twoPi = 2.0 * std::numbers::pi;
    const std::uint64_t detailHash = mixSplitMix64(cellHash);
    const double segmentWavelengthMeters = 8'500.0 + 7'500.0 * extractSixteenBitUnit(cellHash, 32U);
    return CachedShellLatticeSite{
        .positionMeters = rawPosition * (planetRadiusMeters / radialLength),
        .hashBits = cellHash,
        .faultCrossSupportHalfWidthMeters = faultDamageHalfWidthMeters * 2.6 * (0.85 + 0.30 * upperSixteenUnit),
        .foldStrikeDispersionSignedUnit = 2.0 * extractSixteenBitUnit(cellHash, 16U) - 1.0,
        .foldAlongHalfLengthMeters = foldHingeSupportRadiusMeters * (0.76 + 0.22 * upperSixteenUnit),
        .foldCubicRelayCurvature = (2.0 * extractSixteenBitUnit(detailHash, 16U) - 1.0) * 0.22,
        .foldSegmentWaveNumber = twoPi / segmentWavelengthMeters,
        .foldCrossHalfWidthMeters =
            std::min(foldHingeSupportRadiusMeters * 0.92,
                     segmentWavelengthMeters * (1.50 + 0.55 * extractSixteenBitUnit(detailHash, 0U))),
        .foldSegmentSign = extractSixteenBitUnit(detailHash, 32U) < 0.5 ? -1.0 : 1.0,
        .onShell = true,
        .dikeActive = dikeActive,
    };
}

} // namespace detail

// Per-tile precomputed world-space shell site lattice cache yielding bitwise-identical 3x3x3 neighborhoods across
// tiles.
struct RegionalTileShellSiteCache {
    double spacingMeters = 1.0;
    double inverseSpacingMeters = 1.0;
    double planetRadiusMeters = referenceEarthRadiusMeters;
    std::uint64_t seed = 0U;
    bool filterActiveDikes = false;
    brittleDiscontinuity::ShellLatticeGridWindow window{};
    std::vector<CachedShellLatticeSite> sites;

    void build(const glm::dvec3& minimumWorldMeters, const glm::dvec3& maximumWorldMeters, double latticeSpacingMeters,
               double radiusMeters, std::uint64_t latticeSeed, bool filterDikes = false) {
        spacingMeters = latticeSpacingMeters;
        inverseSpacingMeters = 1.0 / latticeSpacingMeters;
        planetRadiusMeters = radiusMeters;
        seed = latticeSeed;
        filterActiveDikes = filterDikes;
        const std::size_t totalCells =
            window.initializeBounds(minimumWorldMeters, maximumWorldMeters, inverseSpacingMeters);
        sites.clear();
        if (totalCells == 0U) {
            return;
        }
        sites.resize(totalCells);
        window.populateCells([&](std::size_t slot, std::int64_t cellX, std::int64_t cellY, std::int64_t cellZ) {
            sites[slot] = detail::computeShellLatticeSite(cellX, cellY, cellZ, spacingMeters, planetRadiusMeters, seed,
                                                          filterActiveDikes);
        });
    }

    template <typename Visitor>
    void visitNeighborhoodSites(const glm::dvec3& worldPositionMeters, Visitor&& visitor) const noexcept {
        const auto baseX = static_cast<std::int64_t>(std::floor(worldPositionMeters.x * inverseSpacingMeters));
        const auto baseY = static_cast<std::int64_t>(std::floor(worldPositionMeters.y * inverseSpacingMeters));
        const auto baseZ = static_cast<std::int64_t>(std::floor(worldPositionMeters.z * inverseSpacingMeters));
        const bool cached = window.coversThreeByThreeNeighborhood(baseX, baseY, baseZ);
        for (std::int64_t offsetZ = -1; offsetZ <= 1; ++offsetZ) {
            for (std::int64_t offsetY = -1; offsetY <= 1; ++offsetY) {
                for (std::int64_t offsetX = -1; offsetX <= 1; ++offsetX) {
                    if (cached) {
                        const CachedShellLatticeSite& site =
                            sites[window.linearSlotForCell(baseX + offsetX, baseY + offsetY, baseZ + offsetZ)];
                        if (site.onShell) {
                            visitor(site);
                        }
                    } else {
                        const CachedShellLatticeSite site =
                            detail::computeShellLatticeSite(baseX + offsetX, baseY + offsetY, baseZ + offsetZ,
                                                            spacingMeters, planetRadiusMeters, seed, filterActiveDikes);
                        if (site.onShell) {
                            visitor(site);
                        }
                    }
                }
            }
        }
    }

    template <typename Visitor>
    void visitNeighborhood(const glm::dvec3& worldPositionMeters, Visitor&& visitor) const noexcept {
        visitNeighborhoodSites(worldPositionMeters, [&](const CachedShellLatticeSite& site) noexcept {
            visitor(site.positionMeters, site.hashBits);
        });
    }
};

} // namespace derivean::engine::regionalLandscape
