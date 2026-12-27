#pragma once

#include "regional-landscape/constant/RegionalLandscapeConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::regionalLandscape {

struct CachedShellLatticeSite {
    glm::dvec3 positionMeters{0.0, 0.0, 0.0};
    std::uint64_t hashBits = 0U;
    bool onShell = false;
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
                                                                    double planetRadiusMeters,
                                                                    std::uint64_t seed) noexcept {
    const std::uint64_t cellHash = hashShellLatticeCell(cellX, cellY, cellZ, seed);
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
    return CachedShellLatticeSite{
        .positionMeters = rawPosition * (planetRadiusMeters / radialLength),
        .hashBits = cellHash,
        .onShell = true,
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
    std::int64_t minimumCellX = 0;
    std::int64_t minimumCellY = 0;
    std::int64_t minimumCellZ = 0;
    std::int64_t spanX = 0;
    std::int64_t spanY = 0;
    std::int64_t spanZ = 0;
    std::vector<CachedShellLatticeSite> sites;

    void build(const glm::dvec3& minimumWorldMeters, const glm::dvec3& maximumWorldMeters, double latticeSpacingMeters,
               double radiusMeters, std::uint64_t latticeSeed) {
        spacingMeters = latticeSpacingMeters;
        inverseSpacingMeters = 1.0 / latticeSpacingMeters;
        planetRadiusMeters = radiusMeters;
        seed = latticeSeed;
        minimumCellX = static_cast<std::int64_t>(std::floor(minimumWorldMeters.x * inverseSpacingMeters)) - 1;
        minimumCellY = static_cast<std::int64_t>(std::floor(minimumWorldMeters.y * inverseSpacingMeters)) - 1;
        minimumCellZ = static_cast<std::int64_t>(std::floor(minimumWorldMeters.z * inverseSpacingMeters)) - 1;
        const auto maximumCellX =
            static_cast<std::int64_t>(std::floor(maximumWorldMeters.x * inverseSpacingMeters)) + 1;
        const auto maximumCellY =
            static_cast<std::int64_t>(std::floor(maximumWorldMeters.y * inverseSpacingMeters)) + 1;
        const auto maximumCellZ =
            static_cast<std::int64_t>(std::floor(maximumWorldMeters.z * inverseSpacingMeters)) + 1;
        spanX = maximumCellX - minimumCellX + 1;
        spanY = maximumCellY - minimumCellY + 1;
        spanZ = maximumCellZ - minimumCellZ + 1;
        sites.clear();
        if (spanX <= 0 || spanY <= 0 || spanZ <= 0 || spanX * spanY * spanZ > 4'096) {
            spanX = 0;
            return;
        }
        sites.resize(static_cast<std::size_t>(spanX * spanY * spanZ));
        for (std::int64_t offsetZ = 0; offsetZ < spanZ; ++offsetZ) {
            for (std::int64_t offsetY = 0; offsetY < spanY; ++offsetY) {
                for (std::int64_t offsetX = 0; offsetX < spanX; ++offsetX) {
                    const auto index = static_cast<std::size_t>((offsetZ * spanY + offsetY) * spanX + offsetX);
                    sites[index] = detail::computeShellLatticeSite(minimumCellX + offsetX, minimumCellY + offsetY,
                                                                   minimumCellZ + offsetZ, spacingMeters,
                                                                   planetRadiusMeters, seed);
                }
            }
        }
    }

    template <typename Visitor>
    void visitNeighborhood(const glm::dvec3& worldPositionMeters, Visitor&& visitor) const noexcept {
        const auto baseX = static_cast<std::int64_t>(std::floor(worldPositionMeters.x * inverseSpacingMeters));
        const auto baseY = static_cast<std::int64_t>(std::floor(worldPositionMeters.y * inverseSpacingMeters));
        const auto baseZ = static_cast<std::int64_t>(std::floor(worldPositionMeters.z * inverseSpacingMeters));
        const bool cached = spanX > 0 && baseX - 1 >= minimumCellX && baseX + 1 < minimumCellX + spanX &&
                            baseY - 1 >= minimumCellY && baseY + 1 < minimumCellY + spanY &&
                            baseZ - 1 >= minimumCellZ && baseZ + 1 < minimumCellZ + spanZ;
        for (std::int64_t offsetZ = -1; offsetZ <= 1; ++offsetZ) {
            for (std::int64_t offsetY = -1; offsetY <= 1; ++offsetY) {
                for (std::int64_t offsetX = -1; offsetX <= 1; ++offsetX) {
                    if (cached) {
                        const auto cacheIndex = static_cast<std::size_t>(
                            (((baseZ + offsetZ - minimumCellZ) * spanY) + (baseY + offsetY - minimumCellY)) * spanX +
                            (baseX + offsetX - minimumCellX));
                        const CachedShellLatticeSite& site = sites[cacheIndex];
                        if (site.onShell) {
                            visitor(site.positionMeters, site.hashBits);
                        }
                    } else {
                        const CachedShellLatticeSite site = detail::computeShellLatticeSite(
                            baseX + offsetX, baseY + offsetY, baseZ + offsetZ, spacingMeters, planetRadiusMeters, seed);
                        if (site.onShell) {
                            visitor(site.positionMeters, site.hashBits);
                        }
                    }
                }
            }
        }
    }
};

} // namespace derivean::engine::regionalLandscape
