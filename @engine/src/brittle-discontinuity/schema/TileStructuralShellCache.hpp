#pragma once

#include "brittle-discontinuity/fn/ShellLatticePrimitives.hpp"
#include "brittle-discontinuity/schema/StructuralShellSite.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>
#include <type_traits>
#include <vector>

namespace derivean::engine::brittleDiscontinuity {

// Shared 3D bounding lattice window supporting deterministic lexicographic (cellZ, cellY, cellX) 3x3x3 caching.
struct ShellLatticeGridWindow {
    std::int64_t minimumCellX = 0;
    std::int64_t minimumCellY = 0;
    std::int64_t minimumCellZ = 0;
    std::int64_t spanX = 0;
    std::int64_t spanY = 0;
    std::int64_t spanZ = 0;

    [[nodiscard]] std::size_t initializeBounds(const glm::dvec3& minimumWorldMeters,
                                               const glm::dvec3& maximumWorldMeters,
                                               double inverseSpacingMeters) noexcept {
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
        if (spanX <= 0 || spanY <= 0 || spanZ <= 0 || spanX * spanY * spanZ > 4'096) {
            spanX = 0;
            return 0U;
        }
        return static_cast<std::size_t>(spanX * spanY * spanZ);
    }

    template <typename SiteBuilder> void populateCells(SiteBuilder&& builder) const {
        for (std::int64_t offsetZ = 0; offsetZ < spanZ; ++offsetZ) {
            for (std::int64_t offsetY = 0; offsetY < spanY; ++offsetY) {
                for (std::int64_t offsetX = 0; offsetX < spanX; ++offsetX) {
                    const auto slot = static_cast<std::size_t>((offsetZ * spanY + offsetY) * spanX + offsetX);
                    builder(slot, minimumCellX + offsetX, minimumCellY + offsetY, minimumCellZ + offsetZ);
                }
            }
        }
    }

    [[nodiscard]] bool coversThreeByThreeNeighborhood(std::int64_t anchorCellX, std::int64_t anchorCellY,
                                                      std::int64_t anchorCellZ) const noexcept {
        return spanX > 0 && anchorCellX - 1 >= minimumCellX && anchorCellX + 1 < minimumCellX + spanX &&
               anchorCellY - 1 >= minimumCellY && anchorCellY + 1 < minimumCellY + spanY &&
               anchorCellZ - 1 >= minimumCellZ && anchorCellZ + 1 < minimumCellZ + spanZ;
    }

    [[nodiscard]] std::size_t linearSlotForCell(std::int64_t cellX, std::int64_t cellY,
                                                std::int64_t cellZ) const noexcept {
        return static_cast<std::size_t>((((cellZ - minimumCellZ) * spanY) + (cellY - minimumCellY)) * spanX +
                                        (cellX - minimumCellX));
    }
};

// Tile-scoped 3x3x3 shell-lattice cache precomputing on-shell lattice sites once per tile so per-node queries skip
// 3D lattice hashing while visiting the exact same sites in identical lexicographic (cellZ, cellY, cellX) order.
struct TileStructuralShellCache {
    double spacingMeters = 1.0;
    double inverseSpacingMeters = 1.0;
    double planetRadiusMeters = minimumPlanetRadiusMeters;
    std::uint64_t tierSeed = 0U;
    ShellLatticeGridWindow window{};
    std::vector<StructuralShellSite> sites{};

    void build(const glm::dvec3& minimumWorldMeters, const glm::dvec3& maximumWorldMeters, double latticeSpacingMeters,
               double radiusMeters, std::uint64_t latticeTierSeed) {
        spacingMeters = std::max(latticeSpacingMeters, 1.0);
        inverseSpacingMeters = 1.0 / spacingMeters;
        planetRadiusMeters = std::max(radiusMeters, minimumPlanetRadiusMeters);
        tierSeed = latticeTierSeed;
        const std::size_t totalCells =
            window.initializeBounds(minimumWorldMeters, maximumWorldMeters, inverseSpacingMeters);
        sites.clear();
        if (totalCells == 0U) {
            return;
        }
        sites.resize(totalCells);
        window.populateCells([&](std::size_t slot, std::int64_t cellX, std::int64_t cellY, std::int64_t cellZ) {
            sites[slot] = evaluateStructuralShellSite(cellX, cellY, cellZ, spacingMeters, planetRadiusMeters, tierSeed);
        });
    }

    template <typename SiteVisitor>
    void visitNeighborhood(const glm::dvec3& worldShellPositionMeters, SiteVisitor&& visitor) const
        noexcept(std::is_nothrow_invocable_v<SiteVisitor&, const StructuralShellSite&>) {
        const auto anchorCellX =
            static_cast<std::int64_t>(std::floor(worldShellPositionMeters.x * inverseSpacingMeters));
        const auto anchorCellY =
            static_cast<std::int64_t>(std::floor(worldShellPositionMeters.y * inverseSpacingMeters));
        const auto anchorCellZ =
            static_cast<std::int64_t>(std::floor(worldShellPositionMeters.z * inverseSpacingMeters));
        const bool withinCache = window.coversThreeByThreeNeighborhood(anchorCellX, anchorCellY, anchorCellZ);
        for (std::int64_t offsetZ = -1; offsetZ <= 1; ++offsetZ) {
            for (std::int64_t offsetY = -1; offsetY <= 1; ++offsetY) {
                for (std::int64_t offsetX = -1; offsetX <= 1; ++offsetX) {
                    if (withinCache) {
                        const StructuralShellSite& site = sites[window.linearSlotForCell(
                            anchorCellX + offsetX, anchorCellY + offsetY, anchorCellZ + offsetZ)];
                        if (site.isOnSphericalShell) {
                            visitor(site);
                        }
                    } else {
                        const StructuralShellSite site = evaluateStructuralShellSite(
                            anchorCellX + offsetX, anchorCellY + offsetY, anchorCellZ + offsetZ, spacingMeters,
                            planetRadiusMeters, tierSeed);
                        if (site.isOnSphericalShell) {
                            visitor(site);
                        }
                    }
                }
            }
        }
    }
};

} // namespace derivean::engine::brittleDiscontinuity
