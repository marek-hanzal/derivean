#pragma once

#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <limits>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

inline constexpr std::uint32_t invalidCarriedCellIndex = std::numeric_limits<std::uint32_t>::max();

struct PreviousPatchCarryOver {
    glm::dvec3 centerDirectionUnit{0.0, 1.0, 0.0};
    glm::dvec3 eastAxisUnit{1.0, 0.0, 0.0};
    glm::dvec3 southAxisUnit{0.0, 0.0, 1.0};
    std::vector<simulation::surfaceFlow::SurfaceFlowCellState> cells;
    std::vector<double> edgeUnitDischarges;
    bool valid = false;
};

// Captures overlapping active patch state when recentering within the same planet run and matter revision.
// Returns an empty carry-over on far teleports or planet changes so the destination initializes fresh.
[[nodiscard]] PreviousPatchCarryOver capturePreviousPatchCarryOver(
    LocalSurfaceFlowPatch& patch, std::uint64_t runIdentity, std::uint64_t matterRevision,
    glm::dvec3 requestedCenterUnit, double planetRadiusMeters, std::uint32_t side, double cellSpacingMeters) noexcept;

// Configures the patch's world-space tangent frame: snaps by exact integer cell shifts along the previous
// tangent grid when carrying over overlapping cells, or builds a fresh orthonormal frame otherwise.
void configurePatchTangentFrame(LocalSurfaceFlowPatch& patch, const PreviousPatchCarryOver& previous,
                                glm::dvec3 requestedCenterUnit, double planetRadiusMeters,
                                double cellSpacingMeters) noexcept;

// Projects a world-space unit direction into the previous patch's interior cell index (excluding its outer rim).
[[nodiscard]] std::uint32_t locateCarryOverCellIndex(const PreviousPatchCarryOver& previous, glm::dvec3 direction,
                                                     double planetRadiusMeters, std::uint32_t side,
                                                     double cellSpacingMeters, double halfExtentMeters) noexcept;

// Populates edge discharges by carrying over exact matching edges from the previous patch and projecting
// world-space wave discharge vectors onto freshly initialized edges.
void populateInitialPatchEdgeDischarges(LocalSurfaceFlowPatch& patch, const PreviousPatchCarryOver& previous,
                                        const std::vector<std::uint32_t>& transferredOldIndices,
                                        const std::vector<glm::dvec3>& initialDischargeVectors) noexcept;

} // namespace derivean::engine::surfaceFlowPatch
