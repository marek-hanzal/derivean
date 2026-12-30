#pragma once

#include "terrain-archetypes/schema/ArchetypeLodContext.hpp"
#include "terrain-archetypes/schema/GeologicalFieldSample.hpp"
#include "terrain-archetypes/schema/GeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/PreparedGeologicalColumnStack.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <array>

namespace derivean::engine::terrainArchetypes {
namespace detail {
struct PreparedGeologicalRecipeConstants;
struct GeologicalDomainWarpLatticeCache;
struct PreparedColumnVolumeStackInvariants;
} // namespace detail

// Unified 5-pass 3D Geological VolumeStack evaluator (pure, thread-safe, zero heap allocations, 1T == NT bitwise
// deterministic): Pass 1 Warp -> Pass 2 Horizons -> Pass 3 Differential Erosion -> Pass 4 Fracture -> Pass 5 Mantle.
[[nodiscard]] GeologicalFieldSample evaluateGeologicalVolumeStack3D(
    const core::Vector3Double& worldPositionMeters, double baseSignedDistanceMeters,
    const core::Vector3Double& baseGradientUnit, const PreparedGeologicalColumnStack& preparedColumn,
    const GeologicalStackRecipe& recipe, const ArchetypeLodContext& lodContext = {},
    bool suppressNonIceMantleForOverhangCeiling = false) noexcept;

// Hoisted-constants full-optics evaluator reusing brick-wide recipe constants and lattice caches per surface vertex.
[[nodiscard]] GeologicalFieldSample evaluateGeologicalVolumeStack3DPrepared(
    const core::Vector3Double& worldPositionMeters, double precomputedRadialLengthMeters,
    const core::Vector3Double& precomputedSphereMeters, double baseSignedDistanceMeters,
    const core::Vector3Double& safeGradientUnit, double upwardNormalComponent, double horizontalNormalComponent,
    const PreparedGeologicalColumnStack& preparedColumn, const detail::PreparedGeologicalRecipeConstants& constants,
    const ArchetypeLodContext& lodContext, detail::GeologicalDomainWarpLatticeCache* latticeCache = nullptr,
    const detail::PreparedColumnVolumeStackInvariants* columnInvariants = nullptr,
    bool suppressNonIceMantleForOverhangCeiling = false) noexcept;

// Scalar signed-distance evaluator bitwise-identical to evaluateGeologicalVolumeStack3D(...).signedDistanceMeters for
// hot 19^3 Dual Contouring corner sweeps and 4-tap tetrahedral Hermite edge-normal evaluations.
[[nodiscard]] double evaluateGeologicalVolumeStackSignedDistanceMeters(
    const core::Vector3Double& worldPositionMeters, double baseSignedDistanceMeters,
    const core::Vector3Double& baseGradientUnit, const PreparedGeologicalColumnStack& preparedColumn,
    const GeologicalStackRecipe& recipe, const ArchetypeLodContext& lodContext = {}) noexcept;

// Hoisted-constants scalar signed-distance evaluator sharing brick-wide lattice caches, column invariants, and
// precomputed radial length + sphere position so 19^3 corner sweeps skip redundant trig, hashes, and square roots.
[[nodiscard]] double evaluateGeologicalVolumeStackSignedDistancePrepared(
    const core::Vector3Double& worldPositionMeters, double precomputedRadialLengthMeters,
    const core::Vector3Double& precomputedSphereMeters, double baseSignedDistanceMeters,
    const core::Vector3Double& safeGradientUnit, double upwardNormalComponent, double horizontalNormalComponent,
    const PreparedGeologicalColumnStack& preparedColumn, const detail::PreparedGeologicalRecipeConstants& constants,
    const ArchetypeLodContext& lodContext, detail::GeologicalDomainWarpLatticeCache* latticeCache = nullptr,
    const detail::PreparedColumnVolumeStackInvariants* columnInvariants = nullptr) noexcept;

// 4-point batch signed-distance evaluator sharing hoisted recipe constants, optional column invariants, and persistent
// 3D lattice cache across 4 tetrahedral normal taps (100% bitwise identical to scalar).
void evaluateGeologicalVolumeStackSignedDistanceBatch4Prepared(
    const std::array<core::Vector3Double, 4U>& worldPositionsMeters,
    const std::array<double, 4U>& baseSignedDistancesMeters, const core::Vector3Double& safeGradientUnit,
    double upwardNormalComponent, double horizontalNormalComponent, const PreparedGeologicalColumnStack& preparedColumn,
    const detail::PreparedGeologicalRecipeConstants& constants, const ArchetypeLodContext& lodContext,
    detail::GeologicalDomainWarpLatticeCache* latticeCache, std::array<double, 4U>& signedDistancesOut,
    const detail::PreparedColumnVolumeStackInvariants* precomputedInvariants = nullptr) noexcept;

void evaluateGeologicalVolumeStackSignedDistanceBatch4(const std::array<core::Vector3Double, 4U>& worldPositionsMeters,
                                                       const std::array<double, 4U>& baseSignedDistancesMeters,
                                                       const core::Vector3Double& baseGradientUnit,
                                                       const PreparedGeologicalColumnStack& preparedColumn,
                                                       const GeologicalStackRecipe& recipe,
                                                       const ArchetypeLodContext& lodContext,
                                                       std::array<double, 4U>& signedDistancesOut) noexcept;

// Fast 2.5D-compatible surface projection for Band B CDLOD tiles sharing identical Pass 1 stratigraphicHeightMeters,
// Pass 2 horizon optics, and Pass 5 mantle while suppressing multi-valued overhang undercuts and sub-grid crack carves.
[[nodiscard]] GeologicalFieldSample evaluateGeologicalSurfaceProjection(
    const core::Vector3Double& surfaceWorldPositionMeters, const core::Vector3Double& surfaceNormalUnit,
    const PreparedGeologicalColumnStack& preparedColumn, const GeologicalStackRecipe& recipe,
    const ArchetypeLodContext& lodContext = {}) noexcept;

[[nodiscard]] GeologicalFieldSample evaluateGeologicalSurfaceProjectionPrepared(
    const core::Vector3Double& surfaceWorldPositionMeters, double precomputedRadialLengthMeters,
    const core::Vector3Double& precomputedSphereMeters, const core::Vector3Double& safeSurfaceNormalUnit,
    const PreparedGeologicalColumnStack& preparedColumn, const detail::PreparedGeologicalRecipeConstants& constants,
    const ArchetypeLodContext& lodContext, detail::GeologicalDomainWarpLatticeCache* latticeCache = nullptr,
    const detail::PreparedColumnVolumeStackInvariants* columnInvariants = nullptr) noexcept;

// Fast scalar-only Band B outer surface projection signed-distance query (skips optical evaluation on halo/coarse
// nodes).
[[nodiscard]] double evaluateGeologicalSurfaceProjectionSignedDistanceMeters(
    const core::Vector3Double& surfaceWorldPositionMeters, const core::Vector3Double& surfaceNormalUnit,
    const PreparedGeologicalColumnStack& preparedColumn, const GeologicalStackRecipe& recipe,
    const ArchetypeLodContext& lodContext = {}) noexcept;

[[nodiscard]] double evaluateGeologicalSurfaceProjectionSignedDistancePrepared(
    const core::Vector3Double& surfaceWorldPositionMeters, double precomputedRadialLengthMeters,
    const core::Vector3Double& precomputedSphereMeters, const core::Vector3Double& safeSurfaceNormalUnit,
    const PreparedGeologicalColumnStack& preparedColumn, const detail::PreparedGeologicalRecipeConstants& constants,
    const ArchetypeLodContext& lodContext, detail::GeologicalDomainWarpLatticeCache* latticeCache = nullptr,
    const detail::PreparedColumnVolumeStackInvariants* columnInvariants = nullptr) noexcept;

} // namespace derivean::engine::terrainArchetypes
