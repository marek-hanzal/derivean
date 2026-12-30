#pragma once

#include "column-stratigraphy/schema/ColumnStratigraphyState.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricStrataSculpting.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnContext.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainMatterSample.hpp"
#include "terrain-archetypes/schema/ArchetypeThreeDimensionalColumnCache.hpp"

#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes::detail {
struct PreparedColumnVolumeStackInvariants;
} // namespace derivean::engine::terrainArchetypes::detail

namespace derivean::engine::surfaceVolumetricTerrain {
namespace detail {
struct VolumetricBrickGeologicalStackCache;
} // namespace detail

// Evaluates only the 3D signed distance F(x, y, z) in meters (< 0 inside solid, > 0 outside air) using column-hoisted
// macro planetary state for fast Dual Contouring corner and Hermite edge sampling.
[[nodiscard]] double evaluateVolumetricTerrainSignedDistanceMeters(
    const VolumetricTerrainColumnContext& column, glm::dvec3 pointChartMeters,
    const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyState = nullptr) noexcept;

// Fast per-vertex matter classifier reusing an already-prepared column context and brick-wide VolumeStack cache.
[[nodiscard]] VolumetricTerrainMatterSample evaluateVolumetricTerrainMatterPrepared(
    const VolumetricTerrainColumnContext& column, const detail::PreparedVolumetricColumn& prepared,
    glm::dvec3 pointChartMeters, glm::dvec3 outwardUnitNormal,
    const terrainArchetypes::ArchetypeThreeDimensionalColumnCache* archetypeColumnCache = nullptr,
    bool evaluateSignedDistance = true, detail::VolumetricBrickGeologicalStackCache* brickStackCache = nullptr,
    const terrainArchetypes::detail::PreparedColumnVolumeStackInvariants* columnInvariants = nullptr,
    std::size_t precomputedColumnSlot = static_cast<std::size_t>(-1)) noexcept;

// Evaluates the full 3D volumetric matter classification, iron-oxide stratigraphic band phase, linear mineralogy
// albedo, roughness, wetness, and molten plate state at an extracted surface point with known outward unit normal.
[[nodiscard]] VolumetricTerrainMatterSample evaluateVolumetricTerrainMatter(
    const VolumetricTerrainColumnContext& column, glm::dvec3 pointChartMeters, glm::dvec3 outwardUnitNormal,
    const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyState = nullptr) noexcept;

} // namespace derivean::engine::surfaceVolumetricTerrain
