#pragma once

#include "brittle-discontinuity/schema/TectonicStrainRegimeInput.hpp"
#include "column-tectonics/schema/ColumnDeformationFieldSnapshot.hpp"
#include "mesoscale-incision/schema/StratifiedHorizonProfile.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "stratigraphic-subgrid/schema/StratigraphicInventorySubgrid.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::stratigraphicSubgrid {

// Converts one disaggregated ~2 km subgrid cell into a mesoscaleIncision::StratifiedHorizonProfile.
// Maps crystalline-only mafic/felsic masses alongside coarse/fine clastics, carbonate, evaporite, and iron so
// mesoscale horizon thicknesses match ColumnStratigraphyState with zero silicate double-counting.
// Sets baseElevationMeters so the top of the horizon stack aligns with surfaceReferenceElevationMeters.
[[nodiscard]] mesoscaleIncision::StratifiedHorizonProfile convertSubgridCellToHorizonProfile(
    const StratigraphicSubgridCell& cell, double surfaceReferenceElevationMeters, double beddingDipGradientEast = 0.0,
    double beddingDipGradientNorth = 0.0) noexcept;

// Derives a planet-anchored TectonicStrainRegimeInput directly from authoritative PlanetColumns fields (strain rate,
// convergence, shear, brittle damage, lithosphere thickness, and buoyant melt edifice potential) anchored in
// Lagrangian cellMaterialOrigin coordinates.
[[nodiscard]] brittleDiscontinuity::TectonicStrainRegimeInput buildTectonicStrainRegimeFromPlanetColumns(
    const simulation::planetColumns::PlanetColumns& columns,
    const simulation::columnTectonics::ColumnDeformationFieldSnapshot* deformationSnapshot, std::uint32_t columnIndex,
    const glm::dvec3& worldUnitDirection, double elevationMeters, double referenceDatumElevationMeters,
    std::uint64_t worldSeed) noexcept;

// Continuously interpolates a planet-global Lagrangian TectonicStrainRegimeInput across the 3 Delaunay vertices of
// worldUnitDirection with nematic principal-strike alignment and parallel transport into the Lagrangian frame
// (zero Voronoi-edge discontinuities, zero tile-center dependence, rigid plate-rotation invariance).
[[nodiscard]] brittleDiscontinuity::TectonicStrainRegimeInput buildContinuousTectonicStrainRegimeFromPlanetColumns(
    const simulation::planetColumns::PlanetColumns& columns,
    const simulation::columnTectonics::ColumnDeformationFieldSnapshot* deformationSnapshot,
    const std::array<std::uint32_t, 3U>& vertexCellIndices, const std::array<double, 3U>& barycentricWeights,
    const glm::dvec3& worldUnitDirection, double elevationMeters, double referenceDatumElevationMeters,
    std::uint64_t worldSeed) noexcept;

// Locates the nearest subgrid cell index in O(1) via tangent-plane projection onto the regional subgrid.
[[nodiscard]] std::uint32_t locateNearestSubgridCellIndex(const StratigraphicInventorySubgrid& subgrid,
                                                          const glm::dvec3& worldUnitDirection) noexcept;

} // namespace derivean::engine::stratigraphicSubgrid
