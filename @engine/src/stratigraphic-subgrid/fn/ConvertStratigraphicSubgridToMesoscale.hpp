#pragma once

#include "brittle-discontinuity/schema/TectonicStrainRegimeInput.hpp"
#include "column-tectonics/schema/ColumnDeformationFieldSnapshot.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <array>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::stratigraphicSubgrid {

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

} // namespace derivean::engine::stratigraphicSubgrid
