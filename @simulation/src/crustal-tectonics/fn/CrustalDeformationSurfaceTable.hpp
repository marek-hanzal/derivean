#pragma once

#include "crustal-tectonics/fn/BuildCrustalEdgeTransport.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <expected>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace derivean::simulation::crustalTectonics {

inline constexpr std::uint32_t maximumCrustalColumnNeighbors = 6U;
inline constexpr std::uint32_t invalidCrustalTransportEdgeIndex = 0xFFFFFFFFU;

struct ColumnIncidentCrustalEdge {
    std::uint32_t networkEdgeIndex = invalidCrustalTransportEdgeIndex;
    std::uint32_t neighborColumnIndex = 0U;
    std::int8_t directionSign = 0;
};

struct SurfaceSpeciesDenseTable {
    std::vector<std::uint32_t> componentKeys;
    std::vector<double> surfaceSpeciesMassesKilograms;
};

// Unpacks ONLY the surface layer (layer K-1) species masses into a compact columnCount x speciesCount buffer
// so crustal deformation stays L2-cache resident instead of unpacking all 3D mantle layers.
[[nodiscard]] SurfaceSpeciesDenseTable unpackSurfaceLayerSpeciesTable(const world::MaterialFields& fields);

// Repacks ONLY the updated surface layer (layer K-1) cells back into fields.components/componentOffsets in one
// linear pass while copying all interior layers verbatim.
[[nodiscard]] std::expected<void, std::string> repackSurfaceLayerSpeciesTable(
    const SurfaceSpeciesDenseTable& table, std::span<const double> updatedSurfaceSpeciesMassesKilograms,
    world::MaterialFields& fields, std::string_view stageName);

// Builds a flat 6-slot per-column incident edge table mapping each column's canonical Voronoi slots to network edges.
[[nodiscard]] std::vector<ColumnIncidentCrustalEdge> buildColumnIncidentCrustalEdges(
    const world::voronoiSphere::VoronoiSphereGrid& grid, const CrustalTransportNetwork& network);

} // namespace derivean::simulation::crustalTectonics
