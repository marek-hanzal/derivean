#include "crustal-tectonics/fn/CrustalDeformationSurfaceTable.hpp"

#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <format>

namespace derivean::simulation::crustalTectonics {

SurfaceSpeciesDenseTable unpackSurfaceLayerSpeciesTable(const world::MaterialFields& fields) {
    const std::uint32_t columnCount = fields.grid->totalCellCount;
    const std::uint32_t radialLayerCount = fields.radialLayerCount;
    SurfaceSpeciesDenseTable table{};

    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const std::uint32_t surfaceCell = world::surfaceCellIndex(column, radialLayerCount);
        for (const auto& entry : world::componentsAt(fields, surfaceCell)) {
            if (std::ranges::find(table.componentKeys, entry.component) == table.componentKeys.end()) {
                table.componentKeys.push_back(entry.component);
            }
        }
    }
    std::ranges::sort(table.componentKeys);

    const std::size_t speciesCount = table.componentKeys.size();
    table.surfaceSpeciesMassesKilograms.assign(static_cast<std::size_t>(columnCount) * speciesCount, 0.0);
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const std::uint32_t surfaceCell = world::surfaceCellIndex(column, radialLayerCount);
        const std::size_t columnOffset = static_cast<std::size_t>(column) * speciesCount;
        for (const auto& entry : world::componentsAt(fields, surfaceCell)) {
            const auto iterator = std::ranges::lower_bound(table.componentKeys, entry.component);
            if (iterator != table.componentKeys.end() && *iterator == entry.component) {
                const std::size_t speciesSlot = static_cast<std::size_t>(iterator - table.componentKeys.begin());
                table.surfaceSpeciesMassesKilograms[columnOffset + speciesSlot] = entry.kilograms;
            }
        }
    }
    return table;
}

std::expected<void, std::string> repackSurfaceLayerSpeciesTable(
    const SurfaceSpeciesDenseTable& table, std::span<const double> updatedSurfaceSpeciesMassesKilograms,
    world::MaterialFields& fields, std::string_view stageName) {
    const std::uint32_t columnCount = fields.grid->totalCellCount;
    const std::uint32_t radialLayerCount = fields.radialLayerCount;
    const std::size_t totalCells = world::cellCount(fields);
    const std::size_t speciesCount = table.componentKeys.size();
    if (updatedSurfaceSpeciesMassesKilograms.size() != static_cast<std::size_t>(columnCount) * speciesCount) {
        return std::unexpected(std::format("{} encountered mismatched surface species table size", stageName));
    }

    std::vector<world::ComponentMass> nextComponents;
    nextComponents.reserve(fields.components.size() + static_cast<std::size_t>(columnCount) * speciesCount);
    std::vector<std::size_t> nextOffsets(totalCells + 1U, 0U);

    // Copy central core cell (cell 0) verbatim.
    nextOffsets[0] = 0U;
    const auto coreView = world::componentsAt(fields, 0U);
    nextComponents.insert(nextComponents.end(), coreView.begin(), coreView.end());

    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const std::uint32_t firstLayerCell = world::columnCellIndex(column, 0U, radialLayerCount);
        const std::uint32_t surfaceCell = world::surfaceCellIndex(column, radialLayerCount);
        for (std::uint32_t cell = firstLayerCell; cell < surfaceCell; ++cell) {
            nextOffsets[cell] = nextComponents.size();
            const auto cellView = world::componentsAt(fields, cell);
            nextComponents.insert(nextComponents.end(), cellView.begin(), cellView.end());
        }

        nextOffsets[surfaceCell] = nextComponents.size();
        const std::size_t columnOffset = static_cast<std::size_t>(column) * speciesCount;
        for (std::size_t speciesIndex = 0U; speciesIndex < speciesCount; ++speciesIndex) {
            const double massKilograms = updatedSurfaceSpeciesMassesKilograms[columnOffset + speciesIndex];
            if (!std::isfinite(massKilograms) || massKilograms < 0.0) {
                return std::unexpected(
                    std::format("{} produced invalid species mass at cell {}", stageName, surfaceCell));
            }
            if (massKilograms > 0.0) {
                nextComponents.push_back(world::ComponentMass{
                    .component = table.componentKeys[speciesIndex],
                    .kilograms = massKilograms,
                });
            }
        }
    }
    nextOffsets[totalCells] = nextComponents.size();

    fields.components = std::move(nextComponents);
    fields.componentOffsets = std::move(nextOffsets);
    return {};
}

std::vector<ColumnIncidentCrustalEdge> buildColumnIncidentCrustalEdges(
    const world::voronoiSphere::VoronoiSphereGrid& grid, const CrustalTransportNetwork& network) {
    const std::uint32_t columnCount = grid.totalCellCount;
    std::vector<std::uint32_t> networkEdgeByGridEdge(grid.edges.size(), invalidCrustalTransportEdgeIndex);
    for (std::size_t networkEdgeIndex = 0U; networkEdgeIndex < network.edges.size(); ++networkEdgeIndex) {
        const std::uint32_t gridEdgeIndex = network.edges[networkEdgeIndex].gridEdgeIndex;
        if (gridEdgeIndex < networkEdgeByGridEdge.size()) {
            networkEdgeByGridEdge[gridEdgeIndex] = static_cast<std::uint32_t>(networkEdgeIndex);
        }
    }

    std::vector<ColumnIncidentCrustalEdge> incidentEdges(static_cast<std::size_t>(columnCount) *
                                                         maximumCrustalColumnNeighbors);
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const std::uint8_t neighborCount = std::min<std::uint8_t>(
            grid.cellPolygonVertexCounts[column], static_cast<std::uint8_t>(maximumCrustalColumnNeighbors));
        const std::size_t baseSlot = static_cast<std::size_t>(column) * maximumCrustalColumnNeighbors;
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t gridEdgeIndex = grid.cellIncidentEdgeIndices[column][slot];
            const std::uint32_t networkEdgeIndex = networkEdgeByGridEdge[gridEdgeIndex];
            if (networkEdgeIndex == invalidCrustalTransportEdgeIndex) {
                continue;
            }
            const auto& edge = network.edges[networkEdgeIndex];
            const bool isFirst = (edge.firstColumn == column);
            incidentEdges[baseSlot + slot] = ColumnIncidentCrustalEdge{
                .networkEdgeIndex = networkEdgeIndex,
                .neighborColumnIndex = isFirst ? edge.secondColumn : edge.firstColumn,
                .directionSign = isFirst ? static_cast<std::int8_t>(1) : static_cast<std::int8_t>(-1),
            };
        }
    }
    return incidentEdges;
}

} // namespace derivean::simulation::crustalTectonics
