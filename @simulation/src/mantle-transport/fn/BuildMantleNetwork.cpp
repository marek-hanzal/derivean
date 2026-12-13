#include "mantle-transport/fn/BuildMantleNetwork.hpp"

#include "hydrostatics/fn/Hydrostatics.hpp"
#include "mantle-circulation/fn/MantleCirculation.hpp"
#include "mantle-exchange/fn/MixColumn.hpp"
#include "planet-material/fn/InitialPortions.hpp"
#include "surface-strain/fn/SurfaceStrain.hpp"
#include "world-face/fn/FaceParts.hpp"
#include "world-grid/fn/Panel.hpp"

#include <numeric>

namespace derivean::simulation::planet {

std::shared_ptr<const MantleNetwork> buildMantleNetwork(const world::WorldGrid& grid,
                                                        const HydrostaticProfile& profile) {
    if (!assembly::referenceGeometry(grid) || !grid.panelWidth || grid.panelWidth > world::planetPanelWidth ||
        grid.totalCellCount != world::surfaceCellCount(grid.panelWidth)) {
        return {};
    }
    const auto width = grid.totalCellCount;
    const auto surface = sampleHydrostaticProfile(profile, grid.planetRadiusMeters);
    const auto rock = sampleHydrostaticProfile(
        profile, std::midpoint(referenceRadiiMeters[mantleLayers - 1], grid.planetRadiusMeters));
    if (!surface || !rock || !(rock->referenceDensityKilogramsPerCubicMeter > 0.) ||
        !(surface->gravityMetersPerSecondSquared > 0.)) {
        return {};
    }
    auto network = std::make_shared<MantleNetwork>();
    network->densityKilogramsPerCubicMeter = rock->referenceDensityKilogramsPerCubicMeter;
    network->gravityMetersPerSecondSquared = surface->gravityMetersPerSecondSquared;
    // Reproduce assembly's integer prefixes even on a cold restore. Subtract
    // them before projecting the small mass anomaly to floating point.
    network->referenceSurfaceMassCounts.resize(width);
    const auto remember = [&](const world::VolumeAddress& address,
                              std::span<const world::MaterialContribution> contributions) {
        const auto [column, row, plane] = address.root;
        if (address.block != world::centerBlock && plane == grid.transitionIntervals + mantleLayers - 1) {
            if (contributions.size() != 1) {
                return false;
            }
            const auto cell = world::surfaceIndex(grid.panelWidth, address.block, column, row);
            network->referenceSurfaceMassCounts[cell] = contributions.front().portion.balance.mass;
        }
        return true;
    };
    if (!assembly::visitInitialPortions(grid, std::nullopt, remember)) {
        return {};
    }

    network->edges.reserve(2 * width);
    network->edgeBySide.resize(width);
    for (std::uint32_t cell = 0; cell < width; ++cell) {
        const auto neighbors = world::surfaceNeighbors(grid, cell);
        for (unsigned side = 0; side < neighbors.size(); ++side) {
            const auto other = neighbors[side];
            if (other <= cell) {
                continue;
            }
            const auto adjacent = world::surfaceNeighbors(grid, other);
            const auto reciprocal = std::ranges::find(adjacent, cell);
            if (reciprocal == adjacent.end()) {
                return {};
            }
            const auto opposite = static_cast<unsigned>(reciprocal - adjacent.begin());
            const auto edge = static_cast<std::uint32_t>(network->edges.size());
            network->edgeBySide[cell][side] = edge;
            network->edgeBySide[other][opposite] = edge;
            network->edges.push_back({cell, other, side, opposite});
        }
    }
    network->circulation = prepareMantleCirculation(grid, network->edges);
    if (!network->circulation || network->edges.size() != 2 * width) {
        return {};
    }
    network->faces.reserve((3 * mantleLayers - 1) * width);
    for (std::uint32_t layer = 0; layer < mantleLayers; ++layer) {
        for (const auto& edge : network->edges) {
            network->faces.push_back({layer * width + edge.first, layer * width + edge.second});
        }
    }
    for (std::uint32_t stock = 0; stock < (mantleLayers - 1) * width; ++stock) {
        network->faces.push_back({stock, stock + width});
    }
    if (grid.panelWidth > 1) {
        network->strain = prepareSurfaceStrain(grid, *network);
        if (!network->strain) {
            return {};
        }
    }
    return network;
}

} // namespace derivean::simulation::planet
