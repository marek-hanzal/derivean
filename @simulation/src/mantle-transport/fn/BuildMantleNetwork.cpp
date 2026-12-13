#include "mantle-transport/fn/BuildMantleNetwork.hpp"

#include "buoyancy-spectrum/fn/BuoyancySpectrum.hpp"
#include "hydrostatics/fn/Hydrostatics.hpp"
#include "mantle-circulation/fn/MantleCirculation.hpp"
#include "mantle-exchange/fn/MixColumn.hpp"
#include "planet-material/fn/InitialPortions.hpp"
#include "plate-contact/fn/PlateContact.hpp"
#include "surface-strain/fn/SurfaceStrain.hpp"
#include "world-face/fn/FaceParts.hpp"
#include "world-grid/fn/Panel.hpp"

#include <cmath>
#include <numeric>

namespace derivean::simulation::planet {

std::shared_ptr<const MantleNetwork> buildMantleNetwork(const world::WorldGrid& grid,
                                                        const HydrostaticProfile& profile) {
    if (!assembly::referenceGeometry(grid) || !grid.panelWidth || grid.panelWidth > world::planetPanelWidth ||
        grid.totalCellCount != world::surfaceCellCount(grid.panelWidth)) {
        return {};
    }
    const auto width = grid.totalCellCount;
    constexpr double basalRadiusMeters = referenceRadiiMeters[mantleLayers - 1];
    // Hemingway & Matsuyama (2017), section 2.3. Use gravity at each
    // undeformed interface and density inside the shell below it.
    const auto basal = sampleHydrostaticProfile(profile, basalRadiusMeters);
    const auto surface = sampleHydrostaticProfile(profile, grid.planetRadiusMeters);
    const auto lowerRock =
        sampleHydrostaticProfile(profile, std::midpoint(referenceRadiiMeters[mantleLayers - 2], basalRadiusMeters));
    const auto upperRock = sampleHydrostaticProfile(profile, std::midpoint(basalRadiusMeters, grid.planetRadiusMeters));
    const auto positive = [](double value) {
        return value > 0. && std::isfinite(value);
    };
    if (!basal || !surface || !lowerRock || !upperRock || !positive(basal->gravityMetersPerSecondSquared) ||
        !positive(surface->gravityMetersPerSecondSquared) ||
        !positive(lowerRock->referenceDensityKilogramsPerCubicMeter) ||
        !positive(upperRock->referenceDensityKilogramsPerCubicMeter)) {
        return {};
    }
    auto network = std::make_shared<MantleNetwork>();
    network->basalDensityKilogramsPerCubicMeter = lowerRock->referenceDensityKilogramsPerCubicMeter;
    network->basalGravityMetersPerSecondSquared = basal->gravityMetersPerSecondSquared;
    network->densityKilogramsPerCubicMeter = upperRock->referenceDensityKilogramsPerCubicMeter;
    network->gravityMetersPerSecondSquared = surface->gravityMetersPerSecondSquared;
    // Reproduce assembly's integer prefixes even on a cold restore. Subtract
    // them before projecting the small mass anomaly to floating point.
    const auto surfacePlane = grid.transitionIntervals + mantleLayers - 1;
    network->referenceBasalMassCounts.resize(width);
    network->referenceSurfaceMassCounts.resize(width);
    const auto remember = [&](const world::VolumeAddress& address,
                              std::span<const world::MaterialContribution> contributions) {
        const auto [column, row, plane] = address.root;
        if (address.block != world::centerBlock && (plane == surfacePlane - 1 || plane == surfacePlane)) {
            if (contributions.size() != 1) {
                return false;
            }
            const auto cell = world::surfaceIndex(grid.panelWidth, address.block, column, row);
            auto& reference =
                plane == surfacePlane ? network->referenceSurfaceMassCounts : network->referenceBasalMassCounts;
            reference[cell] = contributions.front().portion.balance.mass;
        }
        return true;
    };
    if (!assembly::visitInitialPortions(grid, std::nullopt, remember)) {
        return {};
    }

    network->edges.reserve(2 * width);
    network->plateContactGeometry.reserve(2 * width);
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
            const auto contact = plateContactGeometry(grid, network->edges.back());
            if (!contact) {
                return {};
            }
            network->plateContactGeometry.push_back(*contact);
        }
    }
    network->circulation = prepareMantleCirculation(grid, network->edges);
    network->spectrum = prepareBuoyancySpectrum(grid, network->edges);
    if (!network->spectrum || !network->circulation || network->edges.size() != 2 * width) {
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
