#include "silicate-motion/fn/Gather.hpp"
#include "interior/fn/ShellGeometry.hpp"
#include "interior/fn/ShellGravity.hpp"
#include "silicate-motion/fn/ConservativeFlux.hpp"
#include "world-body/fn/Surface.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-material/fn/TransportedStock.hpp"
#include "world-volume/fn/Volume.hpp"
#include <tuple>

namespace derivean::simulation::motion {
bool gather(Transport& transport, world::MaterialInventory& inventory, const magma::MagmaOcean& ocean,
            std::span<const ReferenceLayer> profile, double seconds) {
    const auto& grid = *inventory.grid;
    const auto rows = grid.totalCellCount / grid.panelWidth;
    transport.batches.resize(ocean.layers.size() + rows);
    for (unsigned row = 0; row < rows; ++row) {
        transport.batches[ocean.layers.size() + row].deliveries.reserve(grid.panelWidth * ocean.layers.size());
    }
    for (const auto& [route, residual] : inventory.massResiduals) {
        const auto depth = ocean.layers.front().radialIndex - route.second.root[2];
        if (depth >= ocean.layers.size()) {
            return false;
        }
        const bool radial = route.first.block == route.second.block && route.first.root[0] == route.second.root[0] &&
                            route.first.root[1] == route.second.root[1];
        const auto row = route.second.block * grid.panelWidth + route.second.root[1];
        transport.batches.at(radial ? ocean.layers.size() + row : depth).massResiduals.emplace(route, residual);
    }
    inventory.massResiduals.clear();
    transport.cells.reserve(ocean.layers.size() * grid.totalCellCount);
    const auto planeSize = grid.panelWidth * grid.panelWidth;
    for (std::size_t depth = 0; depth < ocean.layers.size(); ++depth) {
        const auto& layer = ocean.layers[depth];
        transport.batches[depth].deliveries.reserve(2 * grid.totalCellCount);
        const auto& shell = layer.shell;
        for (std::uint32_t panel = 0; panel < world::centerBlock; ++panel) {
            auto& block = world::writableBlock(inventory, {panel, {0, 0, layer.radialIndex}});
            if (block.ranges.size() != planeSize) {
                return false;
            }
            for (std::uint32_t local = 0; local < planeSize; ++local) {
                const auto index = local + panel * planeSize;
                const auto& range = block.ranges[local];
                if (!range.count) {
                    return false;
                }
                const auto& state = layer.cells[index];
                const auto address = world::columnAddress(grid, layer.radialIndex, index);
                double volume =
                    world::volumeCubicMeters(grid, address) + world::surfaceVolumeChangeCubicMeters(inventory, address);
                auto& cell = transport.cells.emplace_back();
                cell.address = address;
                cell.depth = depth;
                cell.radialBatch = ocean.layers.size() + index / grid.panelWidth;
                cell.plane = &block;
                cell.stock = std::span(block.portions).subspan(range.first, range.count);
                cell.initial = cell.stock.front().balance;
                const auto layout = inventory.layouts.find(address);
                if (layout != inventory.layouts.end()) {
                    if (layout->second.background.ordinals != std::vector<std::size_t>{0}) {
                        return false;
                    }
                    volume = layout->second.supportCubicMeters.at(0) +
                             world::surfaceVolumeChangeCubicMeters(inventory, address);
                }
                for (const auto& portion : cell.stock.subspan(1)) {
                    if (world::isAdvected(portion) ? !postChange(cell.initial, portion.balance)
                                                   : layout == inventory.layouts.end()) {
                        return false;
                    }
                }
                cell.mass = world::massKilograms(cell.initial);
                if (!(cell.mass > 0. && volume > 0. && state.soundSpeedMetersPerSecond > 0.)) {
                    return false;
                }
                cell.density = cell.mass / volume;
                cell.impedance = cell.density * state.soundSpeedMetersPerSecond;
                cell.viscosity = state.viscosityPascalSeconds;
                const double height = world::surfaceDisplacementMeters(inventory, index);
                cell.innerRadius =
                    shell.innerRadiusMeters + world::faceDisplacementMeters(grid, shell.innerRadiusMeters, height);
                cell.outerRadius =
                    shell.outerRadiusMeters + world::faceDisplacementMeters(grid, shell.outerRadiusMeters, height);
                cell.sampleRadius = shell.sampleRadiusMeters;
                cell.potential = profile[depth].samplePotential;
                double pressure = shell.samplePressurePascals;
                if (cell.outerRadius != shell.outerRadiusMeters || cell.innerRadius != shell.innerRadiusMeters) {
                    cell.sampleRadius = interior::radialCentroidMeters(cell.outerRadius, cell.innerRadius);
                    std::tie(pressure, cell.potential) = pressureAndPotential(profile, depth, cell.sampleRadius);
                }
                cell.pressureDeviation = state.pressurePascals - pressure;
                const auto momentum = world::momentumKilogramMetersPerSecond(cell.initial);
                // The hydrostatic pressure gradient already supports the reference density.
                const double impulse = (shell.referenceDensityKilogramsPerCubicMeter - cell.density) *
                                       shell.gravityMetersPerSecondSquared * volume * seconds;
                const auto force = world::scaleVector(grid.cellDirections[index], impulse);
                const auto change = fluxPacket(0., 0., force);
                if (!change) {
                    return false;
                }
                cell.change = *change;
                cell.velocity =
                    world::scaleVector(world::addVectors(momentum, world::scaleVector(force, .5)), 1. / cell.mass);
            }
        }
    }
    return true;
}

} // namespace derivean::simulation::motion
