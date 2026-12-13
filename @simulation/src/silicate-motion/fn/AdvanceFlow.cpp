#include "silicate-motion/fn/AdvanceFlow.hpp"
#include "interior/fn/ShellGravity.hpp"
#include "magma/fn/SilicateInventory.hpp"
#include "silicate-motion/fn/ApplyTransport.hpp"
#include "silicate-motion/fn/ConservativeFlux.hpp"
#include "silicate-motion/fn/SurfaceMotion.hpp"
#include "world-body/fn/Ownership.hpp"
#include "world-body/fn/Surface.hpp"
#include "world-volume/fn/Volume.hpp"
#include <numeric>

namespace derivean::simulation::motion {
namespace {

bool gather(Transport& transport, world::MaterialInventory& inventory, const magma::MagmaOcean& ocean, double seconds) {
    const auto& grid = *inventory.grid;
    for (const auto& recipe : inventory.compositions) {
        const auto fractions = magma::silicateFractions(recipe);
        if (!fractions) {
            return false;
        }
        transport.fractions.push_back(*fractions);
    }
    transport.cells.reserve(ocean.layers.size() * grid.totalCellCount);
    const auto planeSize = grid.panelWidth * grid.panelWidth;
    for (const auto& layer : ocean.layers) {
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
                auto& portion = block.portions.at(range.first);
                const auto& state = layer.cells[index];
                const auto address = world::columnAddress(grid, layer.radialIndex, index);
                double volume =
                    world::volumeCubicMeters(grid, address) + world::surfaceVolumeChangeCubicMeters(inventory, address);
                if (range.count > 1) {
                    const auto layout = inventory.layouts.find(address);
                    if (layout == inventory.layouts.end() ||
                        layout->second.background.ordinals != std::vector<std::size_t>{0}) {
                        return false;
                    }
                    volume = world::portionSupportCubicMeters(inventory, {address, 0});
                }
                auto& cell = transport.cells.emplace_back();
                cell.portion = &portion;
                cell.mass = world::massKilograms(portion.balance);
                if (!(cell.mass > 0. && volume > 0. && state.soundSpeedMetersPerSecond > 0.)) {
                    return false;
                }
                cell.density = cell.mass / volume;
                cell.impedance = cell.density * state.soundSpeedMetersPerSecond;
                cell.viscosity = state.viscosityPascalSeconds;
                cell.pressureDeviation = state.pressurePascals - shell.samplePressurePascals;
                if (&layer == &ocean.layers.front()) {
                    cell.pressureDeviation += sampleRise(shell, surfaceHeight(inventory, index)) *
                                              shell.referenceDensityKilogramsPerCubicMeter *
                                              shell.gravityMetersPerSecondSquared;
                }
                const auto momentum = world::momentumKilogramMetersPerSecond(portion.balance);
                cell.specificTotalEnergy =
                    (world::internalEnergyJoules(portion.balance) + kineticEnergy(cell.mass, momentum)) / cell.mass;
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

// Rigid, free-slip boundary at the metal contact. A reflected
// acoustic characteristic supplies the reaction, with zero swept volume.
bool reflect(FlowCell& cell, world::Vector3Double areaSeconds) {
    const auto normal = world::normalizeVector(areaSeconds);
    const double pressure = cell.pressureDeviation + cell.impedance * world::computeDotProduct(cell.velocity, normal);
    const auto impulse = fluxPacket(0., 0., world::scaleVector(areaSeconds, pressure));
    return impulse && postChange(cell.change, *impulse, true);
}

bool fluxes(Transport& transport, planet::PlanetMaterials& materials, world::MaterialInventory& inventory,
            std::span<const FlowSide> sides, double seconds) {
    const auto& grid = *materials.inventory->grid;
    const auto& layers = materials.magmaOcean.layers;
    const auto& metal = materials.liquidCore.elements;
    double enclosed = std::accumulate(metal.begin(), metal.end(), 0.);
    double lowerRise = 0.;
    const auto count = grid.totalCellCount;
    for (std::size_t depth = layers.size(); depth-- > 0;) {
        const auto& shell = layers[depth].shell;
        const auto inner = shell.innerRadiusMeters, outer = shell.outerRadiusMeters;
        const double span = (outer - inner) * (outer + inner);
        const auto start = depth * count;
        for (const auto& side : sides) {
            if (depth == 0) {
                if (!surfaceSide(materials, transport, side, seconds)) {
                    return false;
                }
                continue;
            }
            if (!transportAcross(transport, transport.cells[start + side.left], transport.cells[start + side.right],
                                 side.normal, seconds * span * side.areaPerSquaredRadiusDifference,
                                 shell.sampleRadiusMeters * side.angularDistance, shell.samplePressurePascals, 0.)) {
                return false;
            }
        }
        const double potentialDrop =
            lowerRise + interior::shellPotentialDifference(shell, enclosed, inner, shell.sampleRadiusMeters);
        lowerRise = interior::shellPotentialDifference(shell, enclosed, shell.sampleRadiusMeters, outer);
        enclosed += shell.volumeCubicMeters * shell.referenceDensityKilogramsPerCubicMeter;
        for (std::uint32_t index = 0; index < count; ++index) {
            auto& cell = transport.cells[start + index];
            const auto integral = grid.cellNormalIntegrals[index];
            const double elevation = depth == 0 ? sampleRise(shell, surfaceHeight(inventory, index)) : 0.;
            const auto area = world::scaleVector(integral, -seconds * inner * inner);
            if (depth + 1 == layers.size()) {
                if (!reflect(cell, area)) {
                    return false;
                }
            } else if (!transportAcross(transport, cell, transport.cells[start + index + count],
                                        world::normalizeVector(area), world::computeVectorLength(area),
                                        shell.sampleRadiusMeters - layers[depth + 1].shell.sampleRadiusMeters,
                                        shell.innerPressurePascals,
                                        potentialDrop + shell.gravityMetersPerSecondSquared * elevation)) {
                return false;
            }
            if (depth == 0 && !moveSurface(materials, inventory, cell, index, seconds)) {
                return false;
            }
        }
    }
    return true;
}
} // namespace

bool advanceFlow(planet::PlanetMaterials& materials, world::MaterialInventory& inventory,
                 std::span<const FlowSide> sides, double seconds) {
    if (inventory.surfaceDisplacementsMeters.empty()) {
        inventory.surfaceDisplacementsMeters.resize(inventory.grid->totalCellCount);
    }
    Transport transport;
    return gather(transport, inventory, materials.magmaOcean, seconds) &&
           fluxes(transport, materials, inventory, sides, seconds) &&
           applyTransport(transport, inventory, materials.magmaOcean.mechanicalChangeJoules);
}
} // namespace derivean::simulation::motion
