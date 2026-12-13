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

bool gather(Transport& transport, world::MaterialInventory& inventory, const magma::MagmaOcean& ocean,
            std::span<const ReferenceLayer> profile, double seconds) {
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
    for (std::size_t depth = 0; depth < ocean.layers.size(); ++depth) {
        const auto& layer = ocean.layers[depth];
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

bool radialFluxes(Transport& transport, const world::MaterialInventory& inventory,
                  const world::MaterialInventory& original, std::span<const ReferenceLayer> profile, double seconds) {
    const auto& grid = *inventory.grid;
    const auto count = grid.totalCellCount;
    for (std::size_t depth = 0; depth < profile.size(); ++depth) {
        const auto& shell = *profile[depth].shell;
        for (std::uint32_t index = 0; index < count; ++index) {
            const auto position = depth * count + index;
            auto& cell = transport.cells[position];
            const auto area =
                world::scaleVector(grid.cellNormalIntegrals[index], -seconds * cell.innerRadius * cell.innerRadius);
            if (depth + 1 == profile.size()) {
                if (!reflect(cell, area)) {
                    return false;
                }
                continue;
            }
            const auto height = world::surfaceDisplacementMeters(inventory, index);
            const double shift = world::faceDisplacementMeters(grid, shell.innerRadiusMeters, height);
            const double previous = world::faceDisplacementMeters(grid, shell.innerRadiusMeters,
                                                                  world::surfaceDisplacementMeters(original, index));
            const double angle =
                grid.cellAreasSquareMeters[index] / (grid.planetRadiusMeters * grid.planetRadiusMeters);
            // Positive transport points inward. A rising wall sweeps stock into the deeper cell.
            const double swept = world::integratedVolumeCubicMeters(angle, shell.innerRadiusMeters + shift,
                                                                    cell.innerRadius, previous - shift);
            auto& lower = transport.cells[position + count];
            const double reference = cell.innerRadius == shell.innerRadiusMeters
                                         ? shell.innerPressurePascals
                                         : pressureAndPotential(profile, depth, cell.innerRadius).first;
            if (!transportAcross(transport, cell, lower, world::normalizeVector(area), world::computeVectorLength(area),
                                 cell.sampleRadius - lower.sampleRadius, reference, cell.potential - lower.potential,
                                 swept)) {
                return false;
            }
        }
    }
    return true;
}

bool fluxes(Transport& transport, planet::PlanetMaterials& materials, world::MaterialInventory& inventory,
            std::span<const ReferenceLayer> profile, std::span<const FlowSide> sides, double seconds) {
    const auto& grid = *inventory.grid;
    const auto count = grid.totalCellCount;
    double reach = 0.;
    for (std::uint32_t index = 0; index < count; ++index) {
        reach = std::max(reach, std::abs(world::surfaceDisplacementMeters(inventory, index)));
        if (!moveSurface(materials, inventory, transport.cells[index], profile, index, seconds)) {
            return false;
        }
    }
    if (!world::validSurfaceDisplacements(inventory)) {
        return false;
    }
    // Aligned deeper layers still share exactly one full side per neighbor.
    std::size_t moving = 1;
    while (moving < profile.size() && grid.planetRadiusMeters - profile[moving].shell->outerRadiusMeters < 2. * reach) {
        ++moving;
    }
    for (const auto& side : sides) {
        if (!surfaceSide(materials, transport, side, profile.first(moving), seconds)) {
            return false;
        }
    }
    for (std::size_t depth = moving; depth < profile.size(); ++depth) {
        const auto& shell = *profile[depth].shell;
        const double inner = shell.innerRadiusMeters, outer = shell.outerRadiusMeters;
        const double span = (outer - inner) * (outer + inner);
        const auto start = depth * count;
        for (const auto& side : sides) {
            if (!transportAcross(transport, transport.cells[start + side.left], transport.cells[start + side.right],
                                 side.normal, seconds * span * side.areaPerSquaredRadiusDifference,
                                 shell.sampleRadiusMeters * side.angularDistance, shell.samplePressurePascals, 0.)) {
                return false;
            }
        }
    }
    if (!radialFluxes(transport, inventory, *materials.inventory, profile, seconds)) {
        return false;
    }
    for (double height : inventory.surfaceDisplacementsMeters) {
        reach = std::max(reach, std::abs(height));
    }
    // Potential drops in flux packets use the old centres. Charge the shift of
    // each centroid once to the mass remaining after all packets have arrived.
    for (std::size_t depth = 0; depth < profile.size(); ++depth) {
        const auto& shell = *profile[depth].shell;
        if (grid.planetRadiusMeters - shell.outerRadiusMeters >= 2. * reach) {
            break;
        }
        for (std::uint32_t index = 0; index < count; ++index) {
            auto& cell = transport.cells[depth * count + index];
            const auto height = world::surfaceDisplacementMeters(inventory, index);
            const double inner =
                shell.innerRadiusMeters + world::faceDisplacementMeters(grid, shell.innerRadiusMeters, height);
            const double outer =
                shell.outerRadiusMeters + world::faceDisplacementMeters(grid, shell.outerRadiusMeters, height);
            if (cell.innerRadius != inner || cell.outerRadius != outer) {
                const double next = interior::radialCentroidMeters(outer, inner);
                const double change = pressureAndPotential(profile, depth, next).second - cell.potential;
                cell.mechanicalWork -= (cell.mass + world::massKilograms(cell.change)) * change;
            }
        }
    }
    return true;
}
} // namespace

bool advanceFlow(planet::PlanetMaterials& materials, world::MaterialInventory& inventory,
                 std::span<const FlowSide> sides, double seconds) {
    if (&inventory == materials.inventory.get() || !world::validSurfaceDisplacements(inventory) ||
        !world::validSurfaceDisplacements(*materials.inventory)) {
        return false;
    }
    if (inventory.surfaceDisplacementsMeters.empty()) {
        inventory.surfaceDisplacementsMeters.resize(inventory.grid->totalCellCount);
    }
    const auto profile = referenceProfile(materials);
    Transport transport;
    return gather(transport, inventory, materials.magmaOcean, profile, seconds) &&
           fluxes(transport, materials, inventory, profile, sides, seconds) &&
           applyTransport(transport, inventory, materials.magmaOcean.mechanicalChangeJoules);
}
} // namespace derivean::simulation::motion
