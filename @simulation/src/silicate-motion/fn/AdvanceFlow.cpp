#include "silicate-motion/fn/AdvanceFlow.hpp"
#include "interior/fn/ShellGravity.hpp"
#include "parallel/fn/ParallelRanges.hpp"
#include "silicate-motion/fn/ApplyTransport.hpp"
#include "silicate-motion/fn/ConservativeFlux.hpp"
#include "silicate-motion/fn/Gather.hpp"
#include "silicate-motion/fn/PressureVolumes.hpp"
#include "silicate-motion/fn/SurfaceMotion.hpp"
#include "world-body/fn/Ownership.hpp"
#include "world-body/fn/Surface.hpp"
#include "world-volume/fn/Volume.hpp"
#include <numeric>

namespace derivean::simulation::motion {
namespace {

// Rigid, free-slip boundary at the metal contact. A reflected
// acoustic characteristic supplies the reaction, with zero swept volume.
bool reflect(FlowCell& cell, world::Vector3Double areaSeconds) {
    const auto normal = world::normalizeVector(areaSeconds);
    const double pressure = cell.pressureDeviation + cell.impedance * world::computeDotProduct(cell.velocity, normal);
    const auto impulse = fluxPacket(0., 0., world::scaleVector(areaSeconds, pressure));
    return impulse && postChange(cell.change, *impulse, true);
}

bool radialFluxes(Transport& transport, const world::MaterialInventory& inventory,
                  const world::MaterialInventory& original, std::span<const ReferenceLayer> profile, double seconds,
                  std::uint32_t first, std::uint32_t last) {
    const auto& grid = *inventory.grid;
    const auto count = grid.totalCellCount;
    for (std::size_t depth = 0; depth < profile.size(); ++depth) {
        const auto& shell = *profile[depth].shell;
        for (std::uint32_t index = first; index < last; ++index) {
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
    // Aligned planes own disjoint cells and inboxes. Keep the receipt order
    // within each plane and finish all horizontal work before radial debits.
    const auto aligned = [&](std::uint32_t first, std::uint32_t last) {
        for (auto depth = moving + first; depth < moving + last; ++depth) {
            const auto& shell = *profile[depth].shell;
            const auto start = depth * count;
            for (const auto& side : sides) {
                if (!alignedSide(transport, side, transport.cells[start + side.left],
                                 transport.cells[start + side.right], shell, seconds)) {
                    return false;
                }
            }
        }
        return true;
    };
    const auto radial = [&](std::uint32_t first, std::uint32_t last) {
        return radialFluxes(transport, inventory, *materials.inventory, profile, seconds, first * grid.panelWidth,
                            last * grid.panelWidth);
    };
    if (!parallelRanges(profile.size() - moving, 1, aligned) || !parallelRanges(count / grid.panelWidth, 1, radial)) {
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
           applyTransport(transport, inventory, materials.magmaOcean.mechanicalChangeJoules) &&
           pressureVolumes(inventory, materials.magmaOcean);
}
} // namespace derivean::simulation::motion
