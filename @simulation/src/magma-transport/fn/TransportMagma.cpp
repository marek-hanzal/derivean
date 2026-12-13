#include "magma-transport/fn/TransportMagma.hpp"

#include "hydrostatics/fn/Hydrostatics.hpp"
#include "isostasy/fn/ReferenceIsostasy.hpp"
#include "lava-transport/fn/AdvanceLava.hpp"
#include "magma-contact/fn/MagmaContacts.hpp"
#include "magma-donor/fn/RetainedMagma.hpp"
#include "magma-outlet/fn/SurfaceHost.hpp"
#include "magma-source/fn/SeparateMagma.hpp"
#include "magma-transport/fn/TraceMagma.hpp"
#include "mantle-transport/schema/MantleNetwork.hpp"
#include "mantle-transport/schema/MantleWorkspace.hpp"
#include "planet/schema/PlanetMaterials.hpp"
#include "silicate-thermal/fn/SilicateThermalState.hpp"
#include "terrain-publication/fn/PublishTerrain.hpp"
#include "thermal-evolution/schema/SilicateColumnState.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world-balance/fn/PostChange.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-terrain/fn/TerrainColumn.hpp"

#include <algorithm>
#include <cmath>
#include <span>

namespace derivean::simulation::planet {
namespace {

bool accumulate(world::MagmaAmount& total, world::MagmaAmount amount) {
    return !__builtin_add_overflow(total.mass, amount.mass, &total.mass) &&
           !__builtin_add_overflow(total.internalEnergy, amount.internalEnergy, &total.internalEnergy);
}

bool postPath(const MagmaPath& path, const MagmaDonor& donor, SilicateColumnState& columns, MantleWorkspace& workspace,
              std::span<world::MaterialBalance> transfers) {
    const auto& transfer = path.transfer;
    const auto& extraction = transfer.extracted;
    const auto& delivery = transfer.delivered;
    auto& magma = workspace.magma;
    auto& budget = magma.byCell[path.cellIndex];
    if (!accumulate(budget.extracted, extraction) || !accumulate(budget.delivered, delivery)) {
        return false;
    }

    // All the extracted mass and energy cross into the same upper stock.
    // Spreading this subset later must not add another mass or energy source.
    auto& face = transfers[donor.faceIndex];
    const auto move = [&](auto& counts, world::QuantityCount amount) {
        auto& source = counts[donor.sourceIndex];
        auto& target = counts[donor.targetIndex];
        return source > amount && !__builtin_sub_overflow(source, amount, &source) &&
               !__builtin_add_overflow(target, amount, &target);
    };
    if (!move(columns.massCounts, extraction.mass) || !move(columns.energyCounts, extraction.internalEnergy) ||
        !world::postChange(face, {extraction.mass, extraction.internalEnergy})) {
        return false;
    }
    workspace.faceMassCounts[donor.faceIndex] = face.mass;
    return true;
}

bool placeOutlets(const world::WorldGrid& grid, const SilicateColumnState& columns, const FaultState& faults,
                  world::MagmaInventory& magma, double densityKilogramsPerCubicMeter) {
    if (magma.outlets.empty()) {
        return true;
    }
    const auto terrain = reconstructTerrain(grid, columns.heightMeters, columns.basalDisplacementsMeters, faults,
                                            {magma.lava, densityKilogramsPerCubicMeter});
    if (!terrain || !*terrain) {
        return false;
    }
    // A transfer changes both radial faces. Keep the delivery ray fixed
    // and seat each available portion on the final exposed interface.
    for (auto& outlet : magma.outlets) {
        outlet.heightMeters = world::terrainColumn(**terrain, outlet.direction).surfaceHeightMeters;
    }
    return true;
}

} // namespace

bool transportMagma(const PlanetMaterials& materials, SilicateColumnState& columns, time::SimulationClock start,
                    double seconds, MantleWorkspace& workspace, MantleFlow* flow, ThermalBudget& budget) {
    const auto& grid = *materials.inventory->grid;
    const auto& network = *materials.network;
    const auto width = grid.totalCellCount;
    if ((flow && !flow->faults) || !(seconds > 0.) || !std::isfinite(seconds)) {
        return false;
    }
    const auto& faults = flow ? *flow->faults : workspace.faults.state;
    if (!returnLostSupport(faults, workspace)) {
        return false;
    }
    auto& lava = workspace.magma.lava;
    const LavaFoundation foundation{lava, network.densityKilogramsPerCubicMeter, lava, workspace.faults.strength,
                                    network.gravityMetersPerSecondSquared};
    std::shared_ptr<const world::Terrain> bed;
    std::vector<MagmaContact> contacts;
    if (!collectMagmaContacts(grid, columns.heightMeters, columns.basalDisplacementsMeters, faults, contacts,
                              foundation, &bed)) {
        return false;
    }
    if (flow) {
        flow->magmaPaths.clear();
        flow->lavaPulses.clear();
    }
    if (contacts.empty()) {
        return placeOutlets(grid, columns, faults, workspace.magma, network.densityKilogramsPerCubicMeter);
    }

    // Only the accepted, energy-corrected faces can establish a residual donor.
    // Read every one before changing any of them, including on unpublished intervals.
    auto& transfers = flow ? flow->transfers : workspace.privateTransfers;
    const auto hosts = surfaceHostStocks(columns, workspace.magma.outlets);
    if (!hosts || columns.heightMeters.size() != width || !materials.hydrostaticProfile ||
        grid.cellAreasSquareMeters.size() != width || workspace.faults.strength.size() != width ||
        columns.energyCounts.size() != workspace.opening.size() ||
        columns.massCounts.size() != workspace.opening.size() || workspace.faceMassCounts.size() != transfers.size() ||
        workspace.result.size() != workspace.opening.size() ||
        (!workspace.magma.byCell.empty() && workspace.magma.byCell.size() != width)) {
        return false;
    }
    std::vector<double> footprints(width);
    for (const auto& contact : contacts) {
        if (contact.cellIndex >= width) {
            return false;
        }
        footprints[contact.cellIndex] += magmaFootprintSquareMeters(contact);
    }

    std::vector<world::MagmaAmount> assigned(width);
    std::vector<MagmaDonor> donors;
    std::vector<MagmaPath> paths;
    donors.reserve(contacts.size());
    paths.reserve(contacts.size());
    for (const auto& contact : contacts) {
        const auto cell = contact.cellIndex;
        const auto donor = retainedMagma(network, workspace.opening, transfers, cell);
        const auto sample = sampleHydrostaticProfile(*materials.hydrostaticProfile,
                                                     grid.planetRadiusMeters + contact.sourceHeightMeters);
        if (!donor || !sample) {
            return false;
        }
        const auto source = separateMagma(donor->retained, sample->pressurePascals);
        const auto wall = silicateThermalState(hostSpecificEnergy(columns, *hosts, cell), 0.);
        if (!source || !wall) {
            return false;
        }
        // The current contact already follows plate motion. Only the time
        // after first failure can supply a newly fractured opening.
        const auto failure = faults.markers[contact.markerIndex].firstFailure;
        const double delay = std::clamp(time::computeSimulationClockDifferenceSeconds(failure, start), 0., seconds);
        const double duration = seconds - delay;
        const MagmaFeed feed{*source,
                             workspace.faults.strength[cell],
                             wall->temperatureKelvin,
                             sample->pressurePascals,
                             network.basalDensityKilogramsPerCubicMeter,
                             network.densityKilogramsPerCubicMeter,
                             network.basalGravityMetersPerSecondSquared,
                             columns.conductivityWattsPerMeterKelvin,
                             world::massKilograms({.mass = donor->upwellingMass}) * (duration / seconds),
                             std::max(grid.cellAreasSquareMeters[cell], footprints[cell]),
                             duration};
        const auto path = traceMagma(feed, contact, assigned[cell]);
        if (!path || !accumulate(assigned[cell], path->transfer.extracted) ||
            assigned[cell].mass > source->liquid.mass ||
            assigned[cell].internalEnergy > source->liquid.internalEnergy ||
            assigned[cell].mass > donor->upwellingMass) {
            return false;
        }
        paths.push_back(*path);
        donors.push_back(*donor);
    }

    bool changed = false;
    for (std::size_t index = 0; index < paths.size(); ++index) {
        if (paths[index].transfer.extracted.mass) {
            if (workspace.magma.byCell.empty()) {
                workspace.magma.byCell.resize(width);
            }
            changed = true;
            if (!postPath(paths[index], donors[index], columns, workspace, transfers)) {
                return false;
            }
        }
    }
    if (changed && (!bed || !advanceLava(materials, columns, budget, *bed, paths, workspace, flow))) {
        return false;
    }
    if (flow) {
        flow->magmaPaths = std::move(paths);
    }
    return (!changed || restoreSurfaceColumns(materials, columns)) &&
           placeOutlets(grid, columns, faults, workspace.magma, network.densityKilogramsPerCubicMeter);
}

} // namespace derivean::simulation::planet
