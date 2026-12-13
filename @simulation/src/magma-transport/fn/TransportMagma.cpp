#include "magma-transport/fn/TransportMagma.hpp"

#include "hydrostatics/fn/Hydrostatics.hpp"
#include "magma-contact/fn/MagmaContacts.hpp"
#include "magma-donor/fn/RetainedMagma.hpp"
#include "magma-source/fn/SeparateMagma.hpp"
#include "magma-transport/fn/TraceMagma.hpp"
#include "mantle-transport/schema/MantleNetwork.hpp"
#include "mantle-transport/schema/MantleWorkspace.hpp"
#include "planet/schema/PlanetMaterials.hpp"
#include "silicate-thermal/fn/SilicateThermalState.hpp"
#include "thermal-evolution/schema/SilicateColumnState.hpp"
#include "world-balance/fn/PostChange.hpp"
#include "world-balance/fn/Quantities.hpp"

#include <algorithm>
#include <span>

namespace derivean::simulation::planet {
namespace {

bool accumulate(world::MagmaAmount& total, world::MagmaAmount amount) {
    return !__builtin_add_overflow(total.mass, amount.mass, &total.mass) &&
           !__builtin_add_overflow(total.internalEnergy, amount.internalEnergy, &total.internalEnergy);
}

bool postPath(const MagmaPath& path, const MagmaDonor& donor, MantleWorkspace& workspace,
              std::span<world::MaterialBalance> transfers) {
    const auto& transfer = path.transfer;
    const auto& extraction = transfer.extracted;
    const auto& delivery = transfer.delivered;
    auto& magma = workspace.magma;
    auto& budget = magma.byCell[path.cellIndex];
    if (!accumulate(budget.extracted, extraction) || !accumulate(budget.delivered, delivery)) {
        return false;
    }

    // One radial posting. The whole portion changes shells. Until radiation
    // closes, keep the delivered part separate from the host's cold bulk.
    const world::MaterialBalance crossing{extraction.mass, extraction.internalEnergy};
    const world::MaterialBalance intrusion{extraction.mass - delivery.mass,
                                           extraction.internalEnergy - delivery.internalEnergy};
    auto& face = transfers[donor.faceIndex];
    if (!world::postChange(workspace.result[donor.sourceIndex], crossing, true) ||
        !world::postChange(workspace.result[donor.targetIndex], intrusion) || !world::postChange(face, crossing)) {
        return false;
    }
    workspace.faceMassCounts[donor.faceIndex] = face.mass;
    if (delivery.mass) {
        magma.outlets.push_back({path.cellIndex, path.markerIndex, path.direction, path.outletHeightMeters,
                                 path.feederWidthMeters, delivery});
    }
    return true;
}

} // namespace

bool transportMagma(const PlanetMaterials& materials, const SilicateColumnState& columns, double seconds,
                    MantleWorkspace& workspace, MantleFlow* flow) {
    const auto& grid = *materials.inventory->grid;
    const auto& network = *materials.network;
    const auto width = grid.totalCellCount;
    std::vector<MagmaContact> contacts;
    if (!collectMagmaContacts(grid, columns.heightMeters, columns.basalDisplacementsMeters, workspace.faults.state,
                              contacts)) {
        return false;
    }
    if (flow) {
        flow->magmaPaths.clear();
    }
    if (contacts.empty()) {
        return true;
    }

    // Only the accepted, energy-corrected faces can establish a residual donor.
    // Read every one before changing any of them, including on unpublished intervals.
    auto& transfers = flow ? flow->transfers : workspace.privateTransfers;
    if (!materials.hydrostaticProfile || grid.cellAreasSquareMeters.size() != width ||
        workspace.plate.sections.size() != width || workspace.faults.openingSpecificEnergy.size() != width ||
        workspace.faceMassCounts.size() != transfers.size() || workspace.result.size() != workspace.opening.size() ||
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
        const auto wall = silicateThermalState(workspace.faults.openingSpecificEnergy[cell], 0.);
        if (!source || !wall) {
            return false;
        }
        const MagmaFeed feed{*source,
                             workspace.plate.sections[cell].strength,
                             wall->temperatureKelvin,
                             sample->pressurePascals,
                             network.basalDensityKilogramsPerCubicMeter,
                             network.densityKilogramsPerCubicMeter,
                             network.basalGravityMetersPerSecondSquared,
                             columns.conductivityWattsPerMeterKelvin,
                             world::massKilograms({.mass = donor->upwellingMass}),
                             std::max(grid.cellAreasSquareMeters[cell], footprints[cell]),
                             seconds};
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

    for (std::size_t index = 0; index < paths.size(); ++index) {
        if (paths[index].transfer.extracted.mass) {
            if (workspace.magma.byCell.empty()) {
                workspace.magma.byCell.resize(width);
            }
            if (!postPath(paths[index], donors[index], workspace, transfers)) {
                return false;
            }
        }
    }
    if (flow) {
        flow->magmaPaths = std::move(paths);
    }
    return true;
}

} // namespace derivean::simulation::planet
