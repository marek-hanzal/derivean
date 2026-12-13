#include "thrust-transport/fn/AdvanceUnderthrusts.hpp"

#include "mantle-exchange/fn/MixColumn.hpp"
#include "mantle-flow/schema/MantleFlow.hpp"
#include "mantle-transport/schema/MantleNetwork.hpp"
#include "mantle-transport/schema/MantleWorkspace.hpp"
#include "plate-bending/fn/BendMotion.hpp"
#include "silicate-strength/constant/StrengthReference.hpp"
#include "thermal-evolution/schema/SilicateColumnState.hpp"
#include "thrust-balance/fn/ThrustBalance.hpp"
#include "thrust-drive/fn/ThrustDrives.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-interface-sector/fn/InterfaceSector.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::planet {
namespace {

std::size_t position(std::uint32_t host, unsigned side) noexcept {
    return 4 * static_cast<std::size_t>(host) + side;
}

bool deposit(const world::WorldGrid& grid, const MantleNetwork& network, const ThrustDrive& drive,
             const BendMotion& motion, MantleWorkspace& workspace, MantleFlow* flow) {
    auto& bodies = workspace.underthrusts;
    const auto host = drive.hostCellIndex;
    auto& slot = workspace.thrustIndex[position(host, drive.hostSide)];
    const double area = slot ? bodies[slot - 1].footprintSquareMeters : 0.;
    const auto sector = world::interfaceSector(grid, host, drive.hostSide);
    if (!sector || !(area <= sector->areaSquareMeters)) {
        return false;
    }
    const double width = sector->edgeLengthMeters;
    const double advance = std::min(motion.advanceMeters, (sector->areaSquareMeters - area) / width);
    if (advance == 0.) {
        return true;
    }
    const double columnMass = motion.engagedThicknessMeters * network.densityKilogramsPerCubicMeter;
    world::QuantityCount request{};
    if (!world::quantizeMass(columnMass * width * advance, request)) {
        return false;
    }
    const auto accepted = std::min(request, drive.acceptedMassCounts);
    if (!accepted) {
        return true;
    }
    // The volume coordinate is area on the reference sphere times an
    // equivalent thickness. Keep any uncovered remainder in ordinary flow.
    const double growth = world::massKilograms({.mass = accepted}) / columnMass;
    const double footprint = std::min(area + growth, sector->areaSquareMeters);
    if (!slot) {
        bodies.push_back({host, drive.hostSide, drive.sourceCellIndex});
        slot = bodies.size();
    }
    auto& body = bodies[slot - 1];
    if (body.sourceCellIndex != drive.sourceCellIndex || !(footprint > 0.) ||
        __builtin_add_overflow(body.massCounts, accepted, &body.massCounts)) {
        return false;
    }
    body.footprintSquareMeters = footprint;
    if (flow) {
        const auto face = (mantleLayers - 1) * network.edges.size() + drive.edgeIndex;
        const auto energy = thrustEnergyCounts(flow->transfers[face], accepted);
        if (!energy) {
            return false;
        }
        const double fraction = std::min(1., growth / (width * motion.advanceMeters));
        flow->thrustTransfers.push_back({host, drive.hostSide, drive.sourceCellIndex, accepted, *energy,
                                         drive.shorteningMeters, drive.slidingMeters, drive.compressionPascals,
                                         motion.failureDepthMeters, drive.densityContrastKilogramsPerCubicMeter,
                                         motion.resistanceNewtonsPerMeter * fraction});
    }
    return true;
}

bool updateLoads(const MantleNetwork& network, double radius, MantleWorkspace& workspace) {
    const double density = network.densityKilogramsPerCubicMeter;
    const double weight = density * network.gravityMetersPerSecondSquared;
    auto& bodies = workspace.underthrusts;
    const auto& sections = workspace.plate.sections;
    // The trace ceases to be a coherent part if the host loses all
    // crystal contacts. Its material and heat stay in the upper stock.
    std::erase_if(bodies, [&](const auto& body) {
        return sections[body.hostCellIndex].strength.shearModulusPascals == 0.;
    });
    for (auto& body : bodies) {
        const auto host = body.hostCellIndex;
        const auto edge = network.edgeBySide[host][body.hostSide];
        const double width = network.plateContactGeometry[edge].lengthMeters;
        const double thickness =
            world::massKilograms({.mass = body.massCounts}) / (density * body.footprintSquareMeters);
        const auto load = bendLoadNewtonsPerMeter(body.footprintSquareMeters / width, radius, thickness, weight);
        if (!load) {
            return false;
        }
        const auto modulus = [&](std::uint32_t cell) {
            return sections[cell].strength.shearModulusPascals;
        };
        const double contact = std::min(modulus(host), modulus(body.sourceCellIndex)) / intactShearModulusPascals;
        body.normalForceNewtons = *load * width * contact;
        if (!std::isfinite(body.normalForceNewtons)) {
            return false;
        }
    }
    return true;
}

} // namespace

bool advanceUnderthrusts(const world::WorldGrid& grid, const MantleNetwork& network, const SilicateColumnState& columns,
                         std::span<const MantleResponse> responses, double seconds, MantleWorkspace& workspace,
                         MantleFlow* flow) {
    if (flow) {
        flow->thrustTransfers.clear();
    }
    auto& bodies = workspace.underthrusts;
    auto& drives = workspace.thrustDrives;
    if (!thrustDrives(grid, network, responses, seconds, workspace, drives)) {
        return false;
    }
    if (bodies.empty() && drives.empty()) {
        return true;
    }
    if (!retainUnderthrusts(network, workspace.opening, workspace.faceMassCounts, bodies)) {
        return false;
    }
    auto& slots = workspace.thrustIndex;
    slots.assign(4 * grid.totalCellCount, 0);
    for (std::size_t index = 0; index < bodies.size(); ++index) {
        slots[position(bodies[index].hostCellIndex, bodies[index].hostSide)] = index + 1;
    }
    const auto retained = bodies.size();
    const double radius = grid.planetRadiusMeters - grid.sphericalRadiiMeters[mantleLayers - 1];
    for (const auto& drive : drives) {
        const auto host = drive.hostCellIndex;
        const auto slot = slots[position(host, drive.hostSide)];
        const double area = slot ? bodies[slot - 1].footprintSquareMeters : 0.;
        const double step = std::abs(columns.heightMeters[host] - columns.heightMeters[drive.sourceCellIndex]);
        const auto motion =
            bendMotion({drive.compressionPascals, drive.connectedFraction, drive.thicknessMeters, step,
                        drive.viscosityPascalSeconds, drive.densityContrastKilogramsPerCubicMeter,
                        network.densityKilogramsPerCubicMeter, network.gravityMetersPerSecondSquared,
                        drive.shorteningMeters, drive.slidingMeters, seconds, radius, area / drive.edgeLengthMeters});
        if (!motion || (motion->advanceMeters > 0. && !deposit(grid, network, drive, *motion, workspace, flow))) {
            return false;
        }
    }
    if (bodies.size() != retained) {
        std::ranges::sort(bodies, {}, [](const auto& body) {
            return position(body.hostCellIndex, body.hostSide);
        });
    }
    return updateLoads(network, radius, workspace);
}

} // namespace derivean::simulation::planet
