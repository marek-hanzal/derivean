#include "SimulationTestSupport.hpp"
#include "ThrustTransportReference.hpp"
#include "mantle-circulation/fn/MantleCirculation.hpp"
#include "mantle-exchange/fn/MixColumn.hpp"
#include "mantle-transport/fn/TransportMantle.hpp"
#include "planet-material/fn/BuildPlanetMaterials.hpp"
#include "planet-material/fn/InitialInventory.hpp"
#include "world-flux/fn/Proportion.hpp"
#include "world-interface-sector/fn/InterfaceSector.hpp"
#include "world-underthrust/fn/UnderthrustSection.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cstdio>
#include <numeric>
#include <span>
#include <stdexcept>
#include <utility>

namespace derivean::simulation::test {
namespace {

using namespace planet;

using namespace thrust;

MantleFlow transport(int& failures, const PlanetMaterials& materials, SilicateColumnState& columns,
                     MantleWorkspace& workspace) {
    auto mass = columns.massCounts;
    auto stocks = mass;
    auto energy = columns.energyCounts;
    auto& heat = workspace.faults.openingSpecificEnergy;
    heat.resize(count);
    for (unsigned cell = 0; cell < count; ++cell) {
        heat[cell] = world::specificEnergyJoulesPerKilogram(energy[surface + cell], mass[surface + cell]);
    }
    MantleFlow flow;
    if (!transportMantle(columns, materials, workspace.responses, workspace.rates,
                         workspace.upperResistancePascalsPerVolumeRate, seconds, workspace, &flow) ||
        !applyMantleTransport(columns, materials, workspace, &flow)) {
        throw std::runtime_error("Rejected W7 transport across 143/27");
    }
    const auto& network = *materials.network;
    for (std::size_t index = 0; index < network.faces.size(); ++index) {
        const auto [first, second] = network.faces[index];
        const auto& transfer = flow.transfers.at(index);
        mass[first] -= transfer.mass;
        mass[second] += transfer.mass;
        energy[first] -= transfer.internalEnergy;
        energy[second] += transfer.internalEnergy;
    }
    for (std::size_t index = 0; index < network.edges.size(); ++index) {
        const auto& edge = network.edges[index];
        stocks[surface + edge.first] -= flow.surfaceTransfers.at(index);
        stocks[surface + edge.second] += flow.surfaceTransfers[index];
        stocks[surface - count + edge.first] -= flow.basalTransfers.at(index);
        stocks[surface - count + edge.second] += flow.basalTransfers[index];
    }
    requireSimulationCondition(failures, stocks == columns.massCounts, "S11 accounts exactly for both stocks, once");
    requireSimulationCondition(failures, mass == columns.massCounts && energy == columns.energyCounts,
                               "Every stock closes exactly from accepted faces alone, including basal return");
    return flow;
}

void checkSection(int& failures, const PlanetMaterials& materials, const SilicateColumnState& closing,
                  const MantleWorkspace& workspace, const MantleFlow& flow) {
    const auto published = publishSilicateColumns(materials, closing, workspace.underthrusts, nullptr, nullptr, {});
    const auto& inventory = *published->inventory;
    const auto& body = inventory.underthrusts.at(0);
    const auto section = world::underthrustSection(inventory, body).value();
    const auto direction = world::interfaceDirection(*inventory.grid, host, 1, body.footprintSquareMeters / 2.).value();
    const auto span = world::underthrustSpan(section, section.reachMeters / 2.).value();
    const auto sample = [&](double radius) {
        return world::underthrustAtPoint(inventory, world::scaleVector(direction, radius));
    };
    requireSimulationCondition(failures,
                               world::validUnderthrusts(inventory) && body.sourceCellIndex == source &&
                                   body.hostCellIndex == host && body.hostSide == 1 &&
                                   body.massCounts == flow.thrustTransfers.front().massCounts &&
                                   sample(std::midpoint(span.bottomRadiusMeters, span.topRadiusMeters)) == &body &&
                                   span.topRadiusMeters < section.surfaceRadiusMeters &&
                                   !sample(std::midpoint(span.topRadiusMeters, section.surfaceRadiusMeters)),
                               "Only the buried volume under the +X seam retains the +Y origin");
    checkMechanics(failures, inventory, *materials.network, workspace, flow, section);
}

void checkControls(int& failures, const PlanetState& state, const SilicateColumnState& opening,
                   const MantleWorkspace& settled, const MantleFlow& accepted) {
    auto workspace = settled;
    auto flow = accepted;
    const auto& network = *state.materials->network;
    const auto replay = [&](MantleFlow* record) {
        workspace.underthrusts.clear();
        workspace.plate.motion.clear();
        std::ranges::fill(workspace.plate.requestedKilogramsPerSecond, 0.);
        if (!advanceUnderthrusts(*state.grid, network, opening, workspace.responses, seconds, workspace, record)) {
            throw std::runtime_error("Rejected replay on fixed accepted faces");
        }
        return workspace.faceMassCounts == settled.faceMassCounts && workspace.result == settled.result &&
               flow.transfers == accepted.transfers;
    };
    requireSimulationCondition(failures, replay(nullptr) && workspace.underthrusts == settled.underthrusts,
                               "Unobserved interval rebuilds the same body from accepted transfers");
    auto& density = workspace.responses[surface + source].densityKilogramsPerCubicMeter;
    density = network.densityKilogramsPerCubicMeter - 0.25;
    requireSimulationCondition(failures,
                               replay(&flow) && workspace.underthrusts.empty() && flow.thrustTransfers.empty(),
                               "Lighter donor at the same convergence stays above");
    density = network.densityKilogramsPerCubicMeter + 0.25;
    workspace.plate.sections[host].strength = workspace.plate.sections[source].strength;
    requireSimulationCondition(failures,
                               replay(&flow) && workspace.underthrusts.empty() && flow.thrustTransfers.empty() &&
                                   workspace.thrustDrives.size() == 1 &&
                                   workspace.thrustDrives.front().compressionPascals ==
                                       accepted.thrustTransfers.front().compressionPascals,
                               "Full connection blocks entry under exactly the same normal traction");
}

void checkRelaxation(int& failures, const PlanetMaterials& materials, SilicateColumnState columns,
                     MantleWorkspace& workspace) {
    const auto body = workspace.underthrusts.front();
    const auto openingMass = columns.massCounts[surface + host];
    std::ranges::fill(workspace.rates, 0.);
    auto control = workspace;
    control.underthrusts.front().normalForceNewtons = 0.;
    auto unloaded = columns;
    transport(failures, materials, unloaded, control);
    const auto flow = transport(failures, materials, columns, workspace);
    const auto& network = *materials.network;
    const double weight = network.densityKilogramsPerCubicMeter * network.gravityMetersPerSecondSquared;
    for (auto cell : {source, host}) {
        const double reaction =
            flow.openingUpperSupportMeters.at(cell) * weight * materials.inventory->grid->cellAreasSquareMeters[cell];
        // Force to pressure, then head and back. Allow roundoff of both conversions.
        requireSimulationNear(failures, cell == host ? "27 S11 lift" : "143 S11 depression", reaction,
                              cell == source ? -body.normalForceNewtons : body.normalForceNewtons,
                              1.e-14 * body.normalForceNewtons, "N");
    }
    const double depression = unloaded.heightMeters[source] - columns.heightMeters[source];
    const double uplift = columns.heightMeters[host] - unloaded.heightMeters[host];
    requireSimulationCondition(failures, depression > 0. && uplift > 0.,
                               "Relative to the same stocks without force, 143 sinks and 27 rises");
    if (currentTest.verbose) {
        std::printf("W7 143 -> 27, %.9g kg over %.9g m², relative heights after relaxation %+.12g / %+.12g m\n",
                    world::massKilograms({.mass = body.massCounts}), body.footprintSquareMeters, -depression, uplift);
    }
    auto remaining = openingMass;
    for (std::size_t index = 0; index < network.faces.size(); ++index) {
        const auto [first, second] = network.faces[index];
        const auto mass = flow.transfers[index].mass;
        if ((first == surface + host && mass > 0) || (second == surface + host && mass < 0)) {
            remaining -= mass > 0 ? mass : -mass;
        }
    }
    if (remaining <= 0 || remaining >= openingMass) {
        throw std::runtime_error("Expected a partial withdrawal from 27");
    }
    const auto retained = world::flux::proportion(body.massCounts, remaining, openingMass);
    requireSimulationCondition(failures,
                               flow.thrustTransfers.empty() && workspace.underthrusts.size() == 1 && retained > 0 &&
                                   retained < body.massCounts &&
                                   workspace.underthrusts.front().massCounts == retained &&
                                   workspace.underthrusts.front().sourceCellIndex == source,
                               "Only the retained share of the opening host carries the old origin");
    // Impose a fully molten host at the next opening. Its heat and mass still close through ordinary faces.
    columns.energyCounts[surface + host] = 10 * columns.massCounts[surface + host];
    const auto melted = transport(failures, materials, columns, workspace);
    requireSimulationCondition(failures, workspace.underthrusts.empty() && melted.thrustTransfers.empty(),
                               "Melting 27 releases the remaining origin without a second withdrawal");
}

} // namespace

int runThrustTransportTests() {
    int failures{};
    PlanetState state;
    state.grid = world::buildWorldGrid(width, referenceRadiiMeters, planetReferenceRadiusMeters);
    auto inventory = makeInitialInventory(state.grid, std::nullopt).value();
    auto profile = deriveHydrostaticProfile(inventory);
    state.materials = buildPlanetMaterials(std::move(inventory), std::move(profile));
    SilicateColumnState opening;
    if (!state.materials || !readSilicateColumns(state, opening)) {
        throw std::runtime_error("Missing thrust transport fixture");
    }
    const auto& network = *state.materials->network;
    const auto edges = network.edges.size();
    const auto seam = network.edgeBySide[host][1];
    MantleWorkspace workspace;
    workspace.faults.state.markers.resize(count);
    workspace.responses.resize(surface, {network.basalDensityKilogramsPerCubicMeter, 0., 1.e21});
    workspace.responses.resize(surface + count, {network.densityKilogramsPerCubicMeter, 0., 1.e21});
    workspace.responses[surface + source].densityKilogramsPerCubicMeter += 0.25;
    // Exact 1,310,720 and 1,572,864 J/kg give a solid donor and a partially connected receiver.
    for (std::size_t stock = 0; stock < opening.massCounts.size(); ++stock) {
        opening.energyCounts[stock] = (stock == surface + host ? 6 : 5) * opening.massCounts[stock];
    }
    workspace.rates.resize((mantleLayers - 1) * edges);
    workspace.upperResistancePascalsPerVolumeRate.resize(edges);
    if (!mantleLoopRates(*network.circulation, workspace.responses, workspace.rates,
                         workspace.upperResistancePascalsPerVolumeRate)) {
        throw std::runtime_error("Missing circulation resistance");
    }
    // Impose only the three opening loop rates in m³/s. Both flanks converge.
    auto loops = std::span{workspace.rates}.last(edges);
    loops[network.edgeBySide[host][0]] = 300.;
    loops[seam] = -60.;
    loops[network.edgeBySide[source][2]] = 300.;
    // Mirror heat and density. The smaller crossing limits entry to the entire admitted upper mass.
    auto reverse = workspace;
    auto mirrored = opening;
    mirrored.energyCounts[surface + source] = 6 * mirrored.massCounts[surface + source];
    mirrored.energyCounts[surface + host] = 5 * mirrored.massCounts[surface + host];
    std::swap(reverse.responses[surface + host], reverse.responses[surface + source]);
    std::span{reverse.rates}.last(edges)[seam] = 0.125;
    const auto reversed = transport(failures, *state.materials, mirrored, reverse);
    const auto& admitted = reversed.transfers.at(upperWalls + seam);
    requireSimulationCondition(
        failures,
        admitted.mass > reversed.sheetTransfers[seam] && reversed.sheetTransfers[seam] > 0 &&
            reversed.thrustTransfers.size() == 1 && reversed.thrustTransfers.front().massCounts == admitted.mass &&
            reversed.thrustTransfers.front().energyCounts == admitted.internalEnergy &&
            reverse.underthrusts.size() == 1 && reverse.underthrusts.front().massCounts == admitted.mass &&
            reverse.underthrusts.front().hostCellIndex == source &&
            reverse.underthrusts.front().sourceCellIndex == host && reverse.underthrusts.front().hostSide == 3,
        "27 to 143 exhausts the upper face exactly at the opposite panel side");
    auto closing = opening;
    const auto flow = transport(failures, *state.materials, closing, workspace);
    if (flow.thrustTransfers.size() != 1 || workspace.underthrusts.size() != 1) {
        throw std::runtime_error("Expected one new body across 143/27 after 2e12 s");
    }
    const auto& wall = flow.transfers.at(upperWalls + seam);
    const auto& entry = flow.thrustTransfers.front();
    requireSimulationCondition(failures,
                               entry.hostCellIndex == host && entry.hostSide == 1 && entry.sourceCellIndex == source &&
                                   entry.densityContrastKilogramsPerCubicMeter == 0.25 && entry.massCounts > 0 &&
                                   entry.massCounts < -wall.mass && entry.energyCounts == 5 * entry.massCounts &&
                                   wall.internalEnergy == 5 * wall.mass && flow.surfaceTransfers[seam] < 0 &&
                                   flow.basalTransfers[seam] > 0,
                               "A strict subset of the negative upper transfer enters 27 with donor heat");
    requireSimulationCondition(
        failures, flow.openingUpperSupportMeters.at(source) == 0. && flow.openingUpperSupportMeters.at(host) == 0.,
        "No reaction before entry");
    checkSection(failures, *state.materials, closing, workspace, flow);
    checkControls(failures, state, opening, workspace, flow);
    checkRelaxation(failures, *state.materials, closing, workspace);
    return failures;
}

} // namespace derivean::simulation::test
