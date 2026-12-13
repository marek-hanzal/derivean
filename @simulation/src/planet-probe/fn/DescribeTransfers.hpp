#pragma once

#include "planet-probe/fn/DescribeFrame.hpp"
#include "planet-probe/fn/TransferHistory.hpp"
#include "world-grid/fn/WorldGrid.hpp"

namespace derivean::simulation::planet {

[[nodiscard]] inline nlohmann::json describeTransferSite(const world::WorldGrid& grid, const world::MetricCube& cube,
                                                         world::Vector3Double materialCenter,
                                                         const world::PortionAddress& address, std::uint64_t identifier,
                                                         std::span<const world::VolumeAddress> cells) {
    auto leaves = nlohmann::json::array();
    for (const auto& cell : cells) {
        leaves.push_back(describeAddress(cell));
    }
    auto site = nlohmann::json{{"identifier", std::to_string(identifier)},
                               {"owner", describePortionAddress(address)},
                               {"materialCenterMeters", describeCoordinates(materialCenter)},
                               {"cells", std::move(leaves)}};
    if (cube.edgeMeters > 0.) {
        site["cellIndex"] = world::locateSurfaceCell(grid, cube.centerMeters);
        site["depthMeters"] = grid.planetRadiusMeters - world::computeVectorLength(cube.centerMeters);
        site["centerMeters"] = describeCoordinates(cube.centerMeters);
        site["axes"] = describeColumns(cube.axes);
        site["edgeMeters"] = cube.edgeMeters;
    }
    return site;
}

[[nodiscard]] inline nlohmann::json describeTransfer(const world::MaterialInventory& inventory,
                                                     const world::MaterialTransferEvent& event) {
    const auto& grid = *inventory.grid;
    const auto mass = world::massKilograms(event.amount);
    auto elements = nlohmann::json::object();
    for (const auto& [name, fraction] : inventory.compositions.at(event.composition).massFractions) {
        elements[name] = fraction * mass;
    }
    return {
        {"clock", {{"epochSeconds", event.epochSeconds}, {"localSeconds", event.localSeconds}}},
        {"source", describeTransferSite(grid, event.source, event.sourceCenterMeters, event.route.source,
                                        event.sourceIdentifier, event.sourceCells)},
        {"recipient", describeTransferSite(grid, event.recipient, event.recipientCenterMeters, event.route.recipient,
                                           event.recipientIdentifier, event.recipientCells)},
        {"material", event.material.name},
        {"version", event.material.version},
        {"recipientMaterial", event.recipientMaterial.name},
        {"recipientVersion", event.recipientMaterial.version},
        {"recipientComposition", event.recipientComposition},
        {"originAddress", describeAddress(event.origin)},
        {"originEvent", inventory.events.at(event.originEvent)},
        {"elementMassesKilograms", std::move(elements)},
        {"exactBalance", world::encodeBalance(event.amount)},
        {"massKilograms", mass},
        {"internalEnergyJoules", world::internalEnergyJoules(event.amount)},
        {"momentumKilogramMetersPerSecond", describeCoordinates(world::momentumKilogramMetersPerSecond(event.amount))},
        {"externalWorkJoules", event.externalWorkJoules},
        {"gravitationalEnergyChangeJoules", event.gravitationalEnergyChangeJoules},
        {"kineticEnergyChangeJoules", event.kineticEnergyChangeJoules},
        {"acousticKineticEnergyCountHex", world::encodeCount(event.acousticKineticEnergy)},
        {"acousticMomentumCountsHex",
         {world::encodeCount(event.acousticMomentum[0]), world::encodeCount(event.acousticMomentum[1]),
          world::encodeCount(event.acousticMomentum[2])}},
        {"impulseKilogramMetersPerSecond", describeCoordinates(event.impulseKilogramMetersPerSecond)},
        {"angularImpulseKilogramSquareMetersPerSecond",
         describeCoordinates(event.angularImpulseKilogramSquareMetersPerSecond)},
    };
}

[[nodiscard]] inline nlohmann::json describeLatestTransfers(const world::MaterialInventory& inventory) {
    auto events = nlohmann::json::array();
    for (const auto& event : latestMaterialTransfers(inventory)) {
        events.push_back(describeTransfer(inventory, event));
    }
    return events;
}

[[nodiscard]] inline nlohmann::json describeTransferHistory(const world::MaterialInventory& inventory,
                                                            world::Vector3Double position,
                                                            std::optional<std::uint64_t> identifier) {
    auto events = nlohmann::json::array();
    visitMaterialTransfers(inventory, position, identifier, [&](const auto& event) {
        events.push_back(describeTransfer(inventory, event));
    });
    return events;
}

} // namespace derivean::simulation::planet
