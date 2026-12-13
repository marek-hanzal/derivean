#pragma once
#include "planet-material/fn/SpecificEnergyDeviation.hpp"
#include "planet-probe/fn/DescribeFrame.hpp"
#include "world-balance/fn/Encoding.hpp"
#include "world-balance/fn/Resolution.hpp"
#include "world-body/fn/Ownership.hpp"
#include "world-body/fn/Surface.hpp"
#include "world-layout/schema/MaterialRegion.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-volume/fn/Partition.hpp"
#include "world-volume/fn/Volume.hpp"

#include <nlohmann/json.hpp>

namespace derivean::simulation::planet {

[[nodiscard]] inline nlohmann::json describeBalanceResolution(const world::MaterialView& view) {
    auto remainders = nlohmann::json::array();
    for (const auto& [route, pending] : world::localRemainders(view)) {
        const auto momentum = world::momentumKilogramMetersPerSecond(pending);
        remainders.push_back(
            {{"source", describePortionAddress(route.source)},
             {"recipient", describePortionAddress(route.recipient)},
             {"exactBalance", world::encodeBalance(pending)},
             {"massKilograms", world::massKilograms(pending)},
             {"internalEnergyJoules", world::internalEnergyJoules(pending)},
             {"momentumKilogramMetersPerSecond", {momentum.coordinateX, momentum.coordinateY, momentum.coordinateZ}}});
    }
    return {{"massQuantumKilograms", std::ldexp(1., -world::massFractionBits)},
            {"internalEnergyQuantumJoules", std::ldexp(1., -world::internalEnergyFractionBits)},
            {"momentumQuantumKilogramMetersPerSecond", std::ldexp(1., -world::momentumFractionBits)},
            {"pendingRemainders", std::move(remainders)}};
}

[[nodiscard]] inline const char* materialStateName(world::MaterialState state) {
    using enum world::MaterialState;
    switch (state) {
    case Empty:
        return "empty";
    case Single:
        return "single";
    case Separate:
        return "separate";
    case Mixture:
        return "mixture";
    case Unavailable:
        return "unavailable";
    }
    return "unavailable";
}

[[nodiscard]] inline nlohmann::json describePortionStock(const world::MaterialInventory& inventory,
                                                         const world::MaterialPortion& portion,
                                                         const world::MaterialIdentity& identity) {
    const double mass = world::massKilograms(portion.balance);
    const double internalEnergy = world::internalEnergyJoules(portion.balance);
    const auto momentum = world::momentumKilogramMetersPerSecond(portion.balance);
    const auto& composition = inventory.compositions.at(portion.composition);
    auto masses = nlohmann::json::object();
    for (const auto& [name, fraction] : composition.massFractions) {
        masses[name] = fraction * mass;
    }
    return {{"identifier", std::to_string(portion.identifier)},
            {"material", identity.name},
            {"version", identity.version},
            {"originEvent", inventory.events.at(portion.originEvent)},
            {"originAddress", describeAddress(portion.origin)},
            {"componentMassesKilograms", std::move(masses)},
            {"exactBalance", world::encodeBalance(portion.balance)},
            {"binary64MassStepKilograms", world::massProjectionStepKilograms(portion.balance)},
            {"massKilograms", mass},
            {"internalEnergyJoules", internalEnergy},
            {"momentumKilogramMetersPerSecond", {momentum.coordinateX, momentum.coordinateY, momentum.coordinateZ}}};
}

[[nodiscard]] inline nlohmann::json describeMaterial(const world::MaterialView& view,
                                                     const world::VolumeAddress& address,
                                                     const world::MaterialRegion& center,
                                                     std::optional<double> specificEnergy) {
    nlohmann::json profile{{"state", materialStateName(view.state)}};
    if (view.state == world::MaterialState::Unavailable) {
        return profile;
    }
    const auto& inventory = *view.inventory;
    profile["ownerAddress"] = describeAddress(view.owner);
    const double ownerVolumeCubicMeters = world::volumeCubicMeters(*inventory.grid, view.owner) +
                                          world::surfaceVolumeChangeCubicMeters(inventory, view.owner);
    profile["ownerVolumeCubicMeters"] = ownerVolumeCubicMeters;
    const auto root = world::baseVolume(address);
    if (view.owner == root) {
        profile["scope"] = view.owner == address ? "volume" : "containing-volume";
    } else {
        const auto& grid = *inventory.grid;
        profile["scope"] = world::surfaceSide(grid, root) == world::surfaceSide(grid, view.owner) ? "displaced-base"
                                                                                                  : "displaced-surface";
    }
    double massKilograms = 0.;
    auto portions = nlohmann::json::array();
    for (std::size_t portionIndex = 0; portionIndex < view.portions.size(); ++portionIndex) {
        const auto& definition = world::definitionAt(view, portionIndex);
        const auto& portion = view.portions[portionIndex];
        massKilograms += world::massKilograms(portion.balance);
        auto reading = describePortionStock(inventory, portion, definition.identity);
        reading["structure"] = definition.structure;
        portions.push_back(std::move(reading));
    }
    // A private subdivision changes the sampled volume, never the stock or its support.
    profile["densityKilogramsPerCubicMeter"] = massKilograms / ownerVolumeCubicMeters;
    profile["portions"] = std::move(portions);
    profile["accounting"] = describeBalanceResolution(view);
    if (const auto ownerSpecific = world::specificInternalEnergyJoulesPerKilogram(view)) {
        profile["ownerSpecificInternalEnergyJoulesPerKilogram"] = *ownerSpecific;
    }
    // A sub-voxel edit changes the material at the probe without necessarily
    // changing the rounded mean of its much larger containing volume.
    if (!specificEnergy) {
        return profile;
    }
    profile["specificInternalEnergyJoulesPerKilogram"] = *specificEnergy;
    if (center.owners.size() == 1) {
        const auto& identity = world::identityAt(inventory, center.owners.front());
        if (const auto deviation = specificEnergyDeviation(identity, *specificEnergy)) {
            profile["specificEnergyDeviationJoulesPerKilogram"] = *deviation;
        }
    }
    return profile;
}

} // namespace derivean::simulation::planet
