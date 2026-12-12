#pragma once

#include "magma/constant/RetainedSilicate.hpp"
#include "magma/fn/ReadSilicate.hpp"
#include "planet/schema/PlanetMaterials.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-volume/fn/Volume.hpp"

#include <nlohmann/json.hpp>

namespace derivean::simulation::planet {

[[nodiscard]] inline nlohmann::json describeAddress(const world::VolumeAddress& address) {
    return {{"block", address.block},
            {"root", address.root},
            {"offset", address.offset},
            {"horizontalLevel", address.horizontalLevel},
            {"depthLevel", address.depthLevel}};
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

[[nodiscard]] inline nlohmann::json describePortions(const PlanetMaterials& materials,
                                                     const world::MaterialView& view) {
    const auto& ocean = materials.magmaOcean;
    const auto shell = std::ranges::find(ocean.layers, view.owner.root[2], &magma::MantleLayer::radialIndex);
    auto portions = nlohmann::json::array();
    for (std::size_t position = 0; position < view.portions.size(); ++position) {
        const auto& definition = world::definitionAt(view, position);
        const auto& portion = view.portions[position];
        const auto& momentum = portion.momentumKilogramMetersPerSecond;
        const auto& composition = view.inventory->compositions.at(portion.composition);
        auto masses = nlohmann::json::object();
        for (const auto& [name, fraction] : composition.massFractions) {
            masses[name] = fraction * portion.massKilograms;
        }
        nlohmann::json reading{
            {"material", definition.identity.name},
            {"version", definition.identity.version},
            {"structure", definition.structure},
            {"originEvent", view.inventory->events.at(portion.originEvent)},
            {"originAddress", describeAddress(portion.origin)},
            {"elementMassesKilograms", std::move(masses)},
            {"massKilograms", portion.massKilograms},
            {"enthalpyJoules", portion.enthalpyJoules},
            {"momentumKilogramMetersPerSecond", {momentum.coordinateX, momentum.coordinateY, momentum.coordinateZ}}};
        if (definition.identity == magma::retainedSilicateIdentity() && shell != ocean.layers.end() &&
            view.owner.block != world::centerBlock) {
            const auto interval = magma::meltingInterval(shell->shell.samplePressurePascals);
            if (!interval) {
                return nullptr;
            }
            const auto phase =
                magma::readSilicate(portion, shell->shell, ocean.referencePotentialTemperatureKelvin, *interval);
            if (!phase) {
                return nullptr;
            }
            reading["potentialTemperatureKelvin"] = phase->potentialTemperatureKelvin;
            reading["temperatureKelvin"] = phase->temperatureKelvin;
            reading["meltFraction"] = phase->meltFraction;
            // Initial inventory only. Deposited heat is already included in potential enthalpy.
            reading["impactHeatingBasis"] = "initial-enthalpy-excess";
            reading["impactHeatingJoules"] =
                portion.enthalpyJoules -
                portion.massKilograms * materials.impactBudget.inheritedEnthalpyJoulesPerKilogram;
        }
        portions.push_back(std::move(reading));
    }
    return portions;
}

[[nodiscard]] inline nlohmann::json describeMaterial(const PlanetMaterials& materials,
                                                     const world::VolumeAddress& address) {
    const auto& inventory = *materials.inventory;
    const auto view = world::materialAt(inventory, address);
    nlohmann::json profile{{"state", materialStateName(view.state)}};
    if (view.state == world::MaterialState::Unavailable) {
        return profile;
    }
    profile["ownerAddress"] = describeAddress(view.owner);
    profile["ownerVolumeCubicMeters"] = world::volumeCubicMeters(*inventory.grid, view.owner);
    profile["scope"] = view.owner == address ? "volume" : "containing-volume";
    auto portions = describePortions(materials, view);
    if (portions.is_null()) {
        return {{"state", "unavailable"}, {"error", "Silicate phase calculation failed"}};
    }
    profile["portions"] = std::move(portions);
    if (const auto specific = world::specificEnthalpyJoulesPerKilogram(view)) {
        profile["specificEnthalpyJoulesPerKilogram"] = *specific;
    }
    return profile;
}

} // namespace derivean::simulation::planet
