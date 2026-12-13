#pragma once
#include "insert-motion/fn/AdvanceInserts.hpp"
#include "world-material/fn/TransportedStock.hpp"

#include "magma/fn/ReferenceSilicate.hpp"
#include "planet-probe/fn/DescribeChemistry.hpp"
#include "planet-probe/fn/DescribeFrame.hpp"
#include "planet-probe/fn/PointMotion.hpp"

#include "magma/constant/RetainedSilicate.hpp"
#include "planet-probe/fn/DescribeSilicate.hpp"
#include "planet-probe/fn/SilicateProfile.hpp"
#include "planet/schema/PlanetMaterials.hpp"
#include "world-balance/fn/Encoding.hpp"
#include "world-balance/fn/Resolution.hpp"
#include "world-body/fn/Surface.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-layout/fn/Layout.hpp"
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
    return {
        {"identifier", std::to_string(portion.identifier)},
        {"entrySide", world::isAdvected(portion) ? nlohmann::json(portion.entrySide) : nlohmann::json(nullptr)},
        {"throughSide", portion.throughSide < 4 ? nlohmann::json(portion.throughSide) : nlohmann::json(nullptr)},
        {"entryRadialIndex", portion.entrySide < 4 || portion.throughSide < 4 ? nlohmann::json(portion.entryRadialIndex)
                                                                              : nlohmann::json(nullptr)},
        {"donorRadialIndex", portion.entrySide < 4 || portion.throughSide < 4 ? nlohmann::json(portion.donorRadialIndex)
                                                                              : nlohmann::json(nullptr)},
        {"material", identity.name},
        {"version", identity.version},
        {"originEvent", inventory.events.at(portion.originEvent)},
        {"originAddress", describeAddress(portion.origin)},
        {"elementMassesKilograms", std::move(masses)},
        {"oxygenBalanceMilligramsPerKilogram", describePortionOxygen(identity, composition)},
        {"exactBalance", world::encodeBalance(portion.balance)},
        {"binary64MassStepKilograms", world::massProjectionStepKilograms(portion.balance)},
        {"massKilograms", mass},
        {"internalEnergyJoules", internalEnergy},
        {"energyReference", "silicate-v2-solidus-and-dissolved-formation"},
        {"momentumKilogramMetersPerSecond", {momentum.coordinateX, momentum.coordinateY, momentum.coordinateZ}}};
}

[[nodiscard]] inline nlohmann::json describePortions(const PlanetMaterials& materials,
                                                     const world::MaterialView& view) {
    const auto& ocean = materials.magmaOcean;
    const auto shell = std::ranges::find(ocean.layers, view.owner.root[2], &magma::MantleLayer::radialIndex);
    auto portions = nlohmann::json::array();
    for (std::size_t position = 0; position < view.portions.size(); ++position) {
        const auto& definition = world::definitionAt(view, position);
        const auto& portion = view.portions[position];
        const double mass = world::massKilograms(portion.balance);
        const double internalEnergy = world::internalEnergyJoules(portion.balance);
        auto reading = describePortionStock(*view.inventory, portion, definition.identity);
        reading["structure"] = definition.structure;
        if (definition.identity == magma::retainedSilicateIdentity() && shell != ocean.layers.end() &&
            view.owner.block != world::centerBlock) {
            const auto profile =
                silicateProfile(view, position, shell->shell, ocean.referencePotentialTemperatureKelvin);
            if (!profile) {
                return nullptr;
            }
            if (view.portions.size() > 1) {
                if (const auto speed =
                        magma::insertFaceSpeedMetersPerSecond(*view.inventory, ocean, {view.owner, position})) {
                    reading["outwardFaceSpeedMetersPerSecond"] = *speed;
                }
            }
            reading["potentialTemperatureKelvin"] = profile->phase.potentialTemperatureKelvin;
            reading["temperatureKelvin"] = profile->phase.temperatureKelvin;
            reading["meltFraction"] = profile->phase.meltFraction;
            reading["silicateProfile"] = describeSilicate(*profile);
            const double potential =
                mass * magma::referenceEnthalpyJoulesPerKilogram(profile->phase.potentialTemperatureKelvin);
            reading["potentialEnthalpyJoules"] = potential;
            if (profile->storedDensityKilogramsPerCubicMeter) {
                const double support = mass / *profile->storedDensityKilogramsPerCubicMeter;
                reading["occupiedVolumeCubicMeters"] = support;
                reading["localEnthalpyJoules"] = internalEnergy + profile->pressurePascals * support;
            }
            if (!ocean.evolved && materials.inventory->history.empty() && view.portions.size() == 1) {
                // Only the original surface owner exchanged material with its gas column.
                double originalMass = mass;
                double originalEnthalpy = potential;
                if (shell == ocean.layers.begin()) {
                    const auto& address = view.owner;
                    const auto index = world::surfaceIndex(view.inventory->grid->panelWidth, address.block,
                                                           address.root[0], address.root[1]);
                    const auto& column = materials.atmosphere.columns.at(index);
                    originalMass += column.massFromRockKilograms;
                    originalEnthalpy += column.energyFromRockJoules;
                }
                reading["impactHeatingBasis"] = "before-surface-exchange";
                reading["impactHeatingJoules"] =
                    originalEnthalpy - originalMass * materials.impactBudget.inheritedEnthalpyJoulesPerKilogram;
            }
        }
        portions.push_back(std::move(reading));
    }
    return portions;
}

[[nodiscard]] inline nlohmann::json describeMaterial(const PlanetMaterials& materials,
                                                     const world::VolumeAddress& address,
                                                     world::Vector3Double position) {
    const auto& inventory = *materials.inventory;
    const auto requested = world::baseVolume(address);
    const auto actual = world::displacedOwner(inventory, requested, world::computeVectorLength(position));
    const auto view = world::materialAt(inventory, actual);
    nlohmann::json profile{{"state", materialStateName(view.state)}};
    if (view.state == world::MaterialState::Unavailable) {
        return profile;
    }
    if (!view.portions.empty()) {
        profile["advectedMassFraction"] = world::advectedMassFraction(view);
    }
    profile["ownerAddress"] = describeAddress(view.owner);
    profile["ownerVolumeCubicMeters"] = world::volumeCubicMeters(*inventory.grid, view.owner) +
                                        world::surfaceVolumeChangeCubicMeters(inventory, view.owner);
    profile["scope"] = actual != requested     ? "displaced-surface"
                       : view.owner == address ? "volume"
                                               : "containing-volume";
    auto portions = describePortions(materials, view);
    if (portions.is_null()) {
        return {{"state", "unavailable"}, {"error", "Silicate phase calculation failed"}};
    }
    profile["portions"] = std::move(portions);
    profile["accounting"] = describeBalanceResolution(view);
    if (const auto layout = inventory.layouts.find(view.owner); layout != inventory.layouts.end()) {
        world::QuantityCount kinetic{};
        world::MaterialBalance motion{};
        std::size_t count = 0;
        for (const auto& insert : layout->second.inserts) {
            for (const auto& pulse : insert.outgoing) {
                if (__builtin_add_overflow(kinetic, pulse.kineticEnergy, &kinetic)) {
                    return {{"state", "unavailable"}, {"error", "Kinetic energy overflow"}};
                }
                for (std::size_t axis = 0; axis < 3; ++axis) {
                    if (__builtin_add_overflow(motion.momentum[axis], pulse.momentum[axis], &motion.momentum[axis])) {
                        return {{"state", "unavailable"}, {"error", "Acoustic momentum overflow"}};
                    }
                }
                ++count;
            }
        }
        profile["acousticKineticEnergyCountHex"] = world::encodeCount(kinetic);
        profile["acousticKineticEnergyJoules"] = world::internalEnergyJoules({0, kinetic});
        profile["acousticMomentumCountsHex"] = {world::encodeCount(motion.momentum[0]),
                                                world::encodeCount(motion.momentum[1]),
                                                world::encodeCount(motion.momentum[2])};
        profile["acousticMomentumKilogramMetersPerSecond"] =
            describeCoordinates(world::momentumKilogramMetersPerSecond(motion));
        profile["outgoingPulseCount"] = count;
    }
    if (const auto ownerSpecific = world::specificInternalEnergyJoulesPerKilogram(view)) {
        profile["ownerSpecificInternalEnergyJoulesPerKilogram"] = *ownerSpecific;
    }
    // A sub-voxel edit changes the material at the probe without necessarily
    // changing the rounded mean of its much larger containing volume.
    if (const auto specific = world::specificInternalEnergyAtPoint(inventory, position)) {
        profile["specificInternalEnergyJoulesPerKilogram"] = *specific;
    }
    if (auto motion = pointMotion(materials, position)) {
        profile["pressurePascals"] = motion->pressurePascals;
        profile["pressureAnomalyPascals"] = motion->pressureAnomalyPascals;
        profile["densityKilogramsPerCubicMeter"] = motion->densityKilogramsPerCubicMeter;
        profile["speedMetersPerSecond"] = motion->speedMetersPerSecond;
    }
    return profile;
}

} // namespace derivean::simulation::planet
