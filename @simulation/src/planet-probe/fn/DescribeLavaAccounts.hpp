#pragma once

#include "planet-probe/fn/DescribeMagma.hpp"
#include "planet-probe/schema/LavaTotals.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <optional>
#include <span>
#include <utility>

namespace derivean::simulation::planet {

// Check each marker separately so opposite errors cannot cancel in a total.
// Drained material is already included at its receiving stations.
[[nodiscard]] inline std::optional<LavaTotals> lavaTotals(const auto& record, std::uint64_t pulseCount) {
    const auto& delivered = record.delivered;
    if (delivered.mass <= 0 || !pulseCount || record.floorMass < 0 || record.roofMass < 0 ||
        record.floorMass > delivered.mass || record.roofMass > delivered.mass - record.floorMass ||
        record.emittedEnergy < 0 || record.conductedEnergy < 0 || record.emittedEnergy > delivered.internalEnergy ||
        record.conductedEnergy > delivered.internalEnergy - record.emittedEnergy) {
        return {};
    }
    world::QuantityCount stationMass{};
    for (const auto mass : record.stationMass) {
        if (mass < 0 || __builtin_add_overflow(stationMass, mass, &stationMass)) {
            return {};
        }
    }
    if (stationMass != delivered.mass - record.floorMass - record.roofMass) {
        return {};
    }
    return LavaTotals{pulseCount,
                      delivered,
                      stationMass,
                      record.floorMass,
                      record.roofMass,
                      record.emittedEnergy,
                      record.conductedEnergy};
}

[[nodiscard]] inline bool addLavaTotals(LavaTotals& total, const LavaTotals& amount) {
    const auto add = [](auto& value, auto increment) {
        return !__builtin_add_overflow(value, increment, &value);
    };
    return add(total.pulseCount, amount.pulseCount) && add(total.delivered.mass, amount.delivered.mass) &&
           add(total.delivered.internalEnergy, amount.delivered.internalEnergy) &&
           add(total.stationMass, amount.stationMass) && add(total.floorMass, amount.floorMass) &&
           add(total.roofMass, amount.roofMass) && add(total.emittedEnergy, amount.emittedEnergy) &&
           add(total.conductedEnergy, amount.conductedEnergy);
}

[[nodiscard]] inline nlohmann::json describeLavaTotals(const LavaTotals& totals) {
    const auto remaining = totals.delivered.internalEnergy - totals.emittedEnergy - totals.conductedEnergy;
    return {{"pulseCount", totals.pulseCount},
            {"delivered", describeMagmaAmount(magmaProbeBalance(totals.delivered))},
            {"stationMassCounts", world::encodeCount(totals.stationMass)},
            {"stationMassKilograms", world::massKilograms({.mass = totals.stationMass})},
            {"floorMassCounts", world::encodeCount(totals.floorMass)},
            {"floorMassKilograms", world::massKilograms({.mass = totals.floorMass})},
            {"roofMassCounts", world::encodeCount(totals.roofMass)},
            {"roofMassKilograms", world::massKilograms({.mass = totals.roofMass})},
            {"emittedEnergyCounts", world::encodeCount(totals.emittedEnergy)},
            {"emittedEnergyJoules", world::internalEnergyJoules({.internalEnergy = totals.emittedEnergy})},
            {"conductedEnergyCounts", world::encodeCount(totals.conductedEnergy)},
            {"conductedEnergyJoules", world::internalEnergyJoules({.internalEnergy = totals.conductedEnergy})},
            {"remainingEnthalpyCounts", world::encodeCount(remaining)},
            {"remainingEnthalpyJoules", world::internalEnergyJoules({.internalEnergy = remaining})}};
}

[[nodiscard]] inline nlohmann::json describeLavaStations(std::span<const world::QuantityCount> masses,
                                                         const auto& location) {
    auto stations = nlohmann::json::array();
    for (std::size_t index = 0; index < masses.size(); ++index) {
        const auto mass = masses[index];
        if (!mass) {
            continue;
        }
        auto station = location(index);
        if (station.is_null()) {
            return nullptr;
        }
        station["stationIndex"] = index;
        station["massCounts"] = world::encodeCount(mass);
        station["massKilograms"] = world::massKilograms({.mass = mass});
        stations.push_back(std::move(station));
    }
    return stations;
}

// Opening and pulse profiles share the current marker's station keys, not a second copy of its coordinates.
[[nodiscard]] inline nlohmann::json describeLavaStations(std::span<const world::QuantityCount> masses) {
    return describeLavaStations(masses, [](std::size_t) {
        return nlohmann::json::object();
    });
}

[[nodiscard]] inline nlohmann::json describeLavaPulse(const LavaPulse& pulse) {
    const auto totals = lavaTotals(pulse, 1);
    const auto& cooling = pulse.cooling;
    const std::array measurements{pulse.durationSeconds,
                                  pulse.liquidTemperatureKelvin,
                                  pulse.groundTemperatureKelvin,
                                  pulse.densityKilogramsPerCubicMeter,
                                  pulse.outletHeightMeters,
                                  pulse.gravityMetersPerSecondSquared,
                                  pulse.viscosityPascalSeconds,
                                  pulse.flowingDepthMeters,
                                  cooling.emittedJoulesPerSquareMeter,
                                  cooling.conductedJoulesPerSquareMeter,
                                  cooling.roofMeters,
                                  cooling.floorMeters,
                                  cooling.skinTemperatureKelvin,
                                  cooling.contactTemperatureKelvin};
    const auto finite = [](double value) {
        return std::isfinite(value);
    };
    if (!totals || pulse.drainedMass < 0 || pulse.drainedMass > pulse.delivered.mass ||
        !std::ranges::all_of(measurements, finite) || !std::ranges::all_of(pulse.receivingHeightMeters, finite) ||
        !std::ranges::all_of(pulse.speedMetersPerSecond, finite)) {
        return nullptr;
    }
    auto entry = describeLavaTotals(*totals);
    entry["cellIndex"] = pulse.cellIndex;
    entry["markerIndex"] = pulse.markerIndex;
    entry["durationSeconds"] = pulse.durationSeconds;
    entry["liquidTemperatureKelvin"] = pulse.liquidTemperatureKelvin;
    entry["groundTemperatureKelvin"] = pulse.groundTemperatureKelvin;
    entry["densityKilogramsPerCubicMeter"] = pulse.densityKilogramsPerCubicMeter;
    entry["outletHeightMeters"] = pulse.outletHeightMeters;
    entry["gravityMetersPerSecondSquared"] = pulse.gravityMetersPerSecondSquared;
    entry["viscosityPascalSeconds"] = pulse.viscosityPascalSeconds;
    entry["flowingDepthMeters"] = pulse.flowingDepthMeters;
    entry["cooling"] = {{"emittedJoulesPerSquareMeter", cooling.emittedJoulesPerSquareMeter},
                        {"conductedJoulesPerSquareMeter", cooling.conductedJoulesPerSquareMeter},
                        {"roofMeters", cooling.roofMeters},
                        {"floorMeters", cooling.floorMeters},
                        {"skinTemperatureKelvin", cooling.skinTemperatureKelvin},
                        {"contactTemperatureKelvin", cooling.contactTemperatureKelvin}};
    entry["drainedMassCounts"] = world::encodeCount(pulse.drainedMass);
    entry["drainedMassKilograms"] = world::massKilograms({.mass = pulse.drainedMass});
    entry["receivingHeightMeters"] = pulse.receivingHeightMeters;
    entry["speedMetersPerSecond"] = pulse.speedMetersPerSecond;
    entry["stations"] = describeLavaStations(pulse.stationMass);
    return entry;
}

} // namespace derivean::simulation::planet
