#pragma once

#include "world-grid/constant/Resolution.hpp"
#include "world-magma/schema/MagmaInventory.hpp"

#include <array>
#include <cstdint>
#include <stdexcept>
#include <type_traits>

namespace derivean::world::archive {

struct Decoder;

// A fissure can hold the entire deposit. Keep one bit per station, then
// only the occupied masses in increasing station order.
using LavaStationMask = std::array<std::uint8_t, (lavaStations + 7) / 8>;

template <class Stream, class Masses> void lavaStationFields(Stream& stream, Masses& masses) {
    LavaStationMask occupied{};
    if constexpr (std::is_same_v<Stream, Decoder>) {
        masses.fill(0);
    } else {
        for (std::size_t station = 0; station < lavaStations; ++station) {
            if (masses[station] != 0) {
                occupied[station / 8] |= 1u << (station % 8);
            }
        }
    }
    stream(occupied);
    if constexpr (lavaStations % 8 != 0) {
        if (occupied.back() >> (lavaStations % 8)) {
            throw std::runtime_error("Invalid checkpoint lava station mask");
        }
    }
    for (std::size_t station = 0; station < lavaStations; ++station) {
        if (occupied[station / 8] & (1u << (station % 8))) {
            stream(masses[station]);
            if (masses[station] <= 0) {
                throw std::runtime_error("Invalid checkpoint lava station mass");
            }
        }
    }
}

// The opening and current accounts have the same representation. Bound each
// allocation by the packed payload. Several intervals can supply the same marker.
template <class Stream, class Inventory> void magmaFields(Stream& stream, Inventory& magma) {
    auto cellCount = magma.byCell.size();
    stream(cellCount);
    if (cellCount > planetSurfaceCellCount) {
        throw std::runtime_error("Too many checkpoint magma accounts");
    }
    if constexpr (std::is_same_v<Stream, Decoder>) {
        if (cellCount > stream.remaining.size() / (4 * sizeof(QuantityCount))) {
            throw std::runtime_error("Incomplete checkpoint magma accounts");
        }
        magma.byCell.resize(cellCount);
    }
    for (auto& budget : magma.byCell) {
        stream(budget.extracted.mass, budget.extracted.internalEnergy, budget.delivered.mass,
               budget.delivered.internalEnergy);
    }

    auto outletCount = magma.outlets.size();
    stream(outletCount);
    if (outletCount && !cellCount) {
        throw std::runtime_error("Missing checkpoint magma accounts");
    }
    if constexpr (std::is_same_v<Stream, Decoder>) {
        constexpr auto outletBytes = 2 * sizeof(std::uint32_t) + 5 * sizeof(double) + 2 * sizeof(QuantityCount);
        if (outletCount > stream.remaining.size() / outletBytes) {
            throw std::runtime_error("Incomplete checkpoint magma outlets");
        }
        magma.outlets.resize(outletCount);
    }
    for (auto& outlet : magma.outlets) {
        stream(outlet.cellIndex, outlet.markerIndex, outlet.direction, outlet.heightMeters, outlet.widthMeters,
               outlet.liquid.mass, outlet.liquid.internalEnergy);
    }

    auto depositCount = magma.lava.size();
    stream(depositCount);
    if (depositCount > cellCount) {
        throw std::runtime_error("Too many checkpoint lava deposits");
    }
    if constexpr (std::is_same_v<Stream, Decoder>) {
        constexpr auto minimumBytes = sizeof(std::uint32_t) + sizeof(std::uint64_t) + 6 * sizeof(QuantityCount) +
                                      sizeof(double) + LavaStationMask{}.size();
        constexpr auto assimilatedBytes = 2 * sizeof(QuantityCount);
        if (stream.remaining.size() < assimilatedBytes ||
            depositCount > (stream.remaining.size() - assimilatedBytes) / minimumBytes) {
            throw std::runtime_error("Incomplete checkpoint lava deposits");
        }
        magma.lava.resize(depositCount);
    }
    for (auto& deposit : magma.lava) {
        stream(deposit.markerIndex, deposit.pulses, deposit.delivered.mass, deposit.delivered.internalEnergy,
               deposit.emittedEnergy, deposit.conductedEnergy, deposit.floorMass, deposit.roofMass,
               deposit.gapVolumeCubicMeters);
        lavaStationFields(stream, deposit.stationMass);
    }
    stream(magma.assimilated.mass, magma.assimilated.internalEnergy);
}

} // namespace derivean::world::archive
