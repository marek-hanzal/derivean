#pragma once

#include "world-lava/constant/LavaMesh.hpp"
#include "world-magma/schema/MagmaAmount.hpp"

#include <array>
#include <cstdint>

namespace derivean::world {

// Subdivision of the upper silicate stock. Energy accounts refer to emplacement,
// not the temperature after later conduction, advection or solar heating.
struct LavaDeposit {
    std::uint32_t markerIndex{};
    std::uint64_t pulses{};
    MagmaAmount delivered{};
    QuantityCount emittedEnergy{};
    QuantityCount conductedEnergy{};
    QuantityCount floorMass{};
    QuantityCount roofMass{};
    double gapVolumeCubicMeters{};
    std::array<QuantityCount, lavaStations> stationMass{};
    bool operator==(const LavaDeposit&) const = default;
};

} // namespace derivean::world
