#pragma once

#include "lava-cooling/schema/LavaCooling.hpp"
#include "world-lava/schema/LavaDeposit.hpp"

namespace derivean::simulation::planet {

struct LavaPulse {
    std::uint32_t markerIndex{};
    std::uint32_t cellIndex{};
    world::MagmaAmount delivered{};
    double durationSeconds{};
    double liquidTemperatureKelvin{};
    double groundTemperatureKelvin{};
    double densityKilogramsPerCubicMeter{};
    double outletHeightMeters{};
    double gravityMetersPerSecondSquared{};
    double viscosityPascalSeconds{};
    double flowingDepthMeters{};
    LavaCooling cooling{};
    world::QuantityCount emittedEnergy{};
    world::QuantityCount conductedEnergy{};
    world::QuantityCount floorMass{};
    world::QuantityCount roofMass{};
    world::QuantityCount drainedMass{};
    std::array<world::QuantityCount, world::lavaStations> stationMass{};
    std::array<double, world::lavaSectors> receivingHeightMeters{};
    std::array<double, world::lavaSectors> speedMetersPerSecond{};
    bool operator==(const LavaPulse&) const = default;
};

} // namespace derivean::simulation::planet
