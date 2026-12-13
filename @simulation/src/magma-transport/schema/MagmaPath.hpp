#pragma once

#include "world-magma/schema/MagmaBudget.hpp"
#include "world-vector/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::simulation::planet {

struct MagmaPath {
    // One trace after advection and before its radial posting. Heights increase outwards from R.
    std::uint32_t cellIndex{};
    std::uint32_t markerIndex{};
    world::Vector3Double direction{};
    double sourceHeightMeters{};
    double outletHeightMeters{};
    double sourceTemperatureKelvin{};
    double hostTemperatureKelvin{};
    double mouthWidthMeters{};
    double feederWidthMeters{};
    double pressureHeadPascals{};
    double velocityMetersPerSecond{};
    double riseMeters{};
    double travelSeconds{};
    double upwellingKilograms{};
    double availableMeltKilograms{};
    world::MagmaBudget transfer{};
    bool operator==(const MagmaPath&) const = default;
};

} // namespace derivean::simulation::planet
