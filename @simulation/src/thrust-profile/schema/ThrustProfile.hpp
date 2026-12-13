#pragma once

#include "thrust-profile/schema/ThrustStation.hpp"
#include "thrust-transport/schema/ThrustTransfer.hpp"
#include "world-underthrust/schema/Underthrust.hpp"

#include <array>
#include <optional>

namespace derivean::simulation::planet {

struct ThrustProfile {
    world::Underthrust body;
    std::optional<ThrustTransfer> transfer;
    double sourceHeightMeters{};
    double hostHeightMeters{};
    // This body's load on each column for the next interval, positive outwards.
    double sourcePressurePascals{};
    double hostPressurePascals{};
    double bendRadiusMeters{};
    double reachMeters{};
    double massKilograms{};
    // The host includes the body. Both share its current specific energy.
    double hostMassKilograms{};
    double sourceMassKilograms{};
    double specificEnergyJoulesPerKilogram{};
    std::array<ThrustStation, 17> stations{};
};

} // namespace derivean::simulation::planet
