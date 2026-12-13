#pragma once
#include "interior/schema/MantleShell.hpp"
#include "silicate-energy/schema/SilicateState.hpp"
#include "world-balance/schema/MaterialBalance.hpp"
#include "world-balance/schema/PortionAddress.hpp"

namespace derivean::simulation::magma::inserts {
struct InsertPortion {
    world::PortionAddress address;
    world::MaterialBalance balance;
    double supportCubicMeters;
    double formationJoulesPerKilogram;
    const interior::MantleShell* shell;
    SilicateState state{};
};
} // namespace derivean::simulation::magma::inserts
