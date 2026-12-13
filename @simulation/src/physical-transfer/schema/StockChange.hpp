#pragma once
#include "physical-transfer/schema/TransferSums.hpp"
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::simulation::transfer::detail {
// The stock keeps planet-frame momentum. Only the local kinetic balance changes frame.
struct StockChange {
    TransferSums amounts;
    bool hasWithdrawals = false;
    bool withdrawsStandaloneEnergy = false;
    double frameKilograms = 0;
    world::Vector3Double frameMomentum{};
    world::CompensatedSum relativeMomentumX;
    world::CompensatedSum relativeMomentumY;
    world::CompensatedSum relativeMomentumZ;
};
} // namespace derivean::simulation::transfer::detail
