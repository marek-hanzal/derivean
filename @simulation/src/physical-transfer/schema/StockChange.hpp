#pragma once
#include "physical-transfer/schema/TransferSums.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <optional>

namespace derivean::simulation::transfer::detail {
// The stock keeps planet-frame momentum. Only the local kinetic balance changes frame.
struct StockChange {
    TransferSums amounts;
    bool withdrawsStandaloneEnergy = false;
    std::optional<world::Vector3Double> frameVelocity;
    world::CompensatedSum relativeMomentumX;
    world::CompensatedSum relativeMomentumY;
    world::CompensatedSum relativeMomentumZ;
};
} // namespace derivean::simulation::transfer::detail
