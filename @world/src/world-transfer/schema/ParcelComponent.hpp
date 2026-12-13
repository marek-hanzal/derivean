#pragma once
#include "world-layout/schema/FacePulse.hpp"
#include "world-material/schema/MaterialContribution.hpp"
#include "world-transfer/schema/MaterialTransferEvent.hpp"

namespace derivean::world {
struct ParcelComponent {
    MaterialContribution contribution;
    MaterialTransferEvent receipt;
    bool other{};
    double volumeCubicMeters{};
    std::vector<FacePulse> pulses{};
};
} // namespace derivean::world
