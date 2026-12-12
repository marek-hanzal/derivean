#pragma once
#include "world-material/schema/MaterialContribution.hpp"
#include "world-transfer/schema/MaterialTransferEvent.hpp"

namespace derivean::world {
struct ParcelComponent {
    MaterialContribution contribution;
    MaterialTransferEvent receipt;
    bool other{};
    double volumeCubicMeters{};
};
} // namespace derivean::world
