#pragma once

#include "mantle-flow/schema/MantleFlow.hpp"
#include "mantle-transport/schema/MantleNetwork.hpp"
#include "mantle-transport/schema/MantleWorkspace.hpp"

#include <span>

namespace derivean::simulation::planet {

// Loop order is lower layer, then edge. Positive goes up the first column.
// Use the output only on success. All scratch arrays are private to the step.
[[nodiscard]] bool settleCirculation(const MantleNetwork& network, std::span<const double> massKilograms,
                                     std::span<const double> ratesCubicMetersPerSecond, double seconds,
                                     MantleWorkspace& workspace, MantleFlow* flow);

} // namespace derivean::simulation::planet
