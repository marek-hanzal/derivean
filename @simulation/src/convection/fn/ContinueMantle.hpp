#pragma once

#include "convection/schema/MantleStep.hpp"
#include "magma/schema/MagmaOcean.hpp"
#include "mantle-flow/schema/FlowState.hpp"

namespace derivean::simulation::convection {

[[nodiscard]] MantleContinuation retainMantleStep(const mantle::FlowState& state, const magma::MagmaOcean& ocean,
                                                  time::SimulationClock start, time::SimulationClock end);
[[nodiscard]] bool restoreMantleStep(const MantleStep& step, mantle::FlowState& state, magma::MagmaOcean& ocean);

} // namespace derivean::simulation::convection
