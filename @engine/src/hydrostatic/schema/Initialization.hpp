#pragma once
#include "calculation-execution/schema/ExecutionCounts.hpp"
#include "calculation-execution/service/SampleStore.hpp"
#include "hydrostatic-balance/schema/HydrostaticBalance.hpp"
#include "hydrostatic/schema/RadialSolution.hpp"
#include "sample-time/schema/SampleTime.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"
#include <variant>

namespace derivean::engine::hydrostatic {
using Store = execution::SampleStore<simulation::time::SampleTime, std::monostate>;

// Only sample enters the store. All other columns describe this retained sample alone.
struct Initialization {
    Store::View sample;
    simulation::hydrostatic::RadialSolution radial;
    std::vector<std::size_t> layerByPoint;
    std::vector<simulation::thermodynamics::ThermodynamicState> material;
    simulation::hydrostatic::HydrostaticBalance balance;
    execution::ExecutionCounts counts;
};
} // namespace derivean::engine::hydrostatic
