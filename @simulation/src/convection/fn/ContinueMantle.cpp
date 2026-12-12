#include "convection/fn/ContinueMantle.hpp"

namespace derivean::simulation::convection {

MantleContinuation retainMantleStep(const mantle::FlowState& state, const magma::MagmaOcean& ocean,
                                    time::SimulationClock start, time::SimulationClock end) {
    auto step = std::make_shared<MantleStep>();
    step->clock = start;
    step->end = end;
    step->specificEnthalpy = state.specificEnthalpy;
    step->reducedPressure = state.pressure;
    step->outward = state.outward;
    step->lateral = state.lateral;
    step->tracers = state.tracers;
    step->tracerMasses.reserve(state.mass.size() * state.tracers.size());
    for (const auto& layer : ocean.layers) {
        for (const auto& portion : layer.portions) {
            for (const auto element : state.tracers) {
                step->tracerMasses.push_back(portion.elements[element]);
            }
        }
    }
    return step;
}

bool restoreMantleStep(const MantleStep& step, mantle::FlowState& state, magma::MagmaOcean& ocean) {
    const auto count = state.mass.size();
    if (step.specificEnthalpy.size() != count || step.reducedPressure.size() != count || step.outward.size() != count ||
        step.lateral.size() != state.lateral.size() || step.tracers.size() > ocean.elements.size() ||
        step.tracerMasses.size() != count * step.tracers.size()) {
        return false;
    }
    for (const auto element : step.tracers) {
        if (element >= ocean.elements.size()) {
            return false;
        }
    }
    // Preserve the actual pressure iterate and specific energy. Going back
    // through pressure in Pa or extensive energy would round at every pulse.
    state.specificEnthalpy = step.specificEnthalpy;
    state.pressure = step.reducedPressure;
    state.outward = step.outward;
    state.lateral = step.lateral;
    state.tracers = step.tracers;
    const auto depths = ocean.layers.size();
    auto mass = step.tracerMasses.begin();
    for (std::size_t depth = 0; depth < depths; ++depth) {
        auto& portions = ocean.layers[depth].portions;
        for (std::size_t column = 0; column < portions.size(); ++column) {
            auto& portion = portions[column];
            const auto row = column * depths + depth;
            portion.enthalpyJoules = state.specificEnthalpy[row] * state.mass[row];
            for (const auto element : state.tracers) {
                portion.elements[element] = *mass++;
            }
        }
    }
    return true;
}

} // namespace derivean::simulation::convection
