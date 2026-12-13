#pragma once

#include "equilibrium/schema/State.hpp"

namespace derivean::simulation::silicate {

struct OxideBalance {
    equilibrium::State condensed;
    chemistry::ElementMasses unassignedKilograms{};
    double coveredMassFraction{};
    double liquidMassFraction{};
    bool extrapolatedMagnesiaMeltingCurve{};
    bool extrapolatedFerrousOxideMeltingCurve{};
};

} // namespace derivean::simulation::silicate
