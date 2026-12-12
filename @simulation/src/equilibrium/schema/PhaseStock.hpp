#pragma once

#include "chemistry/schema/ElementMasses.hpp"

namespace derivean::simulation::equilibrium {

// One occupied phase, keyed by the model's phase label. All amounts refer to the whole parcel.
struct PhaseStock {
    std::size_t phase{};
    chemistry::ElementMasses elementMassesKilograms{};
    double massKilograms{};
    double massFraction{};
    double volumeCubicMeters{};
    double volumeFraction{};
    double internalEnergyJoules{};
    double enthalpyJoules{};
};

} // namespace derivean::simulation::equilibrium
