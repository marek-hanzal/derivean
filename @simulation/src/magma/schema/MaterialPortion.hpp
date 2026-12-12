#pragma once

#include "chemistry/schema/ElementMasses.hpp"
#include "math/schema/Vector3Double.hpp"

namespace derivean::simulation::magma {

struct MaterialPortion {
    chemistry::ElementMasses elements{};
    double enthalpyJoules = 0.0;
    math::Vector3Double momentumKilogramMetersPerSecond{}; // Planet-fixed frame.
    // Derived independently per portion. Sharing a volume does not equilibrate matter.
    double potentialTemperatureKelvin = 0.0;
    double meltFraction = 0.0;
};

} // namespace derivean::simulation::magma
