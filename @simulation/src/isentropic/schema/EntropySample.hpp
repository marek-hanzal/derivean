#pragma once
#include "thermodynamics/schema/ComponentEquilibrium.hpp"
#include <vector>

namespace derivean::simulation::thermodynamics::isentropic {
struct EntropySample {
    double temperatureKelvin;
    double lowerEntropyJoulesPerKilogramKelvin;
    double upperEntropyJoulesPerKilogramKelvin;
    std::vector<ComponentEquilibrium> equilibria;
};
} // namespace derivean::simulation::thermodynamics::isentropic
