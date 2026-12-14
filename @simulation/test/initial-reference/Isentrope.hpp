#pragma once
#include "initial-planet/schema/Parameters.hpp"

namespace derivean::simulation::test::initialReference {
struct Isentrope {
    double ironMassFraction;
    double silicateMassFraction;
    double specificEntropyJoulesPerKilogramKelvin;
};

[[nodiscard]] Isentrope referenceIsentrope(initialPlanet::Parameters parameters);
[[nodiscard]] double surfacePressureLimit(Isentrope isentrope);
} // namespace derivean::simulation::test::initialReference
