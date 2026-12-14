#pragma once
#include "initial-reference/Isentrope.hpp"
#include "thermodynamics/schema/PhaseProperties.hpp"

namespace derivean::simulation::test::initialReference {
struct Point {
    double temperatureKelvin;
    double specificVolumeCubicMetersPerKilogram;
    double specificInternalEnergyJoulesPerKilogram;
    thermodynamics::PhaseProperties iron;
    thermodynamics::PhaseProperties silicate;
    bool silicateCoexistence;
};

[[nodiscard]] Point occupiedPoint(Isentrope isentrope, double pressurePascals);
} // namespace derivean::simulation::test::initialReference
