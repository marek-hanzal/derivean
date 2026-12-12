#pragma once

#include "chemistry/schema/ElementMasses.hpp"
#include "formation/schema/MantleIntegral.hpp"

namespace derivean::simulation::formation {

struct PrecursorBody {
    chemistry::ElementMasses silicateElements;
    chemistry::ElementMasses metalElements;
    double massKilograms;
    double radiusMeters;
    double selfGravitationalEnergyJoules;
    double mantleEntropyJoulesPerKilogramKelvin;
    double coreEntropyJoulesPerKilogramKelvin;
    MantleIntegral mantle;
};

} // namespace derivean::simulation::formation
