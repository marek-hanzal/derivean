#pragma once
#include <cstdint>

namespace derivean::simulation::thermodynamics {
struct ComponentPhases {
    std::uint32_t component;
    double solidMassKilograms;
    double liquidMassKilograms;
    double solidVolumeCubicMeters;
    double liquidVolumeCubicMeters;
    // The resolved phase mixture, including any coexistence share, per kilogram of this component.
    double specificInternalEnergyJoulesPerKilogram;
};
} // namespace derivean::simulation::thermodynamics
