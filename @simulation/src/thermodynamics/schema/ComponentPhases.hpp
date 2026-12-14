#pragma once
#include <cstdint>

namespace derivean::simulation::thermodynamics {
struct ComponentPhases {
    std::uint32_t component;
    double solidMassKilograms;
    double liquidMassKilograms;
    double solidVolumeCubicMeters;
    double liquidVolumeCubicMeters;
};
} // namespace derivean::simulation::thermodynamics
