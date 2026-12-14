#pragma once
#include "forsterite/constant/PostPerovskite.hpp"
#include "forsterite/schema/MolarState.hpp"
#include "forsterite/schema/SolidEnvelope.hpp"

namespace derivean::simulation::forsterite {
[[nodiscard]] inline double transitionKelvin(double pressurePascals) {
    return referenceTemperatureKelvin +
           (pressurePascals - transitionReferencePascals) / transitionSlopePascalsPerKelvin;
}

[[nodiscard]] SolidEnvelope solidEnvelope(double pressurePascals);
[[nodiscard]] Isobar liquidIsobar(double pressurePascals);
[[nodiscard]] double periclaseVolume(double pressurePascals, double temperatureKelvin);
[[nodiscard]] MolarState heated(const Isobar& branch, double temperatureKelvin, double heatCapacityJoulesPerMoleKelvin);
} // namespace derivean::simulation::forsterite
