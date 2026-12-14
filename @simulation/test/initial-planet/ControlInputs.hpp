#pragma once
#include "initial-planet/fn/InitialPlanet.hpp"
#include <array>
#include <format>
#include <stdexcept>

namespace derivean::simulation::test::initialControls {
// Retain the original #471 inventory as an independent arithmetic control.
inline constexpr initialPlanet::Parameters original{5.97217e24, 0.30, 0.70, 2400};
inline constexpr std::size_t shellCount = 4;

inline auto variants(initialPlanet::Parameters baseline) {
    auto composition = baseline;
    composition.ironMassFraction = 0.31;
    composition.silicateMassFraction = 0.69;
    auto warmer = baseline;
    warmer.potentialTemperatureKelvin += 100;
    auto lighter = baseline;
    lighter.massKilograms *= 0.9;
    return std::array{baseline, composition, warmer, lighter};
}

inline std::string describe(initialPlanet::Parameters parameters, std::size_t count) {
    return std::format("{} kg Fe/Mg2SiO4={}/{} potential={} K shells={}", parameters.massKilograms,
                       parameters.ironMassFraction, parameters.silicateMassFraction,
                       parameters.potentialTemperatureKelvin, count);
}

inline hydrostatic::RadialInput prepareControl(initialPlanet::Parameters parameters, std::size_t count) {
    auto result = initialPlanet::prepare(parameters, count);
    if (!result) {
        throw std::runtime_error(describe(parameters, count) + " | " + result.error().reason);
    }
    return std::move(*result);
}
} // namespace derivean::simulation::test::initialControls
