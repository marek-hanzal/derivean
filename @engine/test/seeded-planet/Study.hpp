#pragma once
#include "calculation-acceptance/Expect.hpp"
#include "initial-planet/schema/Initialization.hpp"
#include "seeded-planet/schema/Initialization.hpp"
#include <limits>

namespace derivean::engine::test::seededStudy {
using seededPlanet::Initialization;
using simulation::initialMixing::Settings;
inline constexpr double epsilon = std::numeric_limits<double>::epsilon();

inline const world::MaterialFields& fields(const Initialization& result) {
    return *result.sample->matter->fields;
}

inline double ironFraction(const world::MaterialFields& matter, std::size_t point) {
    const auto components = world::pointComponents(matter, point);
    return components.front().kilograms / (components.front().kilograms + components.back().kilograms);
}

initialPlanet::Balance totals(const world::MaterialFields& matter, double gravityJoules);
void inspect(const Initialization& result, const initialPlanet::Initialization* original);
void checkRest(const Initialization& control, const initialPlanet::Initialization* original);
void checkReintegratedGravity(const Initialization& result);
void checkReorderedExchange(const initialPlanet::Initialization& original, const Initialization& result);
double measureVariation(const Initialization& result);
void checkResponse(const Initialization& control, const Initialization& regular, const Initialization& reduced,
                   const Initialization& seedZero, const Initialization& seedFortyThree);
} // namespace derivean::engine::test::seededStudy
