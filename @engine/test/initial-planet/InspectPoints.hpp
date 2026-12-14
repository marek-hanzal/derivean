#pragma once
#include "initial-planet/schema/Initialization.hpp"
#include <utility>

namespace derivean::engine::test {
[[nodiscard]] std::pair<double, double> inspectPoints(const initialPlanet::Initialization& initial,
                                                      double referenceEntropyJoulesPerKilogramKelvin);
} // namespace derivean::engine::test
