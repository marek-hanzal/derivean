#pragma once

#include "atmosphere/schema/InitialAtmosphere.hpp"

#include <optional>

namespace derivean::simulation::atmosphere {

// Year-zero partition for the terrestrial inventories in InitialComposition.
// The only source for all gas atoms is the pre-degassing silicate inventory.
[[nodiscard]] std::optional<InitialAtmosphere> partitionAtmosphere(const chemistry::ElementMasses& primitiveMantle,
                                                                   double planetMassKilograms,
                                                                   double radiusMeters) noexcept;

} // namespace derivean::simulation::atmosphere
