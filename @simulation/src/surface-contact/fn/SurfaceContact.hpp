#pragma once
#include "surface-contact/schema/SurfacePair.hpp"
#include <optional>

namespace derivean::simulation::atmosphere {

// Surface temperature is the first-order continuation of the shallow adiabat.
// A zero gradient provides the uncompressed limit.
[[nodiscard]] std::optional<SurfacePair> surfaceContact(const SurfacePair& before, double gravity,
                                                        double kelvinPerPascal,
                                                        double startingTemperatureKelvin = 0.) noexcept;
} // namespace derivean::simulation::atmosphere
