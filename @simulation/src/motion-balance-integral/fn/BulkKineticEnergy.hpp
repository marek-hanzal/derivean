#pragma once
#include "material-geometry/fn/ScaledInteger.hpp"
#include "matter/schema/EndpointSum.hpp"
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::simulation::motion::detail {
// Quantize only at the unit of the signed inventory accumulator. A binary64 endpoint
// rounding here could exceed the entire work of an interval under uniform translation.
[[nodiscard]] world::EndpointSum bulkKineticEnergy(world::Vector3Double momentum, double massKilograms);
[[nodiscard]] world::EndpointSum bulkKineticEnergy(const boost::multiprecision::cpp_rational& joules);
} // namespace derivean::simulation::motion::detail
