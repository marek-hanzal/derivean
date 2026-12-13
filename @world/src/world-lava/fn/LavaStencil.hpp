#pragma once

#include "world-lava/schema/LavaRelief.hpp"

namespace derivean::world {

// Factor repeated azimuths and radial weights without changing summation order.
void indexLavaStencils(LavaRelief& relief);

[[nodiscard]] double sampleLavaStencils(const LavaRelief& relief, std::uint32_t cell, Vector3Double direction,
                                        double referenceSquared) noexcept;

} // namespace derivean::world
