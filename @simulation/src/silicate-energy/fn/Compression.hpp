#pragma once

#include "silicate-energy/schema/Compression.hpp"

namespace derivean::simulation::magma {

[[nodiscard]] Compression crystalCompression(double density) noexcept;
[[nodiscard]] double meltCompressionEnergy(double density) noexcept;

} // namespace derivean::simulation::magma
