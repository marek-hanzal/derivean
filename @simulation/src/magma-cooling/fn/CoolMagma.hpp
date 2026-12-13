#pragma once

#include "magma-cooling/schema/MagmaCooling.hpp"
#include "magma-cooling/schema/MagmaCoolingInput.hpp"

#include <optional>

namespace derivean::simulation::planet {

// Fraction of the initial excess over the host, averaged across the full sheet width.
[[nodiscard]] std::optional<double> magmaHeatRetention(double widthMeters, double diffusivitySquareMetersPerSecond,
                                                       double seconds) noexcept;

// One passage with common constant diffusivity and pressure falling linearly from 0–10 GPa to zero.
// Stop at the first loss of all melt. A zero-duration passage samples the initial state.
[[nodiscard]] std::optional<MagmaCooling> coolMagma(const MagmaCoolingInput& input) noexcept;

} // namespace derivean::simulation::planet
