#pragma once

namespace derivean::world {

// Unit-square form of the edge-zero bubble (Barsukow et al., 2019, equation 4.19).
// Multiply by 1 + x² + y² in centred [-1,1] coordinates to cancel its quadratic
// curvature at the centre, spreading the correction without prescribing a centre value.
// For a,b in [0,1], ab(3-a-b) increases in each argument, so the bound remains one.
[[nodiscard]] inline double interiorBubble(double across, double up) noexcept {
    const double horizontal = 4. * across * (1. - across);
    const double vertical = 4. * up * (1. - up);
    return horizontal * vertical * (3. - horizontal - vertical);
}

} // namespace derivean::world
