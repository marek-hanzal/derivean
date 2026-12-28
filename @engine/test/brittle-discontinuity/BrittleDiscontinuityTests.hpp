#pragma once

namespace derivean::engine::test {

// Verifies Okada (1985) analytical displacement & far-field decay, 3D dipping-plane cut, < 1e-9 m cross-tile seam
// continuity across an oblique 50 km shear discontinuity, Biot (1961) folding, cross-cutting intrusions, and
// Ladeira & Price (1981) joint cleavage scaling.
[[nodiscard]] bool checkBrittleDiscontinuity();

} // namespace derivean::engine::test
