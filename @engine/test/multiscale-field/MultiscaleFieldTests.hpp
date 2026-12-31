#pragma once

namespace derivean::engine::test {

// Verifies Regional -> Meso -> Site multiscale pure functions: bitwise determinism, pole-free smoothness, zero-mean
// parent cell elevation conservation, deep-water attenuation, and genuine 100 km intra-cell archetype diversity.
[[nodiscard]] bool checkMultiscaleField();

} // namespace derivean::engine::test
