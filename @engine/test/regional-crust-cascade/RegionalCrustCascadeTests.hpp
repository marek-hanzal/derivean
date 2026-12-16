#pragma once

namespace derivean::engine::test {

// Verifies the two-stage regional continuum crust cascade (65.5 km @ 256 m Stage A -> 4.1 km @ 16 m Stage B):
// flat zero-perturbation short-circuit, FaultRegime invariance, strict Roering finite-volume mass conservation,
// seamless Stage A / Stage B / cube-face tile boundaries, bitwise 1T==4T determinism & camera-route independence,
// cold solve & cache-hit performance budgets, and exact 0.000000 m cross-system unity.
[[nodiscard]] bool checkRegionalCrustCascade();

} // namespace derivean::engine::test
