#pragma once

namespace derivean::simulation::test {

// Controlled A/B verification suite for Milestone 5 Slice B2 mechanical biotic geomorphology:
// fluvial root cohesion & canopy attenuation + top-down soil stripping, Raupach/Okin aeolian vegetation stabilization,
// and Gabet/Roering aerobic-fauna bioturbation nonlinear soil creep with < 1e-13 conservation and 1T == 4T parity.
[[nodiscard]] int runColumnBioticGeomorphologyTests();

} // namespace derivean::simulation::test
