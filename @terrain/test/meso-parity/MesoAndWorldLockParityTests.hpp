#pragma once

namespace derivean::terrain::test {

// Verifies Deep Review #849 terrain math, world-lock invariance, Lipschitz SDF bounds, Meso recipe bias/seams, and
// planetary Meso seed-grid continuity across -80 m seabed depth.
[[nodiscard]] bool checkMesoAndWorldLockParity();

} // namespace derivean::terrain::test
