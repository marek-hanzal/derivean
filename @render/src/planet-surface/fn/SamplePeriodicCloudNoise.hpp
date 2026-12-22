#pragma once

#include "planet-surface/schema/PeriodicNoiseLattice.hpp"

namespace derivean::render::world {

// Builds a seamlessly tileable 3D noise lattice of the given integer period using salted PCG hashes
// (Perlin 2002; Worley 1996; Jarzynski & Olano 2020 — see docs/credits.md).
[[nodiscard]] PeriodicNoiseLattice buildPeriodicNoiseLattice(int periodCells);

[[nodiscard]] float samplePeriodicLatticeWorley(const PeriodicNoiseLattice& lattice, float normalizedX,
                                                float normalizedY, float normalizedZ) noexcept;

[[nodiscard]] float samplePeriodicLatticePerlin(const PeriodicNoiseLattice& lattice, float normalizedX,
                                                float normalizedY, float normalizedZ) noexcept;

[[nodiscard]] float sampleWorleyThreeOctaves(float normalizedX, float normalizedY, float normalizedZ,
                                             const PeriodicNoiseLattice& octaveLow,
                                             const PeriodicNoiseLattice& octaveMiddle,
                                             const PeriodicNoiseLattice& octaveHigh) noexcept;

[[nodiscard]] float samplePerlinThreeOctaves(float normalizedX, float normalizedY, float normalizedZ,
                                             const PeriodicNoiseLattice& octaveLow,
                                             const PeriodicNoiseLattice& octaveMiddle,
                                             const PeriodicNoiseLattice& octaveHigh,
                                             float contrastScale = 1.15f) noexcept;

} // namespace derivean::render::world
