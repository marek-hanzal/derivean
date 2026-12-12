#pragma once

#include "interior/schema/MantleShell.hpp"

namespace derivean::simulation::magma {

// The reference pressure gradient supports the volume mean. The local
// material accelerates according to its own mass. Density already includes
// thermal expansion and melting, so no additional temperature correction applies.
[[nodiscard]] inline double outwardBuoyancy(const interior::MantleShell& shell, double localDensity,
                                            double meanDensity) noexcept {
    return shell.gravityMetersPerSecondSquared * (meanDensity - localDensity) / localDensity;
}
} // namespace derivean::simulation::magma
