#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::simulation {

// Compact 32-byte 48-bit double-single scratch state per SCVT cell for GPU Chebyshev mantle diffusion.
struct PlanetMantleDiffusionState {
    // x = upper mantle high, y = upper mantle low, z = lower mantle high, w = lower mantle low.
    glm::vec4 upperAndLowerDoubleSingle{0.0f, 0.0f, 0.0f, 0.0f};
    // x = broad inhibition high, y = broad inhibition low, z = reserved, w = reserved.
    glm::vec4 broadDoubleSingleAndReserved{0.0f, 0.0f, 0.0f, 0.0f};
};

} // namespace derivean::render::simulation
