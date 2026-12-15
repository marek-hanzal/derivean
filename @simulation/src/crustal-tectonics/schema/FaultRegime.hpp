#pragma once

#include <cstdint>

namespace derivean::simulation::crustalTectonics {

// Anderson (1905) brittle fault classification derived from the 2D lithospheric horizontal strain-rate tensor
// and Byerlee (1978) Mohr-Coulomb yield criterion.
enum class FaultRegime : std::uint8_t {
    none = 0U,
    thrust = 1U,
    normal = 2U,
    strikeSlip = 3U,
};

} // namespace derivean::simulation::crustalTectonics
