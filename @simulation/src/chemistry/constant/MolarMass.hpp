#pragma once

#include "chemistry/schema/ElementMasses.hpp"

namespace derivean::simulation::chemistry {

// CIAAW 2024 abridged weights, in Element order. See docs/credits.md.
inline constexpr std::array kilogramsPerMole{0.001008, 0.012011, 0.014007, 0.015999, 0.018998, 0.022990, 0.024305,
                                             0.026982, 0.028085, 0.030974, 0.03206,  0.03545,  0.039098, 0.040078,
                                             0.047867, 0.050942, 0.051996, 0.054938, 0.055845, 0.058933, 0.058693,
                                             0.063546, 0.06538,  0.23204,  0.23803};
static_assert(kilogramsPerMole.size() == elementCount);

inline constexpr double milligramsPerMoleOfOxygenAtoms = kilogramsPerMole[oxygen] * 1.e6;

} // namespace derivean::simulation::chemistry
