#pragma once

#include "damped-oscillator/schema/DampedOscillatorState.hpp"

#include <optional>

namespace derivean::simulation::dampedOscillator {

// Solve displacement'' + dampingRate * displacement' + naturalFrequency² * displacement = 0.
[[nodiscard]] std::optional<DampedOscillatorState> advanceDampedOscillator(DampedOscillatorState state,
                                                                           double naturalFrequencyRadiansPerSecond,
                                                                           double dampingRatePerSecond,
                                                                           double stepSeconds) noexcept;

} // namespace derivean::simulation::dampedOscillator
