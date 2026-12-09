#pragma once

namespace derivean::simulation::astronomy {

// Area ratio in a pinhole projection centered on the Moon. The phase cosine is
// the cosine of the angle between the Sun and the observer, as seen from the Moon.
[[nodiscard]] double computeIlluminatedLunarDiscFraction(double phaseCosine, double sineAngularRadius) noexcept;

} // namespace derivean::simulation::astronomy
