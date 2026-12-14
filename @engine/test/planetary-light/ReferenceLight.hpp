#pragma once
#include "planetary-light/schema/PlanetaryLight.hpp"
#include "sample-time/schema/ExactSeconds.hpp"

namespace derivean::engine::test {
// For the held ancient ellipse and the first few seconds around the December solstice.
[[nodiscard]] planetaryLight::PlanetaryLight referenceLight(const simulation::time::ExactSeconds& elapsedSeconds);
} // namespace derivean::engine::test
