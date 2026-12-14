#pragma once
#include "planetary-light/schema/Sample.hpp"
#include <expected>
#include <string>

namespace derivean::engine::planetaryLight {
[[nodiscard]] std::expected<Sample, std::string> evaluate(const planetRun::Revision& revision);

// For a physical instant inside an interval. This carries no claim of a committed boundary.
[[nodiscard]] std::expected<PlanetaryLight, std::string> evaluateAt(
    const simulation::time::ExactSeconds& elapsedSeconds);
} // namespace derivean::engine::planetaryLight
