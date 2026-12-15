#pragma once

namespace derivean::simulation::motion::accuracy {
// Smaller opposing normal speed divided by the span across one contact patch (docs/planet-adaptation.md).
inline constexpr double maximumRelativeOpposingSpeed = 0.001;
} // namespace derivean::simulation::motion::accuracy
