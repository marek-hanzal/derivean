#pragma once
#include "refinement-evidence/schema/ActivitySource.hpp"
#include <optional>

namespace derivean::simulation::refinement {
// Bounds on the maximum of one law-owned signal over its declared support and interval.
struct ActivityEvidence {
    ActivitySource source;
    double strictThreshold;
    std::optional<double> maximumLower;
    std::optional<double> maximumUpper;
};
} // namespace derivean::simulation::refinement
