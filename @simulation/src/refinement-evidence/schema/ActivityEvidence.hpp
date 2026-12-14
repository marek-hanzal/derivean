#pragma once
#include "refinement-evidence/schema/ActivityAssessment.hpp"
#include "refinement-evidence/schema/ActivitySource.hpp"
#include <optional>
#include <string>

namespace derivean::simulation::refinement {
// Bounds on the maximum of one law-owned signal over its declared support and interval.
struct ActivityEvidence {
    ActivitySource source;
    double strictThreshold;
    std::optional<double> maximumLower{};
    std::optional<double> maximumUpper{};
    ActivityAssessment strictAssessment = ActivityAssessment::unresolved;
    std::string reason{};
};
} // namespace derivean::simulation::refinement
