#pragma once
#include "refinement-evidence/schema/ActivitySource.hpp"
#include <optional>
#include <string>

namespace derivean::simulation::refinement {
struct AccuracyEvidence {
    ActivitySource source;
    std::optional<double> absoluteError;
    bool refinementAvailable;
    std::string reason;
};
} // namespace derivean::simulation::refinement
