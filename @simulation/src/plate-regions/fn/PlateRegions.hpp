#pragma once

#include "plate-survey/schema/PlateSurvey.hpp"

namespace derivean::simulation::planet {

// Recompute instantaneous surface labels from the admitted motion. No marker index is needed.
// Invalid topology or measurements leave every label unchanged.
[[nodiscard]] bool identifyPlateRegions(PlateSurvey& survey);

} // namespace derivean::simulation::planet
