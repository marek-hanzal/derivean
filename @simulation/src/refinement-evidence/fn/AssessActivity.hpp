#pragma once
#include "matter-range/schema/RangeRequest.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "refinement-evidence/schema/ActivityAssessment.hpp"
#include "refinement-evidence/schema/ActivityEvidence.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <expected>
#include <optional>
#include <span>
#include <string>

namespace derivean::simulation::refinement {
[[nodiscard]] std::expected<ActivityAssessment, std::string> assessActivity(std::span<const ActivityEvidence> evidence);

// Physical error must bound the represented signal on the law's entire support.
[[nodiscard]] std::expected<ActivityEvidence, std::string>
readMaterialActivity(const world::MatterView& view, world::SpaceBox region, world::RangeRequest request,
                     std::optional<double> maximumRepresentationError);
} // namespace derivean::simulation::refinement
