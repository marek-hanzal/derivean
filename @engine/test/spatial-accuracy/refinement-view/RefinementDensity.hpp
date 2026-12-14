#pragma once

#include "../ProfileRepresentation.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "refinement-evidence/schema/ActivityAssessment.hpp"
#include "refinement-evidence/schema/ActivityEvidence.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <array>
#include <optional>

namespace derivean::engine::test::spatialAccuracy::refinementView {
inline constexpr std::array coarseCoordinatesMeters{0.0, 0.25, 0.5, 0.75, 1.0};
inline constexpr std::array peakPositionsMeters{0.31, 0.35, 0.41, 0.58, 0.62, 0.68};
inline constexpr std::array densityTolerances{0.125, 0.25, 0.5, 2.5};
inline constexpr double referenceAllowance = 1e-10;

struct DensityEvidence {
    simulation::refinement::ActivityAssessment assessment;
    simulation::refinement::ActivityEvidence bounds;
};

[[nodiscard]] world::MatterView densityFixture(std::optional<double> peakMeters);
[[nodiscard]] double densityReading(const world::MatterView& source, double coordinateMeters);
[[nodiscard]] world::SpaceBox densityTrace(double lowerMeters, double upperMeters);
[[nodiscard]] ProfileLinear densityReference(std::optional<double> peakMeters);
[[nodiscard]] DensityEvidence densityEvidence(const world::MatterView& source, double tolerance,
                                              std::optional<double> witnessOnly = std::nullopt);
} // namespace derivean::engine::test::spatialAccuracy::refinementView
