#pragma once

#include "relief-profile/schema/ReliefChange.hpp"

#include <optional>

namespace derivean::simulation::planet {

struct ReliefProfile {
    double surfaceHeightMeters{};
    // Positive outwards from the reference interface. A deeper root has a negative displacement.
    double basalDisplacementMeters{};
    double thicknessMeters{};
    double surfaceDensityKilogramsPerCubicMeter{};
    double basalDensityKilogramsPerCubicMeter{};
    double compensationRadiusMeters{};
    double pressureAnomalyPascals{};
    // Same upper stock with the base at its reference radius.
    double uncompensatedHeightMeters{};
    std::optional<ReliefChange> change;
};

} // namespace derivean::simulation::planet
