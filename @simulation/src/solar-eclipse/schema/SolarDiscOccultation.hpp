#pragma once

#include "math/schema/Vector3Double.hpp"

namespace derivean::simulation::astronomy {

enum class SolarDiscOccultationKind { None, Partial, Annular, Total };

struct SolarDiscOccultation {
    math::Vector3Double sunDirectionUnit{};
    double solarAngularRadiusRadians = 0.0;
    double obscuredSolarDiscFraction = 0.0;
    SolarDiscOccultationKind kind = SolarDiscOccultationKind::None;
};

} // namespace derivean::simulation::astronomy
