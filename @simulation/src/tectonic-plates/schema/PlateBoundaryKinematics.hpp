#pragma once

#include "tectonic-plates/schema/PlateBoundaryKind.hpp"

namespace derivean::simulation::tectonicPlates {

struct PlateBoundaryKinematics {
    PlateBoundaryKind boundaryKind = PlateBoundaryKind::Interior;
    double normalConvergenceMetersPerSecond = 0.0;
    double tangentialSlipMetersPerSecond = 0.0;
};

} // namespace derivean::simulation::tectonicPlates
