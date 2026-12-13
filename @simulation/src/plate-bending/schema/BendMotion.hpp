#pragma once

namespace derivean::simulation::planet {

struct BendMotion {
    double advanceMeters{};
    double engagedThicknessMeters{};
    double failureDepthMeters{};
    double resistanceNewtonsPerMeter{};
};

} // namespace derivean::simulation::planet
