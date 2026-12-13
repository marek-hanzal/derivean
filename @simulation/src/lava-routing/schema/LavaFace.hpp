#pragma once

namespace derivean::simulation::planet {

struct LavaFace {
    double receivingHeightMeters{};
    double velocityMetersPerSecond{};
    double fluxSquareMetersPerSecond{};
    double widthScale{1.};
    double distanceScale{1.};
    bool transverse{};
};

} // namespace derivean::simulation::planet
