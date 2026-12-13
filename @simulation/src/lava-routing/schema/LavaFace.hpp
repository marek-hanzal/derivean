#pragma once

namespace derivean::simulation::planet {

struct LavaFace {
    double receivingHeightMeters{};
    double velocityMetersPerSecond{};
    double fluxSquareMetersPerSecond{};
};

} // namespace derivean::simulation::planet
