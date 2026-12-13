#pragma once

namespace derivean::simulation::planet {

struct CirculationLayer {
    double halfThicknessMeters{};
    double midpointRadiusMeters{};
    double lateralHeightMeters{};
    double lateralShearLengthMeters{};
    double innerQuarterAreaSquareMeters{};
    double radialShearLengthMeters{};
};

} // namespace derivean::simulation::planet
