#pragma once

namespace derivean::simulation::connectedLiquidColumns {

struct ConnectedLiquidColumnGeometry {
    double columnAreaSquareMeters;
    double passageAreaSquareMeters;
    double passageLengthMeters;
    double passageTopMeters;
    double densityKilogramsPerCubicMeter;
    double gravityMetersPerSecondSquared;
};

} // namespace derivean::simulation::connectedLiquidColumns
