#pragma once

namespace derivean::simulation::connectedLiquidColumns {

struct ConnectedLiquidColumnGeometry {
    double columnAreaSquareMeters;
    double passageAreaSquareMeters;
    double passageLengthMeters;
    double passageTopMeters;
    double densityKilogramsPerCubicMeter;
    double gravityMetersPerSecondSquared;
    double passageDynamicViscosityPascalSeconds = 0.0;
};

} // namespace derivean::simulation::connectedLiquidColumns
