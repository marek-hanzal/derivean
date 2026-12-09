#pragma once

namespace derivean::simulation::connectedLiquidColumns {

struct ConnectedLiquidColumnState {
    double leftVolumeCubicMeters;
    double rightVolumeCubicMeters;
    double leftToRightFlowCubicMetersPerSecond;
    double accumulatedHeatJoules = 0.0;
};

} // namespace derivean::simulation::connectedLiquidColumns
