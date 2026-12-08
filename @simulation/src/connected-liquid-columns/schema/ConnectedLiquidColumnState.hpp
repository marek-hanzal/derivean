#pragma once

namespace derivean::simulation::connectedLiquidColumns {

struct ConnectedLiquidColumnState {
    double leftVolumeCubicMeters;
    double rightVolumeCubicMeters;
    double leftToRightFlowCubicMetersPerSecond;
};

} // namespace derivean::simulation::connectedLiquidColumns
