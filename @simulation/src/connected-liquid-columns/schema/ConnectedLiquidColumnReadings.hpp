#pragma once

namespace derivean::simulation::connectedLiquidColumns {

struct ConnectedLiquidColumnReadings {
    double leftSurfaceHeightMeters;
    double rightSurfaceHeightMeters;
    double hydrostaticHeadPressurePascals;
    double totalMassKilograms;
    double gravitationalEnergyJoules;
    double kineticEnergyJoules;
    double undampedPeriodSeconds;
    double viscousPowerWatts;
};

} // namespace derivean::simulation::connectedLiquidColumns
