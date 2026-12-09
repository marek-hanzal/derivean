#pragma once

namespace derivean::simulation::hydraulicStartup {

struct HydraulicStartupReadings {
    double volumeFlowCubicMetersPerSecond;
    double transportedVolumeCubicMeters;
    double kineticEnergyJoules;
    double viscousHeatJoules;
};

} // namespace derivean::simulation::hydraulicStartup
