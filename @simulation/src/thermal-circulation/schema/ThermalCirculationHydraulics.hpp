#pragma once

namespace derivean::simulation::thermalCirculation {

struct ThermalCirculationHydraulics {
    double channelAreaSquareMeters;
    double massKilograms;
    double initialDrivingPressurePascals;
    double inertanceKilogramsPerMeterToTheFourth;
    double resistancePascalSecondsPerCubicMeter;
};

} // namespace derivean::simulation::thermalCirculation
