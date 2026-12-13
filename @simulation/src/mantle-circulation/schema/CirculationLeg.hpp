#pragma once

namespace derivean::simulation::planet {

// Pressure change along the leg at signed volume rate Q is H - R Q - K Q |Q|.
struct CirculationLeg {
    double buoyancyHeadPascals{};
    double viscousPascalsPerVolumeRate{};
    double inertialPascalsPerSquaredVolumeRate{};
};

} // namespace derivean::simulation::planet
