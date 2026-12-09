#pragma once

namespace derivean::simulation::thermalFractureRelease {

struct ThermalFractureRelease {
    bool openedThroughSkin = false;
    double peakTensionAfterPascals = 0.0;
    double axialForceAfterNewtonsPerMeter = 0.0;
    double restraintEnergyAfterJoules = 0.0;
    double newSurfaceEnergyJoules = 0.0;
    double unallocatedReleaseJoules = 0.0;
};

} // namespace derivean::simulation::thermalFractureRelease
