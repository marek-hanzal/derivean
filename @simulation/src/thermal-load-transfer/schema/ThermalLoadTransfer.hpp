#pragma once

namespace derivean::simulation::thermalLoadTransfer {

struct ThermalLoadTransfer {
    bool weakStripOpens = false;
    double weakAxialForceAfterNewtons = 0.0;
    double neighborAxialForceBeforeNewtons = 0.0;
    double neighborAxialForceAfterNewtons = 0.0;
    double neighborPeakTensionBeforePascals = 0.0;
    double neighborPeakTensionAfterPascals = 0.0;
    double elasticEnergyBeforeJoules = 0.0;
    double elasticEnergyAfterJoules = 0.0;
    double newSurfaceEnergyJoules = 0.0;
    double unallocatedReleaseJoules = 0.0;
};

} // namespace derivean::simulation::thermalLoadTransfer
