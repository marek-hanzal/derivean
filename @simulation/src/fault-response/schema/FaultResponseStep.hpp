#pragma once

#include "fault-response/schema/FaultResponse.hpp"

namespace derivean::simulation::planet {

struct FaultResponseStep {
    FaultResponse response{};
    // Elastic energy released at rupture or unclamping plus sliding work.
    // Excludes bulk relaxation. No heat or material transfer is booked here.
    double releasedEnergyJoulesPerSquareMeter{};
    // First loss of cohesion only. Simultaneous thresholds can set both.
    bool tensileFailure{};
    bool shearFailure{};
    // End of the closed trial before rupture or friction. Positive normal
    // means tension, excluding the externally prescribed confinement.
    double trialNormalStressPascals{};
    double trialShearStressPascals{};
    // Elapsed fraction of this interval at first failure. Read only when
    // tensileFailure or shearFailure is set. Zero includes initial overload.
    double failureFraction{};
};

} // namespace derivean::simulation::planet
