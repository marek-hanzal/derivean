#pragma once

namespace derivean::simulation::coupledBrittleSection {

struct CoupledBrittleSection {
    double axialStiffnessNewtonsPerMeter;
    double shearStiffnessNewtonsPerMeter;
    double separationWorkJoules;
};

} // namespace derivean::simulation::coupledBrittleSection
