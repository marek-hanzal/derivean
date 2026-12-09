#pragma once

namespace derivean::simulation::unilateralStripContact {

struct UnilateralStripContact {
    double totalGapMeters = 0.0;
    double contactCompressionNewtons = 0.0;
    double neighborAxialForceNewtons = 0.0;
    double axialEndForceNewtons = 0.0;
    double elasticEnergyJoules = 0.0;
};

} // namespace derivean::simulation::unilateralStripContact
