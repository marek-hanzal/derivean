#pragma once

namespace derivean::simulation::parallelThermoelasticStrips {

struct ParallelThermoelasticStripLoad {
    double sharedSolidDepthMeters = 0.0;
    double compatibleStrain = 0.0;
    double firstStressPascals = 0.0;
    double firstForcePerWidthNewtonsPerMeter = 0.0;
    double elasticEnergyJoulesPerSquareMeter = 0.0;

    bool operator==(const ParallelThermoelasticStripLoad&) const noexcept = default;
};

} // namespace derivean::simulation::parallelThermoelasticStrips
