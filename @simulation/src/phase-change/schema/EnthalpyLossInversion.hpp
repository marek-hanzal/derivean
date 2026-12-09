#pragma once

namespace derivean::simulation::phaseChange {

struct EnthalpyLossInversion {
    double dropAtLiquidusKelvin;
    double latentAtLiquidusKelvin;
    double latentAtSolidusKelvin;
    double lossAtLiquidusKelvin;
    double lossAtSolidusKelvin;
    double mushyHeatCapacityRatio;
};

} // namespace derivean::simulation::phaseChange
