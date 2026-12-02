#pragma once

namespace derivean::sim {

struct AirColumnGas {
    // Standard-pressure N₂–O₂ column for a manually constructed atmosphere.
    // Evolved worlds obtain all dry weights through airColumnGas().
    static constexpr double StandardColumnPressurePa = 101325.0;
    static constexpr double StandardOxygenMassFraction = (StandardColumnPressurePa - 0.78e5) / StandardColumnPressurePa;
    static const double StandardDryColumnKgM2;

    double dryKgM2{StandardDryColumnKgM2};
    double dryGasConstantJkgK{8.31446261815324 *
        ((1.0 - StandardOxygenMassFraction) / 0.028014 + StandardOxygenMassFraction / 0.031998)};
    double carbonMassFraction{}; // CO₂ among dry gases
    double oxygenMassFraction{StandardOxygenMassFraction};
};

} // namespace derivean::sim
