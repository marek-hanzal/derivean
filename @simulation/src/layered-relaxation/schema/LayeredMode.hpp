#pragma once

namespace derivean::simulation::planet {

// Dimensionless coefficients for fixed wave number and reference layer thickness.
struct LayeredMode {
    double freeDenominator{};
    double mixedDenominator{};
    double rigidDenominator{};
    double freeUpper{};
    double mixedUpper{};
    double rigidUpper{};
    double freeBasal{};
    double mixedBasal{};
    double mixedBasalExcess{};
};

} // namespace derivean::simulation::planet
