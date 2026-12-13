#pragma once

namespace derivean::simulation::planet {

enum class NormalStock { Upper, Basal };

// Dimensionless coefficients for fixed wave number and reference layer thickness.
struct LayeredMode {
    double basalShare{};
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
