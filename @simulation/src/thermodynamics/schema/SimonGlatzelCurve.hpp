#pragma once

namespace derivean::simulation::thermodynamics {
// Simon and Glatzel (1929), docs/credits.md#universal-multi-material-equation-of-state.
struct SimonGlatzelCurve {
    double referenceTemperatureKelvin = 0.0;
    double pressureScalePascals = 0.0;
    double exponent = 0.0;
};
} // namespace derivean::simulation::thermodynamics
