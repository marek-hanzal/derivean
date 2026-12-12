#pragma once

#include <optional>

namespace derivean::simulation::rheology {

struct SilicateResponse {
    std::optional<double> liquidViscosityPascalSeconds{};
    std::optional<double> effectiveViscosityPascalSeconds{};
    std::optional<double> shearStressPascals{};
    // Consistency expressed at the 1/s reference rate, independent of the actual rate.
    std::optional<double> suspensionReferenceViscosityPascalSeconds{};
    std::optional<double> suspensionFlowIndex{};
    std::optional<double> creepViscosityUpperBoundPascalSeconds{};
    bool extrapolatedLiquidViscosity = false;
};

} // namespace derivean::simulation::rheology
