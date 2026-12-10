#include "post-impact-pressure-phase/fn/ComputePostImpactPressurePhase.hpp"

#include "phase-change/constant/DryPeridotitePhaseChange.hpp"

#include <cmath>

namespace derivean::simulation::postImpact {

std::optional<phaseChange::PhaseChangeProperties> computePostImpactPressurePhase(double pressurePascals) noexcept {
    // Monteux, Andrault & Samuel (2016), equations (10)–(13), F-peridotitic model.
    constexpr double branchPressurePascals = 20.0e9;
    constexpr double maximumPressurePascals = 140.0e9;
    if (!(pressurePascals >= 0.0 && pressurePascals <= maximumPressurePascals)) {
        return std::nullopt;
    }
    const auto meltingTemperature = [pressurePascals](double kelvin, double pressureScalePascals, double exponent) {
        return kelvin * std::pow(1.0 + pressurePascals / pressureScalePascals, 1.0 / exponent);
    };
    auto phase = phaseChange::dryPeridotitePhaseChange;
    if (pressurePascals <= branchPressurePascals) {
        phase.solidusKelvin = meltingTemperature(1661.2, 1.336e9, 7.437);
        phase.liquidusKelvin = meltingTemperature(1982.1, 6.594e9, 5.374);
    } else {
        phase.solidusKelvin = meltingTemperature(2081.8, 101.69e9, 1.226);
        phase.liquidusKelvin = meltingTemperature(78.74, 4.054e6, 2.44);
    }
    return phase;
}

} // namespace derivean::simulation::postImpact
