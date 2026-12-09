#pragma once

#include "settling-enthalpy/fn/EvaluateSettlingRegion.hpp"

namespace derivean::simulation::settlingEnthalpy {

[[nodiscard]] inline std::optional<SettlingRegion> evaluateClosedSettlingSphere(
    CoupledSettlingConfiguration configuration, double elapsedSeconds, std::optional<std::uint64_t> seed = std::nullopt
) {
    configuration.initialInnerTemperatureKelvin = configuration.initialOuterTemperatureKelvin;
    return evaluateSettlingRegion(configuration, elapsedSeconds, 0U, seed);
}

} // namespace derivean::simulation::settlingEnthalpy
