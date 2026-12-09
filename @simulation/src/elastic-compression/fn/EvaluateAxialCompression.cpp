#include "elastic-compression/fn/EvaluateAxialCompression.hpp"

#include <cmath>

namespace derivean::simulation::elasticCompression {

std::optional<AxialCompressionResponse> evaluateAxialCompression(AxialCompressionInput input) noexcept {
    if (!std::isfinite(input.unloadedLengthMeters) || input.unloadedLengthMeters <= 0.0 ||
        !std::isfinite(input.crossSectionSquareMeters) || input.crossSectionSquareMeters <= 0.0 ||
        !std::isfinite(input.youngModulusPascals) || input.youngModulusPascals <= 0.0 ||
        !std::isfinite(input.compressiveForceNewtons) || input.compressiveForceNewtons < 0.0) {
        return std::nullopt;
    }

    const double stressPascals = input.compressiveForceNewtons / input.crossSectionSquareMeters;
    const double strain = stressPascals / input.youngModulusPascals;
    if (!std::isfinite(strain) || strain >= 1.0) {
        return std::nullopt;
    }
    const double shorteningMeters = input.unloadedLengthMeters * strain;
    const double elasticEnergyJoules = (input.compressiveForceNewtons * 0.5) * shorteningMeters;
    if (!std::isfinite(elasticEnergyJoules)) {
        return std::nullopt;
    }
    return AxialCompressionResponse{stressPascals, strain, shorteningMeters, elasticEnergyJoules};
}

} // namespace derivean::simulation::elasticCompression
