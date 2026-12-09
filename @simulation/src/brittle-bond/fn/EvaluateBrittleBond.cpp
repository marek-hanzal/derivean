#include "brittle-bond/fn/EvaluateBrittleBond.hpp"

#include <cmath>

namespace derivean::simulation::brittleBond {

std::optional<BrittleBondResponse> evaluateBrittleBond(
    double normalStressPascals, double youngModulusPascals, double gaugeLengthMeters,
    double contactAreaSquareMeters, double singleFaceEnergyJoulesPerSquareMeter) noexcept {
    const auto positiveFinite = [](double value) { return value > 0.0 && std::isfinite(value); };
    if (!std::isfinite(normalStressPascals) || !positiveFinite(youngModulusPascals) ||
        !positiveFinite(gaugeLengthMeters) || !positiveFinite(contactAreaSquareMeters) ||
        !positiveFinite(singleFaceEnergyJoulesPerSquareMeter)) {
        return std::nullopt;
    }
    const double elasticEnergy = 0.5 * (normalStressPascals / youngModulusPascals) *
        normalStressPascals * gaugeLengthMeters * contactAreaSquareMeters;
    // The projected plane creates two material surfaces. See the brittle fracture credits.
    const double separationCost = 2.0 * singleFaceEnergyJoulesPerSquareMeter * contactAreaSquareMeters;
    if (!std::isfinite(elasticEnergy) || !positiveFinite(separationCost)) return std::nullopt;
    const bool broken = normalStressPascals > 0.0 && elasticEnergy >= separationCost;
    return BrittleBondResponse{normalStressPascals, elasticEnergy, broken ? 0.0 : elasticEnergy,
        separationCost, broken ? separationCost : 0.0, broken ? elasticEnergy - separationCost : 0.0, broken};
}

} // namespace derivean::simulation::brittleBond
