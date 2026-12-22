#pragma once

#include "crustal-impacts/schema/BolideAtmosphericEntryResult.hpp"
#include "crustal-impacts/schema/BolideAtmosphericScreeningContext.hpp"

#include <cmath>

namespace derivean::simulation::crustalImpacts::detail {

template <typename SurvivalPredicate>
[[nodiscard]] inline double bisectLogarithmicSurvivalBoundary(double lowerDiameterMeters, double upperDiameterMeters,
                                                              bool returnUpperPassingBound,
                                                              SurvivalPredicate&& survivesPredicate) noexcept {
    double lowerLogarithm = std::log(lowerDiameterMeters);
    double upperLogarithm = std::log(upperDiameterMeters);
    for (int iteration = 0; iteration < 32; ++iteration) {
        const double midpointLogarithm = 0.5 * (lowerLogarithm + upperLogarithm);
        if (survivesPredicate(std::exp(midpointLogarithm)) == returnUpperPassingBound) {
            upperLogarithm = midpointLogarithm;
        } else {
            lowerLogarithm = midpointLogarithm;
        }
    }
    return std::exp(returnUpperPassingBound ? upperLogarithm : lowerLogarithm);
}

[[nodiscard]] BolideAtmosphericEntryResult evaluateScreeningEntryAtDiameter(
    const BolideAtmosphericScreeningContext& context, double diameterMeters) noexcept;

[[nodiscard]] bool doesBolideSurviveToCrater(const BolideAtmosphericScreeningContext& context,
                                             double diameterMeters) noexcept;

[[nodiscard]] double evaluateFragmentedRegimeSurvivingSpan(const BolideAtmosphericScreeningContext& context,
                                                           double fragmentedSearchLower, double maximumDiameterMeters,
                                                           double intactBreakupBoundaryDiameter,
                                                           double yieldStrengthPascals) noexcept;

} // namespace derivean::simulation::crustalImpacts::detail
