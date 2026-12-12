#include "SimulationTestSupport.hpp"
#include "formation/fn/BuildPreImpactState.hpp"
#include "impact/fn/MergerEnergy.hpp"

#include "impact/fn/ProjectHeating.hpp"

#include <array>
#include <cmath>
#include <numbers>

namespace derivean::simulation::test {

int runImpactTests() {
    int failures = 0;
    auto history = formation::buildPreImpactState(42, 5.9722e24);
    const auto budget = history ? impact::mergerEnergy(*history) : std::nullopt;
    if (!budget) {
        requireSimulationCondition(failures, false, "Seed 42 merger at mutual escape speed");
        return failures;
    }
    // Independent binding energies and scipy.special.eval_legendre. Allow
    // 1e-13 relative for subtracting binding energies of comparable size.
    requireSimulationNear(failures, "Available mechanical energy", budget->releasedEnergyJoules, 1.1903339538524752e31,
                          1.2e18, "J");
    requireSimulationNear(failures, "Mantle gain", budget->mantleEnergyGainJoules, 7.426527441069296e30, 8e17, "J");
    requireSimulationNear(failures, "Metal gain", budget->coreEnergyGainJoules, 1.7296275775515193e30, 2e17, "J");
    // Difference of four independent DOP853 integrals, 25 and 50 km step ceilings.
    requireSimulationNear(failures, "Reversible mantle work", budget->mantleCompressionJoules, 4.7955286e29, 2e24, "J");
    requireSimulationNear(failures, "Inherited potential enthalpy", budget->inheritedEnthalpyJoulesPerKilogram,
                          925867.706701233, 1e-6, "J/kg");
    const double accounted = budget->mantleHeatingJoules + budget->mantleCompressionJoules +
                             budget->coreEnergyGainJoules + budget->unassignedEnergyJoules;
    requireSimulationNear(failures, "Contact closure", accounted / budget->releasedEnergyJoules, 1.0, 1e-14,
                          "relative");
    history->angleRadians = std::numbers::pi / 6;
    const auto steep = impact::mergerEnergy(*history);
    history->angleRadians = std::numbers::pi / 3;
    const auto shallow = impact::mergerEnergy(*history);
    history->angleRadians += 1e-6;
    requireSimulationCondition(failures,
                               steep && shallow && steep->mantleHeatingJoules > budget->mantleHeatingJoules &&
                                   shallow->mantleHeatingJoules < budget->mantleHeatingJoules &&
                                   !impact::mergerEnergy(*history),
                               "Impact angle controls heating inside the fitted band");
    history->angleRadians = std::numbers::pi / 4;
    history->kineticEnergyJoules *= 2.0;
    requireSimulationCondition(failures, !impact::mergerEnergy(*history), "Reject a non-parabolic encounter");
    // Positive octant. The mean normal is (1/2,1/2,1/2) and the mean of xy is 2/(3 pi).
    constexpr double quarterTurn = std::numbers::pi / 2;
    constexpr double octantMoment = quarterTurn / 2;
    const std::array<math::Vector3Double, 3> octant{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
    const double component = 1.0 / std::sqrt(3.0);
    const auto moments = impact::polygonMoments(octant, {octantMoment, octantMoment, octantMoment}, quarterTurn,
                                                {component, component, component});
    const auto shell = impact::shellHeating(std::numbers::pi / 6, 0.6, 0.9);
    const auto other = impact::shellHeating(std::numbers::pi / 4, 0.6, 0.9);
    const auto grazing = impact::shellHeating(std::numbers::pi / 3, 0.6, 0.9);
    const auto between = impact::shellHeating(7 * std::numbers::pi / 24, 0.6, 0.9);
    if (!moments || !shell || !other || !grazing || !between) {
        requireSimulationCondition(failures, false, "Octant and finite radial intervals");
        return failures;
    }
    requireSimulationNear(failures, "Octant mean cosine", moments->linear, std::sqrt(3.0) / 2, 1e-14, "1");
    requireSimulationNear(failures, "Octant second moment", moments->quadratic, 2 / std::numbers::pi, 1e-14, "1");
    // Adaptive quadrature with volume weight over r/R = 0.6 to 0.9.
    // The source coefficients cancel to about three decimal places.
    requireSimulationNear(failures, "30 degree shell mean", shell->constant, 0.78402727789478, 1e-12, "1");
    requireSimulationNear(failures, "30 degree first moment", shell->linear, 0.41223918210524, 1e-12, "1");
    requireSimulationNear(failures, "45 degree second moment", other->quadratic, 0.23870451491228, 1e-12, "1");
    requireSimulationNear(failures, "60 degree shell mean", grazing->constant, 0.59593042140352, 1e-12, "1");
    requireSimulationNear(failures, "Angular interpolation", impact::heatingWeight(*between, *moments),
                          0.5 * (impact::heatingWeight(*other, *moments) + impact::heatingWeight(*grazing, *moments)),
                          1e-12, "1");
    requireSimulationCondition(failures,
                               !impact::shellHeating(0.6, 0.6, 0.6) && !impact::shellHeating(0.6, 0.6, 1.1) &&
                                   !impact::polygonMoments({}, {}, 0, {}),
                               "Reject empty and out-of-sphere volumes");
    return failures;
}

} // namespace derivean::simulation::test
