#include "post-impact-convective-step/fn/ExchangePostImpactConvectiveFace.hpp"

#include "mixture-radial-cooling/fn/EquilibrateCoolingShell.hpp"
#include "thermal-convection/fn/SuperadiabaticTemperatureDifference.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace derivean::simulation::postImpact {

bool exchangePostImpactConvectiveFace(const mixtureCooling::MixtureEnthalpyTable& table,
                                      const mixtureRadialCooling::MixtureCoolingShell& outerGeometry,
                                      const mixtureRadialCooling::MixtureCoolingShell& innerGeometry,
                                      mixtureRadialCooling::CompactMixtureCoolingShell& outer,
                                      mixtureRadialCooling::CompactMixtureCoolingShell& inner,
                                      std::array<double, 2> referenceEnthalpies, double stepSeconds) noexcept {
    const double ratio = outerGeometry.inwardAdiabaticTemperatureRiseRatio;
    const double conductance = outer.inwardConvectiveConductanceWattsPerSquareMeterKelvin * stepSeconds;
    const auto gap = [&](const auto& outerPhase, const auto& innerPhase) {
        return thermalConvection::superadiabaticTemperatureDifferenceKelvin(outerPhase.temperatureKelvin,
                                                                            innerPhase.temperatureKelvin, ratio);
    };
    const double initialGap = gap(outer.equilibrium, inner.equilibrium);
    if (conductance == 0.0 || initialGap <= 0.0) {
        return true;
    }
    const double available = referenceEnthalpies[1] + inner.enthalpyChangeJoulesPerSquareMeter;
    if (!std::isfinite(conductance) || conductance < 0.0 || !(available > 0.0)) {
        return false;
    }
    const double limit = std::min(available, conductance * initialGap);

    const auto equilibrate = [&](double transfer) {
        return std::array{
            mixtureRadialCooling::equilibrateCoolingShell(
                table, outerGeometry, referenceEnthalpies[0] + (outer.enthalpyChangeJoulesPerSquareMeter + transfer),
                outer.equilibrium.upperEnthalpyKnotIndex),
            mixtureRadialCooling::equilibrateCoolingShell(
                table, innerGeometry, referenceEnthalpies[1] + (inner.enthalpyChangeJoulesPerSquareMeter - transfer),
                inner.equilibrium.upperEnthalpyKnotIndex)};
    };
    const double response = (1.0 + ratio) * outer.equilibrium.temperatureSlopeKelvinPerJoule +
                            inner.equilibrium.temperatureSlopeKelvinPerJoule;
    double transfer = std::min(limit, conductance * initialGap / (1.0 + conductance * response));
    auto phase = equilibrate(transfer);
    const auto sameBranch = [](const auto& candidate, const auto& previous) {
        return candidate && candidate->upperEnthalpyKnotIndex == previous.upperEnthalpyKnotIndex &&
               candidate->temperatureSlopeKelvinPerJoule == previous.temperatureSlopeKelvinPerJoule;
    };
    if (!sameBranch(phase[0], outer.equilibrium) || !sameBranch(phase[1], inner.equilibrium)) {
        // As energy moves outward, both temperature changes reduce the driving gradient.
        // The backward Euler residual is monotone through melt transitions and isothermal plateaus.
        double lower = 0.0;
        double upper = limit;
        for (int iteration = 0; iteration < std::numeric_limits<double>::digits; ++iteration) {
            transfer = std::midpoint(lower, upper);
            if (transfer == lower || transfer == upper) {
                break;
            }
            phase = equilibrate(transfer);
            if (!phase[0] || !phase[1]) {
                return false;
            }
            if (transfer < conductance * std::max(0.0, gap(*phase[0], *phase[1]))) {
                lower = transfer;
            } else {
                upper = transfer;
            }
        }
        transfer = lower;
        phase = equilibrate(transfer);
        if (!phase[0] || !phase[1]) {
            return false;
        }
    }
    outer.enthalpyChangeJoulesPerSquareMeter += transfer;
    inner.enthalpyChangeJoulesPerSquareMeter -= transfer;
    outer.equilibrium = *phase[0];
    inner.equilibrium = *phase[1];
    return true;
}

} // namespace derivean::simulation::postImpact
