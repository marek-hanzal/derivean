#pragma once

#include "chemistry/fn/OxideAmounts.hpp"
#include "rheology/schema/SilicateLoad.hpp"
#include "rheology/schema/SilicateResponse.hpp"

#include <cmath>
#include <limits>
#include <numeric>

namespace derivean::simulation::rheology {

// Russell, Hess & Dingwell (2024), equations 1–3 and table 1.
// The reporting coordinates count all Fe as FeO and dissolved H as H2O.
// This fit does not assign oxidation states or change the oxygen budget.
[[nodiscard]] inline SilicateResponse ultramaficViscosity(const SilicateLoad& load) noexcept {
    const auto equivalents = chemistry::oxideAmounts(load.liquidElements);
    const double pressureGigapascals = load.pressurePascals / 1.e9;
    // Outer extrapolation envelope from Huang et al. (2024), figure 2
    // (6000 K), and Russell et al. (2024), figure 7C (160 GPa).
    if (!equivalents || !(load.temperatureKelvin >= 880. && load.temperatureKelvin <= 6000.) ||
        !(pressureGigapascals >= 0.0001 && pressureGigapascals <= 160.) ||
        !(load.liquidElements[chemistry::oxygen] > 0.)) {
        return {};
    }

    // The oxide coordinates describe this hypothetical liquid only if the
    // retained stock actually contains the oxygen they require. Allow for
    // rounding in the sum of one contribution per oxide and the iron balance.
    const auto budget = chemistry::oxygenBudget(*equivalents);
    constexpr double roundoff = 2. * chemistry::oxideBasis.size() * std::numeric_limits<double>::epsilon();
    if (!budget || budget->balanceWithFerrousIronMoles < -roundoff * budget->availableMoles) {
        return {};
    }
    const auto& moles = equivalents->moles;
    double totalMoles = 0.;
    const double totalMassKilograms = std::accumulate(load.liquidElements.begin(), load.liquidElements.end(), 0.);
    double equivalentMassKilograms = 0.;
    chemistry::ElementMasses oxideMasses{};
    for (const auto& formula : chemistry::oxideBasis) {
        const auto element = formula.element;
        totalMoles += moles[element];
        const double mass = load.liquidElements[element] +
                            moles[element] * formula.oxygenAtoms * chemistry::kilogramsPerMole[chemistry::oxygen];
        equivalentMassKilograms += mass;
        oxideMasses[element] = mass;
    }
    // Count even elements outside the empirical basis in the actual dry mass.
    const double dryMassKilograms =
        totalMassKilograms - oxideMasses[chemistry::hydrogen] - oxideMasses[chemistry::carbon];
    if (!(dryMassKilograms > 0.) || !std::isfinite(totalMoles) || !std::isfinite(totalMassKilograms) ||
        !(moles[chemistry::silicon] > 0.) || !(moles[chemistry::magnesium] > 0.)) {
        return {};
    }

    const double magnesiumNumber =
        100. * (moles[chemistry::magnesium] / (moles[chemistry::magnesium] + moles[chemistry::iron]));
    const double waterMoleFraction = moles[chemistry::hydrogen] / totalMoles;
    const double silica = oxideMasses[chemistry::silicon] / dryMassKilograms;
    const double magnesia = oxideMasses[chemistry::magnesium] / dryMassKilograms;
    // Keep the dry silica and magnesia ranges of the ultramafic family (§2).
    // The Mg number alone cannot distinguish peridotite from silica-rich liquids.
    if (!(magnesiumNumber >= 70. && waterMoleFraction <= .30 && silica >= .40 && silica <= .51 && magnesia >= .25 &&
          magnesia <= .41)) {
        return {};
    }

    const double activationKelvin = 5558.3 + 77.49 * (pressureGigapascals - .0001);
    const double offsetKelvin = 422.93 + 2.69 * magnesiumNumber - 589.4 * std::sqrt(waterMoleFraction);
    const double logarithm = -5.4 + activationKelvin / (load.temperatureKelvin - offsetKelvin);
    const double viscosity = std::pow(10., logarithm);
    if (!(viscosity > 0.) || !std::isfinite(viscosity)) {
        return {};
    }

    SilicateResponse response;
    response.liquidViscosityPascalSeconds = viscosity;
    // §2 describes a sparse calibration set. Even inside this envelope
    // high-pressure observations constrain only a single dry composition.
    const double water = oxideMasses[chemistry::hydrogen] / totalMassKilograms;
    const double alumina = oxideMasses[chemistry::aluminium] / dryMassKilograms;
    const double lime = oxideMasses[chemistry::calcium] / dryMassKilograms;
    response.extrapolatedLiquidViscosity =
        std::abs(equivalentMassKilograms - totalMassKilograms) > roundoff * totalMassKilograms ||
        pressureGigapascals > 25. || load.temperatureKelvin > 2700. ||
        (water > 0. && (pressureGigapascals > .000101325 || water > .044)) || magnesiumNumber < 74. ||
        magnesiumNumber > 99. || alumina < .03 || alumina > .066 || lime < .02 || lime > .17 ||
        oxideMasses[chemistry::iron] / dryMassKilograms > .16 || logarithm > 11.8 || logarithm < -2.;
    return response;
}

} // namespace derivean::simulation::rheology
