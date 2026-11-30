#include "sphere/fn/CrustPetrology.hpp"

#include <algorithm>

namespace derivean::sim {
namespace {

constexpr double MinimumPressure = 0.8; // GPa, lower end of Rapp & Watson (1995)
constexpr double MaximumPressure = 5.0; // GPa, Jain et al. (2019), Appendix C
constexpr double SaturationWater = 0.017; // kg/kg in the amphibolite of Pourteau et al. (2020)
constexpr double DrySolidusOffset = 220.0; // K, dry to saturated solidus contrast in their Fig. 5a

double square(double x) { return x * x; }

double hydratedSolidusKelvin(double pressureGPa) {
    // Sizova et al. (2015), corrected form in Jain et al. (2019), Eq. B.1.
    if (pressureGPa < 1.6) {
        const double scaledPressure = 1000.0 * pressureGPa + 354.0;
        return 973.0 - 70400.0 / scaledPressure + 77800000.0 / square(scaledPressure);
    }
    return 935.0 + pressureGPa * (3.5 + 6.2 * pressureGPa);
}

bool inTtgWindow(double p, double t) {
    // P in GPa and T in °C, Jain et al. (2019), Appendix C. The low and
    // medium branches come from Rozel et al. (2017), after Moyen (2011).
    const bool lowOrMedium = t > 760.0 - 60.0 * square(p - 1.0)
        && t < 1000.0 - 150.0 * square((p - 1.2) / 1.2)
        && p > -0.5 * (t - 870.0) / 220.0
        && p < 1.5 + 0.7 * (t - 700.0) / 200.0;
    const bool high = t > 1000.0 && t < 1100.0 + 50.0 * square((p - 3.5) / 3.5)
        && p > 2.35 + 0.15 * (t - 1000.0) / 100.0;
    return lowOrMedium || high;
}

} // namespace

CrustMelt crustMelt(double pressurePa, double kelvin, double waterMassFraction) {
    const double p = pressurePa * 1e-9;
    // Interpolate the solidus between dry and water-saturated basalt. The
    // hydrated share also limits how much of the cell can differentiate.
    const double hydration = std::clamp(waterMassFraction / SaturationWater, 0.0, 1.0);
    const double wetSolidus = hydratedSolidusKelvin(std::clamp(p, 0.0, MaximumPressure));
    const double solidus = wetSolidus + (1.0 - hydration) * DrySolidusOffset;
    if (p < MinimumPressure || p >= MaximumPressure || hydration <= 0.0 || kelvin <= solidus
        || !inTtgWindow(p, kelvin - 273.15)) return {solidus, 0.0};

    const double liquidus = 1423.0 + 105.0 * p; // Jain et al. (2019), Eq. B.2
    const double partialMelt = (kelvin - solidus) / (liquidus - solidus);
    return {solidus, hydration * std::min(partialMelt, MaximumFelsicMelt)};
}

} // namespace derivean::sim
