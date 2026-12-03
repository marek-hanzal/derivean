#include "petrology/fn/CrustPetrology.hpp"
#include "petrology/fn/CrustHydration.hpp"

#include <algorithm>

namespace derivean::petrology {
namespace {

// Archean TTG continental crust forms by partial melting of hydrated basalt
// thickened into plateaus/orogens at >= 0.72 GPa (~25 km low-P TTG onset;
// Rapp & Watson 1995; Moyen 2011; Moyen & Martin 2012; Palin et al. 2016; Jain et al. 2019).
constexpr double MinimumPressure = 0.72; // GPa
constexpr double MaximumPressure = 5.0; // GPa, Jain et al. (2019), Appendix C
// Unified amphibolite H2O saturation shared with SphereCrust and SphereCrustMelt (1.5 wt%;
// Rapp & Watson 1995; Palin et al. 2016; Pourteau et al. 2020).
constexpr double SaturationWater = HydratedBasaltWaterFraction;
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

double ttgWindowWeight(double p, double t) {
    // P in GPa and T in °C, Jain et al. (2019), Appendix C (after Rozel et al. 2017 / Moyen 2011).
    // Include a smooth 150 K upper dehydration-melting taper (Rapp & Watson 1995)
    // so tonalitic/dioritic melts above 1000 °C taper smoothly rather than dropping to zero.
    const double lowFloor = 760.0 - 60.0 * square(p - 1.0);
    const double lowCeil = 1000.0 - 150.0 * square((p - 1.2) / 1.2);
    const bool inPressure = p > -0.5 * (t - 870.0) / 220.0 && p < 1.5 + 0.7 * (t - 700.0) / 200.0;
    if (inPressure && t > lowFloor) {
        if (t < lowCeil) return 1.0;
        if (t < lowCeil + 150.0) return (lowCeil + 150.0 - t) / 150.0;
    }
    const double highCeil = 1100.0 + 50.0 * square((p - 3.5) / 3.5);
    if (t > 1000.0 && p > 2.35 + 0.15 * (t - 1000.0) / 100.0) {
        if (t < highCeil) return 1.0;
        if (t < highCeil + 150.0) return (highCeil + 150.0 - t) / 150.0;
    }
    return 0.0;
}

} // namespace

CrustMelt crustMelt(double pressurePa, double kelvin, double waterMassFraction) {
    const double p = pressurePa * 1e-9;
    // Interpolate the solidus between dry and water-saturated basalt. The
    // hydrated share also limits how much of the cell can differentiate.
    const double hydration = std::clamp(waterMassFraction / SaturationWater, 0.0, 1.0);
    const double wetSolidus = hydratedSolidusKelvin(std::clamp(p, 0.0, MaximumPressure));
    const double solidus = wetSolidus + (1.0 - hydration) * DrySolidusOffset;
    const double window = ttgWindowWeight(p, kelvin - 273.15);
    if (p < MinimumPressure || p >= MaximumPressure || hydration <= 0.0 || kelvin <= solidus
        || window <= 0.0) return {solidus, 0.0};

    const double liquidus = 1423.0 + 105.0 * p; // Jain et al. (2019), Eq. B.2
    const double partialMelt = (kelvin - solidus) / (liquidus - solidus);
    return {solidus, window * hydration * std::min(partialMelt, MaximumFelsicMelt)};
}

} // namespace derivean::petrology
