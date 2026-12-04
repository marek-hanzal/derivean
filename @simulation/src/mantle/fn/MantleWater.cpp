#include "mantle/fn/MantleWater.hpp"

#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "petrology/constant/Silicate.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::mantle {

double dissolvedWaterCapacity(double meltKgM2) {
    // Bower et al. (2022), Eq. 1 and Table 1, peridotite. Approximate
    // fugacity by the column partial pressure. Convert bar to Pa.
    constexpr double perRootBar = 534.0e-6;
    return meltKgM2 * perRootBar / std::sqrt(1.0e5);
}

MantleWaterPartition mantleWaterAt(const MantleWaterInput& input, double potentialKelvin) {
    constexpr double toColumnMass = physics::LiquidEquivalentDensity / (4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius);
    const double melt = mantleMeltMassKgM2(potentialKelvin);
    const double previous = input.equilibratingMeltKgM2;
    const double crystallized = previous - melt;
    const double dissolved = input.dissolvedWaterVolume * toColumnMass;
    const double trapped = input.trappedWaterVolume * toColumnMass;
    double retained = 0.0;
    double isolated = 0.0;
    const auto confiningCapacityPerKg = [&] {
        const double confiningPa = std::clamp(
            input.surfacePressurePa + petrology::MantleDensity * physics::Gravity * std::max(0.0, input.lithosphereM),
            1.0e5, 2.0e9);
        return dissolvedWaterCapacity(1.0) * std::sqrt(confiningPa);
    };
    if (melt == 0.0 && previous == 0.0 && input.magmaOceanClosed) {
        // Water returned by local remelting can reach a mantle with no
        // connected melt. Then the solid mantle holds the returned water.
        retained = dissolved;
    } else if (crystallized > 0.0 && previous > 0.0) {
        // Hamano et al. (2013): water partitions into minerals and retained
        // interstitial melt. Their fractions give this effective retention.
        constexpr double trappedMeltShare = 0.01;
        constexpr double mineralPartition = 0.0001;
        constexpr double retention = trappedMeltShare + (1.0 - trappedMeltShare) * mineralPartition;
        if (!input.magmaOceanClosed) {
            retained = (melt > 0.0) ? dissolved * (crystallized / previous) * retention : dissolved * retention;
        } else {
            // Exact analytical Rayleigh fractionation until reaching Bower et al. (2022)
            // confining-pressure saturation C_sat(P_conf), followed by saturated exsolution.
            const double capPerKgMelt = confiningCapacityPerKg();
            const double capPrev = previous * capPerKgMelt;
            const double capCurr = melt * capPerKgMelt;
            const double rayleigh = (melt > 0.0 && dissolved <= capPrev)
                ? dissolved * core::exact::pow(melt / previous, retention)
                : 0.0;
            if (melt > 0.0 && dissolved <= capPrev && rayleigh <= capCurr) {
                retained = dissolved - rayleigh;
                isolated = rayleigh;
            } else {
                const double satMelt = (dissolved < capPrev && capPrev > 0.0)
                    ? std::clamp(previous * core::exact::pow(dissolved / capPrev, 1.0 / (1.0 - retention)), melt, previous)
                    : previous;
                const double trappedInRayleigh = (dissolved < capPrev) ? (dissolved - satMelt * capPerKgMelt) : 0.0;
                retained = trappedInRayleigh + retention * capPerKgMelt * (satMelt - melt);
                isolated = capCurr;
            }
        }
    } else if (crystallized < 0.0) {
        const double previousSolid = mantleSolidMassKgM2(potentialKelvin) - crystallized;
        if (previousSolid > 0.0)
            retained = trapped * std::max(-1.0, crystallized / previousSolid);
    }
    if (input.magmaOceanClosed && crystallized <= 0.0 && melt > 0.0)
        isolated = std::min(melt * confiningCapacityPerKg(), std::max(0.0, dissolved - retained));
    return {melt, isolated, trapped + retained};
}

} // namespace derivean::mantle
