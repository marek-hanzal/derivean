#include "sphere/fn/MantleWater.hpp"

#include "mantle/fn/SilicateThermal.hpp"
#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "mantle/constant/Mantle.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "sphere/fn/SphereCrustWater.hpp"
#include "sphere/type/SpherePlanet.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <numbers>

namespace derivean::sim {
namespace {

double uncondensedWaterResidual(const SpherePlanet& planet) {
    return planet.ledger.waterInventory - rockWaterVolume(planet) - planet.surfaceWater
         - planet.ledger.iceSheetWater - planet.ledger.escapedWater;
}

} // namespace

double mantleWaterVolume(const SpherePlanet& planet) {
    return planet.ledger.dissolvedWater + planet.ledger.trappedWater;
}

double magmaticWaterVolume(const SpherePlanet& planet) {
    double water = 0.0;
    for (const auto& column : planet.magmaticCrust)
        water += column.intrusion.water + column.lava.water + column.felsic.water;
    return water;
}

double rockWaterVolume(const SpherePlanet& planet) {
    return mantleWaterVolume(planet) + planet.ledger.boundWater + planet.ledger.slabWater + planet.ledger.magmaticWater;
}

double vaporWaterVolume(const SpherePlanet& planet) {
    const double residual = uncondensedWaterResidual(planet);
    // Queries and thermal predictors read complete reservoir ledgers. Some
    // geometry fixtures provide only the condensed stock without a ledger.
    assert((planet.ledger.waterInventory <= 0.0 || residual >= -1e-12 * planet.ledger.waterInventory) &&
           "surface and rock water exceed the planetary inventory");
    return std::max(0.0, residual);
}

double waterBudgetError(const SpherePlanet& planet) {
    const double inventory = planet.ledger.waterInventory;
    const double bound = boundCrustWaterVolume(planet);
    const double slabs = slabWaterVolume(planet);
    const double magma = magmaticWaterVolume(planet);
    const double residual = uncondensedWaterResidual(planet);
    const double total = mantleWaterVolume(planet) + planet.surfaceWater + planet.ledger.iceSheetWater
                       + planet.ledger.escapedWater + bound + slabs + magma + std::max(0.0, residual);
    const double error = std::max({std::abs(total - inventory), -residual, std::abs(bound - planet.ledger.boundWater),
                                   std::abs(slabs - planet.ledger.slabWater), std::abs(magma - planet.ledger.magmaticWater)});
    return inventory > 0.0 ? error / inventory : error;
}

double dissolvedWaterCapacity(double meltKgM2) {
    // Bower et al. (2022), Eq. 1 and Table 1, peridotite. Approximate
    // fugacity by the column partial pressure. Convert bar to Pa.
    constexpr double perRootBar = 534.0e-6;
    return meltKgM2 * perRootBar / std::sqrt(1.0e5);
}

MantleWaterPartition mantleWaterAt(const SpherePlanet& planet, double potentialKelvin) {
    constexpr double toColumnMass = physics::LiquidEquivalentDensity / (4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius);
    const double melt = mantle::mantleMeltMassKgM2(potentialKelvin);
    const double previous = planet.state.equilibratingMeltKgM2;
    const double crystallized = previous - melt;
    const double dissolved = planet.ledger.dissolvedWater * toColumnMass;
    const double trapped = planet.ledger.trappedWater * toColumnMass;
    double retained = 0.0;
    double isolated = 0.0;
    const auto confiningCapacityPerKg = [&] {
        const double confiningPa = std::clamp(
            planet.state.surfacePressurePa + mantle::MantleDensity * physics::Gravity * std::max(0.0, planet.state.lithosphereM),
            1.0e5, 2.0e9);
        return dissolvedWaterCapacity(1.0) * std::sqrt(confiningPa);
    };
    if (melt == 0.0 && previous == 0.0 && planet.state.magmaOceanClosed) {
        // Water returned by local remelting can reach a mantle with no
        // connected melt. Then the solid mantle holds the returned water.
        retained = dissolved;
    } else if (crystallized > 0.0 && previous > 0.0) {
        // Hamano et al. (2013): water partitions into minerals and retained
        // interstitial melt. Their fractions give this effective retention.
        constexpr double trappedMeltShare = 0.01;
        constexpr double mineralPartition = 0.0001;
        constexpr double retention = trappedMeltShare + (1.0 - trappedMeltShare) * mineralPartition;
        if (!planet.state.magmaOceanClosed) {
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
        const double previousSolid = mantle::mantleSolidMassKgM2(potentialKelvin) - crystallized;
        if (previousSolid > 0.0)
            retained = trapped * std::max(-1.0, crystallized / previousSolid);
    }
    if (planet.state.magmaOceanClosed && crystallized <= 0.0 && melt > 0.0)
        isolated = std::min(melt * confiningCapacityPerKg(), std::max(0.0, dissolved - retained));
    return {melt, isolated, trapped + retained};
}

} // namespace derivean::sim
