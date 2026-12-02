#include "sphere/fn/PlanetEvolution.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "core/fn/Hash.hpp"
#include "hydrology/constant/Water.hpp"
#include "sphere/fn/LidConductance.hpp"
#include "sphere/fn/PlanetCarbon.hpp"
#include "sphere/fn/PlanetHeat.hpp"
#include "sphere/fn/SphereSurfacePhase.hpp"

#include <algorithm>

namespace derivean::sim {

void seedInitialPlanetaryState(SpherePlanet& planet) {
    const uint64_t s = stream(planet.seed, 0x45564f4cULL); // "EVOL"
    planet.salinity = 0.0;

    // Year Zero represents a freshly differentiated post-giant-impact (post-Theia)
    // Earth with a ~96–99% molten silicate mantle down to the core-mantle boundary
    // (Lebrun et al. 2013; CHILI Protocol v1.0, Lichtenberg et al. 2026).
    PlanetaryState& st = planet.state;
    st.co2Bar = ranged(hash(s, 2), 10.0, 22.0); // initial atmospheric CO₂ before shallow magma-ocean outgassing (~35–47 bar post-solidification; Sleep & Zahnle 2001)
    st.mantlePotentialKelvin = ranged(hash(s, 1), 3900.0, 4100.0);
    st.coreKelvin = ranged(hash(s, 3), 5150.0, 5350.0); // post-Theia superheated liquid Fe-Ni core at CMB (Nimmo 2015)
    st.innerCoreRadiusM = innerCoreRadiusForKelvin(st.coreKelvin);
    st.magneticFieldMicroT = 0.0;
    st.cmbHeatFlux = 0.0;
    st.crustRecyclingFlux = 0.0;
    st.bondAlbedo = 0.30;
    st.magmaOceanClosed = false;
    st.oxygenBar = 0.0;
    st.lithosphereM = 0.0;
    st.felsicMaturity = 0.0;
    st.marineBio = 0.0;
    st.landFlora = 0.0;
    st.pelagicChalk = 0.0;
    seedPlanetCarbon(planet);
    initializePlanetHeat(planet);
}

LidHeat stepPlanetaryState(SpherePlanet& planet, double dtYears, Workers* workers) {
    if (dtYears <= 0.0) return {};
    const auto conductance = lidConductance(planet, workers);
    LidHeat heat;
    const bool localSurface = planet.grid && planet.marineCellM3.size() == size_t(planet.grid->cells)
                           && planet.freshwaterCellM3.size() == size_t(planet.grid->cells);

    // Fixed 1 Myr substep chunks plus a shorter remainder preserve exact prefix consistency across ages.
    constexpr double MaxSubstepYears = 1.0 * Myr;
    double curTime = planet.time;
    double remaining = dtYears;

    while (remaining > 0.0) {
        const double dtYr = std::min(MaxSubstepYears, remaining);
        remaining -= dtYr;
        const double dtMyr = dtYr / Myr;
        const double dtSec = dtYr * JulianYear;
        const double midTime = curTime + 0.5 * dtYr;
        const auto before = localSurface ? sphereSurfacePhaseBoundary(planet) : SurfacePhaseBoundary{};
        const auto flux = stepPlanetHeat(planet, midTime, dtSec, conductance);
        if (localSurface && before.liquidM3 != planet.surfaceWater)
            exchangeSphereSurfacePhase(planet, before, workers);
        heat.meanEnergy += flux.conductive * dtSec;
        heat.boundaryM = flux.mantleBoundaryM;
        const double condFrac = planet.ledger.waterInventory > 0.0
            ? planet.surfaceWater / planet.ledger.waterInventory : 0.0;

        if (condFrac > 1e-4) {
            const double landProxy = 0.14 + 0.86 * planet.state.felsicMaturity;
            const double tempFactor = exact::exp(std::clamp((planet.surfaceKelvin - 288.0) / 16.0, -3.0, 5.0));
            planet.salinity += (MatureSalinity - planet.salinity)
                             * -exact::expm1(-0.00075 * landProxy * tempFactor * condFrac * dtMyr);
        }

        curTime += dtYr;
    }
    return heat;
}

} // namespace derivean::sim
