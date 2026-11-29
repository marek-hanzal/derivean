#include "sphere/fn/PlanetEvolution.hpp"

#include "astronomy/constant/Sky.hpp"
#include "astronomy/fn/DeepTime.hpp"
#include "chronology/constant/Timeline.hpp"
#include "core/fn/Exact.hpp"
#include "core/fn/Hash.hpp"
#include "material/definition/Basalt.hpp"
#include "sphere/fn/SphereMantle.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::sim {
namespace {

constexpr double MatureSalinity = 35.0;            // kg/m³
constexpr double PresentCo2Bar = 0.0004;           // bar (400 ppm reference)

double smooth01(double e0, double e1, double x) {
    const double t = std::clamp((x - e0) / (e1 - e0), 0.0, 1.0);
    return t * t * (3.0 - 2.0 * t);
}

// Clausius-Clapeyron liquid water condensation share below the high-pressure steam curve (~580 K -> 345 K; Zahnle et al. 2007).
double steamCondensedShare(double surfaceKelvin) {
    return smooth01(580.0, 345.0, surfaceKelvin);
}

} // namespace

void seedInitialPlanetaryState(SpherePlanet& planet) {
    const uint64_t s = stream(planet.seed, 0x45564f4cULL); // "EVOL"
    planet.surfaceKelvin = ranged(hash(s, 1), 1860.0, 1940.0);
    planet.surfaceWater = 0.0;
    planet.salinity = 0.0;

    PlanetaryState& st = planet.state;
    st.co2Bar = ranged(hash(s, 2), 45.0, 75.0);
    st.oxygenBar = 0.0;
    st.reducedSink = ranged(hash(s, 3), 0.90, 1.10);
    st.lithosphereM = 0.0;
    st.felsicMaturity = 0.0;
    st.sedimentMaturity = 0.0;
    st.carbonateShare = 0.0;
    st.marineBio = 0.0;
    st.landFlora = 0.0;
    st.pelagicChalk = 0.0;
}

void stepPlanetaryState(SpherePlanet& planet, double dtYears) {
    if (dtYears <= 0.0) return;

    // Fixed 1 Myr substep chunks plus a shorter remainder preserve exact prefix consistency across ages.
    constexpr double MaxSubstepYears = 1.0 * Myr;
    PlanetaryState& st = planet.state;
    double curTime = planet.time;
    double remaining = dtYears;

    while (remaining > 0.0) {
        const double dtYr = std::min(MaxSubstepYears, remaining);
        remaining -= dtYr;
        const double dtMyr = dtYr / Myr;
        const double dtSec = dtYr * JulianYear;
        const double midTime = curTime + 0.5 * dtYr;
        const double lumRatio = std::clamp(deepTimeAt(midTime).luminosity / SolarLuminosity, 0.45, 1.5);
        const double radHeat = std::clamp(radiogenicHeatAt(midTime), 0.5, 4.5);

        // 1. Radiative balance (Faint Young Sun + logarithmic CO2 greenhouse; Walker, Hays & Kasting 1981).
        const double tSolar = 288.0 * exact::pow(lumRatio, 0.25);
        const double dTCo2 = 6.2 * exact::log(std::max(st.co2Bar, 1.0e-4) / PresentCo2Bar);
        const double tEq = tSolar + dTCo2;
        planet.surfaceKelvin += (tEq - planet.surfaceKelvin) * (1.0 - exact::exp(-dtMyr / 22.0));

        // 2. Clausius-Clapeyron ocean condensation directly from surface temperature (Zahnle et al. 2007).
        const double condFrac = steamCondensedShare(planet.surfaceKelvin);
        planet.surfaceWater = std::max(0.0, planet.ledger.waterInventory * condFrac);

        // 3. Conductive lithospheric lid thickening once the magma ocean drops below basalt solidus
        //    (Fourier balance L_eq = k*dT/q_m ~ 95 km / radiogenicHeat; kappa ~ 0.9..1.4e-6 m^2/s, Turcotte & Schubert 2014).
        if (planet.surfaceKelvin < double(definition::Basalt.solidus)) {
            const double lEq = 95'000.0 / std::max(0.55, radHeat);
            const double kappa = condFrac > 0.05 ? 1.4e-6 : 0.9e-6; // hydrothermal circulation enhances wet lid cooling
            const double l2 = st.lithosphereM * st.lithosphereM;
            const double eq2 = lEq * lEq;
            // Exact exponential step for d(l^2)/dt = 2*kappa*(1 - l^2/eq^2): unconditionally stable & batch-invariant.
            const double nextL2 = eq2 - (eq2 - l2) * exact::exp(-2.0 * kappa * dtSec / eq2);
            st.lithosphereM = std::sqrt(std::max(0.0, nextL2));
        } else {
            st.lithosphereM = 0.0;
        }

        // 4. Hydrated subduction felsic differentiation once lithosphere reaches negative buoyancy (Korenaga 2013).
        if (condFrac > 0.10 && st.lithosphereM >= CriticalSubductionLithosphereM) {
            const double subRate = (dtMyr / 1100.0) * std::clamp(radHeat, 0.7, 2.2) * (1.0 - 0.35 * st.felsicMaturity);
            st.felsicMaturity = std::min(1.0, st.felsicMaturity + subRate);
        }

        // 5. Walker-Hays-Kasting (1981) carbonate-silicate weathering thermostat, ocean salinity, and sediment cover.
        const double weatherGate = condFrac * smooth01(480.0, 420.0, planet.surfaceKelvin);
        if (weatherGate > 1e-4) {
            const double landProxy = 0.14 + 0.86 * st.felsicMaturity;
            // Vascular land-plant root weathering increases silicate drawdown ~3x (Berner 1997), normalized to 1 at full flora.
            const double bioWeather = (1.0 + 2.2 * st.landFlora) / 3.2;
            const double tempFactor = exact::exp(std::clamp((planet.surfaceKelvin - 288.0) / 16.0, -3.0, 5.0));
            const double volcFlux = radHeat * (1.0 + 2.5 * (1.0 - st.felsicMaturity));
            const double weatherFlux = landProxy * bioWeather
                                     * exact::pow(std::max(st.co2Bar, 1.0e-4) / PresentCo2Bar, 0.25) * tempFactor;
            // Clamp the per-Myr log rate before multiplying by dtMyr for step-size / batching invariance.
            const double rateLnCo2 = std::clamp((volcFlux - weatherFlux) * 0.008, -0.175, 0.175) * weatherGate;
            st.co2Bar = std::clamp(st.co2Bar * exact::exp(rateLnCo2 * dtMyr), 1.5e-4, 120.0);

            planet.salinity += (MatureSalinity - planet.salinity)
                             * (1.0 - exact::exp(-0.00075 * landProxy * tempFactor * weatherGate * dtMyr));

            st.sedimentMaturity = std::min(1.0, st.sedimentMaturity + 0.0014 * st.felsicMaturity * weatherGate * dtMyr);

            const double carbRate = 0.0009 * weatherGate
                * std::clamp((planet.salinity - 8.0) / 20.0, 0.0, 1.0)
                * std::clamp((340.0 - planet.surfaceKelvin) / 30.0, 0.0, 1.0)
                * (0.20 + 0.80 * st.marineBio);
            st.carbonateShare = std::min(1.0, st.carbonateShare + carbRate * dtMyr);
        }

        // 6. Marine photosynthesis & crustal redox titration producing the Great Oxidation Event (Catling & Zahnle 2020).
        if (condFrac > 0.25 && planet.surfaceKelvin < 338.0 && planet.surfaceKelvin > 270.0) {
            const double bioTarget = smooth01(338.0, 322.0, planet.surfaceKelvin);
            st.marineBio += (bioTarget - st.marineBio) * (1.0 - exact::exp(-dtMyr / 120.0));

            const double o2Prod = (0.00068 * st.marineBio + 0.00045 * st.landFlora) * (lumRatio / 0.85) * dtMyr;
            const double volcReduct = 0.00010 * radHeat * dtMyr;
            const double netO2 = o2Prod - volcReduct;
            if (netO2 > 0.0) {
                const double titrated = std::min(st.reducedSink, netO2);
                st.reducedSink -= titrated;
                const double excess = netO2 - titrated;
                if (excess > 0.0) {
                    st.oxygenBar = std::min(0.21, st.oxygenBar + excess * 0.65 * (1.0 - st.oxygenBar / 0.215));
                }
            }
        }

        // Terrestrial embryophytes & vascular flora emerge after O2/ozone UV shield + weathered continents
        // (Kenrick & Crane 1997; Morris et al. 2018).
        const double floraTarget = smooth01(0.10, 0.16, st.oxygenBar)
                                 * smooth01(0.45, 0.85, st.felsicMaturity)
                                 * smooth01(0.40, 0.80, st.sedimentMaturity)
                                 * smooth01(312.0, 298.0, planet.surfaceKelvin);
        st.landFlora = std::clamp(st.landFlora + (floraTarget - st.landFlora) * (1.0 - exact::exp(-dtMyr / 150.0)), 0.0, 1.0);

        // Pelagic calcareous nannoplankton chalk requires oxygenated seas & mature carbonates (Bown, Lees & Young 2004).
        const double chalkTarget = smooth01(0.16, 0.195, st.oxygenBar)
                                 * smooth01(0.75, 0.95, st.carbonateShare)
                                 * smooth01(0.30, 0.90, st.landFlora);
        st.pelagicChalk = std::clamp(st.pelagicChalk + (chalkTarget - st.pelagicChalk) * (1.0 - exact::exp(-dtMyr / 140.0)), 0.0, 1.0);

        curTime += dtYr;
    }
}

} // namespace derivean::sim
