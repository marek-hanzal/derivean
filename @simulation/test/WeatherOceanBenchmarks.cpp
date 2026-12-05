// Quantitative paper-truth benchmarks for @simulation/src/weather/, @simulation/src/ocean/,
// and @simulation/src/water/ (Wave 2).
// Locks Peixoto & Oort (1992) 3-cell wind belts, hydrostatic scale height, North (1975) / Flannery (1984),
// Millero (1978), Gaspar & Ponte (1997) inverse barometer, and Pierson-Moskowitz (1964) / JONSWAP (1973).
#include "astronomy/fn/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "geometry/fn/Frame.hpp"
#include "ocean/fn/Ocean.hpp"
#include "radiation/fn/WaterPhase.hpp"
#include "water/fn/Waves.hpp"
#include "weather/constant/Weather.hpp"
#include "weather/fn/WeatherGrid.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <numbers>

using namespace derivean;

namespace {

void require(bool condition, const char* message) {
    if (condition) return;
    std::cerr << "WeatherOceanBenchmarks failed: " << message << '\n';
    std::exit(1);
}

void requireNear(double got, double expected, double relTol, const char* label) {
    const double scale = std::max(1.0e-30, std::abs(expected));
    const double relErr = std::abs(got - expected) / scale;
    if (relErr <= relTol) return;
    std::cerr << "WeatherOceanBenchmarks failed [" << label << "]: got=" << got
              << " expected=" << expected << " relErr=" << relErr << " tol=" << relTol << '\n';
    std::exit(1);
}

void checkThreeCellWindBeltsAndCoriolis() {
    // Bug 2 lock: Peixoto & Oort (1992) Ch. 7 / Holton & Hakim (2012) §5.3 three-cell surface wind belts.
    constexpr double OmegaEarth = 7.292115e-5;
    const auto eastNorthAt = [](double latDeg, double omega) {
        const double lat = latDeg * (std::numbers::pi / 180.0);
        const geometry::Vec3 u{std::cos(lat), 0.0, std::sin(lat)};
        const auto f = geometry::geographicFrame(u);
        const auto w = ocean::prevailingWind(u, omega);
        return std::pair{dot(w, f.first), dot(w, f.second)};
    };
    // 1. Hadley Trades (15° N): easterly (u < 0), equatorward (v < 0).
    const auto [uTrade, vTrade] = eastNorthAt(15.0, OmegaEarth);
    require(uTrade < -5.0 && vTrade < -0.5, "Hadley trades (15N) are NE-to-SW easterlies");

    // 2. Ferrel Westerlies (43° N): westerly (u > 0), poleward (v > 0).
    const auto [uWest, vWest] = eastNorthAt(43.0, OmegaEarth);
    require(uWest > 5.0 && vWest > 0.5, "Ferrel westerlies (43N) are SW-to-NE westerlies");

    // 3. Polar Easterlies (72° N): MUST be easterly (u < 0) and equatorward (v < 0) — fixes Polar-cell westerly bug!
    const auto [uPolar, vPolar] = eastNorthAt(72.0, OmegaEarth);
    require(uPolar < -3.0 && vPolar < -0.2, "Polar cell (72N) has Coriolis-consistent Polar Easterlies (u < 0, v < 0)");

    // 4. Smooth vanishing at the pole (zero vector singularity at 89.99° N).
    const auto [uPole, vPole] = eastNorthAt(89.99, OmegaEarth);
    require(std::hypot(uPole, vPole) < 0.05, "Surface wind vanishes smoothly at the geographic poles");

    // 5. Southern hemisphere mirror symmetry: 72° S is easterly (u < 0) and equatorward (v > 0).
    const auto [uPolarS, vPolarS] = eastNorthAt(-72.0, OmegaEarth);
    requireNear(uPolarS, uPolar, 1.0e-6, "SH polar easterlies zonal mirror");
    requireNear(vPolarS, -vPolar, 1.0e-6, "SH polar easterlies meridional mirror");

    // 6. External-audit P2 #8 lock: unified Held & Hou (1980) Eqs. 16-17 Hadley latitude phi_H(Omega)
    //    scales strictly as 1/Omega without artificial [0.14, 1.45] clamping, saturating only at pi/2.
    const double phi24h = ocean::hadleyLatitudeRad(OmegaEarth);
    const double phi4h = ocean::hadleyLatitudeRad(6.0 * OmegaEarth);
    const double phi12h = ocean::hadleyLatitudeRad(2.0 * OmegaEarth);
    const double phi72h = ocean::hadleyLatitudeRad(OmegaEarth / 3.0);
    const double phi240h = ocean::hadleyLatitudeRad(0.1 * OmegaEarth);
    requireNear(phi24h, 0.50250124, 1.0e-4, "Held & Hou (1980) Eqs. 16-17 24 h Hadley extent (~28.8 deg)");
    requireNear(phi4h, phi24h / 6.0, 1.0e-9, "Held & Hou 4 h fast rotator (~4.80 deg, never clamped to 0.14 rad)");
    requireNear(phi12h, 0.5 * phi24h, 1.0e-9, "Held & Hou 12 h Hadley extent");
    requireNear(phi72h, 3.0 * phi24h, 1.0e-9, "Held & Hou 72 h Hadley extent (~86.4 deg, never clamped to 1.45 rad)");
    requireNear(phi240h, 0.5 * std::numbers::pi, 1.0e-9, "Held & Hou 240 h slow rotator reaches pole pi/2");
}

void checkAtmosphericScalesAndEBM() {
    // Hydrostatic scale height H = R_u T / (M_d g).
    requireNear(weather::atmosphericScaleHeightM(255.0), 7461.855, 1.0e-4, "Hydrostatic H(255 K)");
    requireNear(weather::atmosphericScaleHeightM(288.15), 8431.896, 1.0e-4, "Hydrostatic H(288.15 K)");
    requireNear(weather::atmosphericScaleHeightM(300.0), 8778.653, 1.0e-4, "Hydrostatic H(300 K)");

    // North (1975) Table 1 + Flannery (1984) moist-diffusive EBM SST profile.
    requireNear(ocean::oceanTemperatureForInsolation(1.0, 288.0), 298.564, 5.0e-4, "North75/Flannery84 Equator SST (288 K)");
    requireNear(ocean::oceanTemperatureForInsolation(0.0, 288.0), 266.871, 5.0e-4, "North75/Flannery84 Pole SST (288 K)");
    requireNear(ocean::oceanTemperatureForInsolation(1.0, 250.0), 265.917, 1.0e-3, "North75/Flannery84 Equator SST (250 K)");
    requireNear(ocean::oceanTemperatureForInsolation(1.0, 310.0), 316.249, 1.0e-3, "North75/Flannery84 Equator SST (310 K)");

    // Millero (1978) seawater freezing depression.
    requireNear(radiation::seawaterFreezeKelvin(0.0), 273.15, 1.0e-9, "Freshwater freeze 273.15 K");
    requireNear(radiation::seawaterFreezeKelvin(35.0), 271.26, 1.0e-4, "Seawater freeze S=35 (~271.26 K)");
}

void checkInverseBarometerAndJonswap() {
    // Gaspar & Ponte (1997) inverse barometer: eta_IB = -dp / (rho_w g) = +0.099485 m per -10 hPa.
    const auto sky = astronomy::skyAt(astronomy::Instant{});
    const geometry::Vec3 obs{1.0, 0.0, 0.0};
    const auto t0 = water::computeTideEstimate(sky, obs, 1.0, 0.0, 0.0);
    const auto tLow = water::computeTideEstimate(sky, obs, 1.0, -1000.0, 0.0);
    requireNear(tLow.barometricSurge - t0.barometricSurge, 0.099485, 2.0e-3, "Gaspar97 inverse barometer -10 hPa");

    // JONSWAP / Pierson-Moskowitz (1964) fully developed sea state (fetch = 1e7 m, U19.5/U10 = 1.07)
    // at U10 = 10 m/s -> Hs = 0.24 * 100 / 9.80665 = 2.4473 m, Tp = 7.66 * 10 / 9.80665 = 7.8110 s.
    water::WaveForcing forcing{};
    forcing.fetchMeters = 1.0e7;
    const auto wf = water::computeWaveField(sky, obs, 0.0, 10.0, 0.0, 0.0, 1.0, 0.0, 0.0, {}, 0.0, forcing);
    requireNear(wf.significantHeight, 2.4473, 5.0e-2, "PM64 fully developed Hs at 10 m/s (2.447 m + swell)");
    requireNear(wf.dominantPeriod, 7.8110, 1.0e-2, "PM64 peak period at 10 m/s (7.811 s)");
}

void checkWeatherColumnsWraparound() {
    constexpr size_t nLon = 128;
    const auto checkInRange = [](weather::WeatherColumns c, const char* label) {
        require(c.west < nLon && c.east < nLon && c.east == (c.west + 1) % nLon
                    && c.eastWeight >= 0.0 && c.eastWeight < 1.0,
                label);
    };
    const auto negTiny = weather::weatherColumnsFromIndex(nLon, -1e-16);
    checkInRange(negTiny, "weatherColumnsFromIndex(128, -1e-16) stays in [0, 1) without extrapolation");
    require(negTiny.west == 0 && negTiny.east == 1 && negTiny.eastWeight == 0.0,
            "weatherColumnsFromIndex(128, -1e-16) wraps cleanly to {0, 1, 0.0}");

    const auto negMin = weather::weatherColumnsFromIndex(nLon, -std::numeric_limits<double>::min());
    checkInRange(negMin, "weatherColumnsFromIndex(128, -DBL_MIN) stays in [0, 1)");
    require(negMin.west == 0 && negMin.east == 1 && negMin.eastWeight == 0.0,
            "weatherColumnsFromIndex(128, -DBL_MIN) wraps cleanly to {0, 1, 0.0}");

    const auto atUpper = weather::weatherColumnsFromIndex(nLon, 128.0);
    checkInRange(atUpper, "weatherColumnsFromIndex(128, 128.0) stays in [0, 1)");
    require(atUpper.west == 0 && atUpper.east == 1 && atUpper.eastWeight == 0.0,
            "weatherColumnsFromIndex(128, 128.0) wraps cleanly to {0, 1, 0.0}");

    const auto nearUpperRounded = weather::weatherColumnsFromIndex(nLon, 128.0 - 1e-15);
    checkInRange(nearUpperRounded, "weatherColumnsFromIndex(128, 128.0 - 1e-15) stays in [0, 1)");

    const auto justBelowUpper = weather::weatherColumnsFromIndex(nLon, std::nextafter(128.0, 0.0));
    checkInRange(justBelowUpper, "weatherColumnsFromIndex(128, nextafter(128.0, 0.0)) stays in [0, 1)");
    require(justBelowUpper.west == 127 && justBelowUpper.east == 0,
            "weatherColumnsFromIndex(128, nextafter(128.0, 0.0)) selects seam pair {127, 0}");

    for (const double x : {-256.0 - 1e-16, -128.0 - 1e-16, -0.25, -0.0, 0.0, 0.25, 127.75, 128.25, 256.0}) {
        checkInRange(weather::weatherColumnsFromIndex(nLon, x), "weatherColumnsFromIndex boundary invariant");
    }
}

} // namespace

void testWeatherOceanBenchmarks() {
    checkThreeCellWindBeltsAndCoriolis();
    checkAtmosphericScalesAndEBM();
    checkInverseBarometerAndJonswap();
    checkWeatherColumnsWraparound();
    std::cout << "  [Papers] WeatherOceanBenchmarks PASS (Peixoto92 3-cell winds, North75/Flannery84 EBM, Millero78, Gaspar97 IB, PM64/JONSWAP, WeatherGrid wrap)\n";
}
