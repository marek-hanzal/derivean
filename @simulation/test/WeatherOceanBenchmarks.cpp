// Quantitative paper-truth benchmarks for @simulation/src/weather/, @simulation/src/ocean/,
// and @simulation/src/water/ (Wave 2).
// Locks Peixoto & Oort (1992) 3-cell wind belts, hydrostatic scale height, North (1975) / Flannery (1984),
// Millero (1978), Gaspar & Ponte (1997) inverse barometer, and Pierson-Moskowitz (1964) / JONSWAP (1973).
#include "astronomy/constant/DeepTime.hpp"
#include "astronomy/fn/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"
#include "glaciology/constant/Ice.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/Ocean.hpp"
#include "ocean/fn/OceanInternal.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "planet/fn/Checkpoint.hpp"
#include "planet/fn/Planet.hpp"
#include "planet/fn/PlanetEvolution.hpp"
#include "planet/fn/PlanetHeat.hpp"
#include "planet/fn/PlanetInternal.hpp"
#include "planet/fn/SurfaceContext.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "radiation/fn/WaterPhase.hpp"
#include "water/fn/Waves.hpp"
#include "weather/constant/Weather.hpp"
#include "weather/fn/Climate.hpp"
#include "weather/fn/SpectralAir.hpp"
#include "weather/fn/WeatherGrid.hpp"
#include "weather/fn/WeatherWater.hpp"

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

void checkPlanetaryEnthalpyPhaseAndIceSheetLatentHeat() {
    // Audit P1 (Task 1):
    // 1. At 272 K and S = 35 kg/m³ (seawaterFreezeKelvin = 271.26 K), saline seawater MUST be
    //    100% liquid in planetary enthalpy (zero bogus 61.9% pure-water ice bias!).
    // 2. Solid continental iceSheetWater carries -L_f fusion enthalpy separate from liquid water,
    //    so melting 1 m³ (1,000 kg) of ice sheet costs the true ~333.55 MJ latent heat at 273.16 K
    //    (and > 333.55 MJ at 288 K including meltwater sensible heating).
    const double area = 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;
    const double toKgM2 = physics::LiquidEquivalentDensity / area;

    planet::Planet saline{};
    saline.state.magmaOceanClosed = true;
    saline.state.co2Bar = 0.0;
    saline.state.oxygenBar = 0.0;
    saline.climate.surfaceKelvin = 272.0;
    saline.ocean.salinity = 35.0;
    saline.ocean.surfaceWater = 1.35e18;
    saline.hydrology.freshwaterVolume = 0.0;
    saline.ledger.iceSheetWater = 0.0;
    saline.ledger.waterInventory = saline.ocean.surfaceWater;

    const double dryMass = radiation::gasPressures({0.0, 0.0}, 0.0).totalPa / physics::Gravity;
    const double expectedDryE = 1000.0 * dryMass * 272.0;
    const double liqMass = saline.ocean.surfaceWater * toKgM2;
    const double expectedSalineLiquidE = expectedDryE + liqMass * 4184.0 * (272.0 - radiation::WaterTripleKelvin);
    const double gotSalineE = planet::surfaceEnthalpyJm2(saline);
    requireNear(gotSalineE, expectedSalineLiquidE, 1.0e-10,
                "272 K saline seawater (S=35) is 100% liquid in surfaceEnthalpyJm2");

    // Freshwater at 272 K is below 273.15 K and therefore partially frozen (strictly lower enthalpy).
    planet::Planet fresh = saline;
    fresh.ocean.salinity = 0.0;
    const double gotFreshE = planet::surfaceEnthalpyJm2(fresh);
    const double specificDiffJkg = (gotSalineE - gotFreshE) / liqMass;
    require(specificDiffJkg > 150'000.0,
            "272 K saline seawater has > 150 kJ/kg higher specific enthalpy than 272 K freshwater");

    // Melting 1 m³ equivalent (scaled to 1e12 m³ for clean double precision) at 273.16 K costs exact 333.55 MJ/m³.
    planet::Planet glacial = saline;
    glacial.climate.surfaceKelvin = radiation::WaterTripleKelvin;
    glacial.ocean.surfaceWater = 1.0e18;
    glacial.ledger.iceSheetWater = 1.0e15;
    glacial.ledger.waterInventory = glacial.ocean.surfaceWater + glacial.ledger.iceSheetWater;
    const double eBeforeTriple = planet::surfaceEnthalpyJm2(glacial);
    const double meltM3 = 1.0e12;
    glacial.ledger.iceSheetWater -= meltM3;
    glacial.ocean.surfaceWater += meltM3;
    const double eAfterTriple = planet::surfaceEnthalpyJm2(glacial);
    const double latentPerM3J = (eAfterTriple - eBeforeTriple) * area / meltM3;
    requireNear(latentPerM3J, radiation::IceFusionJkg * 1000.0, 1.0e-9,
                "Melting 1 m³ (1,000 kg) continental ice sheet at 273.16 K costs exact 333.55 MJ");

    // Above freezing (288 K modern Earth): melting 1 m³ ice sheet costs exact L_f + IAPWS h_liq(288 K).
    glacial.climate.surfaceKelvin = 288.0;
    glacial.ledger.iceSheetWater = 1.0e15;
    glacial.ocean.surfaceWater = 1.0e18;
    const double eBeforeWarm = planet::surfaceEnthalpyJm2(glacial);
    glacial.ledger.iceSheetWater -= meltM3;
    glacial.ocean.surfaceWater += meltM3;
    const double eAfterWarm = planet::surfaceEnthalpyJm2(glacial);
    const double warmMeltPerM3J = (eAfterWarm - eBeforeWarm) * area / meltM3;
    const double hLiq288 = radiation::waterVaporisationHeat(radiation::WaterTripleKelvin)
        + 2000.0 * (288.0 - radiation::WaterTripleKelvin) - radiation::waterVaporisationHeat(288.0);
    const double expectedWarmPerM3J = (radiation::IceFusionJkg + hLiq288) * 1000.0;
    requireNear(warmMeltPerM3J, expectedWarmPerM3J, 1.0e-9,
                "Melting 1 m³ continental ice sheet into 288 K ocean costs exact L_f + meltwater sensible heat");

    // 3. Production stepPlanetaryState regression: real continental ice-sheet melt inside
    //    stepPlanetaryState must draw exact fusion + meltwater enthalpy from the planetary heat
    //    budget (cooling surfaceKelvin relative to an identical ice-free control by exact
    //    dH_melt / C_eff) and must NEVER double-count on the subsequent substep.
    {
        planet::Planet base = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
        const auto& g = *base.grid;
        const size_t n = size_t(g.cells);
        base.time = astronomy::PresentAge;
        base.state.magmaOceanClosed = true;
        base.state.co2Bar = 4.0e-4;
        base.state.oxygenBar = 0.21;
        base.state.surfacePressurePa = 101325.0;
        base.state.boilingKelvin = 373.15;
        base.state.mantlePotentialKelvin = 1600.0;
        base.state.coreKelvin = 4000.0;
        base.state.lithosphereM = 1.0e5;
        base.state.heatPipeFlux = 0.0;
        base.state.magmaExtractionFlux = 0.0;
        base.state.volcanicExtrusionKgM2s = 0.0;
        base.climate.surfaceKelvin = 285.0;
        base.climate.temperature.assign(n, 285.0f);
        base.climate.precipitation.assign(n, 0.0f);
        base.topography.elevation.assign(n, 100.0f);
        base.topography.elevation[0] = -4000.0f;
        base.ocean.seaLevel = 0.0;
        base.ocean.oceanWet.assign(n, 0);
        base.ocean.oceanWet[0] = 1;
        base.ocean.oceanMask.assign(n, 0.0f);
        base.ocean.oceanMask[0] = 1.0f;
        base.ocean.seaSurfaceTemp.assign(n, 285.0f);
        base.ocean.seaIce.assign(n, 0.0f);
        base.ocean.salinity = 35.0;
        base.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);
        base.hydrology.freshwaterCellM3.assign(n, 0.0);
        base.hydrology.freshwaterVolume = 0.0;
        base.ledger.dissolvedWater = base.ledger.trappedWater = base.ledger.boundWater =
            base.ledger.slabWater = base.ledger.magmaticWater = base.ledger.escapedWater = 0.0;

        constexpr double TotalWaterM3 = 1.35e18;
        base.ledger.waterInventory = TotalWaterM3;

        planet::Planet control = base;
        control.ledger.iceSheetWater = 0.0;
        control.ice.thicknessM.assign(n, 0.0f);
        control.ocean.surfaceWater = TotalWaterM3;
        control.ocean.marineCellM3.assign(n, 0.0);
        control.ocean.marineCellM3[0] = TotalWaterM3;
        control.ledger.oceanSaltKg = 35.0 * TotalWaterM3;

        planet::Planet melting = base;
        melting.ice.thicknessM.assign(n, 0.0f);
        double initIceWaterM3 = 0.0;
        for (size_t i = 1; i < n; ++i) {
            melting.ice.thicknessM[i] = 5.0f;
            initIceWaterM3 += double(melting.ice.thicknessM[i]) * g.area[i] * glaciology::IceToWaterRatio;
        }
        melting.ledger.iceSheetWater = initIceWaterM3;
        melting.ocean.surfaceWater = TotalWaterM3 - initIceWaterM3;
        melting.ocean.marineCellM3.assign(n, 0.0);
        melting.ocean.marineCellM3[0] = melting.ocean.surfaceWater;
        melting.ledger.oceanSaltKg = 35.0 * melting.ocean.surfaceWater;

        const double eBeforeCtrl = planet::surfaceEnthalpyJm2(control);
        const double eBeforeMelt = planet::surfaceEnthalpyJm2(melting);
        // Short 1-year step so radiative damping (lambda * dt / C_eff ~ 0.5%) is negligible and
        // surfaceKelvin drops directly by dH_melt / C_eff.
        planet::stepPlanetaryState(control, 1.0);
        planet::stepPlanetaryState(melting, 1.0);

        const double meltedM3 = initIceWaterM3 - melting.ledger.iceSheetWater;
        require(meltedM3 > 0.99 * initIceWaterM3 && melting.ledger.iceSheetWater == 0.0,
                "Production stepPlanetaryState melts the warm continental ice sheet completely");
        const double deltaMKgM2 = meltedM3 * toKgM2;
        const double hLiq285 = radiation::waterVaporisationHeat(radiation::WaterTripleKelvin)
            + 2000.0 * (285.0 - radiation::WaterTripleKelvin) - radiation::waterVaporisationHeat(285.0);
        const double expectedLatentJm2 = deltaMKgM2 * (radiation::IceFusionJkg + hLiq285);
        requireNear(eBeforeCtrl - eBeforeMelt, expectedLatentJm2, 1.0e-9,
                    "Initial enthalpy deficit equals exact L_f + meltwater sensible heat of melted ice");

        // Effective planetary heat capacity C_eff = dE/dT evaluated at the post-melt state.
        planet::Planet probeHi = control, probeLo = control;
        probeHi.climate.surfaceKelvin += 0.1;
        probeLo.climate.surfaceKelvin -= 0.1;
        const double cEffJm2K = (planet::surfaceEnthalpyJm2(probeHi) - planet::surfaceEnthalpyJm2(probeLo)) / 0.2;
        const double gotDropK = control.climate.surfaceKelvin - melting.climate.surfaceKelvin;
        const double expectedDropK = expectedLatentJm2 / cEffJm2K;
        require(gotDropK > 0.0, "Ice-sheet melt cools surfaceKelvin relative to identical ice-free control");
        requireNear(gotDropK, expectedDropK, 2.0e-2,
                    "Production stepPlanetaryState ice-sheet melt cools surfaceKelvin by exact dH_melt / C_eff");

        // Subsequent substep with zero further melt must NEVER double-count latent heat:
        // radiative feedback strictly narrows the temperature gap toward equilibrium.
        planet::stepPlanetaryState(control, 1.0);
        planet::stepPlanetaryState(melting, 1.0);
        const double nextDropK = control.climate.surfaceKelvin - melting.climate.surfaceKelvin;
        require(nextDropK > 0.0 && nextDropK < gotDropK,
                "Subsequent substep relaxes radiatively without double-counting glacial melt enthalpy");
    }
}

void checkWeatherLatentHeatingLakeCoherenceAndMagmaticSync() {
    // Audit P1 (Task 2):
    // 1. ECMWF IFS Eq. 12.24 condensation/evaporation latent heating warms condensing columns relative to dry ones.
    // 2. Shallow lake evaporating dry in SpectralAir is also dry in WorldQuery & samplePlanetTerrain (and stays dry after resync).
    // 3. Live magmatic water emission into Planet immediately syncs from interiorMassKg -> uncondensedMassKg in SpectralAir.
    planet::Planet p = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
    const auto& g = *p.grid;
    const size_t n = size_t(g.cells);
    p.state.magmaOceanClosed = true;
    p.state.co2Bar = 0.0004;
    p.state.oxygenBar = 0.21;
    p.state.surfacePressurePa = 101325.0;
    p.state.boilingKelvin = 373.15;
    p.climate.surfaceKelvin = 293.15;
    p.climate.temperature.assign(n, 293.15f);
    p.climate.precipitation.assign(n, 0.0f);
    p.topography.elevation.assign(n, 100.0f);
    p.ocean.seaLevel = 0.0;
    p.ocean.oceanWet.assign(n, 0);
    p.ocean.oceanMask.assign(n, 0.0f);
    p.ocean.marineCellM3.assign(n, 0.0);
    p.ocean.seaSurfaceTemp.assign(n, 293.15f);
    p.ocean.seaIce.assign(n, 0.0f);
    p.ocean.oceanWet[0] = 1;
    p.ocean.oceanMask[0] = 1.0f;
    p.topography.elevation[0] = -1000.0f;
    p.ocean.marineCellM3[0] = g.area[0] * 1000.0;

    // Place a shallow isolated lake (0.02 m deep) on land cell 1.
    const size_t lakeCell = 1;
    const double lakeVolM3 = 0.02 * g.area[lakeCell];
    p.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);
    p.hydrology.freshwaterCellM3.assign(n, 0.0);
    p.hydrology.freshwaterLevel[lakeCell] = p.topography.elevation[lakeCell] + 0.02;
    p.hydrology.freshwaterCellM3[lakeCell] = lakeVolM3;
    p.hydrology.freshwaterVolume = lakeVolM3;
    p.hydrology.riverLevel.assign(n, ocean::DryWaterLevel);
    p.hydrology.riverDischarge.assign(n, 0.0f);
    p.ocean.surfaceWater = p.ocean.marineCellM3[0] + lakeVolM3;
    p.ledger.dissolvedWater = p.ledger.trappedWater = p.ledger.boundWater = p.ledger.slabWater = p.ledger.iceSheetWater = p.ledger.escapedWater = 0.0;
    p.ledger.magmaticWater = 1.0e12;
    p.ledger.waterInventory = p.ocean.surfaceWater + p.ledger.magmaticWater + 1.0e13;

    // 2a. Latent heating: compare condensing supersaturated column vs non-condensing subsaturated column.
    const auto ctx = planet::planetSpectralAirContext(p);
    weather::SpectralAir wetAir = weather::makeSpectralAir(ctx, 16);
    std::fill(wetAir.vorticity.begin(), wetAir.vorticity.end(), 0.0);
    std::fill(wetAir.zetaRe.begin(), wetAir.zetaRe.end(), 0.0);
    std::fill(wetAir.zetaIm.begin(), wetAir.zetaIm.end(), 0.0);
    std::fill(wetAir.eastWind.begin(), wetAir.eastWind.end(), 0.0);
    std::fill(wetAir.northWind.begin(), wetAir.northWind.end(), 0.0);
    std::fill(wetAir.temperature.begin(), wetAir.temperature.end(), 293.15);
    std::fill(wetAir.cloudCover.begin(), wetAir.cloudCover.end(), 0.0);
    std::fill(wetAir.soilMoisture.begin(), wetAir.soilMoisture.end(), 0.0);
    std::fill(wetAir.surfaceWater.begin(), wetAir.surfaceWater.end(), 0.0);
    std::fill(wetAir.snowpack.begin(), wetAir.snowpack.end(), 0.0);
    weather::SpectralAir dryAir = wetAir;
    const double cap293 = weather::vapourCapacity(293.15);
    std::fill(wetAir.moisture.begin(), wetAir.moisture.end(), 1.35 * cap293);
    std::fill(dryAir.moisture.begin(), dryAir.moisture.end(), 0.50 * cap293);
    const astronomy::Instant inst{.epoch = astronomy::J2000, .seconds = 86400.0 * 172.0, .age = 0.0};
    weather::stepSpectralAir(wetAir, ctx, inst, 900.0, nullptr);
    weather::stepSpectralAir(dryAir, ctx, inst, 900.0, nullptr);
    double sumWetT = 0.0, sumDryT = 0.0, sumPrecipKgM2 = 0.0;
    for (size_t i = 0; i < wetAir.temperature.size(); ++i) {
        sumWetT += wetAir.temperature[i];
        sumDryT += dryAir.temperature[i];
        sumPrecipKgM2 += wetAir.precipitation[i] * 1000.0 * 900.0;
    }
    const double meanDT = (sumWetT - sumDryT) / double(wetAir.temperature.size());
    const double meanCondKgM2 = sumPrecipKgM2 / double(wetAir.temperature.size());
    require(meanCondKgM2 > 0.5 && meanDT > 0.10,
            "ECMWF IFS Eq. 12.24 condensation latent heating measurably warms condensing air columns");

    // 2b. Shallow lake drying coherence between SpectralAir and WorldQuery / samplePlanetTerrain.
    planet::World w{};
    w.planet = p;
    w.air = weather::makeSpectralAir(planet::planetSpectralAirContext(w.planet), 16);
    w.instant = inst;
    w.air.timeSeconds = inst.seconds;
    w.sky = astronomy::skyAt(w.instant);
    const geometry::Vec3 lakeDir = g.centre[lakeCell];
    const auto beforeSurf = planet::sampleSurface(w, lakeDir);
    const auto beforeCol = planet::samplePlanetTerrain(w, lakeDir);
    require(beforeSurf.waterDepth > 0.01 && beforeCol.freshwaterLevel > beforeCol.ground,
            "Shallow lake is initially wet in both sampleSurface and samplePlanetTerrain");
    // Evaporate the shallow lake completely dry in SpectralAir (warm dry wind over lake).
    std::fill(w.air.temperature.begin(), w.air.temperature.end(), 315.0);
    std::fill(w.air.moisture.begin(), w.air.moisture.end(), 0.0);
    std::fill(w.air.eastWind.begin(), w.air.eastWind.end(), 12.0);
    for (int step = 0; step < 64 && w.air.waterLedger.lakeMassKg > 0.0; ++step) {
        std::fill(w.air.moisture.begin(), w.air.moisture.end(), 0.0);
        weather::stepSpectralAir(w.air, planet::planetSpectralAirContext(w.planet), w.instant, 3600.0, nullptr);
    }
    require(w.air.waterLedger.lakeMassKg == 0.0, "Shallow lake evaporates completely dry in SpectralAir");
    const auto afterSurf = planet::sampleSurface(w, lakeDir);
    const auto afterCol = planet::samplePlanetTerrain(w, lakeDir);
    require(afterSurf.waterDepth == 0.0 && afterSurf.freshwaterLevel == ocean::DryWaterLevel
                && afterCol.freshwaterLevel == ocean::DryWaterLevel,
            "Evaporated dry lake is also dry in WorldQuery (sampleSurface) and Player/Wave view (samplePlanetTerrain)");
    // Re-syncing SpectralAir with unchanged geological target keeps BOTH Air and WorldQuery dry.
    weather::syncSpectralAirSurface(w.air, planet::planetSpectralAirContext(w.planet));
    const auto resyncSurf = planet::sampleSurface(w, lakeDir);
    require(w.air.waterLedger.lakeMassKg == 0.0 && resyncSurf.waterDepth == 0.0,
            "Post-resync unchanged geological lake target preserves dry coherence across Air and WorldQuery");

    // 2c. Live magmatic water emission immediately transitions interiorMassKg -> uncondensedMassKg in SpectralAir.
    const double interiorBefore = w.air.waterLedger.interiorMassKg;
    const double uncondBefore = w.air.waterLedger.uncondensedMassKg;
    const double totalBefore = w.air.waterLedger.totalMassKg();
    const double emitM3 = 2.5e11;
    w.planet.ledger.magmaticWater -= emitM3;
    weather::stepSpectralAir(w.air, planet::planetSpectralAirContext(w.planet), w.instant, 900.0, nullptr);
    requireNear(interiorBefore - w.air.waterLedger.interiorMassKg, emitM3 * 1000.0, 1.0e-12,
                "Live magmatic water emission immediately debits SpectralAir interiorMassKg");
    requireNear(w.air.waterLedger.uncondensedMassKg - uncondBefore, emitM3 * 1000.0, 1.0e-12,
                "Live magmatic water emission immediately credits SpectralAir uncondensedMassKg");
    requireNear(w.air.waterLedger.totalMassKg(), totalBefore, 1.0e-12,
                "Live magmatic water sync conserves closed WaterCycleLedger totalMassKg");
}

void checkThermohalineAmocAndAnoxia() {
    // Issue #13: TEOS-10 EOS, sea-ice brine rejection, directional 2-layer AMOC (Norway vs Labrador),
    // Younger Dryas polar freshwater shutdown, convergence fog belts, and hothouse anoxia -> black shales.
    constexpr double OmegaEarth = 7.292115e-5;
    constexpr double SecPerYear = 365.25 * 86400.0;

    // (a0) Linearized UNESCO/TEOS-10 EOS (IOC/SCOR/IAPSO 2010): rho(283.15 K, 35 kg/m³) = 1027 kg/m³.
    requireNear(ocean::seawaterDensityKgM3(283.15, 35.0), 1027.0, 1.0e-12, "TEOS-10 anchor density (10 C, S=35)");
    requireNear(ocean::seawaterDensityKgM3(273.15, 35.0) - ocean::seawaterDensityKgM3(283.15, 35.0),
                1027.0 * 1.67e-4 * 10.0, 1.0e-12, "TEOS-10 thermal contraction (+1.715 kg/m³ per -10 K)");
    requireNear(ocean::seawaterDensityKgM3(283.15, 37.0) - ocean::seawaterDensityKgM3(283.15, 35.0),
                1027.0 * 7.6e-4 * 2.0, 1.0e-12, "TEOS-10 haline contraction (+1.561 kg/m³ per +2 kg/m³)");

    // Build an Atlantic-like meridional ocean basin (lon in [-60 deg, +15 deg], lat in [-58 deg, +80 deg]) on L4.
    const grid::IcoGrid g = grid::makeIcoGrid(4);
    const size_t n = size_t(g.cells);
    auto makeAtlantic = [&](double surfK, double depthM) {
        ocean::OceanState oc{};
        oc.seaLevel = 0.0;
        oc.salinity = 35.0;
        oc.oceanWet.assign(n, 0);
        oc.marinePoolLevel.assign(n, ocean::DryWaterLevel);
        std::vector<float> elev(n, 500.0f);
        double wetVol = 0.0;
        for (size_t i = 0; i < n; ++i) {
            const double latDeg = std::asin(std::clamp(g.centre[i].z, -1.0, 1.0)) * (180.0 / std::numbers::pi);
            const double lonDeg = std::atan2(g.centre[i].y, g.centre[i].x) * (180.0 / std::numbers::pi);
            if (lonDeg >= -60.0 && lonDeg <= 15.0 && latDeg >= -58.0 && latDeg <= 80.0) {
                oc.oceanWet[i] = 1;
                elev[i] = float(-depthM);
                wetVol += depthM * g.area[i];
            }
        }
        oc.surfaceWater = wetVol;
        return std::tuple{oc, elev, wetVol, surfK};
    };
    const std::vector<float> precip(n, 1.0f);
    auto makeIn = [&](ocean::OceanState& oc, const std::vector<float>& elev, double surfK, double dtSec = 0.0) {
        return ocean::OceanSolveInput{
            .grid = g, .elevation = elev, .ocean = oc, .precipitation = precip,
            .timeYears = astronomy::PresentAge, .omega = OmegaEarth,
            .surfaceKelvin = surfK, .boilingKelvin = 373.15, .surfacePressurePa = 101325.0,
            .dryGases = {40.0, 21'000.0}, .dtSec = dtSec,
        };
    };
    const auto sumSalt = [](const ocean::OceanState& oc) {
        double s = 0.0;
        for (double m : oc.saltMassKg) s += m;
        return s;
    };

    // (a) Modern Atlantic basin: 55-68 N E-W coastal asymmetry (Norway warmer than Labrador) + salt/water closure.
    auto [atlBase, atlElev, atlVol, atlSurfK] = makeAtlantic(288.0, 3500.0);
    ocean::solveOcean(makeIn(atlBase, atlElev, atlSurfK));
    const double expectedSaltKg = 35.0 * atlVol;
    requireNear(sumSalt(atlBase), expectedSaltKg, 1.0e-12, "Atlantic AMOC conserves total ocean salt (< 1e-12)");
    double norwaySst = 0.0, norwayA = 0.0, labradorSst = 0.0, labradorA = 0.0;
    double fogFrontPeak = 0.0, fogFrontSum = 0.0, fogFrontA = 0.0, fogSubtropSum = 0.0, fogSubtropA = 0.0;
    for (size_t i = 0; i < n; ++i) {
        if (!atlBase.oceanWet[i]) {
            require(atlBase.convergenceFog[i] == 0.0f && atlBase.deepVentilation[i] == 0.0f
                        && atlBase.anoxiaIndex[i] == 0.0f && atlBase.blackShaleDepositedM[i] == 0.0f,
                    "Dry land has zero fog, deepVentilation, anoxiaIndex, and blackShale");
            continue;
        }
        const double latDeg = std::asin(std::clamp(g.centre[i].z, -1.0, 1.0)) * (180.0 / std::numbers::pi);
        const double lonDeg = std::atan2(g.centre[i].y, g.centre[i].x) * (180.0 / std::numbers::pi);
        if (latDeg >= 55.0 && latDeg <= 68.0) {
            if (lonDeg >= -5.0 && lonDeg <= 15.0) { norwaySst += g.area[i] * atlBase.seaSurfaceTemp[i]; norwayA += g.area[i]; }
            if (lonDeg >= -60.0 && lonDeg <= -40.0) { labradorSst += g.area[i] * atlBase.seaSurfaceTemp[i]; labradorA += g.area[i]; }
        }
        if (latDeg >= 36.0 && latDeg <= 58.0 && lonDeg >= -60.0 && lonDeg <= -35.0) {
            fogFrontPeak = std::max(fogFrontPeak, double(atlBase.convergenceFog[i]));
            fogFrontSum += g.area[i] * atlBase.convergenceFog[i];
            fogFrontA += g.area[i];
        }
        if (latDeg >= 15.0 && latDeg <= 32.0 && lonDeg >= -35.0 && lonDeg <= -10.0) {
            fogSubtropSum += g.area[i] * atlBase.convergenceFog[i];
            fogSubtropA += g.area[i];
        }
    }
    norwaySst /= norwayA;
    labradorSst /= labradorA;
    const double ewAsymK = norwaySst - labradorSst;
    const double fogFrontMean = fogFrontSum / fogFrontA;
    const double fogSubtropMean = fogSubtropSum / fogSubtropA;
    std::cout << "  [AMOC] Norway=" << (norwaySst - 273.15) << " C vs Labrador=" << (labradorSst - 273.15)
              << " C (E-W asym=" << ewAsymK << " K, str=" << atlBase.overturningStrength
              << ", fogPeak=" << fogFrontPeak << ", fogFront=" << fogFrontMean << " vs subtrop=" << fogSubtropMean << ")\n";
    require(atlBase.overturningStrength > 0.35f, "Modern Atlantic has active thermohaline overturning");
    require(ewAsymK > 4.0, "Directional 2-layer AMOC produces strong 55-68 N Norway-vs-Labrador E-W warming asymmetry");
    require(fogFrontPeak > 0.30 && fogFrontMean > 2.5 * std::max(1.0e-4, fogSubtropMean),
            "Convergence fog belt activates at opposing western-boundary / polar-front meeting");

    // (a2) Strict < 1e-12 global heat & salt conservation on an active 2-layer AMOC step with unequal depths.
    {
        auto [consOc, consElev, consVol, _] = makeAtlantic(288.0, 60.0);
        consOc.seaSurfaceTemp.assign(n, 288.0f);
        consOc.oceanSalinity.assign(n, 35.0f);
        double volActual = 0.0;
        for (size_t i = 0; i < n; ++i) {
            if (!consOc.oceanWet[i]) continue;
            const double depthM = (i % 2 == 0) ? 20.0 : 60.0;
            consElev[i] = float(-depthM);
            volActual += depthM * g.area[i];
            const double absZ = std::abs(g.centre[i].z);
            consOc.seaSurfaceTemp[i] = float(298.0 - 20.0 * absZ * absZ); // all >= 278 K (unclamped, ice-free)
            consOc.oceanSalinity[i] = float(34.0 + 3.0 * absZ * absZ);
        }
        consOc.surfaceWater = volActual;
        double saltPre = 0.0;
        std::vector<double> priorT(n, 0.0);
        for (size_t i = 0; i < n; ++i) {
            if (!consOc.oceanWet[i]) continue;
            priorT[i] = double(consOc.seaSurfaceTemp[i]);
            saltPre += double(-consElev[i]) * g.area[i] * double(consOc.oceanSalinity[i]);
        }
        consOc.salinity = saltPre / volActual;
        const std::vector<geometry::Vec3> noWind(n, geometry::Vec3{});
        constexpr double DtHeat = 20.0 * 86400.0;
        auto in = makeIn(consOc, consElev, 288.0, DtHeat);
        in.ledgerSaltKg = saltPre;
        ocean::solveOcean(in, noWind);
        const auto& ws = ocean::oceanWorkspace();
        double netRate = 0.0, rateScale = 0.0;
        for (size_t i = 0; i < n; ++i) {
            if (!consOc.oceanWet[i]) continue;
            const double hMix = std::min(60.0, double(-consElev[i]));
            const double vMix = g.area[i] * hMix;
            const double invTau = (60.0 / hMix) / (110.0 * 86400.0);
            const double dTdt = (ws.sst[i] - priorT[i]) / DtHeat;
            const double relax = (ws.sst[i] - ws.eqSst[i]) * invTau;
            netRate += vMix * (dTdt + relax);
            rateScale += vMix * std::abs(dTdt);
        }
        const double heatErr = std::abs(netRate) / std::max(1.0, rateScale);
        const double saltErr = std::abs(sumSalt(consOc) - saltPre) / saltPre;
        std::cout << "  [AMOC-Cons] str=" << consOc.overturningStrength << " heatErr=" << heatErr << " saltErr=" << saltErr << "\n";
        require(consOc.overturningStrength > 0.05f && heatErr < 1.0e-12 && saltErr < 1.0e-12,
                "Active directional 2-layer AMOC conserves global ocean heat and salt to < 1e-12");
    }

    // (b) Younger Dryas polar freshwater pulse suppresses AMOC & cools downwind Norway coast by 5-10 C.
    auto [atlYD, ydElev, ydVol, ydSurfK] = makeAtlantic(288.0, 3500.0);
    std::vector<double> meltPulseM3Yr(n, 0.0);
    double pulseArea = 0.0;
    for (size_t i = 0; i < n; ++i) {
        if (!atlYD.oceanWet[i]) continue;
        const double latDeg = std::asin(std::clamp(g.centre[i].z, -1.0, 1.0)) * (180.0 / std::numbers::pi);
        if (latDeg >= 52.0) pulseArea += g.area[i];
    }
    constexpr double PulseSv = 0.35e6; // 0.35 Sv Laurentide / Lake Agassiz meltwater pulse (Broecker et al. 1990)
    for (size_t i = 0; i < n; ++i) {
        if (!atlYD.oceanWet[i]) continue;
        const double latDeg = std::asin(std::clamp(g.centre[i].z, -1.0, 1.0)) * (180.0 / std::numbers::pi);
        if (latDeg >= 52.0) meltPulseM3Yr[i] = (PulseSv * SecPerYear) * (g.area[i] / pulseArea);
    }
    auto ydIn = makeIn(atlYD, ydElev, ydSurfK);
    ydIn.ablationMeltM3Yr = meltPulseM3Yr;
    ocean::solveOcean(ydIn);
    double norwayYd = 0.0;
    for (size_t i = 0; i < n; ++i) {
        if (!atlYD.oceanWet[i]) continue;
        const double latDeg = std::asin(std::clamp(g.centre[i].z, -1.0, 1.0)) * (180.0 / std::numbers::pi);
        const double lonDeg = std::atan2(g.centre[i].y, g.centre[i].x) * (180.0 / std::numbers::pi);
        if (latDeg >= 55.0 && latDeg <= 68.0 && lonDeg >= -5.0 && lonDeg <= 15.0)
            norwayYd += g.area[i] * atlYD.seaSurfaceTemp[i];
    }
    norwayYd /= norwayA;
    const double ydCoolingK = norwaySst - norwayYd;
    std::cout << "  [YoungerDryas] str: " << atlBase.overturningStrength << " -> " << atlYD.overturningStrength
              << " | Norway: " << (norwaySst - 273.15) << " C -> " << (norwayYd - 273.15)
              << " C (cooling=" << ydCoolingK << " K)\n";
    require(atlYD.overturningStrength < 0.5f * atlBase.overturningStrength,
            "Polar freshwater pulse strongly suppresses overturningStrength");
    require(ydCoolingK >= 5.0 && ydCoolingK <= 11.0,
            "Younger Dryas AMOC shutdown cools downwind eastern coast by 5-10 C regime");
    requireNear(sumSalt(atlYD), 35.0 * ydVol, 1.0e-12, "Younger Dryas freshwater dilution still conserves global salt (< 1e-12)");

    // (b2) Coastal terrestrial glacier ablation routed into adjacent polar ocean + river runoff also freshens & suppresses AMOC.
    {
        auto [landYd, landElev, landVol, _] = makeAtlantic(288.0, 3500.0);
        std::vector<double> landMeltM3Yr(n, 0.0), riverM3Yr(n, 0.0);
        int coastalLandCells = 0;
        for (size_t i = 0; i < n; ++i) {
            if (landYd.oceanWet[i]) continue;
            const double latDeg = std::asin(std::clamp(g.centre[i].z, -1.0, 1.0)) * (180.0 / std::numbers::pi);
            if (latDeg < 52.0) continue;
            bool adjWet = false;
            for (uint8_t k = 0; k < g.degree[i]; ++k)
                if (landYd.oceanWet[size_t(g.neighbors[i][k])]) adjWet = true;
            if (adjWet) ++coastalLandCells;
        }
        for (size_t i = 0; i < n; ++i) {
            if (landYd.oceanWet[i]) continue;
            const double latDeg = std::asin(std::clamp(g.centre[i].z, -1.0, 1.0)) * (180.0 / std::numbers::pi);
            if (latDeg < 52.0) continue;
            bool adjWet = false;
            for (uint8_t k = 0; k < g.degree[i]; ++k)
                if (landYd.oceanWet[size_t(g.neighbors[i][k])]) adjWet = true;
            if (adjWet) {
                landMeltM3Yr[i] = (0.25e6 * SecPerYear) / double(coastalLandCells);
                riverM3Yr[i] = (0.10e6 * SecPerYear) / double(coastalLandCells);
            }
        }
        auto landIn = makeIn(landYd, landElev, 288.0);
        landIn.ablationMeltM3Yr = landMeltM3Yr;
        landIn.riverRunoffM3Yr = riverM3Yr;
        ocean::solveOcean(landIn);
        require(landYd.overturningStrength < 0.5f * atlBase.overturningStrength,
                "Coastal land glacial ablation + river runoff suppresses polar overturning");
        requireNear(sumSalt(landYd), 35.0 * landVol, 1.0e-12,
                    "Coastal glacial ablation + river runoff conserves total ocean salt (< 1e-12)");
    }

    // (c) Sea-ice brine rejection raises polar salinity & TEOS-10 density while conserving total ocean salt (< 1e-12).
    {
        auto [brineOc, brineElev, brineVol, _] = makeAtlantic(283.0, 3500.0);
        brineOc.seaSurfaceTemp.assign(n, 283.0f);
        brineOc.oceanSalinity.assign(n, 35.0f);
        brineOc.seaIce.assign(n, 0.0f);
        const double initSaltKg = 35.0 * brineVol;
        auto in = makeIn(brineOc, brineElev, 283.0, 365.25 * 86400.0);
        in.ledgerSaltKg = initSaltKg;
        ocean::solveOcean(in);
        double iceSalSum = 0.0, iceRhoSum = 0.0, iceRhoNoBrineSum = 0.0, iceArea = 0.0;
        for (size_t i = 0; i < n; ++i) {
            if (!brineOc.oceanWet[i] || brineOc.seaIce[i] < 0.5f) continue;
            iceSalSum += g.area[i] * brineOc.oceanSalinity[i];
            iceRhoSum += g.area[i] * ocean::seawaterDensityKgM3(brineOc.seaSurfaceTemp[i], brineOc.oceanSalinity[i]);
            iceRhoNoBrineSum += g.area[i] * ocean::seawaterDensityKgM3(brineOc.seaSurfaceTemp[i], 35.0);
            iceArea += g.area[i];
        }
        require(iceArea > 0.0, "Cold 283 K Atlantic forms polar sea ice");
        const double meanIceSal = iceSalSum / iceArea;
        const double rhoGain = (iceRhoSum - iceRhoNoBrineSum) / iceArea;
        // Compare against an identical ice-free control (higher surfaceKelvin) to measure pure brine salinity enrichment.
        auto [noIceOc, noIceElev, noIceVol, _2] = makeAtlantic(298.0, 3500.0);
        ocean::solveOcean(makeIn(noIceOc, noIceElev, 298.0));
        double noIcePolarSal = 0.0;
        for (size_t i = 0; i < n; ++i)
            if (brineOc.oceanWet[i] && brineOc.seaIce[i] >= 0.5f) noIcePolarSal += g.area[i] * noIceOc.oceanSalinity[i];
        noIcePolarSal /= iceArea;
        const double salEnrich = meanIceSal - noIcePolarSal;
        std::cout << "  [BrineRejection] polarIceSal=" << meanIceSal << " vs iceFreePolar=" << noIcePolarSal
                  << " (dS=+" << salEnrich << " kg/m^3, rhoGainVs35=+" << rhoGain << " kg/m^3)\n";
        require(meanIceSal > 35.2 && salEnrich > 0.8 && rhoGain > 0.15,
                "Sea-ice brine rejection raises polar salinity and TEOS-10 density");
        requireNear(sumSalt(brineOc), initSaltKg, 1.0e-12, "Sea-ice brine rejection conserves total ocean salt (< 1e-12)");
    }

    // (e) Sluggish hothouse anoxia: surface solveOcean computes instantaneous ventilation/anoxia WITHOUT
    //     synthesizing persistent blackShaleDepositedM (even on positive dtSec); committed-time depositBlackShale
    //     deposits seafloor black shale on the hothouse ocean and zero on the well-ventilated cold ocean.
    {
        auto [hotOc, hotElev, hotVol, _] = makeAtlantic(314.0, 3500.0);
        ocean::solveOcean(makeIn(hotOc, hotElev, 314.0, 1.0e5 * SecPerYear));
        double hotPubShaleMax = 0.0;
        for (float s : hotOc.blackShaleDepositedM) hotPubShaleMax = std::max(hotPubShaleMax, double(s));
        require(hotPubShaleMax == 0.0,
                "Surface solveOcean never deposits persistent blackShaleDepositedM even on positive dtSec");

        auto makeDepositIn = [&](ocean::OceanState& oc, const std::vector<float>& elev, double surfK, double dtYr) {
            return ocean::BlackShaleDepositInput{
                .grid = g, .elevation = elev, .ocean = oc, .precipitation = precip,
                .omega = OmegaEarth, .surfaceKelvin = surfK, .boilingKelvin = 373.15,
                .surfacePressurePa = 101325.0, .dryGases = {40.0, 21'000.0}, .dtYears = dtYr,
            };
        };
        ocean::OceanState coldDeposit = atlBase;
        ocean::depositBlackShale(makeDepositIn(coldDeposit, atlElev, 288.0, 1.0e5));
        ocean::depositBlackShale(makeDepositIn(hotOc, hotElev, 314.0, 1.0e5));

        double coldVent = 0.0, coldAnoxMax = 0.0, coldShaleMax = 0.0;
        double hotVent = 0.0, hotAnox = 0.0, hotShale = 0.0, wetA = 0.0;
        for (size_t i = 0; i < n; ++i) {
            if (!atlBase.oceanWet[i]) continue;
            wetA += g.area[i];
            coldVent += g.area[i] * atlBase.deepVentilation[i];
            coldAnoxMax = std::max(coldAnoxMax, double(atlBase.anoxiaIndex[i]));
            coldShaleMax = std::max(coldShaleMax, double(coldDeposit.blackShaleDepositedM[i]));
            hotVent += g.area[i] * hotOc.deepVentilation[i];
            hotAnox += g.area[i] * hotOc.anoxiaIndex[i];
            hotShale += g.area[i] * hotOc.blackShaleDepositedM[i];
        }
        coldVent /= wetA; hotVent /= wetA; hotAnox /= wetA; hotShale /= wetA;
        std::cout << "  [Redox] cold(vent=" << coldVent << ", anoxMax=" << coldAnoxMax << ", shaleMax=" << coldShaleMax
                  << ") vs hothouse(str=" << hotOc.overturningStrength << ", vent=" << hotVent
                  << ", anox=" << hotAnox << ", shale=" << hotShale << " m)\n";
        require(hotOc.overturningStrength < 0.25f * atlBase.overturningStrength,
                "Hothouse ocean has sluggish thermohaline overturning");
        require(coldVent > 0.55 && coldAnoxMax == 0.0 && coldShaleMax == 0.0,
                "Well-ventilated cold ocean remains oxic with zero seafloor black shale");
        require(hotVent < 0.25 && hotAnox > 0.50 && hotShale > 0.5,
                "Committed-time depositBlackShale deposits organic-rich seafloor black shale under sluggish hothouse anoxia");

        // (e2) Black shale history preservation across ALL surface publish dtSec (>= 0) & idempotency:
        //  - Existing 1.0 m blackShaleDepositedM on oxic or anoxic cells MUST be preserved identically at 1.0 m
        //    across repeated dtSec == 0 AND positive-dtSec publishes (never zeroed or mutated by solveOcean).
        auto [histOc, histElev, histVol, _h] = makeAtlantic(288.0, 3500.0);
        histOc.blackShaleDepositedM.assign(n, 0.0f);
        size_t testWetCell = n;
        for (size_t i = 0; i < n; ++i) {
            if (histOc.oceanWet[i]) { testWetCell = i; histOc.blackShaleDepositedM[i] = 1.0f; break; }
        }
        require(testWetCell < n, "Found wet cell for black shale history preservation check");
        ocean::solveOcean(makeIn(histOc, histElev, 288.0, 0.0));
        require(histOc.anoxiaIndex[testWetCell] == 0.0f && histOc.blackShaleDepositedM[testWetCell] == 1.0f,
                "Oxic dtSec==0 publish preserves existing 1.0 m blackShaleDepositedM without zeroing");
        const auto histAfterFirst = histOc;
        // Equilibrium publish clears spatial salt cache (matching weather::finalizeClimate) while keeping blackShaleDepositedM.
        histOc.oceanSalinity.clear();
        histOc.saltMassKg.clear();
        histOc.prevMarineDepthM.clear();
        ocean::solveOcean(makeIn(histOc, histElev, 288.0, 0.0));
        require(histOc == histAfterFirst && histOc.blackShaleDepositedM[testWetCell] == 1.0f,
                "Repeated dtSec==0 publish on oxic ocean with 1.0 m black shale is 100% bit-exact idempotent");

        auto [freshHot, freshHotElev, freshHotVol, _fh] = makeAtlantic(314.0, 3500.0);
        freshHot.blackShaleDepositedM.assign(n, 0.0f);
        freshHot.blackShaleDepositedM[testWetCell] = 1.0f;
        ocean::solveOcean(makeIn(freshHot, freshHotElev, 314.0, 0.0));
        double freshAnoxMax = 0.0;
        for (size_t i = 0; i < n; ++i)
            if (freshHot.oceanWet[i]) freshAnoxMax = std::max(freshAnoxMax, double(freshHot.anoxiaIndex[i]));
        require(freshAnoxMax > 0.50 && freshHot.blackShaleDepositedM[testWetCell] == 1.0f,
                "Fresh anoxic publish at dtSec==0 reports anoxiaIndex > 0.50 while preserving existing black shale");
        const auto freshHotFirst = freshHot;
        freshHot.oceanSalinity.clear();
        freshHot.saltMassKg.clear();
        freshHot.prevMarineDepthM.clear();
        ocean::solveOcean(makeIn(freshHot, freshHotElev, 314.0, 0.0));
        require(freshHot == freshHotFirst,
                "Repeated dtSec==0 publish on anoxic ocean is 100% bit-exact idempotent");
        ocean::solveOcean(makeIn(freshHot, freshHotElev, 314.0, 1.0e5 * SecPerYear));
        require(freshHot.blackShaleDepositedM == freshHotFirst.blackShaleDepositedM,
                "Positive-dtSec solveOcean on anoxic ocean preserves existing blackShaleDepositedM identically");
    }

    // (b3) Time-series Younger Dryas transient test over sequential positive-dt steps:
    //      baseline strong AMOC -> polar meltwater pulse -> AMOC collapse & coastal cooling ->
    //      pulse stops -> AMOC recovery & re-warming (strict salt conservation at every step).
    {
        auto [trOc, trElev, trVol, _] = makeAtlantic(288.0, 3500.0);
        const double trSaltKg = 35.0 * trVol;
        auto norwayMean = [&](const ocean::OceanState& oc) {
            double s = 0.0, a = 0.0;
            for (size_t i = 0; i < n; ++i) {
                if (!oc.oceanWet[i]) continue;
                const double latDeg = std::asin(std::clamp(g.centre[i].z, -1.0, 1.0)) * (180.0 / std::numbers::pi);
                const double lonDeg = std::atan2(g.centre[i].y, g.centre[i].x) * (180.0 / std::numbers::pi);
                if (latDeg >= 55.0 && latDeg <= 68.0 && lonDeg >= -5.0 && lonDeg <= 15.0) {
                    s += g.area[i] * oc.seaSurfaceTemp[i];
                    a += g.area[i];
                }
            }
            return s / a;
        };
        constexpr double DtStepSec = 90.0 * 86400.0; // 90-day sequential transient step
        // Spin up baseline strong AMOC.
        {
            auto in = makeIn(trOc, trElev, 288.0, 0.0);
            in.ledgerSaltKg = trSaltKg;
            ocean::solveOcean(in);
        }
        const float baseStr = trOc.overturningStrength;
        const double baseNorway = norwayMean(trOc);
        require(baseStr > 0.35f, "Transient Younger Dryas starts from strong baseline AMOC");

        // Phase 1: apply 0.35 Sv polar meltwater pulse across 10 sequential positive-dt steps.
        float minPulseStr = baseStr;
        double minPulseNorway = baseNorway;
        for (int step = 0; step < 10; ++step) {
            auto in = makeIn(trOc, trElev, 288.0, DtStepSec);
            in.ledgerSaltKg = trSaltKg;
            in.ablationMeltM3Yr = meltPulseM3Yr;
            ocean::solveOcean(in);
            requireNear(sumSalt(trOc), trSaltKg, 1.0e-12, "Younger Dryas pulse step conserves global salt (< 1e-12)");
            minPulseStr = std::min(minPulseStr, trOc.overturningStrength);
            minPulseNorway = std::min(minPulseNorway, norwayMean(trOc));
        }
        const float collapsedStr = trOc.overturningStrength;
        const double collapsedNorway = norwayMean(trOc);
        const double transientCoolingK = baseNorway - collapsedNorway;

        // Phase 2: turn meltwater pulse off across 12 sequential positive-dt steps -> AMOC recovery & re-warming.
        for (int step = 0; step < 12; ++step) {
            auto in = makeIn(trOc, trElev, 288.0, DtStepSec);
            in.ledgerSaltKg = trSaltKg;
            ocean::solveOcean(in);
            requireNear(sumSalt(trOc), trSaltKg, 1.0e-12, "Younger Dryas recovery step conserves global salt (< 1e-12)");
        }
        const float recoveredStr = trOc.overturningStrength;
        const double recoveredNorway = norwayMean(trOc);
        std::cout << "  [YD-Transient] str: " << baseStr << " -> " << collapsedStr << " -> " << recoveredStr
                  << " | Norway: " << (baseNorway - 273.15) << " C -> " << (collapsedNorway - 273.15)
                  << " C -> " << (recoveredNorway - 273.15) << " C\n";
        require(collapsedStr < 0.5f * baseStr && transientCoolingK >= 5.0,
                "Sequential meltwater pulse collapses AMOC and cools downwind Norway coast by >= 5 K");
        require(recoveredStr > 0.85f * baseStr && recoveredNorway > collapsedNorway + 4.0
                    && std::abs(recoveredNorway - baseNorway) < 1.5,
                "Ending meltwater pulse allows AMOC to recover and Norway coast to re-warm toward baseline");
    }

    // (f) 1-vs-4 worker bit-exact determinism across all OceanState fields.
    {
        auto [oc1, elev1, _v1, _t1] = makeAtlantic(288.0, 3500.0);
        auto [oc4, elev4, _v4, _t4] = makeAtlantic(288.0, 3500.0);
        core::Workers w4(4);
        ocean::solveOcean(makeIn(oc1, elev1, 288.0), {}, nullptr);
        ocean::solveOcean(makeIn(oc4, elev4, 288.0), {}, &w4);
        require(oc1 == oc4, "Directional 2-layer AMOC + redox + convergence fog solve is 1-vs-4 worker bit-exact");
    }
}

void checkProductionOceanGlueAndPublishedDeepTimeResume() {
    // Wave-2 Glue (#178 & #174):
    // 1. Production weather::finalizeClimate wires hydrology.mouthDischargeM3Yr and
    //    ice.ablationMeltM3Yr into ocean::solveOcean with exact salt conservation & 1-vs-4 determinism.
    // 2. Publishing mid-run (populating spatial ocean.saltMassKg / oceanSalinity) and resuming across
    //    deep time (dtSec == 0) produces bit-exact ocean & climate state vs continuous deep-time evolution.
    constexpr double SecPerYear = 365.25 * 86400.0;
    const auto sumSalt = [](const ocean::OceanState& oc) {
        double s = 0.0;
        for (double m : oc.saltMassKg) s += m;
        return s;
    };

    // (1) Production finalizeClimate river runoff & glacial ablation freshwater dilution wiring (#178).
    {
        planet::Planet base = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
        const auto& g = *base.grid;
        const size_t n = size_t(g.cells);
        base.time = astronomy::PresentAge;
        base.mantle.omega = 7.292115e-5;
        base.state.magmaOceanClosed = true;
        base.state.co2Bar = 4.0e-4;
        base.state.oxygenBar = 0.21;
        base.state.surfacePressurePa = 101325.0;
        base.state.boilingKelvin = 373.15;
        base.climate.surfaceKelvin = 288.0;
        base.climate.temperature.assign(n, 288.0f);
        base.climate.precipitation.assign(n, 1.0f);
        base.topography.elevation.assign(n, 500.0f);
        base.crust.magmaShare.assign(n, 0.0f);
        base.crust.magmaticCrust.clear();
        base.ocean.seaLevel = 0.0;
        base.ocean.salinity = 35.0;
        base.ocean.oceanWet.assign(n, 0);
        base.ocean.marinePoolLevel.assign(n, ocean::DryWaterLevel);
        base.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);
        base.hydrology.freshwaterCellM3.assign(n, 0.0);
        base.hydrology.freshwaterVolume = 0.0;
        base.hydrology.mouthDischargeM3Yr.assign(n, 0.0);
        base.ice.ablationMeltM3Yr.assign(n, 0.0);

        double wetVol = 0.0;
        for (size_t i = 0; i < n; ++i) {
            const double latDeg = std::asin(std::clamp(g.centre[i].z, -1.0, 1.0)) * (180.0 / std::numbers::pi);
            const double lonDeg = std::atan2(g.centre[i].y, g.centre[i].x) * (180.0 / std::numbers::pi);
            if (lonDeg >= -60.0 && lonDeg <= 15.0 && latDeg >= -58.0 && latDeg <= 80.0) {
                base.ocean.oceanWet[i] = 1;
                base.topography.elevation[i] = -3500.0f;
                wetVol += 3500.0 * g.area[i];
            }
        }
        base.ocean.surfaceWater = wetVol;
        base.ledger.oceanSaltKg = 35.0 * wetVol;

        planet::Planet forced = base;
        int polarCoastLand = 0, polarWet = 0;
        for (size_t i = 0; i < n; ++i) {
            const double latDeg = std::asin(std::clamp(g.centre[i].z, -1.0, 1.0)) * (180.0 / std::numbers::pi);
            if (latDeg < 52.0) continue;
            if (forced.ocean.oceanWet[i]) {
                ++polarWet;
            } else {
                for (uint8_t k = 0; k < g.degree[i]; ++k) {
                    if (forced.ocean.oceanWet[size_t(g.neighbors[i][k])]) { ++polarCoastLand; break; }
                }
            }
        }
        for (size_t i = 0; i < n; ++i) {
            const double latDeg = std::asin(std::clamp(g.centre[i].z, -1.0, 1.0)) * (180.0 / std::numbers::pi);
            if (latDeg < 52.0) continue;
            if (forced.ocean.oceanWet[i]) {
                forced.hydrology.mouthDischargeM3Yr[i] = (0.15e6 * SecPerYear) / double(polarWet);
            } else {
                for (uint8_t k = 0; k < g.degree[i]; ++k) {
                    if (forced.ocean.oceanWet[size_t(g.neighbors[i][k])]) {
                        forced.ice.ablationMeltM3Yr[i] = (0.20e6 * SecPerYear) / double(polarCoastLand);
                        break;
                    }
                }
            }
        }

        planet::Planet forced4 = forced;
        core::Workers w4(4);
        { auto c = planet::planetClimateContext(base); weather::finalizeClimate(c, nullptr, nullptr); }
        { auto c = planet::planetClimateContext(forced); weather::finalizeClimate(c, nullptr, nullptr); }
        { auto c = planet::planetClimateContext(forced4); weather::finalizeClimate(c, nullptr, &w4); }

        require(forced.ocean.overturningStrength < 0.5f * base.ocean.overturningStrength,
                "Production finalizeClimate wires mouthDischargeM3Yr + ablationMeltM3Yr into AMOC freshwater dilution");
        requireNear(sumSalt(forced.ocean), forced.ledger.oceanSaltKg, 1.0e-12,
                    "Production finalizeClimate with river runoff + glacial melt conserves global ocean salt (< 1e-12)");
        require(forced.ocean == forced4.ocean && forced.climate.temperature == forced4.climate.temperature,
                "Production finalizeClimate with river runoff + glacial melt is 1-vs-4 worker bit-exact");
    }

    // (2) Bit-exact deep-time resume from a published checkpoint with an active saline ocean (#174).
    {
        const auto spec = grid::PlanetaryGridSpec::fromLevels(1, 1, 3);
        constexpr double MidAge = 250.0e6;
        constexpr double EndAge = 350.0e6;
        const planet::Planet direct = planet::evolvePlanet(42, EndAge, spec);
        const planet::Planet midPublished = planet::evolvePlanet(42, MidAge, spec);
        require(midPublished.ocean.surfaceWater > 0.0 && midPublished.ocean.salinity > 0.0
                    && !midPublished.ocean.saltMassKg.empty() && sumSalt(midPublished.ocean) > 0.0,
                "Mid-run published checkpoint carries an active saline ocean with populated spatial saltMassKg");
        const planet::Planet resumed = planet::seekPlanet(midPublished, EndAge);
        require(resumed.ocean == direct.ocean,
                "Deep-time seekPlanet from published mid-run checkpoint matches continuous evolvePlanet ocean state bit-for-bit");
        require(resumed.climate.temperature == direct.climate.temperature
                    && resumed.climate.precipitation == direct.climate.precipitation,
                "Deep-time seekPlanet from published mid-run checkpoint matches continuous evolvePlanet climate bit-for-bit");
        requireNear(sumSalt(resumed.ocean), resumed.ledger.oceanSaltKg, 1.0e-12,
                    "Deep-time resumed ocean conserves global planetary marine salt ledger (< 1e-12)");

        planet::Planet republished = resumed;
        planet::publishPlanetSurface(republished);
        require(republished.ocean == resumed.ocean,
                "Repeated equilibrium publishPlanetSurface (dtSec == 0) is bit-exact idempotent on ocean state");
        std::cout << "  [OceanGlue] Published mid-run (" << (MidAge / 1e6) << " Myr) -> " << (EndAge / 1e6)
                  << " Myr resume == continuous deep-time bit-exact (S=" << resumed.ocean.salinity
                  << " kg/m^3, str=" << resumed.ocean.overturningStrength << ")\n";

        // (3) Committed-time black shale path-independent parity (Issue #13):
        //     Seed-42, grid 1/1/3, base evolved toward 250 Myr. Verify genesis, split/checkpoint seek,
        //     live stageSingleGeologyStep (with publication), and makeWorld spin-up all produce
        //     bit-exact identical blackShaleDepositedM > 0.
        planet::Planet stepBase = midPublished;
        const double nextDt = planet::ensureNextGeologyStepYears(stepBase, stepBase.time + 10.0e6, nullptr);
        require(nextDt > 0.0, "Seed-42 250 Myr fixture has positive natural next geological step");

        planet::Planet stagedLive;
        planet::GeologyStepStatus stagedStatus{};
        const double committedDt = planet::stageSingleGeologyStep(stepBase, stagedLive, stagedStatus, nullptr, true);
        require(stagedStatus.committed && committedDt > 0.0, "Live stageSingleGeologyStep with publication commits cleanly");

        const planet::Planet seekOne = planet::seekPlanet(stepBase, stagedLive.time);
        const auto rtBase = planet::deserializePlanet(planet::serializePlanet(stepBase));
        require(rtBase.has_value(), "Seed-42 250 Myr checkpoint round-trips cleanly");
        const planet::Planet saveLoadSeek = planet::seekPlanet(*rtBase, stagedLive.time);
        const planet::Planet directOne = planet::evolvePlanet(42, stagedLive.time, spec);

        // Weather spin-up (36 x 2h steps + positive-dt finalizeClimate) MUST NOT mutate persistent black shale,
        // and committing the next step from that live World MUST match seek & genesis bit-for-bit.
        planet::World liveWorld = planet::makeWorld(stepBase, stepBase.time, 8);
        require(liveWorld.planet.ocean.blackShaleDepositedM == stepBase.ocean.blackShaleDepositedM,
                "makeWorld positive-dt weather spin-up never mutates persistent blackShaleDepositedM");
        planet::Planet worldStaged;
        planet::GeologyStepStatus worldStatus{};
        const double worldDt = planet::stageSingleGeologyStep(liveWorld.planet, worldStaged, worldStatus, nullptr, true);
        require(worldStatus.committed && worldDt == committedDt,
                "Live World stageSingleGeologyStep commits identical step duration");

        // Positive-dt and zero-dt surface publishes MUST NOT mutate persistent black shale.
        planet::Planet pubPos = stagedLive;
        planet::publishPlanetSurface(pubPos, nullptr, committedDt * SecPerYear);
        planet::publishPlanetSurface(pubPos, nullptr, 0.0);
        require(pubPos.ocean.blackShaleDepositedM == stagedLive.ocean.blackShaleDepositedM,
                "publishPlanetSurface at positive or zero dtSec never mutates blackShaleDepositedM");

        double basePeakShale = 0.0, stepPeakDelta = 0.0, endPeakAnox = 0.0;
        for (size_t i = 0; i < stagedLive.ocean.blackShaleDepositedM.size(); ++i) {
            basePeakShale = std::max(basePeakShale, double(stepBase.ocean.blackShaleDepositedM[i]));
            stepPeakDelta = std::max(stepPeakDelta,
                double(stagedLive.ocean.blackShaleDepositedM[i]) - double(stepBase.ocean.blackShaleDepositedM[i]));
            endPeakAnox = std::max(endPeakAnox, double(stagedLive.ocean.anoxiaIndex[i]));
        }
        std::cout << "  [BlackShaleParity] dt=" << committedDt << " yr | basePeak=" << basePeakShale
                  << " m | stepPeakDelta=" << stepPeakDelta << " m | peakAnox=" << endPeakAnox << "\n";
        require(endPeakAnox > 0.5 && stepPeakDelta > 0.5,
                "Seed-42 250 Myr anoxic step deposits strictly positive seafloor black shale (> 0.5 m)");
        require(seekOne.time == stagedLive.time && directOne.time == stagedLive.time && saveLoadSeek.time == stagedLive.time,
                "Live staged step, seekPlanet, save/load seek, and continuous genesis reach identical geological epoch");
        require(stagedLive.ocean.blackShaleDepositedM == seekOne.ocean.blackShaleDepositedM,
                "Live stageSingleGeologyStep matches seekPlanet blackShaleDepositedM bit-for-bit");
        require(stagedLive.ocean.blackShaleDepositedM == saveLoadSeek.ocean.blackShaleDepositedM,
                "Live stageSingleGeologyStep matches checkpoint save/load + seekPlanet blackShaleDepositedM bit-for-bit");
        require(stagedLive.ocean.blackShaleDepositedM == directOne.ocean.blackShaleDepositedM,
                "Live stageSingleGeologyStep matches continuous genesis blackShaleDepositedM bit-for-bit");
        require(worldStaged.ocean.blackShaleDepositedM == stagedLive.ocean.blackShaleDepositedM,
                "Post-spinup live World commit matches seek & genesis blackShaleDepositedM bit-for-bit");
        require(resumed.ocean.blackShaleDepositedM == direct.ocean.blackShaleDepositedM,
                "Long 250->350 Myr split resume matches continuous genesis blackShaleDepositedM bit-for-bit");
    }
}

} // namespace

void testWeatherOceanBenchmarks() {
    checkThreeCellWindBeltsAndCoriolis();
    checkAtmosphericScalesAndEBM();
    checkInverseBarometerAndJonswap();
    checkWeatherColumnsWraparound();
    checkPlanetaryEnthalpyPhaseAndIceSheetLatentHeat();
    checkWeatherLatentHeatingLakeCoherenceAndMagmaticSync();
    checkThermohalineAmocAndAnoxia();
    checkProductionOceanGlueAndPublishedDeepTimeResume();
    std::cout << "  [Papers] WeatherOceanBenchmarks PASS (Peixoto92 3-cell winds, North75/Flannery84 EBM, Millero78, Gaspar97 IB, PM64/JONSWAP, WeatherGrid wrap, PhaseEnthalpy, LatentHeat+LakeCoherence, TEOS10+AMOC+YoungerDryas+BlackShale, OceanGlue+PublishedResume)\n";
}
