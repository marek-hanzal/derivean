// Quantitative paper-truth benchmarks for @simulation/src/radiation/ & @simulation/src/carbon/ (Wave 2).
// Locks Gough (1981), IAPWS SR1-86, Murphy & Koop (2005), Ding & Pierrehumbert (2016),
// Krissansen-Totton et al. (2021) / Goldblatt et al. (2013), Millero et al. (2006) / Mucci (1983),
// Hirschmann (2012) oxidized-mantle remelting, and Coogan & Dosso (2015) Arrhenius seafloor weathering.
#include "astronomy/fn/DeepTime.hpp"
#include "carbon/fn/Carbon.hpp"
#include "carbon/fn/CarbonChemistry.hpp"
#include "carbon/fn/CarbonWeathering.hpp"
#include "core/fn/Exact.hpp"
#include "planet/fn/DeepEarthContext.hpp"
#include "planet/fn/Planet.hpp"
#include "planet/fn/SurfaceContext.hpp"
#include "radiation/fn/AirThermodynamics.hpp"
#include "radiation/fn/CloudRadiation.hpp"
#include "radiation/fn/MarineCloud.hpp"
#include "radiation/fn/PlanetClouds.hpp"
#include "radiation/fn/PlanetRadiation.hpp"
#include "radiation/fn/WaterPhase.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>

using namespace derivean;

namespace {

void require(bool condition, const char* message) {
    if (condition) return;
    std::cerr << "ClimateCarbonBenchmarks failed: " << message << '\n';
    std::exit(1);
}

void requireNear(double got, double expected, double relTol, const char* label) {
    const double scale = std::max(1.0e-30, std::abs(expected));
    const double relErr = std::abs(got - expected) / scale;
    if (relErr <= relTol) return;
    std::cerr << "ClimateCarbonBenchmarks failed [" << label << "]: got=" << got
              << " expected=" << expected << " relErr=" << relErr << " tol=" << relTol << '\n';
    std::exit(1);
}

void checkGoughSolarAndWaterPhase() {
    // Gough (1981) faint young Sun: L(t)/L_sun = 1 / (1 + 0.4 * (1 - t / 4.57 Gyr)), L_sun = 3.828e26 W.
    constexpr double SolarLuminosityW = 3.828e26;
    const auto tNow = astronomy::deepTimeAt(4.50e9);
    requireNear(tNow.luminosity / SolarLuminosityW, 1.0, 2.0e-3, "Gough81 modern solar luminosity");
    const auto tEarly = astronomy::deepTimeAt(0.0);
    require(tEarly.luminosity / SolarLuminosityW > 0.71 && tEarly.luminosity / SolarLuminosityW < 0.73,
            "Gough81 early Earth ~0.72 L_sun");

    // Radiative skin temperature T_skin = (ASR / (2 sigma))^(1/4).
    requireNear(radiation::radiativeSkinKelvin(238.204), 214.0804, 1.0e-4, "Radiative skin T at 238.2 W/m^2");

    // IAPWS SR1-86(1992) liquid saturation + Murphy & Koop (2005) Eq. 7 ice sublimation.
    requireNear(radiation::saturatedWaterPressurePa(200.0), 0.162691, 1.0e-3, "MK05 ice e_s(200 K)");
    requireNear(radiation::saturatedWaterPressurePa(250.0), 76.02389, 1.0e-3, "MK05 ice e_s(250 K)");
    requireNear(radiation::saturatedWaterPressurePa(273.16), 611.657, 1.0e-4, "IAPWS triple point e_s(273.16 K)");
    requireNear(radiation::saturatedWaterPressurePa(298.15), 3169.824, 5.0e-4, "IAPWS liquid e_s(298.15 K)");
    requireNear(radiation::saturatedWaterPressurePa(373.15), 101417.99, 5.0e-4, "IAPWS boiling e_s(373.15 K)");
    requireNear(radiation::saturatedWaterPressurePa(500.0), 2.63922e6, 5.0e-4, "IAPWS liquid e_s(500 K)");
    requireNear(radiation::saturatedLiquidWaterDensity(298.15), 996.999, 5.0e-4, "IAPWS rho_l(298.15 K)");
    requireNear(radiation::waterVaporisationHeat(273.16), 2.50054e6, 1.0e-3, "IAPWS L_v(273.16 K)");
    requireNear(radiation::waterVaporisationHeat(373.15), 2.25660e6, 1.0e-3, "IAPWS L_v(373.15 K)");

    // Ding & Pierrehumbert (2016) Eq. 12 nondilute moist pseudoadiabat on N2-O2 at 1 atm.
    const auto gas = radiation::airColumnGas({28.0, 21278.0});
    const auto dry288 = radiation::airPointThermodynamics(gas, 101325.0, 288.15, 0.0);
    const auto sat288 = radiation::airPointThermodynamics(gas, 101325.0, 288.15,
        radiation::airSaturationVaporKgM2(gas, 101325.0, 288.15));
    requireNear(dry288.dryLapseKelvinPerM * 1000.0, 9.7012, 2.0e-3, "DP16 dry lapse 288.15 K");
    requireNear(sat288.pseudoadiabatKelvinPerM * 1000.0, 4.7350, 5.0e-3, "DP16 moist lapse 288.15 K");
    const auto sat350 = radiation::airPointThermodynamics(gas, 101325.0, 350.0,
        radiation::airSaturationVaporKgM2(gas, 101325.0, 350.0));
    requireNear(sat350.pseudoadiabatKelvinPerM * 1000.0, 2.1325, 1.0e-2, "DP16 moist lapse 350 K");
}

void checkOlrAndSteamAtmosphere() {
    // Krissansen-Totton et al. (2021) clear-sky OLR + Goldblatt et al. (2013) Simpson-Nakajima plateau.
    const double modernOlr = radiation::planetLongwave(288.0, 1700.0, 28.0, 2.7e7, 214.0);
    requireNear(modernOlr, 256.11, 2.0e-3, "KT21 clear-sky OLR modern Earth");
    const double plateau350 = radiation::planetLongwave(350.0, 4.17e4, 28.0, 2.7e7, 214.0);
    const double plateau450 = radiation::planetLongwave(450.0, 9.32e5, 28.0, 2.7e7, 214.0);
    requireNear(plateau350, 278.4, 1.0e-2, "Goldblatt13 Simpson-Nakajima plateau 350 K");
    requireNear(plateau450, 278.9, 1.0e-2, "Goldblatt13 Simpson-Nakajima plateau 450 K");

    // Bug 1.4 lock: planetLongwave above 500 K uses atmospheric waterPartialPa, NOT condensed liquid ocean mass!
    const double olrLowSteam = radiation::planetLongwave(700.0, 30.0e5, 100.0e5, 2.7e7, 214.0);
    const double olrHighSteam = radiation::planetLongwave(700.0, 566.0e5, 100.0e5, 2.7e7, 214.0);
    require(std::abs(olrLowSteam - olrHighSteam) > 5.0,
            "planetLongwave above 500 K must respond to atmospheric waterPartialPa rather than ignoring it");

    // Stephens (1978) Eq. 5 & 14 + Heng et al. (2014): Q_ext = 2 gives tau = 15.0 for LWP=0.10 kg/m2, r_e=10 um;
    // visible conservative two-stream albedo R = 0.15*15 / (1 + 0.15*15) = 0.692308, IR eps = 1 - exp(-142.5*0.015) = 0.88205.
    const auto optStd = radiation::prepareCloudOptics({}, 260.0, 0.10, 0.0, 10.0e-6, 30.0e-6);
    requireNear(optStd.solarLayers[0].reflection, 2.25 / 3.25, 1.0e-5, "Stephens78 Q_ext=2 visible cloud albedo (tau=15)");
    const auto optThin = radiation::prepareCloudOptics({}, 260.0, 0.015, 0.0, 10.0e-6, 30.0e-6);
    requireNear(optThin.irEmissivity, -core::exact::expm1(-142.5 * 0.015), 1.0e-5, "Stephens78 Eq. 14 IR emissivity (142.5 m^2/kg)");

    // Peixoto & Oort (1992) marine RH=0.80 lifts stratocumulus LCL above ground (no LCL=0 surface fog),
    // is continuous at marineBoundaryRh -> 0+, and never dries moist air below bulk vapor over cold sea.
    const radiation::DryGasColumn earthDry{40.0, 21'000.0};
    const auto marine = radiation::marineCloud(earthDry, 25.0, 286.0, 300.0, 210.0, 0.80);
    require(marine.cover > 0.10 && marine.cover <= 0.60 && marine.column.topHeightM > 350.0 && marine.column.dewKelvin < 285.0,
            "MarineCloud at RH=0.80 forms lifted stratocumulus deck rather than LCL=0 surface fog");
    const auto coldMoistZero = radiation::marineCloud(earthDry, 40.0, 275.0, 290.0, 210.0, 0.0);
    const auto coldMoistTiny = radiation::marineCloud(earthDry, 40.0, 275.0, 290.0, 210.0, 1.0e-9);
    const auto coldMoist80 = radiation::marineCloud(earthDry, 40.0, 275.0, 290.0, 210.0, 0.80);
    require(std::abs(coldMoistZero.cover - coldMoistTiny.cover) < 1.0e-6 &&
            coldMoist80.column.liquidKgM2 >= coldMoistZero.column.liquidKgM2 - 1.0e-9,
            "MarineCloud is continuous at marineBoundaryRh -> 0+ and never dries humid air over cold seas");

    // Modern Earth coupled cloud-radiation balance (Bond albedo ~0.27-0.34, |ASR - OLR| < 10 W/m^2).
    radiation::HeatContext earthCtx;
    for (size_t b = 0; b < radiation::HeatContext::AlbedoBins; ++b) {
        earthCtx.oceanShare[b] = 0.70 / double(radiation::HeatContext::AlbedoBins);
        earthCtx.felsicShare[b] = 0.25 / double(radiation::HeatContext::AlbedoBins);
        earthCtx.basaltShare[b] = 0.05 / double(radiation::HeatContext::AlbedoBins);
    }
    const auto wp288 = radiation::partitionWater(earthDry, 288.0, 2.7e6, 0.0);
    const auto cl288 = radiation::preparePlanetClouds(earthCtx, earthDry, wp288.vaporKgM2, 288.0, 340.3, 0.08, true);
    const auto rad288 = radiation::evaluatePlanetRadiation(earthCtx, cl288, earthDry, wp288.vaporKgM2, wp288.liquidKgM2, 288.0, 340.3, true);
    require(rad288.bondAlbedo >= 0.27 && rad288.bondAlbedo <= 0.34 &&
            std::abs(rad288.absorbedWm2 - rad288.outgoingWm2) < 10.0 &&
            rad288.cloudLongwaveWm2 < -18.0 && rad288.cloudLongwaveWm2 > -35.0,
            "Modern Earth cloud radiative balance holds with Q_ext=2, marine RH=0.80, and above-cloud LW window");
}

void checkOceanCarbonChemistryAndMantleRemelting() {
    // Plummer & Busenberg (1982), Millero et al. (2006), Mucci (1983), IAPWS G7-04 / R11-24.
    const auto fresh25 = carbon::oceanCarbonEquilibrium(1.0e18, 298.15, 0.0, 21278.0, 25.0);
    requireNear(-std::log10(fresh25.firstDissociation), 6.3519, 1.0e-3, "PB82 fresh pK1 25C");
    requireNear(-std::log10(fresh25.secondDissociation), 10.3289, 1.0e-3, "PB82 fresh pK2 25C");
    requireNear(-std::log10(fresh25.waterIonization), 13.9947, 1.0e-3, "IAPWS fresh pKw 25C");
    requireNear(-std::log10(fresh25.calciteSolubility), 8.4798, 1.0e-3, "PB82 fresh calcite pKsp 25C");

    // S = 35 g/kg solution corresponds to salinityKgM3 = 35 / (1 - 0.035) = 36.2694 kg/m3 pure water.
    const auto sea25 = carbon::oceanCarbonEquilibrium(1.0e18, 298.15, 36.2694, 21278.0, 25.0);
    requireNear(-std::log10(sea25.firstDissociation), 5.8405, 1.0e-3, "Millero06 seawater pK1 25C S=35");
    requireNear(-std::log10(sea25.secondDissociation), 8.9628, 1.0e-3, "Millero06 seawater pK2 25C S=35");
    requireNear(-std::log10(sea25.waterIonization), 13.2108, 1.0e-3, "Millero95 seawater pKw 25C S=35");
    requireNear(-std::log10(sea25.calciteSolubility), 6.3693, 1.0e-3, "Mucci83 seawater calcite pKsp 25C S=35");

    // Bug 1.5 lock: remelting a fully solidified mantle must expose ONLY 16.6% oxidized upper-mantle carbon, never 100%.
    auto p = planet::evolvePlanet(42, 0.0, 1);
    p.state.magmaOceanClosed = false;
    p.state.co2Bar = 0.0;
    p.carbon.mantleMol = 1.5e22;
    p.carbon.equilibratingMol = 0.0;
    p.carbon.inventoryMol = 1.5e22;
    p.state.equilibratingMeltKgM2 = 0.0;
    p.state.mantlePotentialKelvin = 1600.0; // fully solid reference state
    // Remelt the full mantle column mass (~7.93e9 kg/m2): accessible carbon must be capped at 0.166 * 1.5e22.
    const auto part = carbon::magmaCarbonAt(planet::planetCarbonView(p), 1.0e10);
    const double area = 4.0 * 3.14159265358979323846 * 6'371'000.0 * 6'371'000.0;
    const double exposedMol = (part.mobileKgM2 * area) / 0.04401;
    requireNear(exposedMol, 0.166 * 1.5e22, 5.0e-3, "Hirschmann12 remelting accesses only 16.6% oxidized upper mantle");

    // Bug 1.7 lock: Coogan & Dosso (2015) Arrhenius seafloor basalt dissolution responds to multi-substep tempDriftK.
    carbon::CarbonWeatheringCache wCache{};
    wCache.valid = true;
    wCache.marineBaseTotal = 3.6e14;
    wCache.marineReactiveCapacityMol = 1.0e21;
    wCache.marineRidgeSupplyMolYr = 0.0;
    const auto coolStep = carbon::stepCarbonWeathering(wCache, 1.0e21, 28.0, 8.2, 1.0e4, 0.0);
    const auto warmStep = carbon::stepCarbonWeathering(wCache, 1.0e21, 28.0, 8.2, 1.0e4, 15.0);
    // Exact Arrhenius factor for Ea = 80 kJ/mol, T_pore: 284.5 K -> 297.25 K is exp(9621.79 * (1/284.5 - 1/297.25)) = 4.2625.
    const double expectedRatio = core::exact::exp((80'000.0 / 8.31446261815324) * (1.0 / 284.5 - 1.0 / (284.5 + 0.85 * 15.0)));
    requireNear(warmStep.marineMol / coolStep.marineMol, expectedRatio, 2.0e-3,
                "Coogan & Dosso (2015) Arrhenius seafloor weathering scaling across +15 K drift");
}

} // namespace

void testClimateCarbonBenchmarks() {
    checkGoughSolarAndWaterPhase();
    checkOlrAndSteamAtmosphere();
    checkOceanCarbonChemistryAndMantleRemelting();
    std::cout << "  [Papers] ClimateCarbonBenchmarks PASS (Gough81, IAPWS, MK05, DP16, KT21, Goldblatt13, Millero06, Mucci83, Hirschmann12)\n";
}
