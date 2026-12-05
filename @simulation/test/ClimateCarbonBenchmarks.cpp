// Quantitative paper-truth benchmarks for @simulation/src/radiation/ & @simulation/src/carbon/ (Wave 2).
// Locks Gough (1981), IAPWS SR1-86, Murphy & Koop (2005), Ding & Pierrehumbert (2016),
// Krissansen-Totton et al. (2021) / Goldblatt et al. (2013), Millero et al. (2006) / Mucci (1983),
// Hirschmann (2012) oxidized-mantle remelting, and Coogan & Dosso (2015) Arrhenius seafloor weathering.
#include "astronomy/constant/Sky.hpp"
#include "astronomy/fn/DeepTime.hpp"
#include "carbon/fn/Carbon.hpp"
#include "carbon/fn/CarbonChemistry.hpp"
#include "carbon/fn/CarbonWeathering.hpp"
#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "mantle/fn/CoreHeat.hpp"
#include "planet/fn/DeepEarthContext.hpp"
#include "planet/fn/Planet.hpp"
#include "planet/fn/PlanetEvolution.hpp"
#include "planet/fn/PlanetHeat.hpp"
#include "planet/fn/SurfaceContext.hpp"
#include "radiation/fn/AirThermodynamics.hpp"
#include "radiation/fn/CloudRadiation.hpp"
#include "radiation/fn/MarineCloud.hpp"
#include "radiation/fn/PlanetClouds.hpp"
#include "radiation/fn/PlanetRadiation.hpp"
#include "radiation/fn/WaterPhase.hpp"
#include "rheology/fn/LidConductance.hpp"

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

    // External-audit P2 #5 lock: MarineCloud must conserve column water inventory (vaporBelow + liquid + above <= available)
    // and never fabricate clouds or phantom vapor on ultra-dry columns even with marineBoundaryRh = 0.80.
    const auto dryCloud = radiation::marineCloud(earthDry, 0.01, 288.0, 300.0, 215.0, 0.80);
    require(dryCloud.cover == 0.0 && dryCloud.column.liquidKgM2 == 0.0,
            "ultra-dry 0.01 kg/m^2 column forms zero marine cloud (no phantom sub-cloud vapor)");
    for (double avail : {4.5, 5.5, 10.0, 25.0}) {
        const auto mc = radiation::marineCloud(earthDry, avail, 288.0, 300.0, 215.0, 0.80);
        if (mc.cover > 0.0) {
            require(mc.column.liquidKgM2 >= 0.0 && mc.column.above.waterKgM2 >= 0.0 &&
                    mc.column.liquidKgM2 + mc.column.above.waterKgM2 <= avail + 1.0e-12,
                    "MarineCloud liquid + above-cloud vapor never exceeds availableWaterKgM2");
        }
    }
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
    auto p = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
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

    // External-audit P2 #3 lock: partial sea-ice cover (0 < lidOpen < 1) must store oceanPH and
    // calciteSaturation consistent with charge balance of stored dissolvedMol and 2 * dissolvedCalciumMol.
    {
        auto pIce = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
        const size_t n = size_t(pIce.grid->cells);
        pIce.state.magmaOceanClosed = true;
        pIce.ocean.surfaceWater = 1.35e18;
        pIce.hydrology.freshwaterVolume = 0.0;
        pIce.ocean.salinity = 35.0;
        pIce.ocean.oceanWet.assign(n, 1);
        // 248.5 K places the global ocean inside the Abbot (2011) waterbelt (0 < lidOpen < 1).
        pIce.climate.surfaceKelvin = 248.5;
        pIce.state.boilingKelvin = 373.15;
        pIce.state.oxygenBar = 0.0;
        pIce.state.co2Bar = 0.05;
        pIce.carbon.dissolvedMol = 3.0e18;
        pIce.carbon.dissolvedCalciumMol = 1.6e18;
        pIce.carbon.carbonateMol = 0.0;
        pIce.carbon.buriedCarbonateMol = 0.0;
        pIce.carbon.silicateCalciumMol = 0.0;
        pIce.carbon.slabMol = 0.0;
        pIce.carbon.mantleMol = 1.0e21;
        const double atmBefore = carbon::atmosphericCarbonMol(planet::planetCarbonView(pIce));
        pIce.carbon.inventoryMol = atmBefore + pIce.carbon.dissolvedMol + pIce.carbon.mantleMol;
        pIce.carbon.calciumInventoryMol = pIce.carbon.dissolvedCalciumMol;
        const double waterKg = pIce.ocean.surfaceWater * 1000.0;
        const auto eqBefore = carbon::oceanCarbonEquilibrium(waterKg, pIce.climate.surfaceKelvin, pIce.ocean.salinity, 0.0, 0.0);
        const auto openEquil = carbon::equilibrateOceanCarbon(
            eqBefore, atmBefore + pIce.carbon.dissolvedMol, 2.0 * pIce.carbon.dissolvedCalciumMol, pIce.carbon.dissolvedCalciumMol);
        auto cCtx = planet::planetCarbonContext(pIce);
        cCtx.vaporWaterM3 = 0.0;
        carbon::stepCarbon(cCtx, 1000.0, nullptr);
        const double atmAfter = carbon::atmosphericCarbonMol(planet::planetCarbonView(pIce));
        // Confirm partial sea-ice blending (strictly between sealed 3.0e18 and open-ocean equilibrium).
        require(std::abs(pIce.carbon.dissolvedMol - 3.0e18) > 1.0e15
                    && std::abs(pIce.carbon.dissolvedMol - openEquil.dissolvedMol) > 1.0e15,
                "partial sea-ice test actually exercises 0 < lidOpen < 1 blending");
        const auto checkSpec = carbon::speciateOceanCarbon(
            eqBefore, pIce.carbon.dissolvedMol, 2.0 * pIce.carbon.dissolvedCalciumMol,
            pIce.carbon.dissolvedCalciumMol, atmAfter);
        requireNear(pIce.carbon.oceanPH, checkSpec.pH, 1.0e-9,
                    "partial sea-ice stored oceanPH matches exact closed-ocean charge balance");
        requireNear(pIce.carbon.calciteSaturation, checkSpec.calciteSaturation, 1.0e-9,
                    "partial sea-ice stored calciteSaturation matches exact closed-ocean charge balance");
        require(std::abs(pIce.carbon.oceanPH - openEquil.pH) > 1.0e-3,
                "partial sea-ice oceanPH differs from unblended open-ocean equilibrium pH");
    }

    // Wave 5 Block A lock: Walker et al. (1981) / Krissansen-Totton et al. (2018) implicit
    // carbonate-silicate thermostat must converge step-size-invariantly (dt=250 kyr vs 2.5 Myr),
    // reach low modern-like pCO2 without any 0.043 bar operator-splitting floor, conserve C & Ca
    // to < 1e-12, and preserve Snowball Earth volcanic CO2 accumulation under a sealed ice lid.
    {
        auto makeWetEarth = [] {
            auto p = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
            const size_t n = size_t(p.grid->cells);
            p.state.magmaOceanClosed = true;
            p.ocean.surfaceWater = 1.35e18;
            p.hydrology.freshwaterVolume = 0.0;
            p.ocean.salinity = 35.0;
            p.climate.surfaceKelvin = 288.0;
            p.state.boilingKelvin = 373.15;
            p.state.oxygenBar = 0.21;
            p.state.co2Bar = 0.05;
            p.ocean.oceanWet.assign(n, 1);
            p.hydrology.freshwaterLevel.clear();
            p.ocean.seaLevel = 0.0;
            p.state.lithosphereM = 100'000.0;
            p.lid.solidLid.assign(n, 100'000.0f);
            p.climate.temperature.assign(n, 288.0f);
            p.climate.precipitation.assign(n, 1.0f);
            p.crust.magmaShare.assign(n, 0.0f);
            p.crust.magmaticCrust.clear();
            p.crust.sediment.assign(n, 0.0);
            p.crust.basaltSediment.assign(n, 0.0);
            p.crust.basalt.assign(n, 0.0);
            p.crust.felsic.assign(n, 0.0);
            p.topography.elevation.assign(n, -3500.0f);
            for (size_t i = 0; i < n; ++i) {
                const double a = p.grid->area[i];
                if (i < n / 3) {
                    p.ocean.oceanWet[i] = 0;
                    p.crust.felsic[i] = 35'000.0 * a;
                    p.crust.basalt[i] = 5000.0 * a;
                    p.topography.elevation[i] = 800.0f;
                } else {
                    p.crust.basalt[i] = 7100.0 * a;
                }
            }
            p.carbon.dissolvedMol = 3.2e18;
            p.carbon.dissolvedCalciumMol = 1.6e18;
            p.carbon.carbonateMol = 5.0e20;
            p.carbon.buriedCarbonateMol = 0.0;
            p.carbon.silicateCalciumMol = 5.0e22;
            p.carbon.reactiveSeafloorCaMol = 1.0e21;
            p.carbon.slabMol = 0.0;
            p.carbon.mantleMol = 1.0e22;
            const double atm0 = carbon::atmosphericCarbonMol(planet::planetCarbonView(p));
            p.carbon.inventoryMol = atm0 + p.carbon.dissolvedMol + p.carbon.carbonateMol + p.carbon.mantleMol;
            p.carbon.calciumInventoryMol = p.carbon.silicateCalciumMol + p.carbon.dissolvedCalciumMol + p.carbon.carbonateMol;
            return p;
        };
        constexpr double VolcanicMolYr = 2.0e12; // 2 Tmol/yr steady outgassing on abiotic 33% land
        auto runSteady = [&](double dtYr, int steps) {
            auto p = makeWetEarth();
            for (int s = 0; s < steps; ++s) {
                const double emit = VolcanicMolYr * dtYr;
                p.carbon.mantleMol -= emit;
                auto cctx = planet::planetCarbonContext(p);
                cctx.vaporWaterM3 = 0.0;
                carbon::stepCarbon(cctx, dtYr, nullptr, {}, emit);
            }
            return p;
        };
        const auto fine = runSteady(2.5e5, 160);   // 40 Myr in 250 kyr steps
        const auto coarse = runSteady(2.5e6, 16);  // 40 Myr in 2.5 Myr steps
        require(fine.state.co2Bar < 0.005 && coarse.state.co2Bar < 0.005,
                "implicit carbon thermostat draws CO2 well below old 0.043 bar acidCapacity floor");
        require(fine.carbon.oceanPH > 7.5 && coarse.carbon.oceanPH > 7.5,
                "implicit carbon thermostat reaches alkaline modern-like ocean pH > 7.5");
        requireNear(coarse.state.co2Bar, fine.state.co2Bar, 0.02,
                    "implicit carbon thermostat co2Bar step-size invariant (250 kyr vs 2.5 Myr)");
        require(std::abs(coarse.carbon.oceanPH - fine.carbon.oceanPH) < 0.01,
                "implicit carbon thermostat oceanPH step-size invariant (250 kyr vs 2.5 Myr)");
        require(carbon::carbonBudgetError(planet::planetCarbonView(coarse)) < 1.0e-12,
                "implicit carbon thermostat conserves total carbon to < 1e-12");
        require(carbon::calciumBudgetError(planet::planetCarbonView(coarse)) < 1.0e-12,
                "implicit carbon thermostat conserves total calcium to < 1e-12");

        // Sealed Snowball Earth must still accumulate deferred volcanic CO2 in the atmosphere.
        auto snow = makeWetEarth();
        snow.climate.surfaceKelvin = 215.0;
        snow.ocean.oceanWet.assign(size_t(snow.grid->cells), 1);
        const double atmBefore = carbon::atmosphericCarbonMol(planet::planetCarbonView(snow));
        const double snowOutgas = 5.0e18;
        snow.carbon.mantleMol -= snowOutgas;
        {
            auto cctx = planet::planetCarbonContext(snow);
            cctx.vaporWaterM3 = 0.0;
            carbon::stepCarbon(cctx, 2.5e6, nullptr, {}, snowOutgas);
        }
        const double atmAfter = carbon::atmosphericCarbonMol(planet::planetCarbonView(snow));
        requireNear(atmAfter - atmBefore, snowOutgas, 1.0e-12,
                    "sealed Snowball Earth accumulates full deferred volcanic CO2 in atmosphere");
        require(carbon::carbonBudgetError(planet::planetCarbonView(snow)) < 1.0e-12,
                "sealed Snowball Earth deferred outgas conserves carbon to < 1e-12");

        // Hot wet near-critical ocean (625 K, boiling = WaterCriticalKelvin = 647.096 K) with
        // positive deferred outgas must clamp strictly below WaterCriticalKelvin (never pH = 0).
        auto hotWet = makeWetEarth();
        hotWet.climate.surfaceKelvin = 625.0;
        hotWet.state.boilingKelvin = radiation::WaterCriticalKelvin;
        hotWet.state.co2Bar = 1.0;
        const double hotEmit = 1.0e20;
        hotWet.carbon.mantleMol -= hotEmit;
        {
            auto cctx = planet::planetCarbonContext(hotWet);
            cctx.vaporWaterM3 = 0.0;
            carbon::stepCarbon(cctx, 2.5e6, nullptr, {}, hotEmit);
        }
        require(std::isfinite(hotWet.carbon.oceanPH) && hotWet.carbon.oceanPH > 2.0,
                "near-critical hot wet ocean clamps strictly below WaterCriticalKelvin (never collapses to pH=0)");
    }
}

void checkGeodynamoAndMagnetosphericEscape() {
    // 1. Strong surface dipole on Earth-age 4.6 Gyr core (Christensen & Aubert 2006; Driscoll & Bercovici 2014).
    const auto earthDyn = planet::evaluateGeodynamo(42, 4.5e9, 4110.0, 0.027, 1.22e6, 7.0e6);
    require(earthDyn.dynamoPowerWatts > 0.5e12 && earthDyn.supercriticality > 1.0 &&
            earthDyn.unreversedDipoleMicroT > 20.0 && earthDyn.unreversedDipoleMicroT < 60.0,
            "Earth-age 4.6 Gyr core sustains strong geodynamo dipole (20-60 uT)");

    // 2. Weakening dipole as CMB heat flux drops past critical core adiabatic threshold (Q_ad ~ 10 TW).
    const auto hiFlux = planet::evaluateGeodynamo(42, 4.5e9, 4100.0, 0.036, 0.0, 0.0);
    const auto midFlux = planet::evaluateGeodynamo(42, 4.5e9, 4100.0, 0.024, 0.0, 0.0);
    const auto subAd = planet::evaluateGeodynamo(42, 4.5e9, 4100.0, 0.015, 0.0, 0.0);
    require(hiFlux.unreversedDipoleMicroT > midFlux.unreversedDipoleMicroT &&
            midFlux.unreversedDipoleMicroT > 0.0 && subAd.unreversedDipoleMicroT == 0.0 &&
            subAd.dipoleFieldMicroT == 0.0 && subAd.dynamoPowerWatts == 0.0,
            "geodynamo weakens monotonically and dies below core adiabatic threshold");

    // 3. Deterministic deep-time geomagnetic polarity reversals & smooth low-dipole reversal windows.
    bool sawPos = false, sawNeg = false, sawReversalDip = false;
    double prevRev = -1.0;
    double maxStepRevJump = 0.0;
    for (int i = 0; i < 4000; ++i) { // 20 Myr in 5 kyr steps
        const double t = double(i) * 5000.0;
        const auto d = planet::evaluateGeodynamo(42, t, 4110.0, 0.030, 1.22e6, 7.0e6);
        const auto dRepeat = planet::evaluateGeodynamo(42, t, 4110.0, 0.030, 1.22e6, 7.0e6);
        require(d.magneticPolarity == dRepeat.magneticPolarity &&
                d.reversalFactor == dRepeat.reversalFactor &&
                d.dipoleFieldMicroT == dRepeat.dipoleFieldMicroT,
                "geodynamo polarity & reversal state must be strictly deterministic");
        if (d.magneticPolarity > 0) sawPos = true;
        if (d.magneticPolarity < 0) sawNeg = true;
        if (d.reversalFactor > 0.80 && d.dipoleFieldMicroT < 0.35 * d.unreversedDipoleMicroT) sawReversalDip = true;
        if (prevRev >= 0.0) maxStepRevJump = std::max(maxStepRevJump, std::abs(d.reversalFactor - prevRev));
        prevRev = d.reversalFactor;
    }
    require(sawPos && sawNeg, "deep-time geodynamo exhibits both normal (+1) and reversed (-1) chrons");
    require(sawReversalDip, "geodynamo reversals produce transient low-dipole reversal windows");
    require(maxStepRevJump < 0.55, "reversalFactor transitions smoothly across 5 kyr substeps");

    // 4. Chapman-Ferraro magnetopause standoff R_mp / R_p ∝ B^(1/3) P_sw^(-1/6) (Gunell et al. 2018).
    requireNear(planet::magnetopauseStandoffRp(30.0, 1.0), 10.0, 1.0e-6, "Earth magnetopause standoff 10 R_p");
    requireNear(planet::magnetopauseStandoffRp(3.75, 1.0), 5.0, 1.0e-6, "B^(1/3) magnetopause scaling");
    requireNear(planet::magnetopauseStandoffRp(0.0, 1.0), 1.0, 1.0e-12, "Unmagnetized standoff 1 R_p");
    require(planet::magnetopauseStandoffRp(30.0, 8.0) < planet::magnetopauseStandoffRp(30.0, 1.0),
            "higher solar wind dynamic pressure compresses magnetopause standoff");

    // 5. Non-thermal solar-wind escape increases when core cools and dipole weakens while conserving mass.
    auto makeEscapePlanet = [](double coreK) {
        auto p = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
        const size_t n = size_t(p.grid->cells);
        p.time = 4.0e9;
        p.state.magmaOceanClosed = true;
        p.state.mantlePotentialKelvin = 1600.0;
        p.state.coreKelvin = coreK;
        p.state.innerCoreRadiusM = mantle::innerCoreRadiusM(coreK);
        p.state.co2Bar = 0.0004;
        p.state.oxygenBar = 0.21;
        p.state.lithosphereM = 95'000.0;
        p.lid.solidLid.assign(n, 95'000.0f);
        p.crust.magmaShare.assign(n, 0.0f);
        p.ocean.surfaceWater = 1.335e18;
        p.ocean.salinity = 35.0;
        p.ocean.oceanWet.assign(n, 1);
        p.climate.surfaceKelvin = 295.0;
        p.ledger.escapedWater = 0.0;
        p.ledger.waterInventory = p.ocean.surfaceWater + p.ledger.boundWater + p.ledger.dissolvedWater
                                + p.ledger.trappedWater + p.ledger.slabWater + p.ledger.magmaticWater
                                + p.ledger.iceSheetWater;
        return p;
    };
    auto pStrong = makeEscapePlanet(4150.0);
    auto pWeak = makeEscapePlanet(2600.0); // subadiabatic cooled core -> dead dipole (0 uT)
    const auto lidS = rheology::lidConductance(pStrong.grid.get(), pStrong.lid.solidLid, pStrong.state.lithosphereM);
    const auto lidW = rheology::lidConductance(pWeak.grid.get(), pWeak.lid.solidLid, pWeak.state.lithosphereM);
    const double dtSec = 25.0e6 * astronomy::JulianYear;
    planet::stepPlanetHeat(pStrong, 4.0e9, dtSec, lidS);
    planet::stepPlanetHeat(pWeak, 4.0e9, dtSec, lidW);
    require(pStrong.state.magneticFieldMicroT > 15.0 && pWeak.state.magneticFieldMicroT == 0.0,
            "escape comparison planets have strong vs dead dipole");
    require(pWeak.ledger.escapedWater > pStrong.ledger.escapedWater * 1.5,
            "unmagnetized planet experiences enhanced non-thermal solar-wind H2O escape (Gunell et al. 2018)");
    require(pWeak.state.oxygenBar < pStrong.state.oxygenBar,
            "unmagnetized planet loses more atmospheric O2 via non-thermal heavy-ion stripping");
}

void checkSnowballEarthAndCapCarbonates() {
    auto buildSnowballPlanet = [] {
        auto p = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
        const size_t n = size_t(p.grid->cells);
        p.time = 3.85e9; // Neoproterozoic Cryogenian (~0.94 L_sun, Hoffman et al. 1998; Pierrehumbert 2004)
        p.state.magmaOceanClosed = true;
        p.state.mantlePotentialKelvin = 1600.0;
        p.state.coreKelvin = 4200.0;
        p.state.co2Bar = 0.00005; // low CO2 triggers ice-albedo runaway
        p.state.oxygenBar = 0.01;
        p.state.lithosphereM = 95'000.0;
        p.state.felsicMaturity = 0.8;
        p.lid.solidLid.assign(n, 95'000.0f);
        p.crust.magmaShare.assign(n, 0.0f);
        p.crust.magmaticCrust.clear();
        p.crust.sediment.assign(n, 0.0);
        p.crust.basaltSediment.assign(n, 0.0);
        p.crust.basalt.assign(n, 0.0);
        p.crust.felsic.assign(n, 0.0);
        p.topography.elevation.assign(n, -2000.0f);
        p.ocean.oceanWet.assign(n, 1);
        p.ocean.seaLevel = 0.0;
        p.ocean.surfaceWater = 1.335e18;
        p.ocean.salinity = 35.0;
        p.hydrology.freshwaterVolume = 0.0;
        p.hydrology.freshwaterLevel.clear();
        p.tectonics.fabric.cells.assign(n, tectonics::CellFabric{});
        for (size_t i = 0; i < n; ++i) {
            const double a = p.grid->area[i];
            if (i < n / 3) {
                p.ocean.oceanWet[i] = 0;
                p.topography.elevation[i] = 700.0f;
                p.crust.felsic[i] = 35'000.0 * a;
                p.crust.basalt[i] = 5000.0 * a;
            } else if (i < (n * 2) / 3) {
                p.topography.elevation[i] = -250.0f; // shallow marine carbonate shelf
                p.crust.basalt[i] = 7100.0 * a;
            } else {
                p.crust.basalt[i] = 7100.0 * a;
            }
        }
        // Seed active volcanic vents so mid-Snowball planet retains active volcanism.
        volcanism::VolcanicVent vent{};
        vent.site.unitDir = p.grid->centre[0];
        vent.site.cell = 0;
        vent.site.activity = 0.85;
        vent.site.magmaSupplyM3S = 12.0;
        p.volcanism.vents.push_back(vent);

        p.climate.surfaceKelvin = 246.0;
        p.climate.temperature.assign(n, 246.0f);
        p.climate.precipitation.assign(n, 0.8f);
        p.ice.thicknessM.assign(n, 0.0f);
        p.ice.occupancyYears.assign(n, 0.0f);
        for (size_t i = 0; i < n / 3; ++i) p.ice.thicknessM[i] = 400.0f;
        p.ledger.iceSheetWater = 0.0;
        for (size_t i = 0; i < n / 3; ++i) p.ledger.iceSheetWater += double(p.ice.thicknessM[i]) * p.grid->area[i] * 0.917;
        p.ledger.waterInventory = p.ocean.surfaceWater + p.ledger.boundWater + p.ledger.dissolvedWater
                                + p.ledger.trappedWater + p.ledger.slabWater + p.ledger.magmaticWater
                                + p.ledger.iceSheetWater;
        p.carbon.dissolvedMol = 3.2e18;
        p.carbon.dissolvedCalciumMol = 1.6e18;
        p.carbon.carbonateMol = 5.0e20;
        p.carbon.buriedCarbonateMol = 0.0;
        p.carbon.silicateCalciumMol = 5.0e22;
        p.carbon.reactiveSeafloorCaMol = 1.0e21;
        p.carbon.slabMol = 0.0;
        p.carbon.mantleMol = 1.0e22;
        const double atm0 = carbon::atmosphericCarbonMol(planet::planetCarbonView(p));
        p.carbon.inventoryMol = atm0 + p.carbon.dissolvedMol + p.carbon.carbonateMol + p.carbon.mantleMol;
        p.carbon.calciumInventoryMol = p.carbon.silicateCalciumMol + p.carbon.dissolvedCalciumMol + p.carbon.carbonateMol;
        return p;
    };

    // 1. Sub-ice continental silicate weathering suppression under 400 m grounded continental ice.
    {
        auto pIceW = buildSnowballPlanet();
        pIceW.climate.surfaceKelvin = 288.0;
        pIceW.climate.temperature.assign(size_t(pIceW.grid->cells), 288.0f);
        const auto bareCache = carbon::prepareCarbonWeathering(planet::planetCarbonView(pIceW), nullptr, {}, 0.0, {});
        const auto iceCache = carbon::prepareCarbonWeathering(planet::planetCarbonView(pIceW), nullptr, {}, 0.0, pIceW.ice.thicknessM);
        const auto bareStep = carbon::stepCarbonWeathering(bareCache, pIceW.carbon.reactiveSeafloorCaMol, 28.0, 8.2, 1.0e5);
        const auto iceStep = carbon::stepCarbonWeathering(iceCache, pIceW.carbon.reactiveSeafloorCaMol, 28.0, 8.2, 1.0e5);
        require(bareStep.landMol > 0.0 && iceStep.landMol < 0.01 * bareStep.landMol,
                "400 m continental ice sheet suppresses sub-ice silicate weathering by >99%");
    }

    // 2. Full Snowball glaciation -> mid-Snowball volcanic CO2 buildup -> super-melt deglaciation
    //    -> global cap-carbonate (Limestone) directly over glacial tillite (Conglomerate) + 1-vs-4 determinism.
    auto runSnowballCycle = [&](core::Workers* workers) {
        auto p = buildSnowballPlanet();
        const size_t n = size_t(p.grid->cells);
        bool enteredSnowball = false;
        bool verifiedMidSnowball = false;
        bool deglaciated = false;
        double midSnowballCo2 = 0.0;
        constexpr double StepYr = 1.0e6;
        constexpr double VolcanicCo2MolPerStep = 8.0e18; // ~8 Tmol/yr volcanic CO2 outgassing (Berner 2004)
        for (int step = 0; step < 50; ++step) {
            const bool wasSnow = p.state.snowballActive;
            planet::stepPlanetaryState(p, StepYr, workers);
            p.time += StepYr;
            if (p.state.snowballActive) {
                enteredSnowball = true;
                if (!verifiedMidSnowball && step >= 2) {
                    // Mid-Snowball invariants: frozen ocean, high albedo, active volcanic vents still present, rising CO2.
                    require(p.climate.surfaceKelvin < 250.0 && p.state.bondAlbedo >= 0.45 &&
                            p.ocean.surfaceWater > 0.0 && !p.volcanism.vents.empty() && p.volcanism.vents[0].site.activity > 0.0,
                            "mid-Snowball planet retains frozen ocean, high Bond albedo, and active volcanic vents");
                    require(p.state.co2Bar > midSnowballCo2, "volcanic CO2 accumulates monotonically during Snowball Earth");
                    verifiedMidSnowball = true;
                }
                midSnowballCo2 = std::max(midSnowballCo2, p.state.co2Bar);
            }
            const bool terminated = wasSnow && !p.state.snowballActive;
            // Refresh warm spatial climate on deglaciation so silicate weathering & cap-carbonate chemistry engage.
            p.climate.temperature.assign(n, float(p.climate.surfaceKelvin));
            const double emit = VolcanicCo2MolPerStep;
            p.carbon.mantleMol -= emit;
            double capCarbMol = 0.0;
            {
                auto cctx = planet::planetCarbonContext(p);
                cctx.vaporWaterM3 = 0.0;
                carbon::stepCarbon(cctx, StepYr, workers, {}, emit, p.ice.thicknessM, terminated, &capCarbMol);
            }
            require(carbon::carbonBudgetError(planet::planetCarbonView(p)) < 1.0e-12,
                    "Snowball cycle conserves total carbon to < 1e-12");
            require(carbon::calciumBudgetError(planet::planetCarbonView(p)) < 1.0e-12,
                    "Snowball cycle conserves total calcium to < 1e-12");
            if (terminated) {
                require(capCarbMol > 0.0, "Snowball super-melt deglaciation precipitates positive conservative CaCO3 pulse");
                const double meanCapM = planet::depositSnowballCapCarbonatePulse(p, capCarbMol);
                require(meanCapM > 0.0 && p.state.capCarbonatePulseM == meanCapM,
                        "Snowball termination records positive global cap-carbonate thickness");
                deglaciated = true;
                break;
            }
        }
        require(enteredSnowball && verifiedMidSnowball && deglaciated,
                "synthetic low-CO2 planet enters Snowball Earth and recovers naturally via volcanic CO2 buildup");
        require(p.climate.surfaceKelvin > 280.0 && p.state.bondAlbedo < 0.45,
                "Snowball termination transitions into warm low-albedo deglaciated climate");

        // Verify global cap-carbonate (Limestone, Chemical) deposited directly OVER glacial tillite (Conglomerate, 0x47).
        size_t coupletCount = 0;
        for (size_t i = n / 3; i < (n * 2) / 3; ++i) {
            const auto& cell = p.tectonics.fabric.cells[i];
            if (cell.strataCount >= 2) {
                const auto& under = cell.strata[cell.strataCount - 2];
                const auto& top = cell.strata[cell.strataCount - 1];
                if (under.lithology == tectonics::StratigraphicLithology::Conglomerate &&
                    ((under.unitId >> 24) == 0x47u) &&
                    top.lithology == tectonics::StratigraphicLithology::Limestone &&
                    top.grainClass == tectonics::StratigraphicGrainClass::Chemical &&
                    ((top.unitId >> 24) == 0x43u) &&
                    top.thicknessM > 0.0) {
                    ++coupletCount;
                }
            }
        }
        require(coupletCount == ((n * 2) / 3 - n / 3),
                "every marine shelf cell records a global cap-carbonate (Limestone) directly over glacial tillite");
        return p;
    };

    const auto single = runSnowballCycle(nullptr);
    core::Workers workers(4);
    const auto quad = runSnowballCycle(&workers);
    require(single.state == quad.state && single.carbon == quad.carbon &&
            single.climate.surfaceKelvin == quad.climate.surfaceKelvin &&
            single.tectonics.fabric.cells == quad.tectonics.fabric.cells,
            "1-vs-4 worker bit-exact determinism across geodynamo, Milankovitch, and Snowball cap carbonates");
}

} // namespace

void testClimateCarbonBenchmarks() {
    checkGoughSolarAndWaterPhase();
    checkOlrAndSteamAtmosphere();
    checkOceanCarbonChemistryAndMantleRemelting();
    checkGeodynamoAndMagnetosphericEscape();
    checkSnowballEarthAndCapCarbonates();
    std::cout << "  [Papers] ClimateCarbonBenchmarks PASS (Gough81, IAPWS, MK05, DP16, KT21, Goldblatt13, Millero06, Mucci83, Hirschmann12, CA06/DB14/Gunell18, Hoffman98)\n";
}
