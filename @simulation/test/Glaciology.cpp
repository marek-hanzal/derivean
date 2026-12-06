#include "astronomy/constant/Sky.hpp"
#include "core/service/Workers.hpp"
#include "glaciology/constant/Ice.hpp"
#include "glaciology/fn/GiaRelaxation.hpp"
#include "glaciology/fn/GlacialBasalHeat.hpp"
#include "glaciology/fn/IceMassBalance.hpp"
#include "glaciology/fn/ShallowIceFlow.hpp"
#include "glaciology/fn/StepGlaciology.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "hydrology/fn/Rivers.hpp"
#include "isostasy/fn/SurfaceElevation.hpp"
#include "mantle/fn/Mantle.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "petrology/constant/Crust.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "planet/fn/Checkpoint.hpp"
#include "planet/fn/DeepEarthContext.hpp"
#include "planet/fn/Planet.hpp"
#include "planet/fn/PlanetEvolution.hpp"
#include "planet/fn/PlanetHeat.hpp"
#include "planet/fn/PlanetWater.hpp"
#include "planet/fn/SurfaceContext.hpp"
#include "planet/type/Planet.hpp"
#include "terrain/fn/StructuralQuery.hpp"
#include "weather/fn/Climate.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <numeric>
#include <vector>

using namespace derivean;

namespace {

void require(bool ok, const char* msg) {
    if (ok) return;
    std::fprintf(stderr, "Glaciology test FAILED: %s\n", msg);
    std::exit(1);
}

planet::Planet makeGlaciologyTestPlanet(int level, bool withOcean) {
    planet::Planet p;
    p.seed = 47'2026ULL;
    p.time = 4.5e9;
    p.grid = std::make_shared<const grid::IcoGrid>(grid::makeIcoGrid(level));
    const grid::IcoGrid& g = *p.grid;
    const size_t n = size_t(g.cells);

    p.mantle = mantle::makeMantle(p.seed);
    p.mantleTemp.assign(n, 0.0f);
    p.crust.felsic.assign(n, 0.0);
    p.crust.basalt.assign(n, 0.0);
    p.crust.primordialMafic.assign(n, 0.0);
    p.crust.sediment.assign(n, 0.0);
    p.crust.basaltSediment.assign(n, 0.0);
    p.crust.crust.assign(n, 0.0f);
    p.crust.crustAge.assign(n, 1.5e9f);
    p.crust.meltTime.assign(n, 0.0f);
    p.crust.magmaShare.assign(n, 0.0f);
    p.crust.geotherm.assign(n, 0.025f);
    p.crust.digFloor.assign(n, 3000.0f);
    p.crust.cratonKeel.assign(n, 1.0f);
    p.crust.basement.assign(n, petrology::Basement::Craton);
    p.lid.solidLid.assign(n, 120'000.0f);
    p.lid.viscosity.assign(n, 1.0f);
    p.lid.velocity.assign(n, geometry::Vec3{});
    p.lid.divergence.assign(n, 0.0f);
    p.lid.strainRate.assign(n, 0.0f);
    p.lid.shearRate.assign(n, 0.0f);
    p.tectonics.damage.assign(n, 0.0f);
    p.topography.elevation.assign(n, 500.0f);
    p.topography.curvature.assign(n, 0.0f);
    p.topography.macroGrad.assign(n, geometry::Vec3{});
    p.ocean.marineCellM3.assign(n, 0.0);
    p.ocean.oceanWet.assign(n, 0);
    p.ocean.oceanMask.assign(n, 0.0f);
    p.ocean.seaSurfaceTemp.assign(n, 285.0f);
    p.ocean.oceanSalinity.assign(n, 35.0f);
    p.ocean.oceanUpwelling.assign(n, 0.0f);
    p.ocean.seaIce.assign(n, 0.0f);
    p.ocean.oceanCurrent.assign(n, geometry::Vec3{});
    p.hydrology.freshwaterCellM3.assign(n, 0.0);
    p.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);
    p.hydrology.riverDischarge.assign(n, 0.0f);
    p.hydrology.riverLevel.assign(n, ocean::DryWaterLevel);
    p.climate.temperature.clear();
    p.climate.precipitation.clear();
    glaciology::clearIceState(p.ice, n);

    p.state.co2Bar = 4.0e-4;
    p.state.oxygenBar = 0.21;
    p.state.surfacePressurePa = 101'325.0;
    p.state.boilingKelvin = 373.15;
    p.state.mantlePotentialKelvin = 1600.0;
    p.state.lithosphereM = 120'000.0;
    p.state.magmaOceanClosed = true;
    p.state.bondAlbedo = 0.30;
    p.state.surfaceThermalResponse = 0.0;
    p.climate.surfaceKelvin = 278.0;

    if (withOcean) {
        double wetArea = 0.0;
        for (size_t i = 0; i < n; ++i) {
            const bool polarLand = std::abs(g.centre[i].z) > 0.72;
            const bool eqIsland = std::abs(g.centre[i].z) < 0.25 && g.centre[i].x > 0.65;
            if (polarLand || eqIsland) {
                p.crust.felsic[i] = 36'000.0 * g.area[i];
                p.topography.elevation[i] = polarLand ? 600.0f : 350.0f;
                p.ocean.oceanWet[i] = 0;
            } else {
                p.crust.basalt[i] = 7'000.0 * g.area[i];
                p.crust.basement[i] = petrology::Basement::Oceanic;
                p.topography.elevation[i] = -3500.0f;
                p.ocean.oceanWet[i] = 1;
                wetArea += g.area[i];
            }
        }
        p.ocean.seaLevel = 0.0;
        p.ocean.salinity = 35.0;
        p.ocean.surfaceWater = 1.0e18;
        for (size_t i = 0; i < n; ++i) {
            if (p.ocean.oceanWet[i] != 0) p.ocean.marineCellM3[i] = p.ocean.surfaceWater * (g.area[i] / wetArea);
        }
        p.ledger.waterInventory = p.ocean.surfaceWater;
    } else {
        for (size_t i = 0; i < n; ++i) p.crust.felsic[i] = 38'000.0 * g.area[i];
        p.ocean.seaLevel = ocean::DryWaterLevel;
        p.ocean.surfaceWater = 0.0;
        p.ledger.waterInventory = 0.0;
    }
    return p;
}

void probe1FrozenBedEnergyDeficitGate() {
    // Cold polar shield: conductive deficit strictly yields 0.000 mm/yr basal melt and warmBedFactor == 0.
    const auto frozen = glaciology::evaluateBasalThermalState({
        .iceThicknessM = 1000.0,
        .surfaceKelvin = 238.0,
        .geothermalFluxWm2 = 0.045,
        .frictionalFluxWm2 = 0.0,
    });
    require(frozen.conductiveFluxWm2 > 0.045, "cold polar shield must have conductive energy deficit");
    require(frozen.conductiveBasalTempK < frozen.pressureMeltingK, "steady conductive basal T must stay below T_pmp");
    require(frozen.basalMeltMPerYr == 0.0, "frozen polar shield must have strictly zero basal melt (not 16 mm/yr)");
    require(frozen.warmBedFactor == 0.0, "frozen polar shield must have warmBedFactor == 0");

    // Warm / thick ice sheet exceeding q_cond yields exact basal melt = q_net / (rho_i * L_f) * JulianYear.
    const auto warm = glaciology::evaluateBasalThermalState({
        .iceThicknessM = 3000.0,
        .surfaceKelvin = 258.0,
        .geothermalFluxWm2 = 0.065,
        .frictionalFluxWm2 = 0.025,
    });
    const double expectedQNet = (0.065 + 0.025) - warm.conductiveFluxWm2;
    const double expectedMelt = (expectedQNet / (glaciology::IceDensityKgM3 * glaciology::IceLatentHeatJkg)) * astronomy::JulianYear;
    require(warm.warmBedFactor == 1.0 && expectedQNet > 0.0, "warm thick ice bed must be temperate");
    require(std::abs(warm.basalMeltMPerYr - expectedMelt) <= 1.0e-12 * expectedMelt,
            "temperate basal melt must match exact closed latent heat budget");

    // End-to-end hydrology check: frozen polar craton with spatial 1000 m ice sheet suffers zero wet-bed glacial cut.
    auto g = std::make_shared<grid::IcoGrid>();
    g->cells = 2;
    g->area = {1.25e10, 1.25e10};
    g->degree = {1, 1};
    g->neighbors = {{{1}}, {{0}}};
    g->cellEdges = {{{0}}, {{0}}};
    g->edges = {{.left = 0, .right = 1, .length = 64'600.0, .distance = 112'000.0}};
    planet::Planet p;
    p.grid = g;
    p.ocean.seaLevel = 0.0;
    p.ocean.surfaceWater = 1.0e15;
    p.ocean.oceanWet = {1, 0};
    p.topography.elevation = {-100.0f, 150.0f};
    p.climate.temperature = {270.0f, 238.0f};
    p.climate.precipitation = {0.0f, 0.2f};
    p.crust.basement = {petrology::Basement::Oceanic, petrology::Basement::Craton};
    p.crust.felsic = {0.0, 35'000.0 * g->area[1]};
    p.crust.basalt = {0.0, 5'000.0 * g->area[1]};
    p.crust.sediment = {0.0, 0.0};
    p.crust.basaltSediment = {0.0, 0.0};
    p.crust.geotherm = {0.02f, 0.015f}; // q_geo ~ 0.045 W/m^2
    p.ice.thicknessM = {0.0f, 1000.0f};
    p.ledger.waterInventory = p.ocean.surfaceWater;
    {
        auto hctx = planet::planetHydrologyContext(p);
        hydrology::erodeSurface(hctx, 1.0e5);
    }
    const double cratonCutM = (35'000.0 * g->area[1] - p.crust.felsic[1]) / g->area[1];
    require(cratonCutM < 0.05, "frozen-bed polar shield must have zero wet-bed glacial abrasion");

    // Lapse-rate ice-top check (P2 #5): at bedT = 272 K with H = 2000 m, true ice-surface air is ~259 K
    // (13 K below bed), keeping the base frozen despite bedT > T_pmp(2000 m) = 271.8 K.
    p.climate.temperature[1] = 272.0f;
    p.ice.thicknessM[1] = 2000.0f;
    const double felsicBeforeDome = p.crust.felsic[1];
    {
        auto hctx = planet::planetHydrologyContext(p);
        hydrology::erodeSurface(hctx, 1.0e5);
    }
    const double domeCutM = (felsicBeforeDome - p.crust.felsic[1]) / g->area[1];
    require(domeCutM < 0.05, "2000 m ice dome at 272 K bed must use lapse-cooled ice-top temperature (~259 K) and stay frozen");
    std::cout << "  [Probe 1] frozenMelt=" << frozen.basalMeltMPerYr * 1e3 << " mm/yr, warmMelt="
              << warm.basalMeltMPerYr * 1e3 << " mm/yr, cratonCut=" << cratonCutM << " m, domeCut=" << domeCutM << " m\n";
}

void probe2WaterMassConservation() {
    planet::Planet p = makeGlaciologyTestPlanet(4, true);
    const size_t n = size_t(p.grid->cells);

    // Cold glacial growth phase (262 K for 40 kyr).
    p.climate.surfaceKelvin = 262.0;
    const double grewM3 = planet::updateContinentalIceSheets(p, 0.04, true);
    double spatialIceWater = 0.0, maxThick = 0.0, maxOcc = 0.0, maxFlux = 0.0;
    for (size_t i = 0; i < n; ++i) {
        spatialIceWater += double(p.ice.thicknessM[i]) * p.grid->area[i] * glaciology::IceToWaterRatio;
        maxThick = std::max(maxThick, double(p.ice.thicknessM[i]));
        maxOcc = std::max(maxOcc, double(p.ice.occupancyYears[i]));
        maxFlux = std::max(maxFlux, double(p.ice.fluxIntegralM2[i]));
    }
    const double marineSumGrow = std::accumulate(p.ocean.marineCellM3.begin(), p.ocean.marineCellM3.end(), 0.0);
    const double ledgerErrGrow = planet::waterBudgetError(p);
    const double spatialErrGrow = std::abs(spatialIceWater - p.ledger.iceSheetWater) / std::max(1.0, p.ledger.waterInventory);
    const double marineErrGrow = std::abs((marineSumGrow + p.hydrology.freshwaterVolume) - p.ocean.surfaceWater) / p.ledger.waterInventory;
    require(grewM3 > 0.0 && maxThick > 50.0 && maxOcc > 0.0 && maxFlux > 0.0,
            "cold climate must grow flowing grounded polar ice sheets");
    require(ledgerErrGrow < 1.0e-12 && spatialErrGrow < 1.0e-12 && marineErrGrow < 1.0e-12,
            "glacial growth must conserve global and spatial water to < 1e-12");

    // Warm deglaciation phase (296 K for 60 kyr).
    p.climate.surfaceKelvin = 296.0;
    const double meltedM3 = planet::updateContinentalIceSheets(p, 0.06, true);
    double postIceWater = 0.0;
    for (size_t i = 0; i < n; ++i)
        postIceWater += double(p.ice.thicknessM[i]) * p.grid->area[i] * glaciology::IceToWaterRatio;
    const double marineSumMelt = std::accumulate(p.ocean.marineCellM3.begin(), p.ocean.marineCellM3.end(), 0.0);
    const double ledgerErrMelt = planet::waterBudgetError(p);
    const double spatialErrMelt = std::abs(postIceWater - p.ledger.iceSheetWater) / p.ledger.waterInventory;
    const double marineErrMelt = std::abs((marineSumMelt + p.hydrology.freshwaterVolume) - p.ocean.surfaceWater) / p.ledger.waterInventory;
    require(meltedM3 < 0.0 && p.ledger.iceSheetWater == 0.0, "warm greenhouse must fully deglaciate ice sheets");
    require(ledgerErrMelt < 1.0e-12 && spatialErrMelt < 1.0e-12 && marineErrMelt < 1.0e-12,
            "deglaciation must return exact ice water mass to ocean (< 1e-12)");
    std::cout << "  [Probe 2] peakIce=" << maxThick << " m, iceWater=" << (grewM3 / 1e15)
              << "e15 m^3, growErr=" << ledgerErrGrow << ", meltErr=" << ledgerErrMelt << "\n";
}

void probe3GiaFlexuralDepressionForebulgeAndRebound() {
    const double tauModernYr = glaciology::giaRelaxationYears(1600.0);
    const double tauArcheanYr = glaciology::giaRelaxationYears(1800.0);
    require(tauModernYr >= 3500.0 && tauModernYr <= 6500.0,
            "present-Earth GIA relaxation timescale must be ~4-6 kyr");
    require(tauArcheanYr < tauModernYr, "hotter Archean mantle must relax GIA faster via lower viscosity");

    planet::Planet p = makeGlaciologyTestPlanet(5, false);
    const grid::IcoGrid& g = *p.grid;
    const size_t n = size_t(g.cells);
    p.lid.solidLid.assign(n, 200'000.0f);
    p.state.lithosphereM = 200'000.0;

    isostasy::updateElevation(planet::planetElevationContext(p));
    const std::vector<float> baseElev = p.topography.elevation;

    // Place a 3000 m polar ice cap centered on the North Pole (angular radius ~11 deg ~ 1200 km).
    size_t poleCell = 0;
    double bestZ = -2.0;
    for (size_t i = 0; i < n; ++i) {
        if (g.centre[i].z > bestZ) {
            bestZ = g.centre[i].z;
            poleCell = i;
        }
        if (g.centre[i].z > 0.98) p.ice.thicknessM[i] = 3000.0f;
    }
    // Relax GIA load to full equilibrium under the cap.
    glaciology::relaxGiaLoad(p.ice, 20.0 * tauModernYr, p.state.mantlePotentialKelvin);
    isostasy::updateElevation(planet::planetElevationContext(p));

    const double centerDepressM = double(p.topography.elevation[poleCell]) - double(baseElev[poleCell]);
    double maxForebulgeM = -1.0e9;
    for (size_t i = 0; i < n; ++i) {
        if (p.ice.thicknessM[i] == 0.0f && g.centre[i].z > 0.85 && g.centre[i].z <= 0.98) {
            maxForebulgeM = std::max(maxForebulgeM, double(p.topography.elevation[i]) - double(baseElev[i]));
        }
    }
    require(centerDepressM < -400.0, "3 km continental ice cap must flexurally depress shield center (> 400 m)");
    require(maxForebulgeM > 5.0, "elastic shield must exhibit measurable peripheral GIA forebulge (> 5 m)");

    // Instant deglaciation: rebound must progress monotonically back toward baseline over tau_GIA.
    std::fill(p.ice.thicknessM.begin(), p.ice.thicknessM.end(), 0.0f);
    double prevElev = double(p.topography.elevation[poleCell]);
    const double steps[4] = {0.5 * tauModernYr, 0.5 * tauModernYr, 1.0 * tauModernYr, 3.0 * tauModernYr};
    for (double dt : steps) {
        glaciology::relaxGiaLoad(p.ice, dt, p.state.mantlePotentialKelvin);
        isostasy::updateElevation(planet::planetElevationContext(p));
        const double curElev = double(p.topography.elevation[poleCell]);
        require(curElev > prevElev, "post-glacial bedrock elevation must rebound strictly monotonically");
        prevElev = curElev;
    }
    const double residualDepressM = std::abs(prevElev - double(baseElev[poleCell]));
    require(residualDepressM < 0.05 * std::abs(centerDepressM), "after 5*tau_GIA rebound must recover > 95% of depression");
    std::cout << "  [Probe 3] tauGia=" << tauModernYr << " yr (Archean " << tauArcheanYr
              << " yr), centerDepress=" << centerDepressM << " m, forebulge=+" << maxForebulgeM
              << " m, residual=" << residualDepressM << " m\n";
}

void probe4WorkerDeterminism() {
    planet::Planet serial = makeGlaciologyTestPlanet(5, true);
    serial.climate.surfaceKelvin = 264.0;
    planet::Planet parallel = serial;

    core::Workers workers(4);
    const double dSerial = planet::updateContinentalIceSheets(serial, 0.025, true, nullptr);
    const double dParallel = planet::updateContinentalIceSheets(parallel, 0.025, true, &workers);

    require(dSerial == dParallel && dSerial > 0.0, "net ice water transfer must be bit-exact across 1 vs 4 workers");
    require(serial.ledger.iceSheetWater == parallel.ledger.iceSheetWater, "iceSheetWater must be bit-exact");
    require(serial.ocean.surfaceWater == parallel.ocean.surfaceWater, "surfaceWater must be bit-exact");
    require(serial.ice.thicknessM == parallel.ice.thicknessM, "thicknessM must be bit-exact across 1 vs 4 workers");
    require(serial.ice.giaEffectiveLoadM == parallel.ice.giaEffectiveLoadM, "giaEffectiveLoadM must be bit-exact");
    require(serial.ice.occupancyYears == parallel.ice.occupancyYears, "occupancyYears must be bit-exact");
    require(serial.ice.fluxIntegralM2 == parallel.ice.fluxIntegralM2, "fluxIntegralM2 must be bit-exact");
    require(serial.ice.basalSlideSpeedMYr == parallel.ice.basalSlideSpeedMYr
                && serial.ice.basalMeltMYr == parallel.ice.basalMeltMYr,
            "basalSlideSpeedMYr and basalMeltMYr must be bit-exact across 1 vs 4 workers");
    require(serial.ocean.marineCellM3 == parallel.ocean.marineCellM3, "marineCellM3 must be bit-exact");
    std::cout << "  [Probe 4] L5 (" << serial.grid->cells << " cells) 1-vs-4 workers bit-exact match, deltaIce="
              << (dSerial / 1e15) << "e15 m^3\n";
}

void probe5UnifiedClimateGlaciationAgreement() {
    planet::Planet p = makeGlaciologyTestPlanet(4, true);
    const grid::IcoGrid& g = *p.grid;
    const size_t n = size_t(g.cells);
    p.climate.surfaceKelvin = 282.0;
    p.climate.temperature.assign(n, 282.0f);
    p.climate.precipitation.assign(n, 0.0f);
    {
        auto cctx = planet::planetClimateContext(p);
        weather::updateMeanRain(cctx, nullptr);
    }

    const auto forcing = glaciology::buildMassBalanceForcing(
        p.state.co2Bar, p.state.oxygenBar, p.state.surfacePressurePa,
        p.climate.surfaceKelvin, planet::planetTropopauseKelvin(p),
        p.climate.weatherDatumM, p.state.surfaceThermalResponse, true);

    double maxTempDiffK = 0.0;
    for (size_t i = 0; i < n; ++i) {
        if (p.ocean.oceanWet[i] != 0) continue;
        const double tGlac = glaciology::bedSurfaceTemperatureK(g.centre[i].z, double(p.topography.elevation[i]), 0.0, forcing);
        maxTempDiffK = std::max(maxTempDiffK, std::abs(tGlac - double(p.climate.temperature[i])));
    }
    require(maxTempDiffK < 1.0e-3, "glaciology bare-bed temperature must match weather ClimateTemperature exactly");

    planet::updateContinentalIceSheets(p, 0.02, true);
    int coldLandWithIce = 0;
    int warmLandWithIce = 0;
    for (size_t i = 0; i < n; ++i) {
        if (p.ocean.oceanWet[i] != 0) continue;
        if (p.climate.temperature[i] < 263.0f && p.climate.precipitation[i] > 0.05f && p.ice.thicknessM[i] > 0.0f)
            ++coldLandWithIce;
        if (p.climate.temperature[i] > 282.0f && p.ice.thicknessM[i] > 0.0f)
            ++warmLandWithIce;
    }
    require(coldLandWithIce > 0, "sub-freezing polar land cells with weather snowfall must accumulate ice");
    require(warmLandWithIce == 0, "warm equatorial land cells must never grow ice sheets");
    std::cout << "  [Probe 5] maxWeatherGlaciologyTempDiff=" << maxTempDiffK
              << " K, coldLandWithIce=" << coldLandWithIce << ", warmLandWithIce=" << warmLandWithIce << "\n";
}

void probe6CheckpointAndStructuralContract() {
    planet::Planet p = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(3, 3, 5));
    const std::size_t n = std::size_t(p.grid->cells);
    std::size_t poleCell = 0;
    double bestZ = -2.0;
    p.ice.basalSlideSpeedMYr.assign(n, 0.0f);
    p.ice.basalMeltMYr.assign(n, 0.0f);
    for (std::size_t i = 0; i < n; ++i) {
        if (p.grid->centre[i].z > bestZ) {
            bestZ = p.grid->centre[i].z;
            poleCell = i;
        }
        if (p.grid->centre[i].z > 0.85) {
            p.ice.thicknessM[i] = 1850.0f;
            p.ice.giaEffectiveLoadM[i] = 1220.0f;
            p.ice.occupancyYears[i] = 42'500.0f;
            p.ice.fluxIntegralM2[i] = 9.5e6f;
            p.ice.basalSlideSpeedMYr[i] = 42.5f;
            p.ice.basalMeltMYr[i] = 0.0327f;
        }
    }
    const auto tCtx = planet::planetTerrainContext(p);
    const auto sc = terrain::sampleStructuralContract(tCtx, p.grid->centre[poleCell]);
    require(sc.iceThicknessM > 1500.0f && sc.glacialOccupancyYears > 35'000.0f && sc.glacialFluxIntegralM2 > 8.0e6f,
            "StructuralContract must expose spatial ice thickness, occupancy, and flux");
    auto iceOnlyCtx = tCtx;
    iceOnlyCtx.structuralFabric = nullptr;
    const auto scIceOnly = terrain::sampleStructuralContract(iceOnlyCtx, p.grid->centre[poleCell]);
    require(scIceOnly.iceThicknessM == sc.iceThicknessM && scIceOnly.glacialOccupancyYears == sc.glacialOccupancyYears
            && scIceOnly.glacialFluxIntegralM2 == sc.glacialFluxIntegralM2,
            "StructuralContract must still expose glacial fields when structuralFabric is null");

    const auto bytes = planet::serializePlanet(p);
    const auto loaded = planet::deserializePlanet(bytes);
    require(loaded.has_value(), "checkpoint with glaciology state must deserialize");
    require(loaded->ice.thicknessM == p.ice.thicknessM, "ice.thicknessM must round-trip bit-exact");
    require(loaded->ice.giaEffectiveLoadM == p.ice.giaEffectiveLoadM, "ice.giaEffectiveLoadM must round-trip bit-exact");
    require(loaded->ice.occupancyYears == p.ice.occupancyYears, "ice.occupancyYears must round-trip bit-exact");
    require(loaded->ice.fluxIntegralM2 == p.ice.fluxIntegralM2, "ice.fluxIntegralM2 must round-trip bit-exact");
    require(loaded->ice.basalSlideSpeedMYr == p.ice.basalSlideSpeedMYr
                && loaded->ice.basalMeltMYr == p.ice.basalMeltMYr,
            "ice.basalSlideSpeedMYr and ice.basalMeltMYr must round-trip bit-exact");
    std::cout << "  [Probe 6] contractIce=" << sc.iceThicknessM << " m, checkpointBytes=" << bytes.size() << "\n";
}

void probe7BasalMeltZeroPrecipSubmergedLakeAndZeroIceErosion() {
    // (a) Flat 2 km ice sheet at 245 K: raising geothermal flux 0.001 -> 0.25 W/m^2 over 1000 yr
    //     must subtract basal melt directly from ice.thicknessM and credit exact liquid water.
    auto makeFlatIce = [](double qGeoWm2) {
        planet::Planet p = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
        const size_t n = size_t(p.grid->cells);
        p.topography.elevation.assign(n, 500.0f);
        p.ocean.oceanWet.assign(n, 0);
        p.ocean.marinePoolLevel.assign(n, ocean::DryWaterLevel);
        p.ocean.marineCellM3.assign(n, 0.0);
        p.ocean.seaLevel = -1000.0;
        p.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);
        p.hydrology.freshwaterCellM3.assign(n, 0.0);
        p.hydrology.freshwaterVolume = 0.0;
        p.climate.surfaceKelvin = 245.0;
        p.climate.temperature.assign(n, 245.0f);
        p.climate.precipitation.assign(n, 0.0f);
        p.state.surfaceThermalResponse = 0.0;
        p.crust.geotherm.assign(n, float(qGeoWm2 / petrology::FelsicConductivity));
        p.ice.thicknessM.assign(n, 2000.0f);
        double iceWater = 0.0;
        for (size_t i = 0; i < n; ++i) iceWater += 2000.0 * p.grid->area[i] * glaciology::IceToWaterRatio;
        p.ledger.iceSheetWater = iceWater;
        p.ocean.surfaceWater = 1.0e17;
        p.ocean.marineCellM3[0] = 0.0;
        p.ledger.waterInventory = p.ocean.surfaceWater + p.ledger.iceSheetWater;
        p.ledger.dissolvedWater = 0.0;
        return p;
    };
    planet::Planet coldGeo = makeFlatIce(0.001);
    planet::Planet hotGeo = makeFlatIce(0.25);
    const double dCold = planet::updateContinentalIceSheets(coldGeo, 0.001, false);
    const double dHot = planet::updateContinentalIceSheets(hotGeo, 0.001, false);
    const double hCold = double(coldGeo.ice.thicknessM[0]);
    const double hHot = double(hotGeo.ice.thicknessM[0]);
    const double meltedM = 2000.0 - hHot;
    require(std::abs(hCold - 2000.0) < 0.05 && std::abs(dCold) < 1.0e12,
            "cold-bed flat 2 km ice sheet at 0.001 W/m^2 retains full 2000 m thickness");
    require(meltedM > 15.0 && meltedM < 30.0 && dHot < 0.0 &&
            planet::waterBudgetError(hotGeo) < 1.0e-12,
            "warm-bed flat 2 km ice sheet at 0.25 W/m^2 loses ~20-23 m to basal melt and conserves water to < 1e-12");

    // (b) Authoritative all-zero precipitation vs missing precipitation vs positive snowfall,
    //     plus submerged deep freshwater lake cell (2 km water depth, oceanWet == 0).
    auto makeColdLand = [](bool supplyPrecip, float precipVal) {
        planet::Planet p = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
        const size_t n = size_t(p.grid->cells);
        p.topography.elevation.assign(n, 500.0f);
        p.topography.elevation[0] = -2000.0f;
        p.ocean.seaLevel = 0.0;
        p.ocean.oceanWet.assign(n, 0);
        p.ocean.oceanWet[0] = 1;
        p.ocean.marinePoolLevel.assign(n, ocean::DryWaterLevel);
        p.ocean.marineCellM3.assign(n, 0.0);
        p.ocean.marineCellM3[0] = 2000.0 * p.grid->area[0];
        p.ocean.surfaceWater = p.ocean.marineCellM3[0];
        p.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);
        p.hydrology.freshwaterCellM3.assign(n, 0.0);
        // Cell 1 sits under a 2 km deep inland freshwater lake (not in reference oceanWet).
        p.hydrology.freshwaterLevel[1] = 2500.0f;
        p.hydrology.freshwaterCellM3[1] = 2000.0 * p.grid->area[1];
        p.hydrology.freshwaterVolume = p.hydrology.freshwaterCellM3[1];
        p.ocean.surfaceWater += p.hydrology.freshwaterVolume;
        p.ledger.waterInventory = p.ocean.surfaceWater;
        p.ledger.dissolvedWater = 0.0;
        p.climate.surfaceKelvin = 250.0;
        p.climate.temperature.assign(n, 250.0f);
        if (supplyPrecip) p.climate.precipitation.assign(n, precipVal);
        else p.climate.precipitation.clear();
        p.state.surfaceThermalResponse = 0.0;
        return p;
    };
    planet::Planet pZero = makeColdLand(true, 0.0f);
    planet::Planet pMissing = makeColdLand(false, 0.0f);
    planet::Planet pSnow = makeColdLand(true, 0.5f);
    planet::updateContinentalIceSheets(pZero, 0.01, true);
    planet::updateContinentalIceSheets(pMissing, 0.01, true);
    planet::updateContinentalIceSheets(pSnow, 0.01, true);
    require(pZero.ledger.iceSheetWater == 0.0,
            "authoritative all-zero precipitation field must grow zero ice (no silent fallback)");
    require(pMissing.ledger.iceSheetWater > 1.0e14 && pSnow.ledger.iceSheetWater > 1.0e14,
            "missing precipitation uses fallback while positive snowfall grows physical ice sheets");
    require(pMissing.ice.thicknessM[1] == 0.0f && pSnow.ice.thicknessM[1] == 0.0f,
            "grounded continental ice must never grow beneath a 2 km deep freshwater lake");

    // (c) Hydrology erosion must never invent a proxy glacier when spatial IceState has thicknessM == 0.
    auto alpGrid = std::make_shared<grid::IcoGrid>();
    alpGrid->cells = 3;
    alpGrid->area = {6.25e8, 6.25e8, 6.25e8};
    alpGrid->meanSpacing = 25'000.0;
    alpGrid->degree = {1, 2, 1};
    alpGrid->neighbors = {{{1}}, {{0, 2}}, {{1}}};
    alpGrid->cellEdges = {{{0}}, {{0, 1}}, {{1}}};
    alpGrid->edges = {
        {.left = 0, .right = 1, .length = 25'000.0, .distance = 25'000.0},
        {.left = 1, .right = 2, .length = 25'000.0, .distance = 25'000.0},
    };
    planet::Planet alp;
    alp.grid = alpGrid;
    alp.topography.elevation = {3200.0f, 1600.0f, -200.0f};
    alp.ocean.seaLevel = 0.0;
    alp.ocean.surfaceWater = 1.0e15;
    alp.ocean.oceanWet = {0, 0, 1};
    alp.hydrology.freshwaterLevel = {ocean::DryWaterLevel, ocean::DryWaterLevel, ocean::DryWaterLevel};
    alp.hydrology.freshwaterCellM3 = {0.0, 0.0, 0.0};
    alp.hydrology.riverDischarge = {0.0f, 0.0f, 0.0f};
    alp.hydrology.riverLevel = {ocean::DryWaterLevel, ocean::DryWaterLevel, ocean::DryWaterLevel};
    alp.climate.temperature = {272.5f, 272.5f, 275.0f};
    alp.climate.precipitation = {3.0f, 3.0f, 0.0f};
    alp.crust.felsic = {25'000.0 * 6.25e8, 25'000.0 * 6.25e8, 0.0};
    alp.crust.basalt = {0.0, 0.0, 7'000.0 * 6.25e8};
    alp.crust.sediment = {0.0, 0.0, 0.0};
    alp.crust.basaltSediment = {0.0, 0.0, 0.0};
    alp.crust.basement = {petrology::Basement::Orogen, petrology::Basement::Orogen, petrology::Basement::Oceanic};
    alp.crust.geotherm = {0.04f, 0.04f, 0.03f};
    alp.ice.thicknessM = {0.0f, 0.0f, 0.0f}; // Authoritatively zero ice!
    const double felsicBeforeZero = alp.crust.felsic[0];
    auto hctxZero = planet::planetHydrologyContext(alp);
    hydrology::erodeSurface(hctxZero, 2.0e6);
    const double cutWithZeroIce = (felsicBeforeZero - alp.crust.felsic[0]) / alpGrid->area[0];

    planet::Planet alpProxy = alp;
    alpProxy.crust.felsic[0] = felsicBeforeZero;
    alpProxy.crust.felsic[1] = 25'000.0 * 6.25e8;
    alpProxy.crust.sediment = {0.0, 0.0, 0.0};
    alpProxy.ice.thicknessM.clear(); // No spatial IceState -> fallback proxy allowed.
    auto hctxProxy = planet::planetHydrologyContext(alpProxy);
    hydrology::erodeSurface(hctxProxy, 2.0e6);
    const double cutWithProxy = (felsicBeforeZero - alpProxy.crust.felsic[0]) / alpGrid->area[0];
    require(cutWithProxy > cutWithZeroIce + 50.0,
            "authoritative zero IceState suppresses glacial abrasion (only hillslope diffusion acts), whereas missing IceState uses proxy");
    std::cout << "  [Probe 7] basalMelt=" << meltedM << " m | zeroPrecipIce=0 | lakeIce=0 | zeroIceCut="
              << cutWithZeroIce << " m vs proxyCut=" << cutWithProxy << " m\n";
}

void probe8WarmSheetWorkerRaceAndSiaCflConvergence() {
    // (a) Item 2a regression: L5 pre-existing warm uneven ice sheet with active basal melt across
    //     thousands of cells must be bit-exact across 1 vs 4 workers AND repeated 4 vs 4 runs.
    planet::Planet warmBase = makeGlaciologyTestPlanet(5, true);
    const grid::IcoGrid& g = *warmBase.grid;
    const size_t n = size_t(g.cells);
    warmBase.climate.surfaceKelvin = 266.0;
    warmBase.climate.temperature.assign(n, 266.0f);
    warmBase.climate.precipitation.assign(n, 0.35f);
    warmBase.crust.geotherm.assign(n, float(0.18 / petrology::FelsicConductivity));
    double initialIceWater = 0.0;
    for (size_t i = 0; i < n; ++i) {
        if (warmBase.ocean.oceanWet[i] != 0) continue;
        // Uneven 1.2–3.4 km warm ice dome so adjacent cells have steep slopes and strong basal melt.
        const double h = 1200.0 + 2200.0 * std::abs(g.centre[i].z) + 400.0 * std::sin(7.0 * g.centre[i].x);
        warmBase.ice.thicknessM[i] = float(std::max(500.0, h));
        initialIceWater += double(warmBase.ice.thicknessM[i]) * g.area[i] * glaciology::IceToWaterRatio;
    }
    warmBase.ledger.iceSheetWater = initialIceWater;

    core::Workers w1(1, core::WorkerQos::Interactive, "glac-w1");
    core::Workers w4(4, core::WorkerQos::Interactive, "glac-w4");
    planet::Planet run1 = warmBase;
    const double d1 = planet::updateContinentalIceSheets(run1, 0.01, true, &w1);
    for (int rep = 0; rep < 4; ++rep) {
        planet::Planet run4 = warmBase;
        const double d4 = planet::updateContinentalIceSheets(run4, 0.01, true, &w4);
        require(d4 == d1, "L5 warm-sheet net ice transfer must be bit-exact across 1 vs 4 and repeated 4 vs 4");
        require(run4.ice.thicknessM == run1.ice.thicknessM, "L5 warm-sheet thicknessM must be bit-exact (no basal-melt data race)");
        require(run4.ice.fluxIntegralM2 == run1.ice.fluxIntegralM2, "L5 warm-sheet fluxIntegralM2 must be bit-exact");
        require(run4.ledger.iceSheetWater == run1.ledger.iceSheetWater && run4.ocean.surfaceWater == run1.ocean.surfaceWater,
                "L5 warm-sheet water reservoirs must be bit-exact");
    }

    // (b) Item 5c regression (Bueler & Brown 2009 Eq. 11): 3 km single-cell L5 ice dome evolved
    //     over 31,250 yr in one SIA call vs 200 substeps must converge smoothly in shape without
    //     emptying the dome center or reversing flow on a follow-up step.
    planet::Planet dome = makeGlaciologyTestPlanet(5, true);
    const size_t dn = size_t(dome.grid->cells);
    dome.topography.elevation.assign(dn, 500.0f);
    dome.ocean.oceanWet.assign(dn, 0);
    dome.ocean.marinePoolLevel.assign(dn, ocean::DryWaterLevel);
    dome.ocean.marineCellM3.assign(dn, 0.0);
    size_t apex = 0;
    for (size_t i = 0; i < dn; ++i)
        if (dome.grid->centre[i].z > dome.grid->centre[apex].z) apex = i;
    std::vector<uint8_t> dryMask(dn, 0u);
    std::vector<double> surfT(dn, 260.0), geoQ(dn, 0.06), warmF(dn, 0.0);
    std::vector<double> hSingle(dn, 0.0), hRef(dn, 0.0);
    std::vector<float> fluxSingle(dn, 0.0f), fluxRef(dn, 0.0f);
    hSingle[apex] = 3000.0;
    hRef[apex] = 3000.0;
    glaciology::ShallowIceScratch siaSc{};
    constexpr double DtStepYr = 31250.0;
    glaciology::stepShallowIceFlow(*dome.grid, dome.topography.elevation, dryMask, -1000.0,
                                   surfT, geoQ, hSingle, fluxSingle, DtStepYr, siaSc, nullptr, warmF);
    for (int s = 0; s < 200; ++s) {
        glaciology::stepShallowIceFlow(*dome.grid, dome.topography.elevation, dryMask, -1000.0,
                                       surfT, geoQ, hRef, fluxRef, DtStepYr / 200.0, siaSc, nullptr, warmF);
    }
    double volSingle = 0.0, volRef = 0.0, maxNbSingle = 0.0;
    for (size_t i = 0; i < dn; ++i) {
        volSingle += hSingle[i] * dome.grid->area[i];
        volRef += hRef[i] * dome.grid->area[i];
    }
    for (uint8_t k = 0; k < dome.grid->degree[apex]; ++k)
        maxNbSingle = std::max(maxNbSingle, hSingle[size_t(dome.grid->neighbors[apex][k])]);
    const double initialVol = 3000.0 * dome.grid->area[apex];
    require(std::abs(volSingle - initialVol) < 1.0e-12 * initialVol && std::abs(volRef - initialVol) < 1.0e-12 * initialVol,
            "SIA CFL substepping must conserve ice volume to < 1e-12");
    require(hSingle[apex] > maxNbSingle && hSingle[apex] > 1000.0,
            "3 km dome over 31,250 yr must remain monotonically peaked at center (no center emptying or gradient flip)");
    const double relShapeErr = std::abs(hSingle[apex] - hRef[apex]) / std::max(1.0, hRef[apex]);
    std::cout << "  [Probe 8] L5 warm-sheet 1v4+4v4x4 bit-exact | 3km dome @ 31.25 kyr: single="
              << hSingle[apex] << " m vs 200-step=" << hRef[apex] << " m (err=" << (100.0 * relShapeErr) << "%)\n";
    require(relShapeErr < 0.05, "single 31,250 yr SIA call must match 200-substep reference shape within 5%");
    // Second step must continue flattening monotonically (never reverse flow back into apex).
    const double apexAfter1 = hSingle[apex];
    glaciology::stepShallowIceFlow(*dome.grid, dome.topography.elevation, dryMask, -1000.0,
                                   surfT, geoQ, hSingle, fluxSingle, DtStepYr, siaSc, nullptr, warmF);
    require(hSingle[apex] <= apexAfter1, "follow-up SIA step must not reverse flow back into apex");
}

void probe9SharedBasalThermalCreepParity() {
    // External-audit P2 #6 lock: StepGlaciology, ShallowIceFlow, and GlacialErosion share a single
    // Glen creep strain-heating evaluator at the conductive/Robin basal temperature T_b,geo <= T_pmp.
    constexpr double hIceM = 2000.0;
    constexpr double surfK = 230.0;
    constexpr double qGeoWm2 = 0.032;
    constexpr double tauBPa = 100'000.0;
    const double qDef = glaciology::glenDeformationHeatFluxWm2(hIceM, surfK, qGeoWm2, tauBPa, 0.0);
    // Surface-evaluated A(230 K) would severely underestimate basal shear heating (> 20x lower).
    const double qDefSurfaceWrong = (2.0 / (glaciology::GlenExponentN + 2.0))
        * glaciology::glenRateFactorPa3S(surfK) * (tauBPa * tauBPa * tauBPa * tauBPa) * hIceM;
    const auto withCreep = glaciology::evaluateBasalThermalWithCreep(hIceM, surfK, qGeoWm2, tauBPa, 0.0);
    const auto surfaceWrong = glaciology::evaluateBasalThermalState({
        .iceThicknessM = hIceM, .surfaceKelvin = surfK,
        .geothermalFluxWm2 = qGeoWm2, .frictionalFluxWm2 = qDefSurfaceWrong,
    });
    require(qDef > 2.5 * qDefSurfaceWrong,
            "basal Glen creep heat flux evaluates A(T) at warm basal boundary layer, not cold ice top");
    require(withCreep.warmBedFactor == 1.0 && surfaceWrong.warmBedFactor == 0.0,
            "shared evaluateBasalThermalWithCreep triggers temperate bed consistently across ice & erosion");
    std::cout << "  [Probe 9] shared qDef=" << qDef << " W/m^2 (vs surface-T " << qDefSurfaceWrong
              << " W/m^2), warmBed=" << withCreep.warmBedFactor << "\n";
}

void probe10BasalSlidingHeatMassBalanceAndErosionParity() {
    // Issue #47 audit #1 (Rezvanbehbahani et al. 2019 §5): basal sliding frictional heat tau_b * u_slide
    // melts the corresponding ice mass, routes that meltwater consistently (conserving ice + water),
    // and drives glacial erosion from the exact same accepted basal thermal/sliding state.
    constexpr double hTest = 2000.0, surfK = 260.0, qGeo = 0.12, tauYield = glaciology::IceBasalYieldStressPa;
    const auto creepOnly = glaciology::evaluateBasalThermalWithCreep(hTest, surfK, qGeo, tauYield, 0.0);
    const auto withSlide = glaciology::evaluateBasalThermalWithSliding(hTest, surfK, qGeo, tauYield, 0.0);
    const double expectedQSlide = tauYield * (100.0 / astronomy::JulianYear);
    const double expectedExtraMeltMYr = (expectedQSlide / (glaciology::IceDensityKgM3 * glaciology::IceLatentHeatJkg)) * astronomy::JulianYear;
    require(withSlide.thermal.warmBedFactor == 1.0 && std::abs(withSlide.slideSpeedMYr - 100.0) < 1.0e-12,
            "temperate bed at 100 kPa slides at 100 m/yr");
    require(std::abs(withSlide.slidingHeatFluxWm2 - expectedQSlide) < 1.0e-12,
            "sliding frictional heating equals tau_b * u_slide (~0.317 W/m^2 at 100 kPa, 100 m/yr)");
    require(std::abs((withSlide.thermal.basalMeltMPerYr - creepOnly.basalMeltMPerYr) - expectedExtraMeltMYr) < 1.0e-12,
            "sliding heat adds ~32.7 mm/yr of basal melt on a temperate bed");

    auto makeSlidingFixture = [](bool sloped) {
        auto g = std::make_shared<grid::IcoGrid>();
        g->cells = 3;
        g->area = {2.5e9, 2.5e9, 2.5e9};
        g->meanSpacing = 50'000.0;
        g->centre = {{0.0, 0.0, 1.0}, {0.01, 0.0, 0.99995}, {0.02, 0.0, 0.9998}};
        g->degree = {1, 2, 1};
        g->neighbors = {{{1}}, {{0, 2}}, {{1}}};
        g->cellEdges = {{{0}}, {{0, 1}}, {{1}}};
        g->edges = {
            {.left = 0, .right = 1, .length = 50'000.0, .distance = 50'000.0, .weight = 1.0, .normal = {1.0, 0.0, 0.0}},
            {.left = 1, .right = 2, .length = 50'000.0, .distance = 50'000.0, .weight = 1.0, .normal = {1.0, 0.0, 0.0}},
        };
        planet::Planet p;
        p.grid = g;
        p.state.co2Bar = 4.0e-4; p.state.oxygenBar = 0.21; p.state.surfacePressurePa = 101'325.0;
        p.state.mantlePotentialKelvin = 1600.0; p.state.magmaOceanClosed = true;
        p.climate.surfaceKelvin = 266.0;
        p.climate.temperature = {266.0f, 266.0f, 276.0f};
        p.climate.precipitation = {0.0f, 0.0f, 0.0f}; // Zero rain/snowfall: only basal meltwater exists.
        p.topography.elevation = sloped ? std::vector<float>{2500.0f, 1000.0f, -500.0f}
                                        : std::vector<float>{2500.0f, 2500.0f, -500.0f};
        p.ocean.seaLevel = 0.0;
        p.ocean.oceanWet = {0, 0, 1};
        p.ocean.marinePoolLevel = {ocean::DryWaterLevel, ocean::DryWaterLevel, ocean::DryWaterLevel};
        p.ocean.marineCellM3 = {0.0, 0.0, 500.0 * g->area[2]};
        p.ocean.surfaceWater = p.ocean.marineCellM3[2];
        p.hydrology.freshwaterLevel = {ocean::DryWaterLevel, ocean::DryWaterLevel, ocean::DryWaterLevel};
        p.hydrology.freshwaterCellM3 = {0.0, 0.0, 0.0};
        p.hydrology.riverDischarge = {0.0f, 0.0f, 0.0f};
        p.hydrology.riverLevel = {ocean::DryWaterLevel, ocean::DryWaterLevel, ocean::DryWaterLevel};
        p.crust.basement = {petrology::Basement::Orogen, petrology::Basement::Orogen, petrology::Basement::Oceanic};
        p.crust.felsic = {25'000.0 * g->area[0], 25'000.0 * g->area[1], 0.0};
        p.crust.basalt = {5'000.0 * g->area[0], 5'000.0 * g->area[1], 7'000.0 * g->area[2]};
        p.crust.sediment = {0.0, 0.0, 0.0};
        p.crust.basaltSediment = {0.0, 0.0, 0.0};
        p.crust.geotherm = {float(qGeo / petrology::FelsicConductivity),
                            float(qGeo / petrology::FelsicConductivity), 0.025f};
        glaciology::clearIceState(p.ice, 3);
        p.ice.thicknessM = sloped ? std::vector<float>{2000.0f, 0.0f, 0.0f}
                                  : std::vector<float>{2000.0f, 2000.0f, 0.0f};
        p.ledger.iceSheetWater = 0.0;
        for (size_t i = 0; i < 3; ++i)
            p.ledger.iceSheetWater += double(p.ice.thicknessM[i]) * g->area[i] * glaciology::IceToWaterRatio;
        p.ledger.waterInventory = p.ocean.surfaceWater + p.ledger.iceSheetWater;
        return p;
    };

    planet::Planet sloped = makeSlidingFixture(true);
    planet::Planet flat = makeSlidingFixture(false);
    constexpr double DtYr = 100.0;
    const double dSloped = planet::updateContinentalIceSheets(sloped, DtYr / 1.0e6, true);
    const double dFlat = planet::updateContinentalIceSheets(flat, DtYr / 1.0e6, true);
    require(dSloped < 0.0 && dFlat < 0.0, "both temperate beds lose ice mass to basal melt");
    require(sloped.ice.basalSlideSpeedMYr.size() == 3 && sloped.ice.basalMeltMYr.size() == 3,
            "stepGlaciology publishes accepted per-cell basal sliding and melt rates");
    require(std::abs(double(sloped.ice.basalSlideSpeedMYr[0]) - 100.0) < 0.5 && flat.ice.basalSlideSpeedMYr[0] == 0.0f,
            "sloped temperate glacier slides at ~100 m/yr while flat interior has zero sliding");
    const auto mfSloped = glaciology::buildMassBalanceForcing(
        sloped.state.co2Bar, sloped.state.oxygenBar, sloped.state.surfacePressurePa,
        266.0, planet::planetTropopauseKelvin(sloped), 0.0, 0.0, true);
    const double iceTopSlopedK = glaciology::iceSurfaceTemperatureK(266.0, 2000.0, mfSloped);
    const auto analyticSloped = glaciology::evaluateBasalThermalWithSliding(2000.0, iceTopSlopedK, qGeo, tauYield, 0.0);
    const auto analyticCreepOnly = glaciology::evaluateBasalThermalWithCreep(2000.0, iceTopSlopedK, qGeo, tauYield, 0.0);
    const double slideOnlyDeltaMYr = double(sloped.ice.basalMeltMYr[0]) - analyticCreepOnly.basalMeltMPerYr;
    require(std::abs(double(sloped.ice.basalMeltMYr[0]) - analyticSloped.thermal.basalMeltMPerYr) < 1.0e-4,
            "sloped temperate bed basal melt matches exact q_geo + q_def + tau_b * u_slide budget");
    require(std::abs(slideOnlyDeltaMYr - expectedExtraMeltMYr) < 1.0e-4
                && double(sloped.ice.basalMeltMYr[0]) > double(flat.ice.basalMeltMYr[0]) + expectedExtraMeltMYr,
            "sliding frictional heat tau_b * u_slide melts ~32.7 mm/yr extra ice beyond geothermal + Glen creep");
    const double expectedAblM3Yr = double(sloped.ice.basalMeltMYr[0]) * sloped.grid->area[0] * glaciology::IceToWaterRatio;
    require(std::abs(sloped.ice.ablationMeltM3Yr[0] - expectedAblM3Yr) <= 1.0e-5 * expectedAblM3Yr,
            "basal meltwater routed in ablationMeltM3Yr matches exact debited basal ice mass");
    require(planet::waterBudgetError(sloped) < 1.0e-12,
            "basal sliding melt conserves total ice + liquid water mass to < 1e-12");

    // Verify GlacialErosion consumes the exact accepted basal state and routes basal meltwater.
    const double felsicBefore = sloped.crust.felsic[0];
    {
        auto hctx = planet::planetHydrologyContext(sloped);
        hydrology::erodeSurface(hctx, 1.0e4);
    }
    const double cutSlidingM = (felsicBefore - sloped.crust.felsic[0]) / sloped.grid->area[0];
    require(sloped.hydrology.riverDischarge[0] >= float(sloped.ice.ablationMeltM3Yr[0] * 0.999)
                && sloped.hydrology.mouthDischargeM3Yr[2] >= sloped.ice.ablationMeltM3Yr[0] * 0.999,
            "basal sliding meltwater routes cleanly downslope into local rivers and ocean mouth");
    require(cutSlidingM > 15.0, "accepted basal sliding speed drives substantial wet-bed glacial abrasion");

    // Verify accepted zero-sliding state (frozen bed) suppresses wet-bed abrasion even on the same slope.
    planet::Planet frozenAccepted = sloped;
    frozenAccepted.crust.felsic[0] = felsicBefore;
    frozenAccepted.crust.sediment = {0.0, 0.0, 0.0};
    frozenAccepted.ice.basalSlideSpeedMYr = {0.0f, 0.0f, 0.0f};
    frozenAccepted.ice.basalMeltMYr = {0.0f, 0.0f, 0.0f};
    {
        auto hctx = planet::planetHydrologyContext(frozenAccepted);
        hydrology::erodeSurface(hctx, 1.0e4);
    }
    const double cutFrozenAcceptedM = (felsicBefore - frozenAccepted.crust.felsic[0]) / frozenAccepted.grid->area[0];
    require(cutSlidingM > cutFrozenAcceptedM + 10.0,
            "glacial erosion uses the accepted StepGlaciology sliding state rather than inventing unmelted sliding");
    std::cout << "  [Probe 10] uSlide=" << sloped.ice.basalSlideSpeedMYr[0] << " m/yr, slideMeltDelta="
              << slideOnlyDeltaMYr * 1e3 << " mm/yr (analytic " << expectedExtraMeltMYr * 1e3
              << " mm/yr), cut=" << cutSlidingM << " m vs frozen=" << cutFrozenAcceptedM << " m\n";
}

void probe11TimeDependentGiaRampAndHistoryFlexure() {
    // Issue #47 audit #2 (Peltier 1974): GIA integrates time-dependent ice loads over accepted
    // substeps. Starting in equilibrium at H0, a linear unload to 0 over 1 * tau_GIA gives
    // (1 - e^-1) * H0 ≈ 0.63212 * H0, NOT endpoint e^-1 * H0 ≈ 0.36788 * H0.
    const double tauModernYr = glaciology::giaRelaxationYears(1600.0);
    const double analyticRampFrac = 1.0 - std::exp(-1.0); // 0.6321205588...
    const double endpointWrongFrac = std::exp(-1.0);       // 0.3678794412...

    // (a) Analytical piecewise-linear integrator check: 1 step vs 100 substeps both give exact 0.63212 * H0.
    const double wOne = glaciology::relaxGiaLoadLinearScalar(2000.0, 2000.0, 0.0, tauModernYr, tauModernYr);
    double wSub = 2000.0;
    for (int k = 0; k < 100; ++k) {
        const double h0 = 2000.0 * (1.0 - double(k) / 100.0);
        const double h1 = 2000.0 * (1.0 - double(k + 1) / 100.0);
        wSub = glaciology::relaxGiaLoadLinearScalar(wSub, h0, h1, tauModernYr / 100.0, tauModernYr);
    }
    require(std::abs(wOne / 2000.0 - analyticRampFrac) < 1.0e-12
                && std::abs(wSub / 2000.0 - analyticRampFrac) < 1.0e-12,
            "piecewise-linear GIA integrator must match (1 - e^-1) * H0 = 0.63212 * H0 identically");

    // (b) End-to-end geology/glaciology/flexure path: linear unload from equilibrium H0 = 2000 m to 0
    //     over 1 * tau_GIA using uniform ice-surface temperature (tropopause == bedT so melt rate is constant).
    planet::Planet p = makeGlaciologyTestPlanet(5, false);
    const grid::IcoGrid& g = *p.grid;
    const size_t n = size_t(g.cells);
    p.lid.solidLid.assign(n, 200'000.0f);
    p.state.lithosphereM = 200'000.0;
    p.topography.elevation.assign(n, 500.0f);
    p.crust.geotherm.assign(n, float(0.001 / petrology::FelsicConductivity)); // negligible basal melt
    p.climate.precipitation.assign(n, 0.0f);

    size_t poleCell = 0;
    for (size_t i = 0; i < n; ++i)
        if (g.centre[i].z > g.centre[poleCell].z) poleCell = i;
    constexpr double H0 = 2000.0;

    // Bisect bedTempK so evaluateSurfaceMassBalance gives exact constant melt rate -H0 / tauModernYr
    // when tropopauseKelvin == bedTempK (zero lapse gradient across h -> strictly linear unload).
    const double targetMeltIceMYr = H0 / tauModernYr;
    double loT = 240.0, hiT = 295.0;
    for (int it = 0; it < 60; ++it) {
        const double midT = 0.5 * (loT + hiT);
        const auto mf = glaciology::buildMassBalanceForcing(
            p.state.co2Bar, p.state.oxygenBar, p.state.surfacePressurePa,
            midT, midT, 0.0, 0.0, false);
        const double meltRate = -glaciology::evaluateSurfaceMassBalance(midT, H0, g.centre[poleCell].z, 0.0, mf).netBalanceIceMYr;
        if (meltRate < targetMeltIceMYr) loT = midT; else hiT = midT;
    }
    const double poleRampTempK = 0.5 * (loT + hiT);
    p.climate.surfaceKelvin = poleRampTempK; // keep lithosphere thermal baseline identical across base, eq, and ramp
    isostasy::updateElevation(planet::planetElevationContext(p));
    const std::vector<float> baseElev = p.topography.elevation;

    for (size_t i = 0; i < n; ++i) {
        if (g.centre[i].z > 0.96) {
            p.ice.thicknessM[i] = float(H0);
            p.ice.giaEffectiveLoadM[i] = float(H0);
            p.ledger.iceSheetWater += H0 * g.area[i] * glaciology::IceToWaterRatio;
        }
    }
    p.ocean.surfaceWater = 1.0e17;
    p.ledger.waterInventory = p.ocean.surfaceWater + p.ledger.iceSheetWater;
    isostasy::updateElevation(planet::planetElevationContext(p));
    const double depEq = double(p.topography.elevation[poleCell]) - double(baseElev[poleCell]);
    require(depEq < -300.0, "equilibrium 2 km polar cap must depress shield (> 300 m)");

    planet::Planet rampP = p;
    rampP.climate.temperature.assign(n, float(poleRampTempK));
    {
        glaciology::GlaciologyContext gctx{
            .grid = g, .elevation = rampP.topography.elevation, .mantleTemp = rampP.mantleTemp,
            .geotherm = rampP.crust.geotherm, .precipitation = rampP.climate.precipitation,
            .temperature = rampP.climate.temperature, .ocean = rampP.ocean,
            .freshwaterLevel = rampP.hydrology.freshwaterLevel, .freshwaterCellM3 = rampP.hydrology.freshwaterCellM3,
            .freshwaterVolumeM3 = &rampP.hydrology.freshwaterVolume,
            .ice = rampP.ice, .iceSheetWaterM3 = rampP.ledger.iceSheetWater,
            .co2Bar = rampP.state.co2Bar, .oxygenBar = rampP.state.oxygenBar,
            .surfacePressurePa = rampP.state.surfacePressurePa, .surfaceKelvin = poleRampTempK,
            .tropopauseKelvin = poleRampTempK, .surfaceThermalResponse = 0.0,
            .mantlePotentialKelvin = rampP.state.mantlePotentialKelvin, .localSurface = false,
        };
        glaciology::stepGlaciology(gctx, tauModernYr);
    }
    isostasy::updateElevation(planet::planetElevationContext(rampP));
    const double depRamp = double(rampP.topography.elevation[poleCell]) - double(baseElev[poleCell]);
    const double loadFrac = double(rampP.ice.giaEffectiveLoadM[poleCell]) / H0;
    const double depFrac = depRamp / depEq;
    require(rampP.ice.thicknessM[poleCell] < 5.0f, "linear unload ramp over 1*tau must empty the cap at t=tau");
    require(std::abs(loadFrac - analyticRampFrac) < 0.01 && std::abs(loadFrac - endpointWrongFrac) > 0.25,
            "substep GIA effective load after 1*tau linear unload must match ~0.632*H0 (NOT 0.368*H0)");
    require(std::abs(depFrac - analyticRampFrac) < 0.025 && std::abs(depFrac - endpointWrongFrac) > 0.20,
            "flexural depression through updateElevation must reflect ~0.632*depEq (NOT 0.368*depEq)");

    // (c) Early vs Late unloading history over identical 4*tau interval through stepPlanetaryState +
    //     updateElevation: both end with h == 0, yet early unload rebounds near baseline while late
    //     unload retains strong flexural depression (~0.632 * depEq).
    planet::Planet earlyP = p, lateP = p;
    earlyP.climate.surfaceKelvin = 305.0;
    earlyP.climate.temperature.assign(n, 305.0f);
    planet::stepPlanetaryState(earlyP, 4.0 * tauModernYr);
    earlyP.climate.surfaceKelvin = poleRampTempK;
    isostasy::updateElevation(planet::planetElevationContext(earlyP));
    const double depEarly = double(earlyP.topography.elevation[poleCell]) - double(baseElev[poleCell]);

    lateP.climate.surfaceKelvin = 250.0;
    lateP.climate.temperature.assign(n, 250.0f);
    planet::stepPlanetaryState(lateP, 3.0 * tauModernYr);
    lateP.climate.surfaceKelvin = poleRampTempK;
    lateP.climate.temperature.assign(n, float(poleRampTempK));
    {
        glaciology::GlaciologyContext gctx{
            .grid = g, .elevation = lateP.topography.elevation, .mantleTemp = lateP.mantleTemp,
            .geotherm = lateP.crust.geotherm, .precipitation = lateP.climate.precipitation,
            .temperature = lateP.climate.temperature, .ocean = lateP.ocean,
            .freshwaterLevel = lateP.hydrology.freshwaterLevel, .freshwaterCellM3 = lateP.hydrology.freshwaterCellM3,
            .freshwaterVolumeM3 = &lateP.hydrology.freshwaterVolume,
            .ice = lateP.ice, .iceSheetWaterM3 = lateP.ledger.iceSheetWater,
            .co2Bar = lateP.state.co2Bar, .oxygenBar = lateP.state.oxygenBar,
            .surfacePressurePa = lateP.state.surfacePressurePa, .surfaceKelvin = poleRampTempK,
            .tropopauseKelvin = poleRampTempK, .surfaceThermalResponse = 0.0,
            .mantlePotentialKelvin = lateP.state.mantlePotentialKelvin, .localSurface = false,
        };
        glaciology::stepGlaciology(gctx, tauModernYr);
    }
    isostasy::updateElevation(planet::planetElevationContext(lateP));
    const double depLate = double(lateP.topography.elevation[poleCell]) - double(baseElev[poleCell]);

    require(earlyP.ice.thicknessM[poleCell] == 0.0f && lateP.ice.thicknessM[poleCell] < 5.0f,
            "both early and late unload histories end ice-free at pole");
    require(std::abs(depEarly / depEq) < 0.12 && (depLate / depEq) > 0.55,
            "early unload rebounds (>88%) while late unload retains strong GIA depression (>55%)");
    std::cout << "  [Probe 11] linear 1*tau ramp: giaLoad=" << loadFrac << "*H0, flexDep=" << depFrac
              << "*depEq (analytic " << analyticRampFrac << ") | early=" << (depEarly / depEq)
              << " vs late=" << (depLate / depEq) << "\n";
}

void probe12InlandLakeCalvingHeadAndBasinTransfer() {
    // Issue #47 audit #3: calving into an elevated inland lake (bed 800 m, head 1200 m, sea level 0 m)
    // must use the 100 m glacier-to-lake surface drop (NOT 500 m to bed/sea level), credit the lake's
    // freshwater volume, leave the disconnected ocean unchanged, and conserve total ice + water mass.
    auto makeLakeCalvingFixture = [](double lakeHeadM) {
        auto g = std::make_shared<grid::IcoGrid>();
        g->cells = 3; // 0 = elevated glacier, 1 = inland lake, 2 = distant ocean
        g->area = {2.5e9, 2.5e9, 2.5e9};
        g->meanSpacing = 50'000.0;
        g->centre = {{0.0, 0.0, 1.0}, {0.01, 0.0, 0.99995}, {0.02, 0.0, 0.9998}};
        g->degree = {1, 2, 1};
        g->neighbors = {{{1}}, {{0, 2}}, {{1}}};
        g->cellEdges = {{{0}}, {{0, 1}}, {{1}}};
        g->edges = {
            {.left = 0, .right = 1, .length = 50'000.0, .distance = 50'000.0, .weight = 1.0, .normal = {1.0, 0.0, 0.0}},
            {.left = 1, .right = 2, .length = 50'000.0, .distance = 50'000.0, .weight = 1.0, .normal = {1.0, 0.0, 0.0}},
        };
        planet::Planet p;
        p.grid = g;
        p.state.co2Bar = 4.0e-4; p.state.oxygenBar = 0.21; p.state.surfacePressurePa = 101'325.0;
        p.state.mantlePotentialKelvin = 1600.0; p.state.magmaOceanClosed = true;
        p.climate.surfaceKelvin = 250.0;
        p.climate.temperature = {250.0f, 250.0f, 275.0f}; // Cold glacier: zero surface melt
        p.climate.precipitation = {0.0f, 0.0f, 0.0f};     // Zero snowfall
        p.crust.geotherm = {0.002f, 0.002f, 0.025f};      // Frozen bed: zero basal melt
        p.topography.elevation = {1000.0f, 800.0f, -2000.0f};
        p.ocean.seaLevel = 0.0;
        p.ocean.oceanWet = {0, 0, 1};
        p.ocean.marinePoolLevel = {ocean::DryWaterLevel, ocean::DryWaterLevel, ocean::DryWaterLevel};
        p.ocean.marineCellM3 = {0.0, 0.0, 2000.0 * g->area[2]};
        const double lakeDepthM = std::max(0.01, lakeHeadM - 800.0);
        p.hydrology.freshwaterLevel = {ocean::DryWaterLevel, lakeHeadM, ocean::DryWaterLevel};
        p.hydrology.freshwaterCellM3 = {0.0, lakeDepthM * g->area[1], 0.0};
        p.hydrology.freshwaterVolume = p.hydrology.freshwaterCellM3[1];
        p.ocean.surfaceWater = p.ocean.marineCellM3[2] + p.hydrology.freshwaterVolume;
        glaciology::clearIceState(p.ice, 3);
        p.ice.thicknessM = {300.0f, 0.0f, 0.0f}; // Glacier surface = 1000 + 300 = 1300 m
        p.ledger.iceSheetWater = 300.0 * g->area[0] * glaciology::IceToWaterRatio;
        p.ledger.waterInventory = p.ocean.surfaceWater + p.ledger.iceSheetWater;
        return p;
    };

    planet::Planet lakeHigh = makeLakeCalvingFixture(1200.0); // 100 m drop (1300 -> 1200 m)
    planet::Planet lakeLow = makeLakeCalvingFixture(800.01);  // ~500 m drop (1300 -> 800 m, matching old sea-datum bug)
    const double lakeBefore = lakeHigh.hydrology.freshwaterCellM3[1];
    const double marineBefore = lakeHigh.ocean.marineCellM3[2];
    const double iceWaterBefore = lakeHigh.ledger.iceSheetWater;

    constexpr double DtYr = 5000.0;
    const double dHigh = planet::updateContinentalIceSheets(lakeHigh, DtYr / 1.0e6, true);
    const double dLow = planet::updateContinentalIceSheets(lakeLow, DtYr / 1.0e6, true);
    const double calvedHighM3 = -dHigh;
    const double calvedLowM3 = -dLow;
    const double ratioLowOverHigh = calvedLowM3 / std::max(1.0, calvedHighM3);

    // (a) With 100 m drop vs 500 m drop, Glen creep flux scales as (500/100)^3 = 125x (slightly
    //     attenuated by finite-step drawdown of H over 5 kyr, still >> 50x).
    require(calvedHighM3 > 0.0 && ratioLowOverHigh > 60.0 && ratioLowOverHigh < 140.0,
            "inland lake calving must use actual 100 m lake-head drop (~125x less raw Glen flux than 500 m sea-datum drop)");

    // (b) Inland lake receives the exact calved water volume.
    const double lakeGainCell = lakeHigh.hydrology.freshwaterCellM3[1] - lakeBefore;
    const double lakeGainVol = lakeHigh.hydrology.freshwaterVolume - lakeBefore;
    const double iceWaterLost = iceWaterBefore - lakeHigh.ledger.iceSheetWater;
    require(std::abs(lakeGainCell - iceWaterLost) <= 1.0e-12 * iceWaterBefore
                && std::abs(lakeGainVol - iceWaterLost) <= 1.0e-12 * iceWaterBefore,
            "inland lake freshwaterCellM3 and freshwaterVolume must receive exact calved ice water equivalent");

    // (c) Disconnected ocean volume does NOT gain the inland lake's calved ice.
    require(lakeHigh.ocean.marineCellM3[2] == marineBefore,
            "disconnected ocean marineCellM3 must remain untouched by inland lake calving");

    // (d) Total ice + ocean + inland lake water mass is strictly conserved (< 1e-12).
    const double spatialLiquid = lakeHigh.ocean.marineCellM3[2] + lakeHigh.hydrology.freshwaterCellM3[1];
    const double liquidErr = std::abs(spatialLiquid - lakeHigh.ocean.surfaceWater) / lakeHigh.ledger.waterInventory;
    require(liquidErr < 1.0e-12 && planet::waterBudgetError(lakeHigh) < 1.0e-12,
            "inland lake calving must conserve total ice + ocean + freshwater mass to < 1e-12");
    std::cout << "  [Probe 12] lakeCalved=" << (calvedHighM3 / 1e9) << " km^3 vs 500m-drop=" << (calvedLowM3 / 1e9)
              << " km^3 (ratio=" << ratioLowOverHigh << "x), oceanDelta="
              << (lakeHigh.ocean.marineCellM3[2] - marineBefore) << " m^3, budgetErr="
              << planet::waterBudgetError(lakeHigh) << "\n";
}

void probe13ClosedLakeCalvingFeedbackAndSillEquilibrium() {
    // Issue #47 R2 P1 #1: closed freshwater lake behind a 2300 m sill with frozen bed and zero
    // accumulation/melt. As ice calves into the lake, lake head rises by dV_w / A_lake and feeds
    // back into SIA calving so the lake level NEVER exceeds the source glacier surface (tested at
    // 250 kyr, 1 Myr, and multi-substep 2 Myr), with zero ocean outflow and exact mass conservation.
    auto makeClosedLakeChain = [](double sillElevM, bool twoCellLake) {
        auto g = std::make_shared<grid::IcoGrid>();
        const int nCells = twoCellLake ? 5 : 4; // 0=glacier, 1..lakeEnd=lake, sill, ocean
        g->cells = nCells;
        g->area.assign(size_t(nCells), 2.5e9);
        g->meanSpacing = 50'000.0;
        g->centre.resize(size_t(nCells));
        g->degree.assign(size_t(nCells), 0u);
        g->neighbors.resize(size_t(nCells));
        g->cellEdges.resize(size_t(nCells));
        for (int i = 0; i < nCells; ++i) g->centre[size_t(i)] = {0.01 * double(i), 0.0, 1.0 - 5e-5 * double(i * i)};
        for (int i = 0; i + 1 < nCells; ++i) {
            const int eIdx = int(g->edges.size());
            g->edges.push_back({.left = i, .right = i + 1, .length = 50'000.0, .distance = 50'000.0,
                                .weight = 1.0, .normal = {1.0, 0.0, 0.0}});
            g->neighbors[size_t(i)][g->degree[size_t(i)]] = i + 1;
            g->cellEdges[size_t(i)][g->degree[size_t(i)]++] = eIdx;
            g->neighbors[size_t(i + 1)][g->degree[size_t(i + 1)]] = i;
            g->cellEdges[size_t(i + 1)][g->degree[size_t(i + 1)]++] = eIdx;
        }
        planet::Planet p;
        p.grid = g;
        p.state.co2Bar = 4.0e-4; p.state.oxygenBar = 0.21; p.state.surfacePressurePa = 101'325.0;
        p.state.mantlePotentialKelvin = 1600.0; p.state.magmaOceanClosed = true;
        p.climate.surfaceKelvin = 262.0;
        p.climate.temperature.assign(size_t(nCells), 262.0f);
        p.climate.temperature.back() = 275.0f;
        p.climate.precipitation.assign(size_t(nCells), 0.0f);
        p.crust.geotherm.assign(size_t(nCells), 0.001f); // Frozen bed: zero basal melt
        p.topography.elevation.assign(size_t(nCells), 0.0f);
        p.topography.elevation[0] = 1000.0f;                      // Glacier bed (+1000 m ice => 2000 m surface)
        p.topography.elevation[1] = 1200.0f;                      // Lake cell 1 (head 1700 m => 500 m depth)
        if (twoCellLake) p.topography.elevation[2] = 1200.0f;     // Lake cell 2 (head 1700 m => 500 m depth)
        const size_t sillIdx = size_t(nCells - 2), oceanIdx = size_t(nCells - 1);
        p.topography.elevation[sillIdx] = float(sillElevM);       // Sill separating lake from ocean
        p.topography.elevation[oceanIdx] = -2000.0f;              // Disconnected ocean
        p.ocean.seaLevel = 0.0;
        p.ocean.oceanWet.assign(size_t(nCells), 0);
        p.ocean.oceanWet[oceanIdx] = 1;
        p.ocean.marinePoolLevel.assign(size_t(nCells), ocean::DryWaterLevel);
        p.ocean.marineCellM3.assign(size_t(nCells), 0.0);
        p.ocean.marineCellM3[oceanIdx] = 2000.0 * g->area[oceanIdx];
        p.hydrology.freshwaterLevel.assign(size_t(nCells), ocean::DryWaterLevel);
        p.hydrology.freshwaterCellM3.assign(size_t(nCells), 0.0);
        p.hydrology.freshwaterVolume = 0.0;
        for (size_t c = 1; c < sillIdx; ++c) {
            p.hydrology.freshwaterLevel[c] = 1700.0;
            p.hydrology.freshwaterCellM3[c] = (1700.0 - double(p.topography.elevation[c])) * g->area[c];
            p.hydrology.freshwaterVolume += p.hydrology.freshwaterCellM3[c];
        }
        p.ocean.surfaceWater = p.ocean.marineCellM3[oceanIdx] + p.hydrology.freshwaterVolume;
        glaciology::clearIceState(p.ice, size_t(nCells));
        p.ice.thicknessM[0] = 1000.0f; // Glacier surface = 2000 m
        p.ledger.iceSheetWater = 1000.0 * g->area[0] * glaciology::IceToWaterRatio;
        p.ledger.waterInventory = p.ocean.surfaceWater + p.ledger.iceSheetWater;
        return p;
    };

    const double eq1CellM = (1700.0 + glaciology::IceToWaterRatio * 2000.0) / (1.0 + glaciology::IceToWaterRatio);
    for (double dtMyr : {0.25, 1.0}) {
        planet::Planet p = makeClosedLakeChain(2300.0, false);
        const double marineBefore = p.ocean.marineCellM3[3];
        const double dIce = planet::updateContinentalIceSheets(p, dtMyr, true);
        const double glacierSurfM = double(p.topography.elevation[0]) + double(p.ice.thicknessM[0]);
        const double trueLakeHeadM = double(p.topography.elevation[1]) + p.hydrology.freshwaterCellM3[1] / p.grid->area[1];
        const double spatialLiquid = p.ocean.marineCellM3[3] + p.hydrology.freshwaterCellM3[1];
        const double liquidErr = std::abs(spatialLiquid - p.ocean.surfaceWater) / p.ledger.waterInventory;
        require(dIce < 0.0 && trueLakeHeadM > 1750.0,
                "closed-lake calving must transfer significant ice into lake over 250 kyr - 1 Myr");
        require(trueLakeHeadM <= glacierSurfM + 1.0e-4,
                "closed freshwater lake head must NEVER rise above the source glacier surface");
        require(std::abs(p.hydrology.freshwaterLevel[1] - trueLakeHeadM) < 1.0e-3,
                "published freshwaterLevel must track credited lake volume head");
        require(trueLakeHeadM <= eq1CellM + 1.0e-3 && glacierSurfM >= eq1CellM - 1.0e-3,
                "glacier and closed lake must stay on their physical sides of hydrostatic equilibrium");
        require(p.ocean.marineCellM3[3] == marineBefore,
                "disconnected ocean behind 2300 m sill must have zero outflow/gain");
        require(liquidErr < 1.0e-12 && planet::waterBudgetError(p) < 1.0e-12,
                "closed-lake calving must conserve ice + lake + ocean water mass to < 1e-12");
        std::cout << "  [Probe 13] 1-cell @" << dtMyr << " Myr: glacier=" << glacierSurfM
                  << " m >= lake=" << trueLakeHeadM << " m (eq=" << eq1CellM << " m), oceanDelta="
                  << (p.ocean.marineCellM3[3] - marineBefore) << "\n";
    }

    // Consecutive 1 Myr + 1 Myr glaciology calls without intermediate settleStandingWater:
    planet::Planet pMulti = makeClosedLakeChain(2300.0, false);
    const double marineBeforeMulti = pMulti.ocean.marineCellM3[3];
    planet::updateContinentalIceSheets(pMulti, 1.0, true);
    planet::updateContinentalIceSheets(pMulti, 1.0, true);
    const double glacMultiM = double(pMulti.topography.elevation[0]) + double(pMulti.ice.thicknessM[0]);
    const double lakeMultiM = double(pMulti.topography.elevation[1]) + pMulti.hydrology.freshwaterCellM3[1] / pMulti.grid->area[1];
    require(lakeMultiM <= glacMultiM + 1.0e-4 && lakeMultiM <= eq1CellM + 1.0e-3 && glacMultiM >= eq1CellM - 1.0e-3,
            "consecutive 1 Myr + 1 Myr glaciology steps must keep closed lake <= source glacier surface");
    require(pMulti.ocean.marineCellM3[3] == marineBeforeMulti && planet::waterBudgetError(pMulti) < 1.0e-12,
            "consecutive closed-lake calving steps must conserve mass with zero ocean outflow");

    // Two-cell connected closed lake behind 2300 m sill: shared basin area 2*A lowers equilibrium head
    // to (2*1700 + r*2000)/(2 + r) ~ 1794.31 m and keeps both lake cells hydrostatically level.
    planet::Planet p2 = makeClosedLakeChain(2300.0, true);
    const double marineBefore2 = p2.ocean.marineCellM3[4];
    const double eq2CellM = (2.0 * 1700.0 + glaciology::IceToWaterRatio * 2000.0) / (2.0 + glaciology::IceToWaterRatio);
    planet::updateContinentalIceSheets(p2, 1.0, true);
    const double glac2M = double(p2.topography.elevation[0]) + double(p2.ice.thicknessM[0]);
    const double lake2Cell1M = double(p2.topography.elevation[1]) + p2.hydrology.freshwaterCellM3[1] / p2.grid->area[1];
    const double lake2Cell2M = double(p2.topography.elevation[2]) + p2.hydrology.freshwaterCellM3[2] / p2.grid->area[2];
    require(lake2Cell1M <= glac2M + 1.0e-4 && lake2Cell2M <= glac2M + 1.0e-4,
            "two-cell closed lake must never invert above source glacier surface");
    require(std::abs(lake2Cell1M - lake2Cell2M) < 1.0e-4 && lake2Cell1M <= eq2CellM + 1.0e-3,
            "two-cell closed lake distributes calved water hydrostatically across both basin cells");
    require(p2.ocean.marineCellM3[4] == marineBefore2 && planet::waterBudgetError(p2) < 1.0e-12,
            "two-cell closed lake conserves mass to < 1e-12 with untouched ocean");

    // Low 1760 m spill sill (< eq1CellM ~ 1843.5 m): lake head caps at 1760 m sill while calving continues.
    planet::Planet pSill = makeClosedLakeChain(1760.0, false);
    planet::updateContinentalIceSheets(pSill, 1.0, true);
    const double glacSillM = double(pSill.topography.elevation[0]) + double(pSill.ice.thicknessM[0]);
    require(pSill.hydrology.freshwaterLevel[1] <= 1760.0 + 1.0e-6 && pSill.hydrology.freshwaterLevel[1] >= 1759.0,
            "lake behind 1760 m spill sill caps its calving head at the 1760 m sill");
    require(glacSillM < eq1CellM - 10.0 && glacSillM >= 1760.0 - 1.0e-4 && planet::waterBudgetError(pSill) < 1.0e-12,
            "spilling lake allows glacier to calve below closed-basin equilibrium down toward 1760 m sill while conserving mass");
    std::cout << "  [Probe 13] 2-cell @1 Myr: glacier=" << glac2M << " m >= lake=(" << lake2Cell1M
              << "," << lake2Cell2M << ") m | 1760m-sill: glacier=" << glacSillM
              << " m, lakeHead=" << pSill.hydrology.freshwaterLevel[1] << " m\n";
}

void probe14MultiSubstepDeglaciationRunoffAndBasalPreservation() {
    // Issue #47 R2 P1 #2: multi-substep thermal intervals (> 1 Myr) in stepPlanetaryState must
    // time-average ablationMeltM3Yr, basalSlideSpeedMYr, and basalMeltMYr across ALL thermal
    // substeps instead of letting a later ice-free substep overwrite them with zeros.
    planet::Planet warm = makeGlaciologyTestPlanet(5, false);
    const grid::IcoGrid& g = *warm.grid;
    const size_t n = size_t(g.cells);
    warm.lid.solidLid.assign(n, 200'000.0f);
    warm.state.lithosphereM = 200'000.0;
    warm.topography.elevation.assign(n, 500.0f);
    warm.crust.geotherm.assign(n, float(0.001 / petrology::FelsicConductivity));
    warm.climate.precipitation.assign(n, 0.0f);
    warm.climate.surfaceKelvin = 305.0;
    warm.climate.temperature.assign(n, 305.0f);
    for (size_t i = 0; i < n; ++i) {
        if (g.centre[i].z > 0.96) {
            warm.ice.thicknessM[i] = 2000.0f;
            warm.ice.giaEffectiveLoadM[i] = 2000.0f;
            warm.ledger.iceSheetWater += 2000.0 * g.area[i] * glaciology::IceToWaterRatio;
        }
    }
    const double initIceWaterM3 = warm.ledger.iceSheetWater;
    warm.ocean.surfaceWater = 1.0e17;
    warm.ledger.waterInventory = warm.ocean.surfaceWater + warm.ledger.iceSheetWater;

    planet::Planet p1 = warm, p2 = warm;
    planet::stepPlanetaryState(p1, 1.0e6);
    planet::stepPlanetaryState(p2, 2.0e6);
    double runoff1M3 = 0.0, runoff2M3 = 0.0;
    for (size_t i = 0; i < n; ++i) {
        runoff1M3 += p1.ice.ablationMeltM3Yr[i] * 1.0e6;
        runoff2M3 += p2.ice.ablationMeltM3Yr[i] * 2.0e6;
    }
    require(p1.ledger.iceSheetWater == 0.0 && p2.ledger.iceSheetWater == 0.0,
            "both 1 Myr and 2 Myr warm steps must fully deglaciate the polar ice cap");
    require(std::abs(runoff1M3 - initIceWaterM3) <= 1.0e-5 * initIceWaterM3,
            "1 Myr warm deglaciation integrated ablation runoff must equal melted ice water equivalent");
    require(std::abs(runoff2M3 - initIceWaterM3) <= 1.0e-5 * initIceWaterM3,
            "2 Myr multi-substep warm deglaciation must preserve exact integrated ablation runoff (NOT zero!)");

    // Verify hydrology::erodeSurface receives and routes the full 2 Myr deglaciation meltwater runoff to ocean mouths.
    p2.ocean.seaLevel = 0.0;
    p2.ocean.oceanWet.assign(n, 0);
    for (size_t i = 0; i < n; ++i) {
        if (g.centre[i].z < 0.0) { p2.topography.elevation[i] = -1000.0f; p2.ocean.oceanWet[i] = 1; }
        else p2.topography.elevation[i] = float(200.0 + 1500.0 * g.centre[i].z);
    }
    {
        auto hctx = planet::planetHydrologyContext(p2);
        hydrology::erodeSurface(hctx, 2.0e6);
    }
    const double totalMouthQ2Myr = std::accumulate(
        p2.hydrology.mouthDischargeM3Yr.begin(), p2.hydrology.mouthDischargeM3Yr.end(), 0.0);
    const double expectedMeanQ2Myr = initIceWaterM3 / 2.0e6;
    require(std::abs(totalMouthQ2Myr - expectedMeanQ2Myr) <= 1.0e-4 * expectedMeanQ2Myr,
            "2 Myr deglaciation meltwater must route exact integrated meltwater volume into ocean mouths in hydrology::erodeSurface");

    // Sloped temperate glacier that finishes melting in substep 1 of a 2 Myr interval:
    // verify time-integrated ablationMeltM3Yr, basalMeltMYr, and basalSlideSpeedMYr match 1 Myr vs 2 Myr!
    auto g3 = std::make_shared<grid::IcoGrid>();
    g3->cells = 3;
    g3->area = {2.5e9, 2.5e9, 2.5e9};
    g3->meanSpacing = 50'000.0;
    g3->centre = {{0.0, 0.0, 1.0}, {0.01, 0.0, 0.99995}, {0.02, 0.0, 0.9998}};
    g3->degree = {1, 2, 1};
    g3->neighbors = {{{1}}, {{0, 2}}, {{1}}};
    g3->cellEdges = {{{0}}, {{0, 1}}, {{1}}};
    g3->edges = {
        {.left = 0, .right = 1, .length = 50'000.0, .distance = 50'000.0, .weight = 1.0, .normal = {1.0, 0.0, 0.0}},
        {.left = 1, .right = 2, .length = 50'000.0, .distance = 50'000.0, .weight = 1.0, .normal = {1.0, 0.0, 0.0}},
    };
    planet::Planet sBase;
    sBase.grid = g3;
    sBase.time = 4.5e9;
    sBase.state.co2Bar = 4.0e-4; sBase.state.oxygenBar = 0.21; sBase.state.surfacePressurePa = 101'325.0;
    sBase.state.boilingKelvin = 373.15; sBase.state.lithosphereM = 120'000.0; sBase.state.bondAlbedo = 0.30;
    sBase.state.mantlePotentialKelvin = 1600.0; sBase.state.magmaOceanClosed = true;
    sBase.lid.solidLid.assign(3, 120'000.0f);
    sBase.climate.surfaceKelvin = 270.0;
    sBase.climate.temperature = {260.0f, 280.0f, 280.0f};
    sBase.climate.precipitation = {0.0f, 0.0f, 0.0f};
    sBase.topography.elevation = {1000.0f, 500.0f, -500.0f};
    sBase.ocean.seaLevel = 0.0;
    sBase.ocean.oceanWet = {0, 0, 1};
    sBase.ocean.marinePoolLevel = {ocean::DryWaterLevel, ocean::DryWaterLevel, ocean::DryWaterLevel};
    sBase.ocean.marineCellM3 = {0.0, 0.0, 1.0e17};
    sBase.ocean.surfaceWater = 1.0e17;
    sBase.hydrology.freshwaterLevel = {ocean::DryWaterLevel, ocean::DryWaterLevel, ocean::DryWaterLevel};
    sBase.hydrology.freshwaterCellM3 = {0.0, 0.0, 0.0};
    sBase.hydrology.riverDischarge = {0.0f, 0.0f, 0.0f};
    sBase.hydrology.riverLevel = {ocean::DryWaterLevel, ocean::DryWaterLevel, ocean::DryWaterLevel};
    sBase.crust.basement = {petrology::Basement::Orogen, petrology::Basement::Orogen, petrology::Basement::Oceanic};
    sBase.crust.felsic = {25'000.0 * g3->area[0], 25'000.0 * g3->area[1], 0.0};
    sBase.crust.basalt = {5'000.0 * g3->area[0], 5'000.0 * g3->area[1], 7'000.0 * g3->area[2]};
    sBase.crust.sediment = {0.0, 0.0, 0.0};
    sBase.crust.basaltSediment = {0.0, 0.0, 0.0};
    sBase.crust.geotherm = {float(0.25 / petrology::FelsicConductivity),
                            float(0.25 / petrology::FelsicConductivity), 0.025f};
    glaciology::clearIceState(sBase.ice, 3);
    sBase.ice.thicknessM = {2000.0f, 0.0f, 0.0f};
    sBase.ledger.iceSheetWater = 2000.0 * g3->area[0] * glaciology::IceToWaterRatio;
    sBase.ledger.waterInventory = sBase.ocean.surfaceWater + sBase.ledger.iceSheetWater;

    planet::Planet s1 = sBase, s2 = sBase;
    planet::stepPlanetaryState(s1, 1.0e6);
    planet::stepPlanetaryState(s2, 2.0e6);
    require(s1.ledger.iceSheetWater == 0.0 && s2.ledger.iceSheetWater == 0.0,
            "sloped temperate glacier melts out completely in substep 1");
    const double basalMelt1 = double(s1.ice.basalMeltMYr[0]) * 1.0e6;
    const double basalMelt2 = double(s2.ice.basalMeltMYr[0]) * 2.0e6;
    const double basalSlide1 = double(s1.ice.basalSlideSpeedMYr[0]) * 1.0e6;
    const double basalSlide2 = double(s2.ice.basalSlideSpeedMYr[0]) * 2.0e6;
    const double abl1 = (s1.ice.ablationMeltM3Yr[0] + s1.ice.ablationMeltM3Yr[1]) * 1.0e6;
    const double abl2 = (s2.ice.ablationMeltM3Yr[0] + s2.ice.ablationMeltM3Yr[1]) * 2.0e6;
    require(basalMelt1 > 100.0 && std::abs(basalMelt2 - basalMelt1) <= 1.0e-5 * basalMelt1,
            "2 Myr multi-substep stepPlanetaryState must preserve integrated basalMeltMYr * dt");
    require(basalSlide1 > 1.0e5 && std::abs(basalSlide2 - basalSlide1) <= 1.0e-5 * basalSlide1,
            "2 Myr multi-substep stepPlanetaryState must preserve integrated basalSlideSpeedMYr * dt");
    require(abl1 > 0.0 && std::abs(abl2 - abl1) <= 1.0e-5 * abl1,
            "2 Myr multi-substep stepPlanetaryState must preserve integrated ablationMeltM3Yr * dt");
    require(s2.ice.occupancyYears[0] == s1.ice.occupancyYears[0] && s2.ice.fluxIntegralM2[0] == s1.ice.fluxIntegralM2[0],
            "cumulative occupancyYears and fluxIntegralM2 must not be double-counted or cleared on ice-free substep 2");

    // Surviving temperate sloped glacier across a 2 Myr interval: hydrology::erodeSurface consumes
    // the non-zero interval-averaged basalSlideSpeedMYr and drives wet-bed glacial abrasion.
    planet::Planet sSurv = sBase;
    sSurv.time = 2.4e9;        // Paleoproterozoic faint Sun keeps climate cold across both 1 Myr substeps
    sSurv.state.co2Bar = 1.0e-5;
    sSurv.climate.surfaceKelvin = 260.0;
    sSurv.climate.temperature = {258.0f, 258.0f, 268.0f};
    sSurv.climate.precipitation = {0.4f, 0.0f, 0.0f};
    planet::stepPlanetaryState(sSurv, 2.0e6);
    require(sSurv.ice.lastSolveConverged && sSurv.ice.basalSlideSpeedMYr.size() == 3 && sSurv.ice.basalMeltMYr.size() == 3,
            "surviving 2 Myr sloped temperate glacier must converge and publish basal fields");
    require(sSurv.ice.thicknessM[0] > 100.0f && sSurv.ice.basalSlideSpeedMYr[0] > 1.0f && sSurv.ice.basalMeltMYr[0] > 0.0f,
            "surviving 2 Myr sloped temperate glacier retains positive interval-averaged basal sliding and melt");
    const double felsicBeforeSurv = sSurv.crust.felsic[0];
    {
        auto hctx = planet::planetHydrologyContext(sSurv);
        hydrology::erodeSurface(hctx, 2.0e6);
    }
    const double cutSurvM = (felsicBeforeSurv - sSurv.crust.felsic[0]) / g3->area[0];
    require(cutSurvM > 50.0, "surviving 2 Myr glacier's averaged basalSlideSpeedMYr drives wet-bed glacial erosion");
    std::cout << "  [Probe 14] warm deglaciation runoff: 1Myr=" << (runoff1M3 / 1e16) << "e16 vs 2Myr="
              << (runoff2M3 / 1e16) << "e16 m^3 (ice=" << (initIceWaterM3 / 1e16) << "e16, mouthQ=" << (totalMouthQ2Myr / 1e9)
              << "e9 m^3/yr) | basalSlideInt: 1Myr=" << basalSlide1 << " vs 2Myr=" << basalSlide2
              << " m | survCut=" << cutSurvM << " m\n";
}

} // namespace

void testGlaciology() {
    probe1FrozenBedEnergyDeficitGate();
    probe2WaterMassConservation();
    probe3GiaFlexuralDepressionForebulgeAndRebound();
    probe4WorkerDeterminism();
    probe5UnifiedClimateGlaciationAgreement();
    probe6CheckpointAndStructuralContract();
    probe7BasalMeltZeroPrecipSubmergedLakeAndZeroIceErosion();
    probe8WarmSheetWorkerRaceAndSiaCflConvergence();
    probe9SharedBasalThermalCreepParity();
    probe10BasalSlidingHeatMassBalanceAndErosionParity();
    probe11TimeDependentGiaRampAndHistoryFlexure();
    probe12InlandLakeCalvingHeadAndBasinTransfer();
    probe13ClosedLakeCalvingFeedbackAndSillEquilibrium();
    probe14MultiSubstepDeglaciationRunoffAndBasalPreservation();
}
