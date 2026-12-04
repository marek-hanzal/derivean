#include "astronomy/constant/Sky.hpp"
#include "core/service/Workers.hpp"
#include "glaciology/constant/Ice.hpp"
#include "glaciology/fn/GiaRelaxation.hpp"
#include "glaciology/fn/GlacialBasalHeat.hpp"
#include "glaciology/fn/IceMassBalance.hpp"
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
    planet::Planet p = planet::evolvePlanet(42, 0.0, 3);
    const std::size_t n = std::size_t(p.grid->cells);
    std::size_t poleCell = 0;
    double bestZ = -2.0;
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
    std::cout << "  [Probe 6] contractIce=" << sc.iceThicknessM << " m, checkpointBytes=" << bytes.size() << "\n";
}

} // namespace

void testGlaciology() {
    probe1FrozenBedEnergyDeficitGate();
    probe2WaterMassConservation();
    probe3GiaFlexuralDepressionForebulgeAndRebound();
    probe4WorkerDeterminism();
    probe5UnifiedClimateGlaciationAgreement();
    probe6CheckpointAndStructuralContract();
}
