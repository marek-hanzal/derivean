// Cohesive hydrology and atmospheric radiation coverage (2058 lines), from water phase and basin
// storage through circulation, drainage and its material transport.
#include "planet/fn/SurfaceContext.hpp"
#include "astronomy/constant/Sky.hpp"
#include "terrain/fn/Terrain.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "hydrology/constant/Fluvial.hpp"
#include "chronology/constant/Timeline.hpp"
#include "hydrology/fn/Evaporation.hpp"
#include "hydrology/fn/Lake.hpp"
#include "hydrology/fn/Rivers.hpp"
#include "mantle/constant/Mantle.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "weather/constant/Weather.hpp"
#include "carbon/fn/CarbonChemistry.hpp"
#include "carbon/fn/CarbonWeathering.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "rheology/fn/LidConductance.hpp"
#include "planet/fn/PlanetWater.hpp"
#include "petrology/fn/BasaltCarbonSolubility.hpp"
#include "petrology/fn/MeltHeat.hpp"
#include "carbon/fn/Carbon.hpp"
#include "planet/fn/PlanetEvolution.hpp"
#include "planet/fn/PlanetHeat.hpp"
#include "radiation/fn/PlanetRadiation.hpp"
#include "planet/fn/SurfacePhase.hpp"
#include "weather/fn/SpectralAir.hpp"
#include "spectral/fn/SpectralBasis.hpp"
#include "hydrology/fn/Lake.hpp"
#include "ocean/fn/Marine.hpp"
#include "ocean/fn/Ocean.hpp"
#include "mantle/fn/Mantle.hpp"
#include "planet/fn/DeepEarthContext.hpp"
#include "planet/fn/Planet.hpp"
#include "weather/fn/Climate.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "weather/fn/Climate.hpp"
#include "radiation/fn/TemperateRadiation.hpp"
#include "radiation/fn/WaterPhase.hpp"
#include "weather/fn/WeatherWater.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include "tectonics/fn/CrustCut.hpp"
#include "channels/type/RiverWater.hpp"
#include "ocean/fn/SeaLevel.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <numeric>
#include <vector>

using namespace derivean;
using namespace derivean::planet;

namespace {

void expect(bool pass, const char* message, double a = 0.0, double b = 0.0) {
    if (pass) return;
    std::fprintf(stderr, "SphereHydrology FAILED: %s (%.12g, %.12g)\n", message, a, b);
    std::exit(1);
}

void runSeaLevel(Planet& planet, bool calculateTides = true) {
    ocean::solveSeaLevel({
        *planet.grid, planet.topography.elevation, planet.ocean,
        {planet.hydrology.freshwaterCellM3, planet.hydrology.freshwaterLevel, planet.hydrology.freshwaterVolume},
        planet.riverWater ? planet.riverWater->volumeM3 : 0.0, planet.ledger.waterInventory,
        planet.crust.primordialMafic.empty() ? std::span<const double>(planet.crust.felsic) : std::span<const double>{}}, calculateTides);
}

void runOcean(Planet& planet) {
    std::vector<double> lavaVol;
    if (!planet.crust.magmaticCrust.empty()) {
        lavaVol.resize(planet.crust.magmaticCrust.size());
        for (size_t i = 0; i < lavaVol.size(); ++i) lavaVol[i] = planet.crust.magmaticCrust[i].lava.volume;
    }
    ocean::solveOcean({
        .grid = *planet.grid, .elevation = planet.topography.elevation, .ocean = planet.ocean,
        .freshwaterLevel = planet.hydrology.freshwaterLevel, .precipitation = planet.climate.precipitation,
        .magmaShare = planet.crust.magmaShare, .lavaVolumeM3 = lavaVol,
        .timeYears = planet.time, .omega = planet.mantle.omega,
        .surfaceKelvin = planet.climate.surfaceKelvin, .boilingKelvin = planet.state.boilingKelvin,
        .surfacePressurePa = planet.state.surfacePressurePa,
        .dryGases = {planet.state.co2Bar * 1.0e5, planet.state.oxygenBar * 1.0e5},
    });
}

void checkAge() {
    const auto early = evolvePlanet(42, 4.5e9 - 1.0, grid::PlanetaryGridSpec::fromLevels(3, 3, 5));
    const auto boundary = evolvePlanet(42, 4.5e9, grid::PlanetaryGridSpec::fromLevels(3, 3, 5));
    const auto late = evolvePlanet(42, 4.5e9 + 1.0, grid::PlanetaryGridSpec::fromLevels(3, 3, 5));
    double worst = 0.0;
    for (size_t c = 0; c < early.topography.elevation.size(); ++c) {
        const double height = boundary.topography.elevation[c];
        worst = std::max({worst, std::abs(early.topography.elevation[c] - height), std::abs(late.topography.elevation[c] - height)});
    }
    expect(worst < 1.0, "one year at a previous pass boundary cannot rebuild the relief", worst);
}

void checkAtmosphericRadiation() {
    // Independently read W/m² at native grid indices (2, 2, 25, 7)
    // and (2, 2, 25, 9) in the credited 2021 archive.
    constexpr double surface = 250.0 + 2.0 * 3750.0 / 199.0;
    constexpr double skin = 180.0 + 2.0 * 170.0 / 9.0;
    constexpr double water = 11'497'569.953977356;
    const double lowCarbon = radiation::temperateLongwave(surface, skin, water, 1'350.3140378698736);
    const double highCarbon = radiation::temperateLongwave(surface, skin, water, 5'484.416576121021);
    expect(std::abs(lowCarbon - 241.35400381457532) < 0.001 &&
           std::abs(highCarbon - 231.04596814139114) < 0.001 && highCarbon < lowCarbon,
           "the cool radiative closure matches source fluxes and responds to CO₂", lowCarbon, highCarbon);
    for (const double edge : {500.0, 550.0}) {
        const double below = radiation::planetLongwave(edge - 1.0e-5, 1.0e6, 1.0e6, water, skin);
        const double above = radiation::planetLongwave(edge + 1.0e-5, 1.0e6, 1.0e6, water, skin);
        expect(std::isfinite(below) && std::isfinite(above) && std::abs(below - above) < 0.01,
               "the overlapping radiative models join without a flux jump", below, above);
    }
    // W5-C2: planetLongwave must be continuous and strictly monotonic across 100..2500 K
    // for CO2 in [1e-6, 100 bar], H2O in [0, 300 bar], and stratospheric T from 180 K through RGB 1200 K.
    for (const double tStrat : {180.0, 205.0, 236.0, 300.0, 350.0, 800.0, 1200.0}) {
        for (const double cBar : {1.0e-6, 4.0e-4, 0.1, 1.0, 40.0, 100.0}) {
            for (const double wBar : {0.0, 1.0, 270.0, 300.0}) {
                double prev = -1.0;
                for (int t = 100; t <= 2500; t += 25) {
                    const double f = radiation::planetLongwave(double(t), wBar * 1.0e5, cBar * 1.0e5, wBar * 1.0e5, tStrat);
                    expect(std::isfinite(f) && f > prev,
                           "planetLongwave is strictly monotonic across 100..2500 K including RGB T_strat", double(t), f - prev);
                    prev = f;
                }
            }
        }
    }
    // Stagnant-lid convection must never outpace mobile-lid convection even at small theta (hot surface).
    expect(mantle::mantleBoundaryDepth(1600.0, 1400.0, 0.0) >= mantle::mantleBoundaryDepth(1600.0, 1400.0, 1.0) - 1.0e-9,
           "stagnant-lid boundary layer is never thinner than mobile-lid at small theta");
    // High-stratosphere continuation above 236.67 K (RGB era) increases emission smoothly.
    const double s236 = radiation::temperateLongwave(450.0, 236.67, 270.0e5, 40.0);
    const double s300 = radiation::temperateLongwave(450.0, 300.0, 270.0e5, 40.0);
    expect(s300 > s236, "stratospheric emission continues smoothly above 236.67 K", s236, s300);

    // W5-H1: Murphy & Koop (2005) ice sublimation below 273.16 K & sub-triple boiling point.
    const double p200 = radiation::saturatedWaterPressurePa(200.0);
    expect(p200 > 0.14 && p200 < 0.19, "ice sublimation vapor pressure at 200 K matches Murphy & Koop (~0.163 Pa)", p200);
    expect(radiation::boilingPointK(100.0) < 260.0 && radiation::boilingPointK(100.0) > 240.0,
           "low-pressure sublimation temperature falls physically below 273.16 K", radiation::boilingPointK(100.0));

    // W5-H3: MeltHeat caps liquid rain heating at 373.15 K and conducts into sub-freezing ice.
    {
        petrology::MeltHeat hotLava{1400.0, 1400.0, 1400.0, 0.0};
        petrology::MeltContact rainDry{.airKelvin = 290.0, .rainMps = 0.0002, .groundKelvin = 290.0}; // extreme cloudburst (~720 mm/hr)
        const auto cooledRain = petrology::coolMelt(hotLava, 0.5, 1180.0, rainDry, 12.0);
        petrology::MeltContact dryOnly{.airKelvin = 290.0, .rainMps = 0.0, .groundKelvin = 290.0};
        const auto cooledDry = petrology::coolMelt(hotLava, 0.5, 1180.0, dryOnly, 12.0);
        // Rain removes sensible heat (290->373 K) + latent heat (~2.6 MJ/kg), not 4184*(1400-290).
        expect(cooledRain.heat.surfaceKelvin < cooledDry.heat.surfaceKelvin
               && cooledRain.heat.surfaceKelvin > 1000.0,
               "rain cools lava physically without unphysical 1400 K liquid heating", cooledRain.heat.surfaceKelvin);
        petrology::MeltHeat coldLava{270.0, 270.0, 270.0, 1000.0};
        petrology::MeltContact subFreezingIce{.airKelvin = 240.0, .groundKelvin = 240.0, .iceDepthM = 5.0};
        const auto cooledIce = petrology::coolMelt(coldLava, 0.5, 1180.0, subFreezingIce, 60.0);
        expect(cooledIce.heat.baseKelvin < 270.0 && cooledIce.iceMeltM == 0.0,
               "cool basalt conducts heat into sub-freezing ice below 273.15 K", cooledIce.heat.baseKelvin);
    }

    // W5-H3: SphereSurfacePhase evaporates overlying freshwater before marine water and
    // preferentially boils ocean water at active lava-pool contact edges.
    {
        planet::Planet evap = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
        const size_t n = size_t(evap.grid->cells);
        evap.climate.surfaceKelvin = 300.0;
        evap.state.boilingKelvin = 373.15;
        evap.state.surfacePressurePa = 101325.0;
        evap.state.co2Bar = 0.0004;
        evap.state.surfaceThermalResponse = 0.0;
        evap.ocean.seaLevel = 0.0;
        evap.topography.elevation.assign(n, -100.0f);
        evap.crust.magmaticCrust.assign(n, tectonics::MagmaticCrust{});
        evap.ocean.marineCellM3.assign(n, 1000.0);
        evap.hydrology.freshwaterCellM3.assign(n, 0.0);
        evap.hydrology.freshwaterCellM3[0] = 500.0; // buoyant freshwater overlying marine at cell 0
        // Active lava pool at cell 1 heats cell 1 and its ocean neighbors to boiling.
        const size_t hotCell = 1;
        evap.crust.magmaticCrust[hotCell].lava.volume = 50.0 * evap.grid->area[hotCell];
        evap.ocean.surfaceWater = 1000.0 * double(n) + 500.0;
        evap.ledger.waterInventory = evap.ocean.surfaceWater + 1.0e14;
        evap.ledger.dissolvedWater = evap.ledger.trappedWater = evap.ledger.boundWater =
            evap.ledger.slabWater = evap.ledger.magmaticWater = evap.ledger.escapedWater = 0.0;
        const auto before = surfacePhaseBoundary(evap);
        evap.ocean.surfaceWater -= 5000.0;
        exchangeSurfacePhase(evap, before, nullptr);
        // Find a cell far from hotCell (not hotCell and not a neighbor of hotCell).
        size_t farCell = 2;
        for (size_t c = 2; c < n; ++c) {
            bool adj = false;
            for (uint8_t k = 0; k < evap.grid->degree[hotCell]; ++k)
                if (size_t(evap.grid->neighbors[hotCell][k]) == c) adj = true;
            if (!adj) { farCell = c; break; }
        }
        const double hotLoss = 1000.0 - evap.ocean.marineCellM3[hotCell];
        const double farLoss = 1000.0 - evap.ocean.marineCellM3[farCell];
        expect(hotLoss > farLoss * 5.0,
               "lava-pool contact edge boils ocean water preferentially over cool ocean", hotLoss, farLoss);
        // Now test freshwater-first evaporation at cell 0 with uniform temperature.
        evap.crust.magmaticCrust[hotCell].lava.volume = 0.0;
        evap.ocean.marineCellM3.assign(n, 1000.0);
        evap.hydrology.freshwaterCellM3.assign(n, 0.0);
        evap.hydrology.freshwaterCellM3[0] = 500.0;
        evap.ocean.surfaceWater = 1000.0 * double(n) + 500.0;
        const auto before2 = surfacePhaseBoundary(evap);
        evap.ocean.surfaceWater -= 200.0 * double(n);
        exchangeSurfacePhase(evap, before2, nullptr);
        expect(evap.hydrology.freshwaterCellM3[0] < 500.0 && evap.ocean.marineCellM3[0] == 1000.0,
               "buoyant overlying freshwater evaporates before underlying denser marine water",
               evap.hydrology.freshwaterCellM3[0], evap.ocean.marineCellM3[0]);
    }
}

void checkMantleOverturn() {
    constexpr double age = 600.0 * chronology::Myr;
    const double reference = mantle::mantleConvectionSpeed(mantle::ReferenceMantleKelvin, 288.0);
    const double partial = mantle::mantleConvectionSpeed(1800.0, 288.0);
    const double molten = mantle::mantleConvectionSpeed(2300.0, 1900.0);
    expect(std::abs(reference - mantle::ReferenceMantleSpeedMPerYear) < 1e-15 && partial > 0.0 && molten == 0.0 &&
               mantle::mantleBoundaryDepth(2300.0, 1900.0) < mantle::mantleBoundaryDepth(mantle::ReferenceMantleKelvin, 288.0),
           "the shallow liquid shell carries heat while coherent solid circulation vanishes", reference, partial);
    expect(mantle::mantleSolidViscosityRatio(mantle::ReferenceMantleKelvin) == 1.0 &&
               mantle::mantleSolidViscosityRatio(1500.0) > 1.0 && mantle::mantleSolidViscosityRatio(1700.0) < 1.0,
           "ambient solid viscosity is normalized at reference and falls with heating");

    const auto initial = mantle::makeMantle(42, 6);
    auto slow = initial, fast = initial, stationary = initial;
    mantle::setMantleConvectionSpeed(slow, reference);
    mantle::setMantleConvectionSpeed(fast, 2.0 * reference);
    mantle::stepMantle(slow, {}, {}, age, 2.0 * chronology::Myr);
    mantle::stepMantle(fast, {}, {}, age, chronology::Myr);
    mantle::stepMantle(stationary, {}, {}, age, chronology::Myr);
    expect(slow.temp != initial.temp && slow.temp == fast.temp,
           "equal overturns yield equal anomaly advection and mixing");
    expect(stationary.temp == initial.temp && stationary.peakSpeed == 0.0,
           "an uncoupled mantle retains its thermal pattern in the absence of spatial forcing");
}

void checkVaporOverdraw() {
    planet::Planet isolated;
    isolated.ledger.waterInventory = 100.0;
    isolated.ocean.surfaceWater = std::nextafter(100.0, 101.0);
    expect(vaporWaterVolume(isolated) == 0.0 && waterBudgetError(isolated) < 1e-12,
           "the vapor floor tolerates a rounded inventory residual");
    isolated.ocean.surfaceWater = 101.0;
    expect(std::abs(waterBudgetError(isolated) - 0.01) < 1e-15,
           "the water audit reports an overdraw independently of the vapor floor");
}

void checkCondensation() {
    // IAPWS SR1-86(1992), Table 1.
    constexpr double WaterColumnPa = 2.0e6 * physics::Gravity;
    const auto boiling = radiation::waterPhaseAt(373.1243, WaterColumnPa);
    expect(std::abs(boiling.vaporPa - 101325.0) < 1.0, "saturation pressure matches the normal boiling point", boiling.vaporPa);
    expect(radiation::boilingPointK(50.0e5) > 530.0 && radiation::boilingPointK(50.0e5) < 540.0,
           "pressure raises the boiling point", radiation::boilingPointK(50.0e5));
    expect(radiation::waterVaporisationHeat(550.0) > 1.5e6 && radiation::waterVaporisationHeat(550.0) < 1.8e6,
           "condensation includes the IAPWS latent heat", radiation::waterVaporisationHeat(550.0));

    auto thermal = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
    const auto lid = rheology::lidConductance(thermal.grid.get(), thermal.lid.solidLid, thermal.state.lithosphereM);
    constexpr double IntervalYears = 1.0e5;
    constexpr double IntervalSeconds = IntervalYears * astronomy::JulianYear;
    for (int i = 0; i < 40; ++i) {
        const double before = mantle::mantleEnthalpyJm2(thermal.state.mantlePotentialKelvin) + surfaceEnthalpyJm2(thermal);
        const auto flux = stepPlanetHeat(thermal, (i + 0.5) * IntervalYears, IntervalSeconds, lid);
        const double after = mantle::mantleEnthalpyJm2(thermal.state.mantlePotentialKelvin) + surfaceEnthalpyJm2(thermal);
        const double expected = IntervalSeconds * (flux.absorbed + flux.radiogenic - flux.outgoing);
        expect(std::abs(after - before - expected) < 1.0e-7 * std::max(1.0e9, std::abs(expected)),
               "radiation and radiogenic heat account for both reservoirs", after - before, expected);
    }
    constexpr double YearSeconds = 365.2422 * 86400.0;
    auto world = makeWorld(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4), 12);
    const double minimumAirK = *std::ranges::min_element(world.air.temperature);
    const double minimumSurfaceK = *std::ranges::min_element(world.planet.climate.temperature);
    expect(world.planet.ocean.surfaceWater == 0.0 && minimumAirK > world.planet.climate.surfaceKelvin - 110.0
               && minimumSurfaceK > world.planet.climate.surfaceKelvin - 360.0,
           "the vapor stage gives the dry surface and air a hot boundary", minimumAirK, minimumSurfaceK);
    const double dryPressure = world.air.referencePressurePa;
    expect(dryPressure == world.planet.state.surfacePressurePa && vaporWaterVolume(world.planet) > 0.0
               && world.planet.climate.surfaceKelvin > world.planet.state.boilingKelvin,
           "the pre-ocean atmosphere carries the primordial steam pressure", world.air.referencePressurePa);
    const auto initial = world.air.waterLedger;
    const double inventory = world.planet.ledger.waterInventory * physics::LiquidEquivalentDensity;
    expect(std::abs(initial.totalMassKg() - inventory) / inventory < 1e-12 && initial.interiorMassKg > 0.0,
           "live water starts with the whole planet inventory, including dissolved mantle water", initial.totalMassKg(), inventory);

    // Read the first wet state through the live geology-to-weather handoff.
    // Keep the weather's active stores fixed so this isolates phase transfer.
    constexpr double SearchStepYears = 0.025 * chronology::Myr;
    constexpr double SearchEndYears = 10.0 * chronology::Myr;
    const double start = world.instant.seconds;
    bool stepped = false;
    for (double age = SearchStepYears; age <= SearchEndYears && world.planet.ocean.surfaceWater == 0.0; age += SearchStepYears)
        stepped = advanceWorld(world, start + age * YearSeconds, 0) || stepped;

    const auto& water = world.air.waterLedger;
    const double liquid = world.planet.ocean.surfaceWater * physics::LiquidEquivalentDensity;
    const double standing = water.oceanMassKg + water.lakeMassKg;
    const double source = (initial.uncondensedMassKg - water.uncondensedMassKg)
                        + (initial.interiorMassKg - water.interiorMassKg)
                        - (water.escapedMassKg - initial.escapedMassKg);
    const double phaseTolerance = 1e-12 * liquid + 4.0 * std::numeric_limits<double>::epsilon() * inventory;
    expect(stepped && liquid > 0.0 && std::abs(standing - liquid) <= phaseTolerance
               && std::abs(source - standing) <= phaseTolerance,
           "live condensation supplies standing water from steam and mantle exchanges", standing, liquid);
    expect(std::abs(water.interiorMassKg - rockWaterVolume(world.planet) * physics::LiquidEquivalentDensity) / inventory < 1e-12
               && std::abs(water.totalMassKg() - inventory) / inventory < 1e-12,
           "weather and condensation preserve the water inventory across all reservoirs", water.totalMassKg(), inventory);
    expect(world.planet.climate.surfaceKelvin > 373.1243 && world.planet.climate.surfaceKelvin < world.planet.state.boilingKelvin,
           "under a dense greenhouse the first liquid ocean is hot and below its pressure-dependent boiling point",
           world.planet.climate.surfaceKelvin, world.planet.state.boilingKelvin);
    expect(world.air.referencePressurePa == world.planet.state.surfacePressurePa &&
           world.air.referencePressurePa != dryPressure,
           "weather pressure follows the evolving atmospheric column", world.air.referencePressurePa);
    const auto station = weather::sampleSpectralAir(world.air, world.planet.grid->centre.front(), 0.0);
    expect(std::abs(station.seaLevelPressure - world.air.referencePressurePa) < 0.1 * world.air.referencePressurePa,
           "weather reports pressure relative to the same planetary column", station.seaLevelPressure, world.air.referencePressurePa);
    expect(std::ranges::any_of(world.planet.ocean.oceanWet, [](uint8_t wet) { return wet != 0; }),
           "the condensed liquid floods at least one marine cell");
    for (size_t c = 0; c < world.planet.ocean.oceanWet.size(); ++c) {
        if (world.planet.ocean.oceanWet[c]) {
            expect(world.planet.ocean.seaSurfaceTemp[c] <= world.planet.state.boilingKelvin + 1.0e-3,
                   "liquid SST stays below the boiling point at the model's pressure", world.planet.ocean.seaSurfaceTemp[c]);
        }
    }
    const double ocean = water.oceanMassKg;
    weather::syncSpectralAirSurface(world.air, planet::planetSpectralAirContext(world.planet));
    expect(water.oceanMassKg == ocean, "resync must preserve weather's ocean balance");
    const double vapor = water.uncondensedMassKg;
    world.planet.ocean.surfaceWater *= 0.98;
    weather::syncSpectralAirSurface(world.air, planet::planetSpectralAirContext(world.planet));
    expect(std::abs(water.oceanMassKg - ocean + 0.02 * liquid) / liquid < 1e-12 &&
           std::abs(water.uncondensedMassKg - vapor - 0.02 * liquid) / liquid < 1e-12,
           "falling equilibrium stock transfers water back to the steam reservoir");
}

struct Basin {
    planet::Planet planet;
    size_t ocean = 0, sill{}, floor{};

    Basin() {
        planet.grid = std::make_shared<const grid::IcoGrid>(grid::makeIcoGrid(1));
        const auto& g = *planet.grid;
        const auto adjacent = [&](size_t a, int32_t b) {
            const auto first = g.neighbors[a].begin(), last = first + g.degree[a];
            return std::find(first, last, b) != last;
        };
        sill = g.neighbors[ocean][0];
        for (int32_t c = 1; c < g.cells; ++c) {
            if (adjacent(sill, c) && !adjacent(ocean, c)) {
                floor = size_t(c);
                break;
            }
        }
        expect(floor != ocean, "fixture has a landlocked basin behind one saddle");
        const size_t n = size_t(g.cells);
        planet.topography.elevation.assign(n, 100.0f);
        planet.topography.elevation[ocean] = -10.0f;
        planet.topography.elevation[sill] = 0.0f;
        planet.topography.elevation[floor] = -5.0f;
        planet.ocean.surfaceWater = 9.0 * g.area[ocean];
        planet.crust.felsic.resize(n);
        for (size_t c = 0; c < n; ++c) planet.crust.felsic[c] = g.area[c] * (c == ocean ? 8000.0 : 10000.0);
        planet.crust.basalt.assign(n, 0.0);
        planet.crust.sediment.assign(n, 0.0);
        planet.climate.precipitation.assign(n, 0.0f);
        planet.climate.temperature.assign(n, 290.0f);
        runSeaLevel(planet);
    }
};

void checkBasin() {
    Basin fixture;
    auto& p = fixture.planet;
    const auto& g = *p.grid;
    expect(p.ocean.seaLevel > p.topography.elevation[fixture.floor] && !p.ocean.oceanWet[fixture.floor], "fixture floor is below the ocean datum on dry land");
    [&]() { auto _c = planet::planetHydrologyContext(p); return hydrology::erodeSurface(_c, 0.0); }();
    expect(p.hydrology.riverDischarge[fixture.ocean] == 0.0 && p.hydrology.freshwaterVolume == 0.0, "zero rain supplies no flow or lake");

    p.climate.precipitation[fixture.floor] = 0.01f;
    [&]() { auto _c = planet::planetHydrologyContext(p); return hydrology::erodeSurface(_c, 0.25); }();
    expect(p.hydrology.riverDischarge[fixture.ocean] == 0.0 && p.hydrology.freshwaterVolume == 0.0,
           "rain below evaporative demand cannot fill this lake terrace");

    p.climate.precipitation[fixture.floor] = 2.0f;
    [&]() { auto _c = planet::planetHydrologyContext(p); return hydrology::erodeSurface(_c, 0.0); }();
    expect(p.hydrology.riverDischarge[fixture.ocean] == 0.0 && p.hydrology.freshwaterVolume == 0.0,
           "computing river diagnostics cannot fill a dry basin");

    const float warm = p.climate.temperature[fixture.ocean];
    p.climate.temperature[fixture.ocean] = 270.0f;
    [&]() { auto _c = planet::planetHydrologyContext(p); return hydrology::erodeSurface(_c, 0.25); }();
    expect(p.hydrology.freshwaterVolume == 0.0, "a frozen sea cannot supply new lake water in the annual liquid cycle");
    p.climate.temperature[fixture.ocean] = warm;

    const double demand = hydrology::evaporativeDemand(warm - 273.15f);
    const double inflow = (2.0 - demand) * g.area[fixture.floor];
    const double supply = demand * g.area[fixture.ocean];
    const double partial = 0.25 * std::min(inflow, supply);
    [&]() { auto _c = planet::planetHydrologyContext(p); return hydrology::erodeSurface(_c, 0.25); }();
    expect(p.hydrology.riverDischarge[fixture.ocean] == 0.0 && p.hydrology.freshwaterVolume == partial &&
               p.hydrology.freshwaterCellM3[fixture.floor] == partial,
           "a short interval stores only the delivered water and does not yet spill", p.hydrology.freshwaterVolume, partial);
    const double stage = p.hydrology.freshwaterLevel[fixture.floor];
    p.topography.elevation[fixture.floor] -= 0.25f;
    runSeaLevel(p);
    [&]() { auto _c = planet::planetHydrologyContext(p); return hydrology::erodeSurface(_c, 0.0); }();
    expect(p.hydrology.freshwaterVolume == partial && p.hydrology.freshwaterLevel[fixture.floor] == stage - 0.25,
           "the bed can move under the lake without changing its stored volume", p.hydrology.freshwaterVolume, partial);
    p.topography.elevation[fixture.floor] += 0.25f;

    [&]() { auto _c = planet::planetHydrologyContext(p); return hydrology::erodeSurface(_c, 20.0); }();
    const double volume = -p.topography.elevation[fixture.floor] * g.area[fixture.floor];
    expect(p.hydrology.riverDischarge[fixture.ocean] > 0.0 && p.hydrology.freshwaterLevel[fixture.floor] == 0.0f
               && p.hydrology.freshwaterVolume == volume, "rain below marine datum fills and spills the inland basin", p.hydrology.freshwaterVolume, volume);
    runSeaLevel(p);
    double marine = 0.0;
    for (size_t c = 0; c < size_t(g.cells); ++c) {
        if (p.ocean.oceanWet[c]) marine += (p.ocean.seaLevel - p.topography.elevation[c]) * g.area[c];
        marine += std::max(0.0, p.ocean.marinePoolLevel[c] - p.topography.elevation[c]) * g.area[c];
    }
    expect(std::abs(marine + volume - p.ocean.surfaceWater) / p.ocean.surfaceWater < 1e-12, "freshwater storage is held out of the marine volume");

    p.climate.precipitation[fixture.floor] = 0.0f;
    [&]() { auto _c = planet::planetHydrologyContext(p); return hydrology::erodeSurface(_c, 0.25); }();
    expect(p.hydrology.riverDischarge[fixture.ocean] == 0.0 &&
               p.hydrology.freshwaterVolume == volume - 0.25 * demand * g.area[fixture.floor],
           "evaporation lowers the stored lake without making it spill", p.hydrology.freshwaterVolume, volume);
}

void checkMarineBasinMemory() {
    Basin fixture;
    auto& p = fixture.planet;
    const auto& g = *p.grid;
    const size_t ocean = fixture.ocean, sill = fixture.sill, basin = fixture.floor;
    p.ocean.marineCellM3.assign(size_t(g.cells), 0.0);
    p.ocean.marineCellM3[ocean] = 10.0 * g.area[ocean];
    p.ocean.marineCellM3[basin] = g.area[basin];
    const double initial = p.ocean.marineCellM3[ocean] + p.ocean.marineCellM3[basin];
    p.ocean.surfaceWater = initial;
    runSeaLevel(p);
    expect(p.ocean.seaLevel == 0.0 && p.ocean.marinePoolLevel[basin] == -4.0 && !p.ocean.oceanWet[sill],
           "standing seawater has its own stage behind the exposed sill");

    const auto detached = p.ocean.marineCellM3;
    p.topography.elevation[sill] = 2.0f;
    runSeaLevel(p);
    expect(p.ocean.seaLevel == 0.0 && p.ocean.marinePoolLevel[basin] == -4.0 && p.ocean.marineCellM3 == detached &&
               !p.ocean.oceanWet[basin],
           "uplift of a dry sill leaves each existing stock and tide domain intact");
    ocean::publishMarineGeometry(*p.grid, p.ocean);
    expect(p.ocean.marineCellM3 == detached, "refreshing tide geometry preserves the committed liquid stock");

    p.topography.elevation[sill] = -6.0f;
    runSeaLevel(p);
    const double shared = -6.0 +
        (initial - 4.0 * g.area[ocean] + g.area[basin]) / (g.area[ocean] + g.area[sill] + g.area[basin]);
    expect(shared > -5.0 && std::abs(p.ocean.seaLevel - shared) < 1.0e-12 &&
               p.ocean.oceanWet[basin] && p.ocean.oceanWet[sill],
           "breaching the sill produces a common head given by all three terraces", p.ocean.seaLevel, shared);

    const auto connected = p.ocean.marineCellM3;
    p.topography.elevation[sill] = 2.0f;
    runSeaLevel(p);
    expect(std::abs(p.ocean.surfaceWater - initial) <= 1.0e-12 * initial &&
               std::abs(p.ocean.marineCellM3[basin] - connected[basin]) <= 1.0e-12 * initial &&
               !p.ocean.oceanWet[basin] && p.ocean.marinePoolLevel[basin] != ocean::DryWaterLevel && !p.ocean.oceanWet[sill],
           "separating connected water retains the stock on the far side");
}

void checkFreshSpillAfterMarineRecession() {
    Basin fixture;
    auto& p = fixture.planet;
    const auto& g = *p.grid;
    const size_t lake = fixture.ocean, divide = fixture.sill, sea = fixture.floor;
    p.topography.elevation[lake] = -3.0f;
    p.topography.elevation[divide] = -2.0f;
    p.topography.elevation[sea] = -10.0f;
    p.ocean.marineCellM3.assign(size_t(g.cells), 0.0);
    p.hydrology.freshwaterCellM3.assign(size_t(g.cells), 0.0);
    p.ocean.marineCellM3[divide] = 4.0 * g.area[sea];
    p.hydrology.freshwaterCellM3[lake] = 2.0 * g.area[lake];
    p.ocean.surfaceWater = p.ocean.marineCellM3[divide] + p.hydrology.freshwaterCellM3[lake];
    const double expectedSea = -6.0 + g.area[lake] / g.area[sea];
    runSeaLevel(p);
    expect(p.hydrology.freshwaterLevel[lake] == -2.0 && !p.ocean.oceanWet[divide] &&
               std::abs(p.ocean.seaLevel - expectedSea) < 1.0e-12,
           "the newly exposed divide drains freshwater into the lower sea in the same solve",
           p.hydrology.freshwaterLevel[lake], p.ocean.seaLevel);
    expect(std::abs(p.hydrology.freshwaterVolume - g.area[lake]) < 1.0e-12 * g.area[lake],
           "freshwater retains its stock below a sill that supplied a marine basin");
    runSeaLevel(p);
    expect(p.hydrology.freshwaterLevel[lake] == -2.0 && std::abs(p.ocean.seaLevel - expectedSea) < 1.0e-12,
           "resettling a filled freshwater sill cannot mix it with an adjacent lower sea");
}

void checkReferenceOceanLabel() {
    Basin fixture;
    auto p = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
    p.topography.elevation = fixture.planet.topography.elevation;
    p.ocean.surfaceWater = fixture.planet.ocean.surfaceWater;
    p.ocean.marinePoolLevel[fixture.floor] = -4.0;
    p.ocean.oceanWet[fixture.ocean] = 1;
    p.ocean.seaLevel = -1.0;

    auto sameWater = p;
    sameWater.ocean.oceanWet[fixture.ocean] = 0;
    sameWater.ocean.marinePoolLevel[fixture.ocean] = p.ocean.seaLevel;
    sameWater.ocean.oceanWet[fixture.floor] = 1;
    sameWater.ocean.seaLevel = p.ocean.marinePoolLevel[fixture.floor];
    sameWater.ocean.marinePoolLevel[fixture.floor] = ocean::DryWaterLevel;

    [&]() { auto _c = planet::planetClimateContext(p); return weather::updateMeanRain(_c); }();
    [&]() { auto _c = planet::planetClimateContext(sameWater); return weather::updateMeanRain(_c); }();
    expect(p.climate.temperature == sameWater.climate.temperature && p.climate.precipitation == sameWater.climate.precipitation,
           "the same two basins set the same annual temperature and rain with either one as tide reference");

    double pressureScale = 0.0, area = 0.0;
    for (int c = 0; c < p.grid->cells; ++c) {
        const double height = std::max(double(p.topography.elevation[c]), ocean::marineLevelAt(p.ocean, p.topography.elevation, c));
        pressureScale += p.grid->area[c] * std::exp((weather::weatherDatum(p.climate) - height) / weather::WeatherScaleHeight);
        area += p.grid->area[c];
    }
    expect(std::abs(pressureScale / area - 1.0) < 1.0e-12,
           "the column-averaged hydrostatic pressure closes the bulk atmospheric mass");
    const auto before = weather::makeSpectralAir(planet::planetSpectralAirContext(p), 12);
    const auto after = weather::makeSpectralAir(planet::planetSpectralAirContext(sameWater), 12);
    expect(before.orography == after.orography && before.landMask == after.landMask &&
               before.temperature == after.temperature && before.pressure == after.pressure,
           "changing the reference basin cannot shift the weather altitude or pressure datum");
}

void checkRetainedStage() {
    Basin fixture;
    auto& p = fixture.planet;
    const auto& g = *p.grid;
    size_t shelf = fixture.floor;
    for (uint8_t i = 0; i < g.degree[fixture.floor]; ++i) {
        const size_t c = size_t(g.neighbors[fixture.floor][i]);
        if (c == fixture.sill) continue;
        const auto neighbors = g.neighbors[c].begin();
        if (std::find(neighbors, neighbors + g.degree[c], int32_t(fixture.ocean)) == neighbors + g.degree[c]) {
            shelf = c;
            break;
        }
    }
    expect(shelf != fixture.floor, "fixture has a second lake cell away from the ocean");
    p.topography.elevation[shelf] = -2.0f;
    p.hydrology.freshwaterLevel.assign(size_t(g.cells), float(ocean::DryWaterLevel));
    p.hydrology.freshwaterLevel[fixture.floor] = p.hydrology.freshwaterLevel[shelf] = 0.0f;
    p.ocean.surfaceWater = 0.8 * (5.0 * g.area[fixture.floor] + 2.0 * g.area[shelf]);
    runSeaLevel(p);
    const double expected = (p.ocean.surfaceWater - 5.0 * g.area[fixture.floor] - 2.0 * g.area[shelf])
                          / (g.area[fixture.floor] + g.area[shelf]);
    expect(p.hydrology.freshwaterLevel[fixture.floor] == p.hydrology.freshwaterLevel[shelf]
               && std::abs(p.hydrology.freshwaterLevel[shelf] - expected) < 1e-6
               && p.hydrology.freshwaterVolume <= p.ocean.surfaceWater,
           "if lake storage exceeds the stock, draw down its connected cells by a common stage",
           p.hydrology.freshwaterLevel[shelf], expected);

    p.hydrology.freshwaterCellM3.assign(size_t(g.cells), 0.0);
    constexpr double priorLevel = -0.5;
    p.hydrology.freshwaterCellM3[fixture.floor] = (priorLevel - p.topography.elevation[fixture.floor]) * g.area[fixture.floor];
    p.hydrology.freshwaterCellM3[shelf] = (priorLevel - p.topography.elevation[shelf]) * g.area[shelf];
    const double stored = p.hydrology.freshwaterCellM3[fixture.floor] + p.hydrology.freshwaterCellM3[shelf];
    p.ocean.surfaceWater = stored + 8.0 * g.area[fixture.ocean];
    runSeaLevel(p);
    const float formerBed = p.topography.elevation[shelf];
    p.topography.elevation[shelf] += 0.75f;
    [&]() { auto _c = planet::planetHydrologyContext(p); return hydrology::settleLakes(_c); }();
    runSeaLevel(p);
    const double newLevel = priorLevel + (p.topography.elevation[shelf] - formerBed) * g.area[shelf] /
        (g.area[fixture.floor] + g.area[shelf]);
    expect(std::abs(p.hydrology.freshwaterVolume - stored) < 1e-12 * stored &&
               p.hydrology.freshwaterLevel[fixture.floor] == p.hydrology.freshwaterLevel[shelf] &&
               std::abs(p.hydrology.freshwaterLevel[shelf] - newLevel) < 1e-12,
           "unequal uplift relevels one connected lake without discarding its stock", p.hydrology.freshwaterLevel[shelf], newLevel);
}

void checkFreshwaterExhaustion() {
    Basin fixture;
    auto& p = fixture.planet;
    const auto& g = *p.grid;
    p.ocean.surfaceWater = 1.5 * g.area[fixture.floor];
    p.hydrology.freshwaterCellM3.assign(size_t(g.cells), 0.0);
    p.hydrology.freshwaterCellM3[fixture.floor] = p.ocean.surfaceWater;
    runSeaLevel(p);
    expect(p.ocean.seaLevel == ocean::DryWaterLevel && p.hydrology.freshwaterVolume == p.ocean.surfaceWater,
           "freshwater can temporarily use the full condensed inventory");
    const double evaporated = 0.25 * hydrology::evaporativeDemand(290.0f - 273.15f) * g.area[fixture.floor];
    [&]() { auto _c = planet::planetHydrologyContext(p); return hydrology::erodeSurface(_c, 0.25); }();
    runSeaLevel(p);
    const double marine = (p.ocean.seaLevel - p.topography.elevation[fixture.ocean]) * g.area[fixture.ocean];
    expect(p.ocean.oceanWet[fixture.ocean] && !p.ocean.oceanWet[fixture.floor] &&
               p.hydrology.freshwaterVolume == p.ocean.surfaceWater - evaporated &&
               std::abs(marine - evaporated) < 1e-12 * evaporated,
           "a former terminal basin can receive water after lake evaporation", marine, evaporated);

    p.topography.elevation.assign(size_t(g.cells), 100.0f);
    p.topography.elevation[fixture.ocean] = 0.0f;
    p.topography.elevation[fixture.sill] = 1.0f;
    p.ocean.marineSourceCell = int32_t(fixture.ocean);
    p.hydrology.freshwaterCellM3.assign(size_t(g.cells), 0.0);
    p.hydrology.freshwaterCellM3[fixture.ocean] = 2.0 * g.area[fixture.ocean];
    p.hydrology.freshwaterCellM3[fixture.sill] = g.area[fixture.sill];
    p.ocean.surfaceWater = p.hydrology.freshwaterCellM3[fixture.ocean] + p.hydrology.freshwaterCellM3[fixture.sill];
    runSeaLevel(p);
    [&]() { auto _c = planet::planetHydrologyContext(p); return hydrology::settleLakes(_c); }();
    runSeaLevel(p);
    expect(p.ocean.seaLevel == ocean::DryWaterLevel && p.hydrology.freshwaterVolume == p.ocean.surfaceWater &&
               p.hydrology.freshwaterLevel[fixture.ocean] == 2.0 && p.hydrology.freshwaterLevel[fixture.sill] == 2.0,
           "the terminal cell shares a closed freshwater lake with its actual wet neighbors",
           p.hydrology.freshwaterVolume, p.ocean.surfaceWater);

    auto unequalArea = std::make_shared<grid::IcoGrid>(*p.grid);
    unequalArea->area[fixture.ocean] = 12'301'234'567.0;
    p.grid = unequalArea;
    p.topography.elevation[fixture.ocean] = -10000.0f;
    p.hydrology.freshwaterCellM3[fixture.sill] = 0.0;
    p.ocean.surfaceWater = 253'633'702.41237113;
    p.hydrology.freshwaterCellM3[fixture.ocean] = p.ocean.surfaceWater;
    runSeaLevel(p);
    [&]() { auto _c = planet::planetHydrologyContext(p); return hydrology::settleLakes(_c); }();
    runSeaLevel(p);
    expect(p.ocean.seaLevel == ocean::DryWaterLevel && p.hydrology.freshwaterVolume == p.ocean.surfaceWater,
           "a rounded terminal depth beneath the datum cannot release the lake into a false sea",
           p.hydrology.freshwaterVolume, p.ocean.surfaceWater);
}

void checkNestedLakeSpill() {
    auto grid = std::make_shared<grid::IcoGrid>();
    grid->cells = 5;
    grid->area.assign(5, 1.0);
    grid->centre.assign(5, geometry::Vec3{1, 0, 0});
    grid->degree = {1, 2, 2, 2, 1};
    grid->neighbors = {{{1}}, {{0, 2}}, {{1, 3}}, {{2, 4}}, {{3}}};
    planet::Planet p;
    p.grid = grid;
    p.topography.elevation = {-10, 10, 0, 5, -2};
    p.crust.felsic = {8000, 10000, 10000, 10000, 10000};
    p.crust.basalt.assign(5, 0.0);
    p.crust.sediment.assign(5, 0.0);
    p.climate.temperature.assign(5, 290.0f);
    p.climate.precipitation.assign(5, 0.0f);
    const auto loadUpperPond = [&](double volume) {
        p.topography.elevation[2] = -10.0f;
        p.hydrology.freshwaterCellM3 = {0, 0, volume, 0, 0};
        p.ocean.surfaceWater = 8.0 + volume;
        runSeaLevel(p);
        p.topography.elevation[2] = 0.0f;
    };

    loadUpperPond(1.0);
    [&]() { auto _c = planet::planetHydrologyContext(p); return hydrology::settleLakes(_c); }();
    expect(p.hydrology.freshwaterCellM3[2] == 1.0 && p.hydrology.freshwaterCellM3[4] == 0.0,
           "water cannot shift into a lower inner pocket below its separating saddle");
    p.climate.precipitation[2] = 2.0f;
    [&]() { auto _c = planet::planetHydrologyContext(p); return hydrology::erodeSurface(_c, 0.25); }();
    expect(p.hydrology.freshwaterCellM3[2] > 1.0 && p.hydrology.freshwaterCellM3[2] < 5.0 && p.hydrology.freshwaterCellM3[4] == 0.0,
           "rain first fills the same local pond without crossing its saddle early");

    loadUpperPond(5.0);
    p.climate.precipitation[2] = 1.0f;
    [&]() { auto _c = planet::planetHydrologyContext(p); return hydrology::erodeSurface(_c, 2.0); }();
    expect(p.hydrology.freshwaterCellM3[2] == 5.0 && p.hydrology.freshwaterCellM3[4] == 0.0,
           "incoming overflow below local evaporation does not raise a downstream pond");
    loadUpperPond(5.0);
    p.climate.precipitation[2] = 2.0f;
    [&]() { auto _c = planet::planetHydrologyContext(p); return hydrology::erodeSurface(_c, 2.0); }();
    const double evaporation = hydrology::evaporativeDemand(290.0f - 273.15f);
    expect(std::abs(p.hydrology.freshwaterCellM3[4] - 2.0 * (2.0 - 2.0 * evaporation)) < 1e-12,
           "downstream storage receives upstream runoff after both ponds' evaporation", p.hydrology.freshwaterCellM3[4]);

    loadUpperPond(5.0);
    p.hydrology.freshwaterCellM3[4] = 1.5;
    p.ocean.surfaceWater += 1.5;
    runSeaLevel(p);
    p.climate.precipitation[2] = float(evaporation) + 0.5f;
    [&]() { auto _c = planet::planetHydrologyContext(p); return hydrology::erodeSurface(_c, 2.0); }();
    const double preserved = 1.5 + 2.0 * (p.climate.precipitation[2] - 2.0 * evaporation);
    expect(std::abs(p.hydrology.freshwaterCellM3[4] - preserved) < 1e-12,
           "continuous inflow offsets ongoing evaporation in an existing receiving lake",
           p.hydrology.freshwaterCellM3[4], preserved);

    loadUpperPond(6.0);
    [&]() { auto _c = planet::planetHydrologyContext(p); return hydrology::settleLakes(_c); }();
    expect(p.hydrology.freshwaterCellM3[2] == 5.0 && p.hydrology.freshwaterCellM3[4] == 1.0 && p.hydrology.freshwaterVolume == 6.0,
           "one cubic metre above the verified saddle flows into the adjoining lower pocket");
    loadUpperPond(14.0);
    [&]() { auto _c = planet::planetHydrologyContext(p); return hydrology::settleLakes(_c); }();
    runSeaLevel(p);
    expect(p.hydrology.freshwaterLevel[2] == p.hydrology.freshwaterLevel[3] && p.hydrology.freshwaterLevel[3] == p.hydrology.freshwaterLevel[4] &&
               std::abs(p.hydrology.freshwaterLevel[2] - (5.0 + 2.0 / 3.0)) < 1e-12 &&
               std::abs(p.hydrology.freshwaterVolume - 14.0) < 1e-12,
           "two full adjoining ponds form one level lake after their connecting saddle floods",
           p.hydrology.freshwaterLevel[2], p.hydrology.freshwaterVolume);
    p.climate.precipitation[2] = 0.0f;
    p.climate.temperature[4] = 270.0f;
    [&]() { auto _c = planet::planetHydrologyContext(p); return hydrology::erodeSurface(_c, 100.0); }();
    expect(p.hydrology.freshwaterCellM3[2] == 0.0 && p.hydrology.freshwaterCellM3[4] == 7.0 && p.hydrology.freshwaterVolume == 7.0 &&
               p.hydrology.freshwaterLevel[4] == 5.0,
           "the colder pond keeps its own column once drawdown exposes the saddle", p.hydrology.freshwaterVolume);

    loadUpperPond(14.0);
    [&]() { auto _c = planet::planetHydrologyContext(p); return hydrology::settleLakes(_c); }();
    p.climate.temperature[4] = 290.0f;
    [&]() { auto _c = planet::planetHydrologyContext(p); return hydrology::erodeSurface(_c, 100.0); }();
    expect(p.hydrology.freshwaterVolume == 0.0 && p.hydrology.freshwaterLevel[2] == ocean::DryWaterLevel &&
               p.hydrology.freshwaterLevel[4] == ocean::DryWaterLevel,
           "all tiers of an already merged lake evaporate during a long dry interval", p.hydrology.freshwaterVolume);
}

void checkCoveredFreshwaterWeather() {
    Basin fixture;
    auto& p = fixture.planet;
    const auto& grid = *p.grid;
    const size_t cells = size_t(grid.cells);
    p.hydrology.freshwaterLevel.assign(cells, float(ocean::DryWaterLevel));
    p.hydrology.freshwaterLevel[fixture.floor] = -4.5f;
    p.ocean.surfaceWater = 11.0 * grid.area[fixture.ocean] + 0.5 * grid.area[fixture.floor];
    p.crust.magmaShare.assign(cells, 0.0f);
    runSeaLevel(p);
    expect(!p.ocean.oceanWet[fixture.floor] && p.ocean.marinePoolLevel[fixture.floor] > p.hydrology.freshwaterLevel[fixture.floor],
           "test basin holds detached saltwater above reserved freshwater");

    weather::SpectralAir air;
    air.basis = spectral::makeSpectralBasis(16);
    const size_t columns = size_t(air.basis.nLat) * size_t(air.basis.nLon);
    air.orography.resize(columns);
    air.landMask.resize(columns);
    air.magma.resize(columns);
    air.temperature.resize(columns, 288.0);
    const double totalKg = p.ocean.surfaceWater * physics::LiquidEquivalentDensity;
    const double freshKg = p.hydrology.freshwaterVolume * physics::LiquidEquivalentDensity;
    air.waterLedger.oceanMassKg = totalKg;
    for (int sync = 0; sync < 2; ++sync) {
        weather::projectWeatherSurface(air, planet::planetWeatherSurfaceContext(p));
        weather::syncWeatherLakes(air, weather::projectWeatherLakes(air, planet::planetWeatherSurfaceContext(p)));
        const auto target = std::ranges::find_if(air.lakeTargetKg, [](double mass) { return mass > 0.0; });
        expect(target != air.lakeTargetKg.end(), "hidden freshwater remains reserved in its atmospheric cell");
        const size_t cell = size_t(target - air.lakeTargetKg.begin());
        expect(air.landMask[cell] < 1.0 && air.lakeCover[cell] == 0.0,
               "overlying saltwater supplies the evaporating surface in the same weather cell");
        expect(std::abs(air.lakeWaterKg[cell] - freshKg) < 1e-12 * freshKg &&
               std::abs(air.waterLedger.totalMassKg() - totalKg) < 1e-12 * totalKg,
               "repeat projection preserves both the submerged lake stock and the total water inventory");
    }
}

void checkRetainedSeawaterCirculation() {
    planet::Planet split;
    split.grid = std::make_shared<const grid::IcoGrid>(grid::makeIcoGrid(2));
    const auto& grid = *split.grid;
    const size_t cells = size_t(grid.cells);
    const int32_t north = int32_t(std::max_element(grid.centre.begin(), grid.centre.end(),
        [](geometry::Vec3 a, geometry::Vec3 b) { return a.z < b.z; }) - grid.centre.begin());
    const int32_t across = grid.neighbors[north][0];
    const std::array<int32_t, 2> primary{north, grid.neighbors[north][1]};
    int32_t retainedNeighbor = -1;
    for (int32_t neighbor : grid.neighbors[across]) {
        if (neighbor >= 0 && neighbor != primary[0] && neighbor != primary[1]) {
            retainedNeighbor = neighbor;
            break;
        }
    }
    expect(retainedNeighbor >= 0, "fixture has an adjacent retained seawater basin");
    const std::array<int32_t, 2> retained{across, retainedNeighbor};

    split.ocean.surfaceWater = 1.0e16;
    split.climate.surfaceKelvin = 282.0;
    split.state.boilingKelvin = 373.15;
    split.ocean.salinity = 35.0;
    split.mantle.omega = 7.292115e-5;
    split.topography.elevation.assign(cells, 500.0f);
    split.climate.precipitation.assign(cells, 1.0f);
    split.crust.magmaShare.assign(cells, 0.0f);
    split.ocean.oceanWet.assign(cells, 0);
    split.ocean.marinePoolLevel.assign(cells, ocean::DryWaterLevel);
    split.hydrology.freshwaterLevel.assign(cells, float(ocean::DryWaterLevel));
    for (int32_t i : primary) {
        split.ocean.oceanWet[i] = 1;
        split.topography.elevation[i] = -1000.0f;
        split.climate.precipitation[i] = 0.1f;
    }
    for (int32_t i : retained) {
        split.ocean.marinePoolLevel[i] = -120.0;
        split.hydrology.freshwaterLevel[i] = -130.0f;
        split.topography.elevation[i] = -1000.0f;
        split.climate.precipitation[i] = 4.8f;
    }
    auto mainOnly = split;
    std::fill(mainOnly.ocean.marinePoolLevel.begin(), mainOnly.ocean.marinePoolLevel.end(), ocean::DryWaterLevel);
    auto retainedOnly = split;
    std::fill(retainedOnly.ocean.oceanWet.begin(), retainedOnly.ocean.oceanWet.end(), 0);
    runOcean(split);
    runOcean(mainOnly);
    runOcean(retainedOnly);

    const auto sameWater = [&](const planet::Planet& alone, int32_t i) {
        return length(split.ocean.oceanCurrent[i] - alone.ocean.oceanCurrent[i]) == 0.0 &&
               split.ocean.oceanUpwelling[i] == alone.ocean.oceanUpwelling[i] &&
               split.ocean.seaSurfaceTemp[i] == alone.ocean.seaSurfaceTemp[i] &&
               split.ocean.oceanSalinity[i] == alone.ocean.oceanSalinity[i] && split.ocean.seaIce[i] == alone.ocean.seaIce[i];
    };
    for (int32_t i : primary) expect(sameWater(mainOnly, i), "lower salt basin leaves its supplier's circulation independent");
    for (int32_t i : retained) expect(sameWater(retainedOnly, i), "retained basin evolves as independently resolved seawater");
    expect(split.ocean.seaIce[across] > 0.0f && length(split.ocean.oceanCurrent[across]) > 0.0,
           "a cold retained salt basin carries sea ice and wind-driven current");

    auto level = split;
    for (int32_t i : retained) level.ocean.marinePoolLevel[i] = level.ocean.seaLevel;
    runOcean(level);
    expect(level.ocean.oceanSalinity[across] != split.ocean.oceanSalinity[across],
           "equal neighboring heads allow intercell salinity transport");
}

void checkDryMarineSeed() {
    Basin fixture;
    auto& p = fixture.planet;
    const auto& g = *p.grid;
    p.topography.elevation[fixture.sill] = -5.0f;
    p.topography.elevation[fixture.floor] = -6.0f;
    p.hydrology.freshwaterLevel.assign(size_t(g.cells), float(ocean::DryWaterLevel));
    p.hydrology.freshwaterLevel[fixture.floor] = -5.0f;
    p.ocean.surfaceWater = 2.0 * g.area[fixture.ocean] + g.area[fixture.floor];
    p.crust.felsic[fixture.floor] = 8000 * g.area[fixture.floor];
    for (int i = 0; i < 2; ++i) {
        runSeaLevel(p);
        expect(std::abs(p.ocean.seaLevel + 8.0) < 1e-12 && p.hydrology.freshwaterLevel[fixture.floor] == -5.0f
                   && !p.ocean.oceanWet[fixture.floor] && p.hydrology.freshwaterVolume == g.area[fixture.floor],
               "Oceanic crust above the marine head must retain rainwater behind its actual sill",
               p.ocean.seaLevel, p.hydrology.freshwaterLevel[fixture.floor]);
    }
    p.topography.elevation[fixture.floor] = -20.0f;
    p.hydrology.freshwaterLevel[fixture.floor] = -18.0f;
    p.ocean.surfaceWater = 2.0 * g.area[fixture.floor];
    runSeaLevel(p);
    expect(p.ocean.seaLevel == ocean::DryWaterLevel && p.hydrology.freshwaterLevel[fixture.floor] == -18.0f
               && p.hydrology.freshwaterVolume == p.ocean.surfaceWater,
           "A lake holding all the liquid stock must stay fresh even on eligible crust");

    p.topography.elevation[fixture.sill] = -7.0f;
    p.topography.elevation[fixture.floor] = -8.0f;
    p.crust.felsic[fixture.floor] = 10000 * g.area[fixture.floor];
    p.hydrology.freshwaterLevel[fixture.ocean] = -9.0f;
    p.hydrology.freshwaterLevel[fixture.floor] = -5.0f;
    p.ocean.surfaceWater = 1.5 * g.area[fixture.ocean] + 3.0 * g.area[fixture.floor];
    runSeaLevel(p);
    const double settled = p.ocean.seaLevel;
    expect(settled > -7.0 && p.ocean.oceanWet[fixture.floor] && p.hydrology.freshwaterVolume == 0.0,
           "An admitting marine seed must release water from the next lake in the same solve", settled);
    runSeaLevel(p);
    expect(std::abs(p.ocean.seaLevel - settled) < 1e-12,
           "Repeating the sea solve must preserve the newly connected stage", p.ocean.seaLevel, settled);
}

void checkSediment() {
    constexpr double discharge = 1e11, reachArea = 110000.0 * 110000.0;
    const auto pass = hydrology::sedimentPassage(discharge, reachArea);
    const auto half = hydrology::sedimentPassage(discharge, 0.5 * reachArea);
    const double expectedIncoming = std::exp(-hydrology::FluvialSettlingMPerYear * (reachArea / discharge));
    expect(std::abs(pass.incoming - expectedIncoming) < 1e-12 && pass.incoming > 0.70 && pass.local > pass.incoming,
           "the reference reach settles local supply over only its remaining path", pass.incoming, pass.local);
    expect(std::abs(pass.incoming - half.incoming * half.incoming) < 1e-15 &&
               std::abs(pass.local - 0.5 * half.local * (1.0 + half.incoming)) < 1e-15,
           "incoming and distributed sediment passage are invariant under subdividing a uniform reach");
    const auto stopped = hydrology::sedimentPassage(0.0, reachArea);
    expect(stopped.incoming == 0.0 && stopped.local == 0.0, "a reach without discharge retains its sediment");
    expect(std::abs(tectonics::sedimentVolume(1.0, 1.0) * 2550.0 - 5825.0) < 1e-10, "bulk sediment volume follows source mass");

    Basin fixture;
    auto& p = fixture.planet;
    const size_t src = fixture.sill;
    const double source = 10000.0 * p.grid->area[src];
    p.crust.felsic[src] = 0.0;
    p.crust.basalt[src] = source;
    p.ledger.initialFelsic = std::accumulate(p.crust.felsic.begin(), p.crust.felsic.end(), 0.0);
    p.ledger.initialBasalt = source;
    expect(tectonics::cutBedrock(p.crust, p.grid->area, src, 1.0).basalt == 0.0 && p.crust.basalt[src] == source,
           "cuts below stock precision cannot add rock to the transported load");
    [&]() { auto _c = planet::planetHydrologyContext(p); return hydrology::erodeSurface(_c, 1e5); }();
    expect(p.ocean.surfaceWater > 0.0 && p.crust.basalt[src] == source && p.ledger.eroded == 0.0,
           "the existence of a separate ocean cannot make a dry reach carry sediment");
    p.climate.precipitation[src] = 2.0f;
    auto sheltered = p;
    const double cover = 150.0 * p.grid->area[src];
    sheltered.crust.sediment[src] = cover;
    sheltered.ledger.initialFelsic += cover;
    [&]() { auto _c = planet::planetHydrologyContext(p); return hydrology::erodeSurface(_c, 1e5); }();
    expect(p.crust.basalt[src] < source && p.crust.basaltSediment[src] > 0.0 && tectonics::rockBudgetError(planet::planetRockBudgetInput(p)) < 1e-12,
           "bare basalt can erode and stays in the basalt inventory after deposition", p.crust.basalt[src], source);
    std::vector<tectonics::SurfaceExchange> exchange(p.crust.felsic.size());
    [&]() { auto _c = planet::planetHydrologyContext(sheltered); return hydrology::erodeSurface(_c, 1e5, exchange); }();
    expect(sheltered.crust.basalt[src] > p.crust.basalt[src] && sheltered.crust.sediment[src] < cover && tectonics::rockBudgetError(planet::planetRockBudgetInput(sheltered)) < 1e-12,
           "alluvial cover shields basalt while the same reach carries mixed-source load");
    [&]() { auto _c = planet::planetHydrologyContext(sheltered); return hydrology::erodeSurface(_c, 1e5, exchange); }();
    const auto& window = exchange[src];
    expect(std::abs(window.removedM3[1] - (source - sheltered.crust.basalt[src])) < 1e-15 * source &&
               std::abs(window.depositedM3[0] - window.removedM3[2] - (sheltered.crust.sediment[src] - cover)) < 1e-15 * cover,
           "refinement receives cumulative bedrock, cover and deposition exchanges over multiple steps");
}

void checkLakeSedimentOutlet() {
    enum Site { Sea, Outlet, OtherSill, OutletFloor, OtherFloor, OtherInlet, OutletInlet, Count };
    auto grid = std::make_shared<grid::IcoGrid>();
    grid->cells = Count;
    grid->area.assign(Count, 1.0);
    grid->degree.resize(Count);
    grid->neighbors.resize(Count);
    grid->cellEdges.resize(Count);
    const auto connect = [&](int left, int right) {
        const int edge = int(grid->edges.size());
        grid->edges.push_back({.left = left, .right = right, .distance = 1000.0});
        for (const int cell : {left, right}) {
            const int slot = grid->degree[cell]++;
            grid->neighbors[cell][slot] = cell == left ? right : left;
            grid->cellEdges[cell][slot] = edge;
        }
    };
    connect(Sea, Outlet);
    connect(Sea, OtherSill);
    connect(Outlet, OutletFloor);
    connect(OtherSill, OtherFloor);
    connect(OutletFloor, OtherFloor);
    connect(OtherInlet, OtherFloor);
    connect(OutletInlet, OutletFloor);

    planet::Planet closed;
    closed.grid = grid;
    closed.ocean.seaLevel = -2.0;
    closed.ocean.surfaceWater = 8.0;
    closed.ocean.oceanWet = {1, 0, 0, 0, 0, 0, 0};
    closed.topography.elevation = {-10, 5, 5, 0, 0, 1000, 1000};
    closed.climate.temperature.assign(Count, 290.0f);
    closed.climate.precipitation.assign(Count, 0.0f);
    closed.crust.felsic.assign(Count, 0.0);
    closed.crust.basalt.assign(Count, 0.0);
    closed.crust.sediment.assign(Count, 0.0);
    closed.crust.felsic[OtherInlet] = closed.ledger.initialFelsic = 10000.0;
    closed.crust.basalt[OutletInlet] = closed.ledger.initialBasalt = 10000.0;
    closed.climate.precipitation[OtherInlet] = 4.0f;
    planet::Planet spilling = closed;

    [&]() { auto _c = planet::planetHydrologyContext(closed); return hydrology::erodeSurface(_c, 0.05); }();
    expect(closed.hydrology.riverDischarge[OtherFloor] > 0.0 && closed.hydrology.riverDischarge[Outlet] == 0.0 &&
               closed.hydrology.riverDischarge[OtherSill] == 0.0 && closed.hydrology.freshwaterLevel[OtherFloor] > 0.0 &&
               closed.crust.sediment[OtherFloor] > 0.0 && closed.crust.sediment[OtherSill] == 0.0 && tectonics::rockBudgetError(planet::planetRockBudgetInput(closed)) < 1e-12,
           "a filling lake intercepts sediment at the floor despite a second flood-tree outlet");

    spilling.ocean.surfaceWater += 10.0;
    spilling.hydrology.freshwaterCellM3 = {0, 0, 0, 5, 5, 0, 0};
    spilling.climate.precipitation[OutletInlet] = 4.0f;
    [&]() { auto _c = planet::planetHydrologyContext(spilling); return hydrology::erodeSurface(_c, 1.0); }();
    expect(spilling.hydrology.riverDischarge[Outlet] > 0.0 && spilling.hydrology.riverDischarge[OtherSill] == 0.0 &&
               spilling.crust.basaltSediment[Outlet] > 0.0 &&
               spilling.crust.basaltSediment[OutletFloor] > 20.0 * spilling.crust.basaltSediment[Outlet] &&
               spilling.crust.sediment[OtherFloor] > 0.0 &&
               spilling.crust.sediment[OtherSill] == 0.0 && tectonics::rockBudgetError(planet::planetRockBudgetInput(spilling)) < 1e-12,
           "actual overflow traps >95% of incoming sediment in the lake while passing fine washload");
}

void checkMeshIndependentFluvialErosion() {
    // Identical 1,000 km trunk river discretized at L5 (200 km), L6 (100 km), and L7 (50 km)
    // cell spacings with identical discharge Q and slope S must yield bedrock incision depth
    // and coastal sediment delivery agreeing within 10% across L5, L6, and L7 (W4-C2).
    const auto runSpacing = [](int landCells) {
        constexpr double ReachLengthM = 1'000'000.0;
        constexpr double BasinWidthM = 200'000.0; // fixed 2D watershed width across L5, L6, L7
        constexpr double DropM = 2000.0;
        constexpr double HeadwaterQ = 1.0e11; // m³/yr
        const double dx = ReachLengthM / double(landCells);
        const int count = landCells + 1; // cell 0 = ocean mouth, 1..landCells = river reach
        auto grid = std::make_shared<grid::IcoGrid>();
        grid->cells = count;
        grid->area.assign(size_t(count), dx * BasinWidthM);
        grid->degree.resize(size_t(count));
        grid->neighbors.resize(size_t(count));
        grid->cellEdges.resize(size_t(count));
        for (int i = 0; i < landCells; ++i) {
            const int edge = int(grid->edges.size());
            grid->edges.push_back({.left = i, .right = i + 1, .distance = dx});
            for (const int c : {i, i + 1}) {
                const int slot = grid->degree[size_t(c)]++;
                grid->neighbors[size_t(c)][size_t(slot)] = (c == i) ? (i + 1) : i;
                grid->cellEdges[size_t(c)][size_t(slot)] = edge;
            }
        }
        planet::Planet p;
        p.grid = grid;
        p.ocean.seaLevel = 0.0;
        p.ocean.surfaceWater = 1.0e16;
        p.ocean.oceanWet.assign(size_t(count), 0);
        p.ocean.oceanWet[0] = 1;
        p.topography.elevation.resize(size_t(count));
        p.topography.elevation[0] = -100.0f;
        for (int i = 1; i <= landCells; ++i) p.topography.elevation[size_t(i)] = float(DropM * double(i) / double(landCells));
        p.climate.temperature.assign(size_t(count), 290.0f);
        p.climate.precipitation.assign(size_t(count), 0.0f);
        p.climate.precipitation[size_t(landCells)] = float(HeadwaterQ / grid->area[size_t(landCells)]);
        p.crust.felsic.assign(size_t(count), 0.0);
        p.crust.basalt.assign(size_t(count), 0.0);
        p.crust.sediment.assign(size_t(count), 0.0);
        p.crust.basaltSediment.assign(size_t(count), 0.0);
        double initialBasalt = 0.0;
        for (int i = 1; i <= landCells; ++i) {
            p.crust.basalt[size_t(i)] = 5000.0 * grid->area[size_t(i)];
            initialBasalt += p.crust.basalt[size_t(i)];
        }
        p.ledger.initialBasalt = initialBasalt;
        [&]() { auto _c = planet::planetHydrologyContext(p); return hydrology::erodeSurface(_c, 1.0e6); }();
        expect(tectonics::rockBudgetError(planet::planetRockBudgetInput(p)) < 1e-12, "mesh-independent fluvial erosion conserves rock budget");
        double meanCutM = 0.0;
        for (int i = 1; i <= landCells; ++i)
            meanCutM += (5000.0 * grid->area[size_t(i)] - p.crust.basalt[size_t(i)]) / grid->area[size_t(i)];
        meanCutM /= double(landCells);
        const double deliveryFrac = p.crust.basaltSediment[0] / std::max(1.0, initialBasalt - std::accumulate(p.crust.basalt.begin(), p.crust.basalt.end(), 0.0));
        return std::pair{meanCutM, deliveryFrac};
    };
    const auto [d5, f5] = runSpacing(5);   // L5 (~200 km)
    const auto [d6, f6] = runSpacing(10);  // L6 (~100 km)
    const auto [d7, f7] = runSpacing(20);  // L7 (~50 km)
    expect(d5 > 1.0 && std::abs(d6 - d5) / d6 < 0.10 && std::abs(d7 - d6) / d7 < 0.10,
           "fluvial bedrock incision depth matches within 10% across L5, L6, and L7", d5, d7);
    expect(f5 > 0.1 && std::abs(f6 - f5) / f6 < 0.10 && std::abs(f7 - f6) / f7 < 0.10,
           "fluvial coastal sediment delivery fraction matches within 10% across L5, L6, and L7", f5, f7);

    // Thin-cover stripping must never double-count bedrock incision (bedrockCut(1 m cover) <= bedrockCut(0 m cover)),
    // and alteredCrust.residue removal must be tracked in exchange->removedM3[1].
    {
        auto makeReach = [](double coverM, bool residueOnly) {
            auto g = std::make_shared<grid::IcoGrid>();
            g->cells = 2;
            g->area = {1.0e10, 1.0e10};
            g->degree = {1, 1};
            g->neighbors = {{{1}}, {{0}}};
            g->cellEdges = {{{0}}, {{0}}};
            g->edges = {{.left = 0, .right = 1, .distance = 100'000.0}};
            planet::Planet p;
            p.grid = g;
            p.ocean.seaLevel = 0.0;
            p.ocean.surfaceWater = 1.0e16;
            p.ocean.oceanWet = {1, 0};
            p.topography.elevation = {-100.0f, 1500.0f};
            p.climate.temperature = {290.0f, 290.0f};
            p.climate.precipitation = {0.0f, 10.0f};
            p.crust.felsic = {0.0, 0.0};
            p.crust.basalt = {0.0, residueOnly ? 0.0 : 5000.0 * g->area[1]};
            p.crust.sediment = {0.0, coverM * (2550.0 / 2700.0) * g->area[1]};
            p.crust.basaltSediment = {0.0, 0.0};
            p.crust.alteredCrust.resize(2);
            if (residueOnly) p.crust.alteredCrust[1].residue = 5000.0 * g->area[1];
            p.ledger.initialFelsic = p.crust.sediment[1];
            p.ledger.initialBasalt = p.crust.basalt[1] + p.crust.alteredCrust[1].residue;
            return p;
        };
        auto bare = makeReach(0.0, false);
        auto thin = makeReach(1.0, false);
        [&]() { auto _c = planet::planetHydrologyContext(bare); return hydrology::erodeSurface(_c, 1.0e6); }();
        [&]() { auto _c = planet::planetHydrologyContext(thin); return hydrology::erodeSurface(_c, 1.0e6); }();
        const double bareCut = 5000.0 * 1.0e10 - bare.crust.basalt[1];
        const double thinCut = 5000.0 * 1.0e10 - thin.crust.basalt[1];
        expect(bareCut > 0.0 && thinCut <= bareCut && tectonics::rockBudgetError(planet::planetRockBudgetInput(thin)) < 1e-12,
               "thin alluvial cover stripping never increases bedrock incision above bare rock", thinCut / bareCut);

        auto res = makeReach(0.0, true);
        std::vector<tectonics::SurfaceExchange> ex(2);
        [&]() { auto _c = planet::planetHydrologyContext(res); return hydrology::erodeSurface(_c, 1.0e6, ex); }();
        const double resCut = 5000.0 * 1.0e10 - res.crust.alteredCrust[1].residue;
        expect(resCut > 0.0 && std::abs(ex[1].removedM3[1] - resCut) < 1e-12 * resCut && tectonics::rockBudgetError(planet::planetRockBudgetInput(res)) < 1e-12,
               "fluvial exchange tracks removed alteredCrust residue in removedM3[1]", ex[1].removedM3[1], resCut);
    }

    // Active hyperpycnal turbidity canyon incision: distinguishes bedrock (0.05x) from soft mud
    // and agrees across L5 vs L6 spacing while strictly conserving rock mass.
    {
        const auto runTurbidity = [](int slopeCells, bool mudCover) {
            constexpr double SlopeLen = 400'000.0;
            constexpr double WidthM = 200'000.0;
            const double dx = SlopeLen / double(slopeCells);
            const int count = slopeCells + 2; // 0 = high land, 1..slopeCells = marine slope, count-1 = abyss
            auto g = std::make_shared<grid::IcoGrid>();
            g->cells = count;
            g->area.assign(size_t(count), dx * WidthM);
            g->area[0] = 2.0e11; // semi-arid mountain catchment (Yellow-River-like hyperpycnal flux)
            g->degree.resize(size_t(count));
            g->neighbors.resize(size_t(count));
            g->cellEdges.resize(size_t(count));
            for (int i = 0; i < count - 1; ++i) {
                const int e = int(g->edges.size());
                g->edges.push_back({.left = i, .right = i + 1, .distance = (i == 0) ? 20'000.0 : dx});
                for (int c : {i, i + 1}) {
                    const int slot = g->degree[size_t(c)]++;
                    g->neighbors[size_t(c)][size_t(slot)] = (c == i) ? (i + 1) : i;
                    g->cellEdges[size_t(c)][size_t(slot)] = e;
                }
            }
            planet::Planet p;
            p.grid = g;
            p.ocean.seaLevel = 0.0;
            p.ocean.salinity = 35.0;
            p.ocean.surfaceWater = 1.0e18;
            p.ocean.oceanWet.assign(size_t(count), 1);
            p.ocean.oceanWet[0] = 0;
            p.topography.elevation.resize(size_t(count));
            p.topography.elevation[0] = 6000.0f;
            for (int i = 1; i <= slopeCells; ++i)
                p.topography.elevation[size_t(i)] = float(-100.0 - 4000.0 * double(i - 1) / double(slopeCells));
            p.topography.elevation[size_t(count - 1)] = -4200.0f;
            p.climate.temperature.assign(size_t(count), 290.0f);
            p.climate.precipitation.assign(size_t(count), 0.0f);
            p.climate.precipitation[0] = float(2.0e10 / g->area[0]); // hyperpycnal sediment-rich flood
            p.crust.felsic.assign(size_t(count), 0.0);
            p.crust.basalt.assign(size_t(count), 0.0);
            p.crust.sediment.assign(size_t(count), 0.0);
            p.crust.basaltSediment.assign(size_t(count), 0.0);
            p.crust.sediment[0] = 800.0 * g->area[0];
            p.crust.basalt[0] = 5000.0 * g->area[0];
            double initRock = 0.0;
            for (int i = 1; i <= slopeCells; ++i) {
                if (mudCover) p.crust.basaltSediment[size_t(i)] = 500.0 * g->area[size_t(i)];
                p.crust.basalt[size_t(i)] = 5000.0 * g->area[size_t(i)];
                initRock += p.crust.basalt[size_t(i)] + p.crust.basaltSediment[size_t(i)];
            }
            p.ledger.initialFelsic = p.crust.sediment[0];
            p.ledger.initialBasalt = p.crust.basalt[0] + initRock;
            std::vector<tectonics::SurfaceExchange> ex(static_cast<size_t>(count));
            [&]() { auto _c = planet::planetHydrologyContext(p); return hydrology::erodeSurface(_c, 1.0e6, ex); }();
            expect(tectonics::rockBudgetError(planet::planetRockBudgetInput(p)) < 1e-12, "hyperpycnal turbidity incision conserves rock mass");
            double slopeCutM = 0.0;
            for (int i = 1; i <= slopeCells; ++i) {
                const double cutVol = ex[size_t(i)].removedM3[1] + ex[size_t(i)].removedM3[3];
                slopeCutM += cutVol / g->area[size_t(i)];
            }
            return slopeCutM / double(slopeCells);
        };
        const double rockL5 = runTurbidity(2, false);
        const double rockL6 = runTurbidity(4, false);
        const double mudL6 = runTurbidity(4, true);
        expect(rockL5 > 0.01 && rockL6 > 0.01 && std::abs(rockL6 - rockL5) / std::max(rockL5, rockL6) < 0.25,
               "hyperpycnal turbidity bedrock canyon incision is mesh-independent across L5 and L6", rockL5, rockL6);
        expect(mudL6 > rockL6 * 2.0,
               "turbidity currents incise loose marine mud cover much faster than hard bedrock", mudL6, rockL6);
    }
}

void checkDeepLake() {
    auto p = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
    p.ocean.surfaceWater = 1e16;
    const geometry::Vec3 centre = p.grid->centre[0];
    const double ground = terrain::sampleTerrain(planet::planetTerrainContext(p), centre).ground;
    p.hydrology.freshwaterLevel[0] = float(ground + 150.0);
    const auto sample = terrain::sampleTerrain(planet::planetTerrainContext(p), centre);
    expect(sample.freshwaterLevel - sample.ground > 100.0, "deep standing water reaches the playable terrain query");
}

void checkHyperpycnalThresholdAndHydroClosure() {
    // 1. Single warm marine cell on L5 must not produce global land runoff exceeding
    //    available open-water potential evaporation (Budyko 1974; Peixoto & Oort 1992).
    planet::Planet dryWorld;
    dryWorld.grid = std::make_shared<grid::IcoGrid>(grid::makeIcoGrid(5));
    const auto& g = *dryWorld.grid;
    dryWorld.mantle.omega = 7.292115e-5;
    dryWorld.climate.surfaceKelvin = 300.0;
    dryWorld.state.boilingKelvin = 373.15;
    dryWorld.ocean.salinity = 35.0;
    dryWorld.ocean.seaLevel = 0.0;
    dryWorld.topography.elevation.assign(g.cells, 100.0f);
    dryWorld.ocean.oceanWet.assign(g.cells, 0);
    dryWorld.ocean.oceanMask.assign(g.cells, 0.0f);
    dryWorld.mantleTemp.assign(g.cells, 0.0f);
    dryWorld.crust.felsic.assign(g.cells, 0.0);
    dryWorld.crust.basalt.assign(g.cells, 0.0);
    dryWorld.crust.meltTime.assign(g.cells, -1.0e9f);
    dryWorld.climate.temperature.assign(g.cells, 300.0f);
    dryWorld.climate.precipitation.assign(g.cells, 0.0f);
    dryWorld.crust.geotherm.assign(g.cells, 0.03f);
    dryWorld.crust.digFloor.assign(g.cells, 10'000.0f);
    const int sea = grid::locateCell(g, {1.0, 0.0, 0.0});
    dryWorld.topography.elevation[sea] = -100.0f;
    dryWorld.ocean.oceanWet[sea] = 1;
    dryWorld.ocean.oceanMask[sea] = 1.0f;
    dryWorld.ocean.surfaceWater = 100.0 * g.area[sea];
    [&]() { auto _c = planet::planetClimateContext(dryWorld); return weather::updateMeanRain(_c); }();
    const double availEvap = double(hydrology::evaporativeDemand(dryWorld.climate.temperature[sea] - 273.15f)) * g.area[sea];
    double totalRunoff = 0.0;
    for (int i = 0; i < g.cells; ++i) {
        if (i == sea) continue;
        if (dryWorld.climate.temperature[i] > 273.15f)
            totalRunoff += double(hydrology::runoffOf(dryWorld.climate.precipitation[i], dryWorld.climate.temperature[i] - 273.15f)) * g.area[i];
    }
    expect(availEvap > 0.0 && totalRunoff <= availEvap * 1.001,
           "global land runoff from a single warm marine cell cannot exceed its open-water potential evaporation");

    // 2. Hypopycnal river mouth with dilute (1e8 m^3) sediment must NOT carve a submarine canyon
    //    (Mulder & Syvitski 1995 density criterion).
    planet::Planet margin;
    margin.grid = std::make_shared<grid::IcoGrid>(grid::makeIcoGrid(3));
    const auto& mg = *margin.grid;
    margin.climate.surfaceKelvin = 290.0;
    margin.ocean.salinity = 35.0;
    margin.ocean.seaLevel = 0.0;
    margin.topography.elevation.assign(mg.cells, -3000.0f);
    margin.ocean.oceanWet.assign(mg.cells, 1);
    margin.hydrology.freshwaterLevel.assign(mg.cells, ocean::DryWaterLevel);
    margin.climate.temperature.assign(mg.cells, 290.0f);
    margin.climate.precipitation.assign(mg.cells, 1.5f);
    margin.crust.felsic.assign(mg.cells, 0.0);
    margin.crust.basalt.assign(mg.cells, 0.0);
    margin.crust.sediment.assign(mg.cells, 0.0);
    margin.crust.basaltSediment.assign(mg.cells, 0.0);
    margin.crust.magmaShare.assign(mg.cells, 0.0f);
    const int land = 0;
    const int mouth = mg.neighbors[land][0];
    const int abyss = [&] {
        for (int k = 0; k < mg.degree[mouth]; ++k)
            if (mg.neighbors[mouth][k] != land) return mg.neighbors[mouth][k];
        return 1;
    }();
    margin.topography.elevation[land] = 500.0f;
    margin.ocean.oceanWet[land] = 0;
    margin.topography.elevation[mouth] = -100.0f;
    margin.topography.elevation[abyss] = -4000.0f;
    margin.crust.basalt[mouth] = 5000.0 * mg.area[mouth];
    // Non-underflowing hypopycnal sediment load (1e8 m^3 -> ~1e-6 kg/m^3 << 40 kg/m^3):
    // must reach mouth and settle passively without carving the submarine slope.
    margin.crust.sediment[land] = 1.0e8;
    margin.ocean.surfaceWater = 1.0e16;
    const double mouthBasaltBefore = margin.crust.basalt[mouth];
    [&]() { auto _c = planet::planetHydrologyContext(margin); return hydrology::erodeSurface(_c, 1.0e6); }();
    expect(margin.crust.sediment[mouth] > 0.0 && margin.crust.basalt[mouth] == mouthBasaltBefore,
           "hypopycnal sediment plume below density threshold settles at the mouth without carving the submarine slope");
}

void checkW6ClimateCarbonOceanAndLavaPlumes() {
    // 1. W6-C1: Budyko-Sellers Snowball Earth bistability (seaIce == 1.0, bondAlbedo ~ 0.60-0.65)
    //    and clean deglaciation via volcanic CO₂ without buried limestone neutralizing CO₂.
    {
        planet::Planet p = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
        const size_t n = size_t(p.grid->cells);
        p.time = 4.5e9;
        p.state.magmaOceanClosed = true;
        p.state.mantlePotentialKelvin = 1600.0;
        p.state.lithosphereM = 80'000.0;
        p.lid.solidLid.assign(n, 80'000.0f);
        p.crust.magmaShare.assign(n, 0.0f);
        p.topography.elevation.assign(n, -2500.0f);
        p.ocean.oceanWet.assign(n, 1);
        for (size_t i = 0; i < n; ++i) {
            if (p.grid->centre[i].x > 0.45) {
                p.topography.elevation[i] = 600.0f;
                p.ocean.oceanWet[i] = 0;
                p.crust.felsic[i] = 30'000.0 * p.grid->area[i];
            }
        }
        p.ocean.seaLevel = 0.0;
        p.ocean.surfaceWater = 1.2e18;
        p.hydrology.freshwaterVolume = 0.0;
        p.ocean.marineCellM3.assign(n, 0.0);
        p.hydrology.freshwaterCellM3.assign(n, 0.0);
        double wetA = 0.0;
        for (size_t i = 0; i < n; ++i) if (p.ocean.oceanWet[i]) wetA += p.grid->area[i];
        for (size_t i = 0; i < n; ++i) if (p.ocean.oceanWet[i]) p.ocean.marineCellM3[i] = p.ocean.surfaceWater * (p.grid->area[i] / wetA);
        p.ledger.waterInventory = p.ocean.surfaceWater;
        p.ledger.dissolvedWater = p.ledger.trappedWater = p.ledger.boundWater =
            p.ledger.slabWater = p.ledger.magmaticWater = p.ledger.iceSheetWater = p.ledger.escapedWater = 0.0;
        p.ocean.salinity = 35.0;
        p.ledger.oceanSaltKg = 35.0 * p.ocean.surfaceWater;
        p.climate.surfaceKelvin = 230.0;
        p.climate.precipitation.clear(); // synthetic fixture skips updateMeanRain (t=0 leaves magma-ocean zeros)
        p.state.co2Bar = 1.0e-5;
        p.carbon.buriedCarbonateMol = 1.0e21;
        p.carbon.carbonateMol = 0.0;
        p.carbon.mantleMol = 0.0;
        p.carbon.slabMol = 0.0;
        p.carbon.equilibratingMol = 0.0;
        p.carbon.inventoryMol = carbon::atmosphericCarbonMol(planet::planetCarbonView(p)) + p.carbon.buriedCarbonateMol;
        p.carbon.calciumInventoryMol = p.carbon.buriedCarbonateMol;
        p.carbon.silicateCalciumMol = 0.0;
        p.carbon.dissolvedCalciumMol = 0.0;
        p.carbon.dissolvedMol = 0.0;

        // Low CO₂ at cold start locks into Snowball Earth with bondAlbedo ~ 0.60-0.65, seaIce == 1.0, iceSheetWater > 0.
        stepPlanetaryState(p, 0.5e6);
        runOcean(p);
        double minIce = 1.0;
        for (size_t i = 0; i < n; ++i) if (p.ocean.oceanWet[i]) minIce = std::min(minIce, double(p.ocean.seaIce[i]));
        expect(p.climate.surfaceKelvin < 250.0 && p.state.bondAlbedo >= 0.58 && p.state.bondAlbedo <= 0.70
                   && minIce >= 0.99 && p.ledger.iceSheetWater > 0.0 && waterBudgetError(p) < 1e-12,
               "low CO2 locks into Budyko-Sellers Snowball Earth with 100% sea ice and conserved ice sheets",
               p.state.bondAlbedo, minIce);

        // Volcanic CO₂ buildup (with 1e21 mol buried limestone) must NOT be neutralized by buried limestone
        // and must cleanly deglaciate Snowball Earth once volcanic CO₂ crosses threshold (Pierrehumbert 2004).
        p.time = 3.8e9;
        p.state.co2Bar = 3.0;
        p.carbon.inventoryMol = carbon::atmosphericCarbonMol(planet::planetCarbonView(p)) + p.carbon.buriedCarbonateMol + p.carbon.dissolvedMol;
        const double co2BeforeCarbon = p.state.co2Bar;
        [&]() { auto _c = planet::planetCarbonContext(p); return carbon::stepCarbon(_c, 1.0e6, nullptr); }();
        expect(p.state.co2Bar > 0.5 * co2BeforeCarbon && p.carbon.buriedCarbonateMol == 1.0e21
                   && carbon::carbonBudgetError(planet::planetCarbonView(p)) < 1e-12 && carbon::calciumBudgetError(planet::planetCarbonView(p)) < 1e-12,
               "Snowball ice lid and buried limestone preserve volcanic CO2 buildup for deglaciation",
               p.state.co2Bar, p.carbon.buriedCarbonateMol);
        for (int s = 0; s < 5; ++s) stepPlanetaryState(p, 1.0e6);
        expect(p.climate.surfaceKelvin > 280.0 && p.state.bondAlbedo < 0.40,
               "volcanic CO2 buildup cleanly deglaciates Snowball Earth", p.climate.surfaceKelvin, p.state.bondAlbedo);

        // Once deglaciated on mature continents, buried carbonate slowly exhumes back into reactive carbonate
        // (no permanent one-way carbon trap) while strictly conserving carbon & calcium budgets.
        p.state.felsicMaturity = 1.0;
        const double buriedBefore = p.carbon.buriedCarbonateMol;
        [&]() { auto _c = planet::planetCarbonContext(p); return carbon::stepCarbon(_c, 5.0e6, nullptr); }();
        expect(p.carbon.buriedCarbonateMol < buriedBefore && p.carbon.carbonateMol > 0.0
                   && carbon::carbonBudgetError(planet::planetCarbonView(p)) < 1e-12 && carbon::calciumBudgetError(planet::planetCarbonView(p)) < 1e-12,
               "ice-free mature continents reversibly exhume buried limestone without leaking budgets",
               p.carbon.buriedCarbonateMol, p.carbon.carbonateMol);

        // Modern Earth warm branch around ~288 K must be linearly stable (perturbations from below
        // and above converge to the same warm equilibrium, no 16-bin staircase attractors).
        planet::Planet pLo = p;
        planet::Planet pHi = p;
        pLo.time = astronomy::PresentAge; pLo.state.co2Bar = 4.0e-4; pLo.climate.surfaceKelvin = 283.0;
        pHi.time = astronomy::PresentAge; pHi.state.co2Bar = 4.0e-4; pHi.climate.surfaceKelvin = 295.0;
        for (int s = 0; s < 6; ++s) {
            stepPlanetaryState(pLo, 0.5e6);
            stepPlanetaryState(pHi, 0.5e6);
        }
        expect(std::abs(pLo.climate.surfaceKelvin - pHi.climate.surfaceKelvin) < 0.5
                   && pLo.climate.surfaceKelvin > 280.0 && pLo.climate.surfaceKelvin < 305.0
                   && pLo.state.bondAlbedo >= 0.24 && pLo.state.bondAlbedo <= 0.36,
               "modern warm branch around 288 K is linearly stable with a unique warm attractor",
               pLo.climate.surfaceKelvin, pHi.climate.surfaceKelvin);
    }

    // 2. W6-C2 & W6-C3: Continental weathering < 5% dt-invariant across 0.025, 0.5, 3.5 Myr,
    //    positive runoff & weathering feedback across 10 -> 35 C, and 0.0 seafloor carbonation at tectonic death.
    {
        planet::Planet w = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
        const size_t n = size_t(w.grid->cells);
        w.state.magmaOceanClosed = true;
        w.state.boilingKelvin = 373.15;
        w.state.ridgeMagmaKm3Yr = 0.0; // tectonic death -> seafloor carbonation MUST be 0.0
        w.ocean.salinity = 35.0;
        w.ocean.seaLevel = 0.0;
        w.ocean.surfaceWater = 1.0e18;
        w.lid.solidLid.assign(n, 80'000.0f);
        w.crust.magmaShare.assign(n, 0.0f);
        w.topography.elevation.assign(n, -2000.0f);
        w.ocean.oceanWet.assign(n, 1);
        w.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);
        w.topography.macroGrad.assign(n, geometry::Vec3{0.005, 0.0, 0.0});
        for (size_t i = 0; i < n; ++i) {
            if (w.grid->centre[i].z > 0.0) {
                w.topography.elevation[i] = 800.0f;
                w.ocean.oceanWet[i] = 0;
                w.crust.felsic[i] = 30'000.0 * w.grid->area[i];
            } else {
                w.crust.basalt[i] = 7000.0 * w.grid->area[i];
            }
        }
        w.climate.surfaceKelvin = 283.15; // 10 C
        [&]() { auto _c = planet::planetClimateContext(w); return weather::updateMeanRain(_c); }();
        double runoff10 = 0.0;
        for (size_t i = 0; i < n; ++i)
            if (!w.ocean.oceanWet[i] && w.climate.temperature[i] > 273.15f)
                runoff10 += double(hydrology::runoffOf(w.climate.precipitation[i], w.climate.temperature[i] - 273.15f)) * w.grid->area[i];
        const double rate025 = carbon::weatherableCationsMol(planet::planetCarbonView(w), 40.0, 8.1, 0.025e6) / 0.025e6;
        const double rate050 = carbon::weatherableCationsMol(planet::planetCarbonView(w), 40.0, 8.1, 0.5e6) / 0.5e6;
        const double rate350 = carbon::weatherableCationsMol(planet::planetCarbonView(w), 40.0, 8.1, 3.5e6) / 3.5e6;
        expect(rate025 > 0.0 && std::abs(rate025 - rate050) / rate050 < 0.05
                   && std::abs(rate350 - rate050) / rate050 < 0.05,
               "continental weathering rate agrees within <5% across dt = 0.025, 0.5, and 3.5 Myr",
               rate025 / rate050, rate350 / rate050);

        w.climate.surfaceKelvin = 308.15; // 35 C
        [&]() { auto _c = planet::planetClimateContext(w); return weather::updateMeanRain(_c); }();
        double runoff35 = 0.0;
        for (size_t i = 0; i < n; ++i)
            if (!w.ocean.oceanWet[i] && w.climate.temperature[i] > 273.15f)
                runoff35 += double(hydrology::runoffOf(w.climate.precipitation[i], w.climate.temperature[i] - 273.15f)) * w.grid->area[i];
        const double rate35C = carbon::weatherableCationsMol(planet::planetCarbonView(w), 40.0, 8.1, 0.5e6) / 0.5e6;
        expect(runoff35 > runoff10 * 1.1 && rate35C > rate050 * 1.3,
               "warming 10 -> 35 C increases global runoff and continental silicate weathering",
               runoff35 / std::max(1.0, runoff10), rate35C / std::max(1.0, rate050));

        // Pure ocean world (#55): fresh seafloor basalt continues carbonating when ridge spreading
        // pauses (ridgeMagmaKm3Yr == 0), drops to 0.0 only once reactiveSeafloorCaMol is depleted,
        // and restarts when active spreading replenishes fresh basalt.
        w.ocean.oceanWet.assign(n, 1);
        w.topography.elevation.assign(n, -2500.0f);
        w.crust.basalt.assign(n, 7000.0 * w.grid->area[0]);
        w.crust.felsic.assign(n, 0.0);
        const double freshPausedSeafloor = carbon::weatherableCationsMol(planet::planetCarbonView(w), 40.0, 7.5, 1.0e6);
        w.carbon.reactiveSeafloorCaMol = 0.0;
        const double exhaustedSeafloor = carbon::weatherableCationsMol(planet::planetCarbonView(w), 40.0, 7.5, 1.0e6);
        w.state.ridgeMagmaKm3Yr = 21.0;
        const double replenishedSeafloor = carbon::weatherableCationsMol(planet::planetCarbonView(w), 40.0, 7.5, 1.0e6);
        expect(freshPausedSeafloor > 1.0e17 && exhaustedSeafloor == 0.0 && replenishedSeafloor > 0.0,
               "fresh seafloor basalt carbonates when spreading pauses, stops when depleted, and restarts with spreading",
               freshPausedSeafloor, replenishedSeafloor);

        // Real-gas CO2 basalt solubility stays strictly monotonic past 0.53 GPa, and calcite Ksp
        // continues retrograde above 90 C.
        expect(petrology::basaltCarbonCapacityMolPerKg(2.0e9) > petrology::basaltCarbonCapacityMolPerKg(1.0e9)
                   && petrology::basaltCarbonCapacityMolPerKg(1.0e9) > petrology::basaltCarbonCapacityMolPerKg(0.5e9),
               "real-gas CO2 basalt solubility increases monotonically past 0.53 GPa");
        const auto eq90 = carbon::oceanCarbonEquilibrium(1.0e20, 363.15, 35.0, 0.0, 0.0);
        const auto eq150 = carbon::oceanCarbonEquilibrium(1.0e20, 423.15, 35.0, 0.0, 0.0);
        expect(eq150.calciteSolubility < eq90.calciteSolubility,
               "calcite solubility stays retrograde above 90 C", eq150.calciteSolubility, eq90.calciteSolubility);
    }

    // 3. W6-H1: Evaporating 90% of ocean volume concentrates conserved salinity by ~10x.
    {
        planet::Planet s = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
        s.time = 4.5e9;
        s.state.magmaOceanClosed = true;
        s.state.mantlePotentialKelvin = 1600.0;
        s.state.heatPipeFlux = 0.0;
        s.lid.solidLid.assign(size_t(s.grid->cells), 70'000.0f);
        s.crust.magmaShare.assign(size_t(s.grid->cells), 0.0f);
        s.ocean.surfaceWater = 1.0e18;
        s.hydrology.freshwaterVolume = 0.0;
        s.ledger.waterInventory = 1.0e18;
        s.ledger.dissolvedWater = s.ledger.trappedWater = s.ledger.boundWater =
            s.ledger.slabWater = s.ledger.magmaticWater = s.ledger.iceSheetWater = s.ledger.escapedWater = 0.0;
        s.ocean.salinity = 20.0;
        s.ledger.oceanSaltKg = 20.0 * s.ocean.surfaceWater;
        // Evaporate & lose 90% of ocean (surfaceWater -> 10%): conserved oceanSaltKg concentrates salinity by ~10x (~200 kg/m³).
        s.ocean.surfaceWater = 0.1e18;
        s.ledger.escapedWater = 0.9e18;
        s.climate.surfaceKelvin = 290.0;
        s.state.co2Bar = 0.01;
        stepPlanetaryState(s, 100.0); // short step so salt mass is conserved while salinity updates
        expect(s.ocean.salinity > 180.0 && s.ocean.salinity < 220.0,
               "evaporating 90% of ocean volume concentrates conserved salinity by ~10x", s.ocean.salinity);
    }

    // 4. Lava-pool ocean SST plume heats adjacent ocean cell and melts local sea ice.
    {
        planet::Planet lavaSea = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
        const size_t n = size_t(lavaSea.grid->cells);
        lavaSea.ocean.surfaceWater = 1.0e18;
        lavaSea.climate.surfaceKelvin = 266.0;
        lavaSea.state.boilingKelvin = 373.15;
        lavaSea.ocean.salinity = 35.0;
        lavaSea.ocean.seaLevel = 0.0;
        lavaSea.mantle.omega = 7.292115e-5;
        lavaSea.topography.elevation.assign(n, -2000.0f);
        lavaSea.ocean.oceanWet.assign(n, 1);
        lavaSea.crust.magmaShare.assign(n, 0.0f);
        lavaSea.crust.magmaticCrust.assign(n, tectonics::MagmaticCrust{});
        lavaSea.climate.precipitation.assign(n, 1.0f);
        size_t hotCell = 0;
        for (size_t i = 1; i < n; ++i)
            if (std::abs(lavaSea.grid->centre[i].z) > std::abs(lavaSea.grid->centre[hotCell].z)) hotCell = i;
        planet::Planet coldSea = lavaSea;
        runOcean(coldSea);
        lavaSea.crust.magmaticCrust[hotCell].lava.volume = 30.0 * lavaSea.grid->area[hotCell];
        runOcean(lavaSea);
        expect(lavaSea.ocean.seaSurfaceTemp[hotCell] > coldSea.ocean.seaSurfaceTemp[hotCell] + 5.0f
                   && coldSea.ocean.seaIce[hotCell] > 0.5f && lavaSea.ocean.seaIce[hotCell] == 0.0f,
               "active lava pool generates a localized warm ocean SST plume and melts local sea ice",
               lavaSea.ocean.seaSurfaceTemp[hotCell], coldSea.ocean.seaSurfaceTemp[hotCell]);
    }
}

void checkTrack1FluvialLowlandsAndDeltas() {
    // 1. dt-invariant active alluvial cover: a downstream coastal plain below a steep eroding
    //    mountain continues incising bedrock cleanly on a 10 Myr step instead of freezing to
    //    exposure ~ 0 under multi-Myr cumulative incoming sediment load.
    {
        auto makeChain = [] {
            auto g = std::make_shared<grid::IcoGrid>();
            g->cells = 3; // 0 = ocean, 1 = coastal plain (500 m), 2 = mountain (3500 m)
            g->area = {1.0e11, 1.0e11, 1.0e11};
            g->degree = {1, 2, 1};
            g->neighbors = {{{1}}, {{0, 2}}, {{1}}};
            g->cellEdges = {{{0}}, {{0, 1}}, {{1}}};
            g->edges = {{.left = 0, .right = 1, .distance = 300'000.0},
                        {.left = 1, .right = 2, .distance = 300'000.0}};
            planet::Planet p;
            p.grid = g;
            p.ocean.seaLevel = 0.0;
            p.ocean.surfaceWater = 1.0e16;
            p.ocean.salinity = 35.0;
            p.ocean.oceanWet = {1, 0, 0};
            p.topography.elevation = {-100.0f, 500.0f, 3500.0f};
            p.climate.temperature = {290.0f, 290.0f, 285.0f};
            p.climate.precipitation = {0.0f, 0.8f, 1.5f};
            p.crust.felsic = {0.0, 25'000.0 * g->area[1], 45'000.0 * g->area[2]};
            p.crust.basalt = {0.0, 0.0, 0.0};
            p.crust.sediment = {0.0, 0.0, 0.0};
            p.crust.basaltSediment = {0.0, 0.0, 0.0};
            p.ledger.initialFelsic = p.crust.felsic[1] + p.crust.felsic[2];
            return p;
        };
        auto pShort = makeChain();
        auto pLong = makeChain();
        [&]() { auto _c = planet::planetHydrologyContext(pShort); return hydrology::erodeSurface(_c, 1.0e6); }();
        [&]() { auto _c = planet::planetHydrologyContext(pLong); return hydrology::erodeSurface(_c, 10.0e6); }();
        const double cutShortM = (25'000.0 * 1.0e11 - pShort.crust.felsic[1]) / 1.0e11;
        const double cutLongM = (25'000.0 * 1.0e11 - pLong.crust.felsic[1]) / 1.0e11;
        expect(cutShortM > 1.0 && cutLongM > 2.0 * cutShortM && cutLongM <= 2.0 * 500.0 + 1.0e-6 &&
                   tectonics::rockBudgetError(planet::planetRockBudgetInput(pShort)) < 1e-12 && tectonics::rockBudgetError(planet::planetRockBudgetInput(pLong)) < 1e-12,
               "dt-invariant alluvial cover keeps downstream coastal bedrock incising within the 2*drop cap",
               cutShortM, cutLongM);
    }

    // 2. Endorheic sink ring-spreading: excess >300 m deposition in a closed basin floor spreads
    //    only onto basin-floor neighbors below the horizontal fill level (never uphill onto high rims).
    {
        auto g = std::make_shared<grid::IcoGrid>();
        // 0 = sink floor (100 m), 1..2 = adjacent low basin floor (150 m),
        // 3 = wet eroding highland feeder (3000 m), 4 = dry high mountain rim (3000 m)
        g->cells = 5;
        g->area = {1.0e10, 1.0e10, 1.0e10, 1.0e10, 1.0e10};
        g->degree = {4, 1, 1, 1, 1};
        g->neighbors = {{{1, 2, 3, 4}}, {{0}}, {{0}}, {{0}}, {{0}}};
        g->cellEdges = {{{0, 1, 2, 3}}, {{0}}, {{1}}, {{2}}, {{3}}};
        g->edges = {{.left = 0, .right = 1, .distance = 100'000.0},
                    {.left = 0, .right = 2, .distance = 100'000.0},
                    {.left = 0, .right = 3, .distance = 100'000.0},
                    {.left = 0, .right = 4, .distance = 100'000.0}};
        planet::Planet p;
        p.grid = g;
        p.ocean.seaLevel = -5000.0;
        p.ocean.surfaceWater = 1.0e11;
        p.hydrology.freshwaterVolume = 1.0e11;
        p.ocean.oceanWet = {0, 0, 0, 0, 0};
        p.topography.elevation = {100.0f, 150.0f, 150.0f, 3000.0f, 3000.0f};
        p.hydrology.freshwaterLevel = {110.0, ocean::DryWaterLevel, ocean::DryWaterLevel, ocean::DryWaterLevel, ocean::DryWaterLevel};
        p.hydrology.freshwaterCellM3 = {1.0e11, 0.0, 0.0, 0.0, 0.0};
        p.climate.temperature = {290.0f, 289.0f, 289.0f, 275.0f, 275.0f};
        p.climate.precipitation = {0.0f, 0.0f, 0.0f, 4.0f, 0.0f};
        p.crust.felsic = {20'000.0 * 1.0e10, 20'000.0 * 1.0e10, 20'000.0 * 1.0e10,
                    40'000.0 * 1.0e10, 40'000.0 * 1.0e10};
        p.crust.basalt = {0.0, 0.0, 0.0, 0.0, 0.0};
        p.crust.sediment = {0.0, 0.0, 0.0, 0.0, 0.0};
        p.crust.basaltSediment = {0.0, 0.0, 0.0, 0.0, 0.0};
        p.ledger.initialFelsic = std::accumulate(p.crust.felsic.begin(), p.crust.felsic.end(), 0.0);
        std::vector<tectonics::SurfaceExchange> ex(5);
        [&]() { auto _c = planet::planetHydrologyContext(p); return hydrology::erodeSurface(_c, 5.0e6, ex); }();
        double depSum = 0.0, remSum = 0.0;
        for (const auto& cellEx : ex) {
            depSum += cellEx.depositedM3[0];
            remSum += cellEx.removedM3[0];
        }
        expect(p.crust.sediment[0] > p.crust.sediment[1] && p.crust.sediment[1] > 0.0 && p.crust.sediment[2] > 0.0 &&
                   p.crust.sediment[4] == 0.0 &&
                   std::abs(depSum - remSum) <= 1.0e-11 * std::max(1.0, remSum) && tectonics::rockBudgetError(planet::planetRockBudgetInput(p)) < 1e-12,
               "overfilled endorheic sink spreads alluvial fill onto low basin neighbors only, never uphill onto high rims",
               p.crust.sediment[0] / 1.0e10, p.crust.sediment[4] / 1.0e10);
    }

    // 3. Hypopycnal coastal delta progradation: excess shelf-mouth sediment progrades seaward
    //    onto the deeper outer shelf instead of stacking into a single-cell mud tower.
    {
        auto g = std::make_shared<grid::IcoGrid>();
        g->cells = 3; // 0 = deep outer shelf (-1200 m), 1 = shallow mouth (-30 m), 2 = steep land (2500 m)
        g->area = {1.0e10, 1.0e10, 1.0e10};
        g->degree = {1, 2, 1};
        g->neighbors = {{{1}}, {{0, 2}}, {{1}}};
        g->cellEdges = {{{0}}, {{0, 1}}, {{1}}};
        g->edges = {{.left = 0, .right = 1, .distance = 100'000.0},
                    {.left = 1, .right = 2, .distance = 100'000.0}};
        planet::Planet p;
        p.grid = g;
        p.ocean.seaLevel = 0.0;
        p.ocean.surfaceWater = 1.0e16;
        p.ocean.salinity = 35.0; // high seawater deficit keeps plume hypopycnal at moderate concentration
        p.ocean.oceanWet = {1, 1, 0};
        p.topography.elevation = {-1200.0f, -30.0f, 2500.0f};
        p.climate.temperature = {290.0f, 290.0f, 285.0f};
        p.climate.precipitation = {0.0f, 0.0f, 4.0f};
        p.crust.felsic = {0.0, 0.0, 40'000.0 * 1.0e10};
        p.crust.basalt = {0.0, 0.0, 0.0};
        p.crust.sediment = {0.0, 0.0, 0.0};
        p.crust.basaltSediment = {0.0, 0.0, 0.0};
        p.ledger.initialFelsic = p.crust.felsic[2];
        std::vector<tectonics::SurfaceExchange> ex(3);
        [&]() { auto _c = planet::planetHydrologyContext(p); return hydrology::erodeSurface(_c, 5.0e6, ex); }();
        double depSum = 0.0, remSum = 0.0;
        for (const auto& cellEx : ex) {
            depSum += cellEx.depositedM3[0];
            remSum += cellEx.removedM3[0];
        }
        expect(p.crust.sediment[1] > 0.0 && p.crust.sediment[0] > 0.0 &&
                   std::abs(depSum - remSum) <= 1.0e-11 * std::max(1.0, remSum) && tectonics::rockBudgetError(planet::planetRockBudgetInput(p)) < 1e-12,
               "hypopycnal coastal delta progrades excess sediment seaward with exact mass conservation",
               p.crust.sediment[1] / 1.0e10, p.crust.sediment[0] / 1.0e10);
    }

    // 4. Mulder & Syvitski (1995) Table 1 & §5 hypopycnal vs flood-peak hyperpycnal partition:
    //    rivers whose annual-mean concentration is below critical (~41 kg/m³) but whose 10x flood
    //    peaks exceed it deposit the bulk (>85%) hypopycnally onto the coastal shelf while sending
    //    only the flood-peak share down the submarine slope into deep-sea turbidite fans.
    {
        auto g = std::make_shared<grid::IcoGrid>();
        g->cells = 4; // 0 = abyssal (-2500 m), 1 = slope (-1600 m), 2 = deep shelf mouth (-900 m), 3 = highland (3500 m)
        g->area = {1.0e10, 1.0e10, 1.0e10, 1.0e10};
        g->degree = {1, 2, 2, 1};
        g->neighbors = {{{1}}, {{0, 2}}, {{1, 3}}, {{2}}};
        g->cellEdges = {{{0}}, {{0, 1}}, {{1, 2}}, {{2}}};
        g->edges = {{.left = 0, .right = 1, .distance = 100'000.0},
                    {.left = 1, .right = 2, .distance = 100'000.0},
                    {.left = 2, .right = 3, .distance = 100'000.0}};
        planet::Planet p;
        p.grid = g;
        p.ocean.seaLevel = 0.0;
        p.ocean.surfaceWater = 1.0e16;
        p.ocean.salinity = 35.0;
        p.ocean.oceanWet = {1, 1, 1, 0};
        p.topography.elevation = {-2500.0f, -1600.0f, -900.0f, 3500.0f};
        p.climate.temperature = {290.0f, 290.0f, 290.0f, 285.0f};
        p.climate.precipitation = {0.0f, 0.0f, 0.0f, 1.1f};
        p.crust.felsic = {0.0, 0.0, 0.0, 40'000.0 * 1.0e10};
        p.crust.basalt = {0.0, 0.0, 0.0, 0.0};
        p.crust.sediment = {0.0, 0.0, 0.0, 0.0};
        p.crust.basaltSediment = {0.0, 0.0, 0.0, 0.0};
        p.ledger.initialFelsic = p.crust.felsic[3];
        [&]() { auto _c = planet::planetHydrologyContext(p); return hydrology::erodeSurface(_c, 1.0e6); }();
        const double marineDep = p.crust.sediment[0] + p.crust.sediment[1] + p.crust.sediment[2];
        const double deepDep = p.crust.sediment[0] + p.crust.sediment[1];
        expect(marineDep > 0.0 && p.crust.sediment[2] > 0.85 * marineDep && deepDep > 0.0 && deepDep < 0.15 * marineDep &&
                   tectonics::rockBudgetError(planet::planetRockBudgetInput(p)) < 1e-12,
               "flood-only-hyperpycnal rivers deposit >85% hypopycnally on the shelf and route only the flood share to deep fans",
               p.crust.sediment[2] / std::max(1.0, marineDep), deepDep / std::max(1.0, marineDep));

        // 5. Hypersaline brine mouth (>213 g/kg salinity where seawater deficit exceeds Bagnold's
        //    250 kg/m³ auto-suspension cap): high-load rivers must stay hypopycnal and conserve
        //    100% of rock mass rather than silently dropping sediment when excessDensity <= 0.
        auto brine = p;
        brine.ocean.salinity = 260.0;
        brine.topography.elevation = {-2500.0f, -1600.0f, -900.0f, 3500.0f};
        brine.climate.precipitation = {0.0f, 0.0f, 0.0f, 0.65f};
        brine.crust.felsic = {0.0, 0.0, 0.0, 40'000.0 * 1.0e10};
        brine.crust.sediment = {0.0, 0.0, 0.0, 0.0};
        brine.crust.basaltSediment = {0.0, 0.0, 0.0, 0.0};
        brine.ledger.initialFelsic = brine.crust.felsic[3];
        [&]() { auto _c = planet::planetHydrologyContext(brine); return hydrology::erodeSurface(_c, 1.0e6); }();
        const double brineDep = brine.crust.sediment[0] + brine.crust.sediment[1] + brine.crust.sediment[2];
        expect(brineDep > 0.0 && brine.crust.sediment[2] > 0.0 && tectonics::rockBudgetError(planet::planetRockBudgetInput(brine)) < 1e-12,
               "hypersaline brine river mouths stay hypopycnal and conserve 100% of rock mass",
               brineDep, tectonics::rockBudgetError(planet::planetRockBudgetInput(brine)));

        // 6. Continuous hyperpycnal flood-duty transition across meanConc == critConc (no 10x step
        //    jump) and no same-step canyon cannibalization of freshly deposited hypopycnal shelf mud.
        auto deepFractionForSalinity = [&](double salinity) {
            auto c = p;
            c.ocean.salinity = salinity;
            c.topography.elevation = {-2500.0f, -1600.0f, -900.0f, 3500.0f};
            c.climate.precipitation = {0.0f, 0.0f, 0.0f, 0.45f};
            c.crust.felsic = {0.0, 0.0, 0.0, 40'000.0 * 1.0e10};
            c.crust.sediment = {0.0, 0.0, 0.0, 0.0};
            c.crust.basaltSediment = {0.0, 0.0, 0.0, 0.0};
            c.ledger.initialFelsic = c.crust.felsic[3];
            [&]() { auto _c = planet::planetHydrologyContext(c); return hydrology::erodeSurface(_c, 1.0e6); }();
            const double tot = c.crust.sediment[0] + c.crust.sediment[1] + c.crust.sediment[2];
            return tot > 0.0 ? (c.crust.sediment[0] + c.crust.sediment[1]) / tot : 0.0;
        };
        // Sweep salinity in fine 1 g/kg steps across the critical density threshold; deep share
        // must vary smoothly without a 10x step jump at meanConc == critConc.
        double prevDeep = deepFractionForSalinity(4.0);
        double maxJump = 0.0;
        for (double sal = 5.0; sal <= 50.0; sal += 1.0) {
            const double curDeep = deepFractionForSalinity(sal);
            maxJump = std::max(maxJump, std::abs(curDeep - prevDeep));
            prevDeep = curDeep;
        }
        expect(maxJump < 0.25,
               "hyperpycnal flood-duty share transitions continuously across critical concentration without a 10x jump",
               maxJump);
    }
}

void checkGlacialBuzzsawAndHillslopeDiffusion() {
    // 1. Frozen alpine peak (< 0 C, zero liquid runoff) actively erodes via temperate glacial
    //    quarrying ("glacial buzzsaw"; Hallet et al. 1996; Egholm et al. 2009) + nonlinear
    //    hillslope mass wasting (Roering et al. 1999), delivering sediment downslope while
    //    conserving rock mass and bound crustal water to < 1e-13.
    {
        auto g = std::make_shared<grid::IcoGrid>();
        g->cells = 3; // 0 = warm ocean, 1 = proglacial valley, 2 = frozen alpine peak
        g->area = {1.25e10, 1.25e10, 1.25e10};
        g->degree = {1, 2, 1};
        g->neighbors = {{{1}}, {{0, 2}}, {{1}}};
        g->cellEdges = {{{0}}, {{0, 1}}, {{1}}};
        g->edges = {{.left = 0, .right = 1, .length = 64'600.0, .distance = 112'000.0},
                    {.left = 1, .right = 2, .length = 64'600.0, .distance = 112'000.0}};
        planet::Planet p;
        p.grid = g;
        p.ocean.seaLevel = 0.0;
        p.ocean.salinity = 35.0;
        p.ocean.surfaceWater = 1.0e16;
        p.ocean.oceanWet = {1, 0, 0};
        p.topography.elevation = {-200.0f, 900.0f, 4100.0f};
        p.climate.temperature = {288.0f, 281.0f, 265.0f}; // peak at -8 C (sub-freezing!)
        p.climate.precipitation = {0.0f, 1.0f, 1.5f};
        p.crust.basement = {petrology::Basement::Oceanic, petrology::Basement::Orogen, petrology::Basement::Orogen};
        p.crust.felsic = {0.0, 25'000.0 * g->area[1], 40'000.0 * g->area[2]};
        p.crust.basalt = {0.0, 5'000.0 * g->area[1], 5'000.0 * g->area[2]};
        p.crust.sediment = {0.0, 0.0, 0.0};
        p.crust.basaltSediment = {0.0, 0.0, 0.0};
        p.crust.alteredCrust.resize(3);
        p.crust.alteredCrust[2].shallowWater = 5.0 * g->area[2];
        p.ledger.boundWater = p.crust.alteredCrust[2].shallowWater;
        p.ledger.waterInventory = p.ocean.surfaceWater + p.ledger.boundWater;
        p.ledger.initialFelsic = p.crust.felsic[1] + p.crust.felsic[2];
        p.ledger.initialBasalt = p.crust.basalt[1] + p.crust.basalt[2];
        std::vector<tectonics::SurfaceExchange> ex(3);
        [&]() { auto _c = planet::planetHydrologyContext(p); return hydrology::erodeSurface(_c, 2.0e6, ex); }();
        const double peakCutM = (40'000.0 * g->area[2] - p.crust.felsic[2]) / g->area[2];
        const double downslopeSed = p.crust.sediment[0] + p.crust.sediment[1];
        double depSum = 0.0, remSum = 0.0;
        for (const auto& cellEx : ex) {
            depSum += cellEx.depositedM3[0];
            remSum += cellEx.removedM3[0];
        }
        // Closed basal heat balance (#47, Paterson 1994) + lapse-cooled ice-dome top yields ~214 m
        // combined glacial-buzzsaw & hillslope erosion over 2 Myr (~0.11 mm/yr) at -8 C bed.
        expect(p.hydrology.riverDischarge[2] == 0.0f && peakCutM > 150.0 && downslopeSed > 0.0 &&
                   std::abs(depSum - remSum) <= 1.0e-12 * std::max(1.0, remSum) &&
                   tectonics::rockBudgetError(planet::planetRockBudgetInput(p)) < 1.0e-13 && waterBudgetError(p) < 1.0e-13,
               "frozen alpine peaks erode via glacial buzzsaw and hillslope diffusion with exact rock/water conservation",
               peakCutM, tectonics::rockBudgetError(planet::planetRockBudgetInput(p)));

        // 2. Flat cold polar craton (-33 C, low slope 0.001) remains protected (< 50 m cut over 10 Myr).
        planet::Planet polar = p;
        polar.topography.elevation = {-200.0f, 100.0f, 220.0f};
        polar.climate.temperature = {285.0f, 245.0f, 240.0f};
        polar.climate.precipitation = {0.0f, 0.3f, 0.3f};
        polar.crust.basement = {petrology::Basement::Oceanic, petrology::Basement::Craton, petrology::Basement::Craton};
        polar.crust.felsic = {0.0, 35'000.0 * g->area[1], 35'000.0 * g->area[2]};
        polar.crust.basalt = {0.0, 5'000.0 * g->area[1], 5'000.0 * g->area[2]};
        polar.crust.sediment = {0.0, 0.0, 0.0};
        polar.crust.basaltSediment = {0.0, 0.0, 0.0};
        polar.crust.alteredCrust.assign(3, {});
        polar.ledger.boundWater = 0.0;
        polar.ledger.waterInventory = polar.ocean.surfaceWater;
        polar.ledger.initialFelsic = polar.crust.felsic[1] + polar.crust.felsic[2];
        polar.ledger.initialBasalt = polar.crust.basalt[1] + polar.crust.basalt[2];
        [&]() { auto _c = planet::planetHydrologyContext(polar); return hydrology::erodeSurface(_c, 10.0e6); }();
        const double polarCutM = (35'000.0 * g->area[2] - polar.crust.felsic[2]) / g->area[2];
        expect(polarCutM < 50.0 && (peakCutM / 2.0) > 20.0 * (polarCutM / 10.0) &&
                   tectonics::rockBudgetError(planet::planetRockBudgetInput(polar)) < 1.0e-13,
               "flat cold polar cratons remain protected relative to steep temperate alpine peaks",
               polarCutM, peakCutM);

        // 3. Hyper-arid steep 1-cell spire (zero precipitation, slope 0.04) diffuses via nonlinear
        //    Roering hillslope mass wasting while conserving bedrock & bound water to < 1e-13.
        planet::Planet drySpire;
        drySpire.grid = g;
        drySpire.ocean.seaLevel = 0.0;
        drySpire.ocean.surfaceWater = 1.0e16;
        drySpire.ocean.oceanWet = {1, 0, 0};
        drySpire.topography.elevation = {-200.0f, 200.0f, 4700.0f};
        drySpire.climate.temperature = {290.0f, 290.0f, 290.0f};
        drySpire.climate.precipitation = {0.0f, 0.0f, 0.0f};
        drySpire.crust.felsic = {0.0, 0.0, 0.0};
        drySpire.crust.basalt = {0.0, 10'000.0 * g->area[1], 20'000.0 * g->area[2]};
        drySpire.crust.sediment = {0.0, 0.0, 0.0};
        drySpire.crust.basaltSediment = {0.0, 0.0, 0.0};
        drySpire.crust.alteredCrust.resize(3);
        drySpire.crust.alteredCrust[2].shallowWater = 20.0 * g->area[2];
        drySpire.ledger.boundWater = drySpire.crust.alteredCrust[2].shallowWater;
        drySpire.ledger.waterInventory = drySpire.ocean.surfaceWater + drySpire.ledger.boundWater;
        drySpire.ledger.initialFelsic = 0.0;
        drySpire.ledger.initialBasalt = drySpire.crust.basalt[1] + drySpire.crust.basalt[2];
        [&]() { auto _c = planet::planetHydrologyContext(drySpire); return hydrology::erodeSurface(_c, 5.0e6); }();
        const double spireCutM = (20'000.0 * g->area[2] - drySpire.crust.basalt[2]) / g->area[2];
        expect(spireCutM > 500.0 && drySpire.crust.basaltSediment[1] > 0.0 &&
                   drySpire.crust.alteredCrust[2].shallowWater < 20.0 * g->area[2] &&
                   tectonics::rockBudgetError(planet::planetRockBudgetInput(drySpire)) < 1.0e-13 && waterBudgetError(drySpire) < 1.0e-13,
               "hyper-arid steep 1-cell spires shed talus via nonlinear hillslope diffusion with exact rock/water conservation",
               spireCutM, waterBudgetError(drySpire));
    }
}

void checkWave2WeatheringAlbedoSaltAndCarbon() {
    // 1. Issue #55: Reactive seafloor basalt reservoir decouples marine CO₂ drawdown from
    //    instantaneous ridgeMagmaKm3Yr, saturates smoothly as reactive stock depletes,
    //    replenishes with spreading, recycles on subduction, and conserves C/Ca < 1e-12.
    {
        planet::Planet p = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
        const size_t n = size_t(p.grid->cells);
        p.time = 4.5e9;
        p.state.magmaOceanClosed = true;
        p.state.boilingKelvin = 373.15;
        p.state.ridgeMagmaKm3Yr = 0.0; // spreading paused!
        p.state.felsicMaturity = 0.0;
        p.climate.surfaceKelvin = 305.0;
        p.ocean.salinity = 35.0;
        p.ocean.seaLevel = 0.0;
        p.ocean.surfaceWater = 1.3e18;
        p.hydrology.freshwaterVolume = 0.0;
        p.ledger.waterInventory = p.ocean.surfaceWater;
        p.ledger.dissolvedWater = p.ledger.trappedWater = p.ledger.boundWater =
            p.ledger.slabWater = p.ledger.magmaticWater = p.ledger.iceSheetWater = p.ledger.escapedWater = 0.0;
        p.lid.solidLid.assign(n, 70'000.0f);
        p.crust.magmaShare.assign(n, 0.0f);
        p.topography.elevation.assign(n, -2500.0f);
        p.ocean.oceanWet.assign(n, 1);
        p.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);
        p.ocean.marinePoolLevel.assign(n, ocean::DryWaterLevel);
        p.climate.temperature.assign(n, 305.0f);
        p.climate.precipitation.assign(n, 0.0f);
        p.crust.felsic.assign(n, 0.0);
        p.crust.sediment.assign(n, 0.0);
        p.crust.basaltSediment.assign(n, 0.0);
        p.crust.basalt.resize(n);
        for (size_t i = 0; i < n; ++i) p.crust.basalt[i] = 7000.0 * p.grid->area[i];
        p.state.co2Bar = 5.0;
        p.carbon.dissolvedMol = 0.0;
        p.carbon.carbonateMol = 0.0;
        p.carbon.buriedCarbonateMol = 0.0;
        p.carbon.slabMol = 0.0;
        p.carbon.dissolvedCalciumMol = 0.0;
        p.carbon.mantleMol = 1.0e22;
        p.carbon.inventoryMol = carbon::atmosphericCarbonMol(planet::planetCarbonView(p)) + p.carbon.mantleMol;
        p.carbon.silicateCalciumMol = 1.0e23;
        p.carbon.calciumInventoryMol = p.carbon.silicateCalciumMol;
        // Start with a modest finite reactive basalt layer (2.0e20 mol) to verify smooth saturation.
        p.carbon.reactiveSeafloorCaMol = 2.0e20;

        // First equilibrate air-sea CO2 at dt = 0, then step with ridgeMagmaKm3Yr == 0.
        [&]() { auto _c = planet::planetCarbonContext(p); return carbon::stepCarbon(_c, 0.0, nullptr); }();
        const double co2Start = p.state.co2Bar;
        const double reactiveStart = p.carbon.reactiveSeafloorCaMol;
        [&]() { auto _c = planet::planetCarbonContext(p); return carbon::stepCarbon(_c, 10.0e6, nullptr); }();
        const double drawdown1 = co2Start - p.state.co2Bar;
        const double reactiveAfter1 = p.carbon.reactiveSeafloorCaMol;
        expect(drawdown1 > 0.05 && reactiveAfter1 < reactiveStart && reactiveAfter1 > 0.0
                   && carbon::carbonBudgetError(planet::planetCarbonView(p)) < 1e-12 && carbon::calciumBudgetError(planet::planetCarbonView(p)) < 1e-12,
               "fresh basaltic seafloor draws down CO2 even with ridgeMagmaKm3Yr == 0",
               drawdown1, reactiveAfter1);

        // Repeated steps smoothly saturate without jumping abruptly to zero.
        const double co2Mid = p.state.co2Bar;
        [&]() { auto _c = planet::planetCarbonContext(p); return carbon::stepCarbon(_c, 10.0e6, nullptr); }();
        const double drawdown2 = co2Mid - p.state.co2Bar;
        expect(drawdown2 > 0.0 && drawdown2 < drawdown1 && p.carbon.reactiveSeafloorCaMol < reactiveAfter1
                   && carbon::carbonBudgetError(planet::planetCarbonView(p)) < 1e-12 && carbon::calciumBudgetError(planet::planetCarbonView(p)) < 1e-12,
               "seafloor carbonation saturates smoothly as reactive basalt stock depletes",
               drawdown1, drawdown2);

        // Verify analytical saturation limit on a small stock: never exceeds reactiveSeafloorCaMol.
        planet::Planet sat = p;
        sat.carbon.reactiveSeafloorCaMol = 1.0e18;
        const double wHuge = carbon::weatherableCationsMol(planet::planetCarbonView(sat), 400.0, 6.5, 1.0e9);
        expect(wHuge > 0.99e18 && wHuge <= 1.0e18 + 1.0e6,
               "paused-ridge seafloor weathering smoothly saturates at the finite reactive basalt stock",
               wHuge, 1.0e18);

        // Resuming ridge spreading replenishes reactiveSeafloorCaMol and subduction recycles it conservatively.
        p.carbon.reactiveSeafloorCaMol = 0.0;
        p.state.ridgeMagmaKm3Yr = 21.0;
        [&]() { auto _c = planet::planetCarbonContext(p); return carbon::stepCarbon(_c, 5.0e6, nullptr); }();
        const double replenished = p.carbon.reactiveSeafloorCaMol;
        expect(replenished > 0.0 && carbon::carbonBudgetError(planet::planetCarbonView(p)) < 1e-12 && carbon::calciumBudgetError(planet::planetCarbonView(p)) < 1e-12,
               "active ridge spreading replenishes depleted reactive seafloor basalt stock",
               replenished, carbon::calciumBudgetError(planet::planetCarbonView(p)));
        [&]() { auto _c = planet::planetCarbonContext(p); return carbon::stepSlabCarbon(_c, 0.25, 0.5); }();
        expect(std::abs(p.carbon.reactiveSeafloorCaMol - 0.75 * replenished) <= 1.0e-12 * replenished
                   && carbon::carbonBudgetError(planet::planetCarbonView(p)) < 1e-12 && carbon::calciumBudgetError(planet::planetCarbonView(p)) < 1e-12,
               "subduction recycles reactive seafloor basalt proportionally while conserving C and Ca",
               p.carbon.reactiveSeafloorCaMol, 0.75 * replenished);
    }

    // 2. Issue #58-1: Adding water exclusively to the solid mantle (or bound crust) on a bone-dry
    //    world leaves planetary albedo and surface temperature bit-identically unchanged.
    {
        auto makeDryWorld = [] {
            planet::Planet d = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
            const size_t n = size_t(d.grid->cells);
            d.time = 4.5e9;
            d.state.magmaOceanClosed = true;
            d.state.mantlePotentialKelvin = 1600.0;
            d.state.equilibratingMeltKgM2 = 0.0;
            d.state.lithosphereM = 85'000.0;
            d.state.co2Bar = 4.0e-4;
            d.state.oxygenBar = 0.0;
            d.state.heatPipeFlux = 0.0;
            d.state.magmaExtractionFlux = 0.0;
            d.state.volcanicExtrusionKgM2s = 0.0;
            d.lid.solidLid.assign(n, 85'000.0f);
            d.crust.magmaShare.assign(n, 0.0f);
            d.topography.elevation.assign(n, 0.0f);
            d.ocean.oceanWet.assign(n, 0);
            d.crust.felsic.assign(n, 0.0);
            d.crust.sediment.assign(n, 0.0);
            d.crust.basalt.assign(n, 7000.0 * d.grid->area[0]);
            d.ocean.surfaceWater = 0.0;
            d.hydrology.freshwaterVolume = 0.0;
            d.ledger.waterInventory = 0.0;
            d.ledger.dissolvedWater = 0.0;
            d.ledger.trappedWater = 0.0;
            d.ledger.boundWater = 0.0;
            d.ledger.slabWater = 0.0;
            d.ledger.magmaticWater = 0.0;
            d.ledger.iceSheetWater = 0.0;
            d.ledger.escapedWater = 0.0;
            return d;
        };
        planet::Planet dry = makeDryWorld();
        planet::Planet mantleWet = makeDryWorld();
        // Add 1 Earth ocean exclusively to solid-mantle trappedWater + crustal boundWater (0 surface/vapor/ice).
        mantleWet.ledger.trappedWater = 1.0e18;
        mantleWet.ledger.boundWater = 0.4e18;
        mantleWet.ledger.waterInventory = mantleWet.ledger.trappedWater + mantleWet.ledger.boundWater;

        initializePlanetHeat(dry);
        initializePlanetHeat(mantleWet);
        expect(dry.state.bondAlbedo == mantleWet.state.bondAlbedo
                   && dry.climate.surfaceKelvin == mantleWet.climate.surfaceKelvin
                   && dry.state.bondAlbedo < 0.35 && dry.climate.surfaceKelvin > 240.0,
               "adding mantle-only water to a bone-dry world leaves initializePlanetHeat albedo and T bit-identical",
               mantleWet.state.bondAlbedo - dry.state.bondAlbedo,
               mantleWet.climate.surfaceKelvin - dry.climate.surfaceKelvin);

        const auto lidDry = rheology::lidConductance(dry.grid.get(), dry.lid.solidLid, dry.state.lithosphereM);
        const auto lidWet = rheology::lidConductance(mantleWet.grid.get(), mantleWet.lid.solidLid, mantleWet.state.lithosphereM);
        const auto fDry = stepPlanetHeat(dry, astronomy::PresentAge, 0.0, lidDry);
        const auto fWet = stepPlanetHeat(mantleWet, astronomy::PresentAge, 0.0, lidWet);
        expect(fDry.absorbed == fWet.absorbed && fDry.outgoing == fWet.outgoing,
               "mantle-only water produces bit-identical radiative fluxes on a bone-dry world",
               fWet.absorbed - fDry.absorbed, fWet.outgoing - fDry.outgoing);

        stepPlanetaryState(dry, 1.0e6);
        stepPlanetaryState(mantleWet, 1.0e6);
        expect(std::abs(dry.state.bondAlbedo - mantleWet.state.bondAlbedo) < 1.0e-6
                   && std::abs(dry.climate.surfaceKelvin - mantleWet.climate.surfaceKelvin) < 0.05
                   && mantleWet.state.bondAlbedo < 0.30 && mantleWet.climate.surfaceKelvin > 270.0,
               "mantle-only water never triggers snow albedo or phantom cooling during stepPlanetaryState",
               mantleWet.state.bondAlbedo - dry.state.bondAlbedo,
               mantleWet.climate.surfaceKelvin - dry.climate.surfaceKelvin);
        stepPlanetaryState(dry, 1.0e6);
        stepPlanetaryState(mantleWet, 1.0e6);
        expect(std::abs(dry.state.bondAlbedo - mantleWet.state.bondAlbedo) < 1.0e-9
                   && std::abs(dry.climate.surfaceKelvin - mantleWet.climate.surfaceKelvin) < 1.0e-4,
               "steady-state bone-dry temperature and albedo are invariant to mantle-only water",
               mantleWet.state.bondAlbedo - dry.state.bondAlbedo,
               mantleWet.climate.surfaceKelvin - dry.climate.surfaceKelvin);
    }

    // 3. Issue #58-2: Basin receiving 0.101% marine inflow carries strictly 0.101%-proportional salt
    //    without flipping into the global marine pool or diluting disconnected marine basins.
    {
        auto runTwoBasinProbe = [](double marineInflowFrac) {
            Basin fixture;
            auto& p = fixture.planet;
            const auto& g = *p.grid;
            const size_t n = size_t(g.cells);
            const size_t seaA = fixture.ocean;
            const size_t sill = fixture.sill;
            const size_t lakeB = fixture.floor;
            p.topography.elevation.assign(n, 100.0f);
            p.topography.elevation[seaA] = -20.0f;
            p.topography.elevation[sill] = 50.0f; // high divide keeps Basin A and Basin B strictly disconnected
            p.topography.elevation[lakeB] = -20.0f;
            const double volA = 10.0 * g.area[seaA];
            const double volB = 10.0 * g.area[lakeB];
            const double inflowM3 = marineInflowFrac * volB;
            p.ocean.marineCellM3.assign(n, 0.0);
            p.hydrology.freshwaterCellM3.assign(n, 0.0);
            p.ocean.marineCellM3[seaA] = volA;
            p.ocean.marineCellM3[lakeB] = inflowM3;
            p.hydrology.freshwaterCellM3[lakeB] = volB - inflowM3;
            p.ocean.surfaceWater = volA + volB;
            p.ocean.salinity = 35.0;
            p.ledger.oceanSaltKg = 35.0 * (volA + inflowM3);
            p.ledger.waterInventory = p.ocean.surfaceWater;
            runSeaLevel(p);
            return std::tuple{p, seaA, lakeB, volA, volB, inflowM3};
        };

        const auto [p099, seaA0, lakeB0, volA0, volB0, in099] = runTwoBasinProbe(0.00099);
        const auto [p101, seaA1, lakeB1, volA1, volB1, in101] = runTwoBasinProbe(0.00101);
        const double totalMarine101 = std::accumulate(p101.ocean.marineCellM3.begin(), p101.ocean.marineCellM3.end(), 0.0);
        const double totalFresh101 = std::accumulate(p101.hydrology.freshwaterCellM3.begin(), p101.hydrology.freshwaterCellM3.end(), 0.0);
        const double salA101 = p101.ledger.oceanSaltKg / totalMarine101;
        const double saltMassA = p101.ocean.marineCellM3[seaA1] * salA101;
        const double saltMassB = p101.ocean.marineCellM3[lakeB1] * salA101;
        const double expectedSaltB = 35.0 * in101;
        const double saltErr = std::abs((saltMassA + saltMassB) - p101.ledger.oceanSaltKg) / p101.ledger.oceanSaltKg;

        expect(!p101.ocean.oceanWet[lakeB1] && p101.ocean.marinePoolLevel[lakeB1] == ocean::DryWaterLevel
                   && p101.hydrology.freshwaterLevel[lakeB1] != ocean::DryWaterLevel && p101.ocean.oceanWet[seaA1],
               "0.101% marine inflow does not flip a freshwater basin into the global marine pool");
        expect(std::abs(p101.ocean.marineCellM3[lakeB1] - in101) <= 1.0e-12 * volB1
                   && std::abs(p099.ocean.marineCellM3[lakeB0] - in099) <= 1.0e-12 * volB0
                   && std::abs(saltMassB - expectedSaltB) <= 1.0e-12 * expectedSaltB,
               "receiving basin retains strictly 0.101%-proportional salt without 496x teleportation",
               saltMassB / expectedSaltB, p101.ocean.marineCellM3[lakeB1] / in101);
        expect(std::abs(salA101 - 35.0) <= 1.0e-12 * 35.0 && saltErr < 1.0e-12
                   && std::abs((totalMarine101 + totalFresh101) - (volA1 + volB1)) <= 1.0e-12 * (volA1 + volB1),
               "disconnected marine basin stays undiluted at 35 kg/m³ with exact salt and water conservation",
               salA101, saltErr);
    }

    // 4. Issue #58-3: Hot dry planet (1,838 K, surfaceWater == 0) degasses carbonates on
    //    stepPlanetCarbon(p, dt), AND sealed Snowball (230 K) strictly blocks air-sea CO₂
    //    equilibration even when dtYears == 0.0 (Δco2 == 0).
    {
        planet::Planet hotDry;
        hotDry.climate.surfaceKelvin = 1838.0;
        hotDry.ocean.surfaceWater = 0.0;
        hotDry.hydrology.freshwaterVolume = 0.0;
        hotDry.ledger.waterInventory = 0.0;
        hotDry.state.co2Bar = 0.1;
        hotDry.carbon.carbonateMol = 5.0e20;
        hotDry.carbon.buriedCarbonateMol = 5.0e20;
        hotDry.carbon.silicateCalciumMol = 1.0e22;
        hotDry.carbon.mantleMol = 1.0e22;
        hotDry.carbon.inventoryMol = carbon::atmosphericCarbonMol(planet::planetCarbonView(hotDry)) + hotDry.carbon.mantleMol
            + hotDry.carbon.carbonateMol + hotDry.carbon.buriedCarbonateMol;
        hotDry.carbon.calciumInventoryMol = hotDry.carbon.silicateCalciumMol
            + hotDry.carbon.carbonateMol + hotDry.carbon.buriedCarbonateMol;
        const double co2BeforeHot = hotDry.state.co2Bar;
        [&]() { auto _c = planet::planetCarbonContext(hotDry); return carbon::stepCarbon(_c, 1.0e6, nullptr); }();
        expect(hotDry.state.co2Bar > co2BeforeHot + 5.0
                   && hotDry.carbon.carbonateMol + hotDry.carbon.buriedCarbonateMol < 1.0e18
                   && carbon::carbonBudgetError(planet::planetCarbonView(hotDry)) < 1e-12 && carbon::calciumBudgetError(planet::planetCarbonView(hotDry)) < 1e-12,
               "hot dry planet at 1838 K thermally decarbonates carbonates into CO2 with exact conservation",
               hotDry.state.co2Bar, hotDry.carbon.carbonateMol + hotDry.carbon.buriedCarbonateMol);

        planet::Planet snowball = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
        const size_t n = size_t(snowball.grid->cells);
        snowball.climate.surfaceKelvin = 230.0;
        snowball.ocean.salinity = 35.0;
        snowball.ocean.surfaceWater = 1.3e18;
        snowball.hydrology.freshwaterVolume = 0.0;
        snowball.ledger.waterInventory = snowball.ocean.surfaceWater;
        snowball.ledger.dissolvedWater = snowball.ledger.trappedWater = snowball.ledger.boundWater =
            snowball.ledger.slabWater = snowball.ledger.magmaticWater = snowball.ledger.iceSheetWater =
            snowball.ledger.escapedWater = 0.0;
        snowball.ocean.oceanWet.assign(n, 1);
        snowball.state.co2Bar = 1.0;
        snowball.carbon.dissolvedMol = 1.0e18;
        snowball.carbon.carbonateMol = 1.0e20;
        snowball.carbon.buriedCarbonateMol = 0.0;
        snowball.carbon.slabMol = 0.0;
        snowball.carbon.mantleMol = 1.0e21;
        snowball.carbon.silicateCalciumMol = 1.0e22;
        snowball.carbon.dissolvedCalciumMol = 1.0e18;
        snowball.carbon.inventoryMol = carbon::atmosphericCarbonMol(planet::planetCarbonView(snowball)) + snowball.carbon.dissolvedMol
            + snowball.carbon.carbonateMol + snowball.carbon.mantleMol;
        snowball.carbon.calciumInventoryMol = snowball.carbon.silicateCalciumMol
            + snowball.carbon.dissolvedCalciumMol + snowball.carbon.carbonateMol;

        const double co2BeforeSnow = snowball.state.co2Bar;
        const double dissBeforeSnow = snowball.carbon.dissolvedMol;
        [&]() { auto _c = planet::planetCarbonContext(snowball); return carbon::stepCarbon(_c, 0.0, nullptr); }();
        expect(snowball.state.co2Bar == co2BeforeSnow && snowball.carbon.dissolvedMol == dissBeforeSnow
                   && carbon::carbonBudgetError(planet::planetCarbonView(snowball)) < 1e-12 && carbon::calciumBudgetError(planet::planetCarbonView(snowball)) < 1e-12,
               "sealed 230 K Snowball ice lid strictly blocks air-sea CO2 equilibration even at dt = 0",
               snowball.state.co2Bar - co2BeforeSnow, snowball.carbon.dissolvedMol - dissBeforeSnow);
        [&]() { auto _c = planet::planetCarbonContext(snowball); return carbon::stepCarbon(_c, 1.0e6, nullptr); }();
        expect(snowball.state.co2Bar == co2BeforeSnow && snowball.carbon.dissolvedMol == dissBeforeSnow
                   && carbon::carbonBudgetError(planet::planetCarbonView(snowball)) < 1e-12 && carbon::calciumBudgetError(planet::planetCarbonView(snowball)) < 1e-12,
               "sealed 230 K Snowball ice lid strictly blocks air-sea CO2 equilibration at dt > 0",
               snowball.state.co2Bar - co2BeforeSnow, snowball.carbon.dissolvedMol - dissBeforeSnow);
    }
}

} // namespace

void testSphereHydrology() {
    checkAtmosphericRadiation();
    checkMantleOverturn();
    checkVaporOverdraw();
    checkAge();
    checkCondensation();
    checkBasin();
    checkMarineBasinMemory();
    checkFreshSpillAfterMarineRecession();
    checkReferenceOceanLabel();
    checkRetainedStage();
    checkFreshwaterExhaustion();
    checkNestedLakeSpill();
    checkCoveredFreshwaterWeather();
    checkRetainedSeawaterCirculation();
    checkDryMarineSeed();
    checkSediment();
    checkLakeSedimentOutlet();
    checkMeshIndependentFluvialErosion();
    checkDeepLake();
    checkHyperpycnalThresholdAndHydroClosure();
    checkW6ClimateCarbonOceanAndLavaPlumes();
    checkTrack1FluvialLowlandsAndDeltas();
    checkGlacialBuzzsawAndHillslopeDiffusion();
    checkWave2WeatheringAlbedoSaltAndCarbon();
}
