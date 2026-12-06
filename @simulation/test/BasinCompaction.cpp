#include "astronomy/constant/Sky.hpp"
#include "chronology/constant/Timeline.hpp"
#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "grid/type/IcoGrid.hpp"
#include "hydrology/fn/Rivers.hpp"
#include "isostasy/fn/SurfaceElevation.hpp"
#include "magmatism/fn/HeatPipes.hpp"
#include "magmatism/fn/HeatPipesInternal.hpp"
#include "mantle/constant/Mantle.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/SeaLevel.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "petrology/fn/SedimentCompaction.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "planet/fn/Checkpoint.hpp"
#include "planet/fn/DeepEarthContext.hpp"
#include "planet/fn/Planet.hpp"
#include "planet/fn/PlanetWater.hpp"
#include "planet/fn/SurfaceContext.hpp"
#include "tectonics/fn/BasinSubsidence.hpp"
#include "tectonics/fn/ColumnLoad.hpp"
#include "tectonics/fn/Crust.hpp"
#include "tectonics/fn/CrustCut.hpp"
#include "tectonics/fn/CrustWater.hpp"
#include "tectonics/fn/GeologicalMemory.hpp"
#include "tectonics/fn/StructuralFabric.hpp"
#include "tectonics/type/SurfaceExchange.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <numeric>

using namespace derivean;

namespace {

void require(bool condition, const char* message) {
    if (condition) return;
    std::cerr << "BasinCompaction check failed: " << message << '\n';
    std::exit(1);
}

void checkAthyCompactionAndBackstripping() {
    // 1D Sclater & Christie (1980) backstripping & exact solid-grain conservation.
    const double testThicknesses[] = {1.0, 50.0, 500.0, 1000.0, 2500.0, 5000.0, 8000.0, 10000.0};
    for (int lith = 0; lith < 3; ++lith) {
        double prevH = 0.0, prevRho = 0.0;
        for (double hs : testThicknesses) {
            const double felM = lith == 0 ? hs : (lith == 1 ? 0.0 : 0.5 * hs);
            const double basM = lith == 0 ? 0.0 : (lith == 1 ? hs : 0.5 * hs);
            const auto params = petrology::sedimentCompactionParams(felM, basM);
            const auto c = petrology::compactSedimentColumn(felM, basM, physics::LiquidEquivalentDensity);
            const double residual = std::abs(
                c.compactedThicknessM + params.surfacePorosity * params.compactionScaleM
                    * core::exact::expm1(-c.compactedThicknessM / params.compactionScaleM) - hs);
            require(residual < 1.0e-13 * std::max(1.0, hs),
                    "Athy/Sclater-Christie Newton solve satisfies exact integral equation to < 1e-13");
            require(c.compactedThicknessM > prevH && c.bulkDensityKgM3 > prevRho,
                    "compacted thickness and bulk density increase strictly monotonically with burial");
            require(std::abs(c.poreHeightM - (c.compactedThicknessM - hs)) <= 1.0e-12 * std::max(1.0, c.compactedThicknessM),
                    "poreHeightM equals compactedThicknessM - solidThicknessM");
            const double expectedSolidMass = felM * petrology::FelsicDensity + basM * petrology::BasaltDensity;
            require(std::abs(c.solidMassKgM2 - expectedSolidMass) <= 1.0e-13 * expectedSolidMass,
                    "solidMassKgM2 conserves solid-grain mass to < 1e-13");
            const auto dryC = petrology::compactSedimentColumn(felM, basM, 0.0);
            require(dryC.compactedThicknessM == c.compactedThicknessM && dryC.bulkDensityKgM3 < c.bulkDensityKgM3,
                    "dry pores have lower bulk density than water-saturated pores at identical compaction");
            prevH = c.compactedThicknessM;
            prevRho = c.bulkDensityKgM3;
        }
    }

    const auto sandParams = petrology::sedimentCompactionParams(1.0, 0.0);
    const auto shaleParams = petrology::sedimentCompactionParams(0.0, 1.0);
    const double rhoSurfSand = petrology::sedimentLocalBulkDensityKgM3(0.0, sandParams);
    const double rho5kmSand = petrology::sedimentLocalBulkDensityKgM3(5000.0, sandParams);
    const double rho5kmShaleCol = petrology::compactSedimentColumn(0.0, 5000.0).bulkDensityKgM3;
    const double rho10kmSandCol = petrology::compactSedimentColumn(10000.0, 0.0).bulkDensityKgM3;
    require(rhoSurfSand > 1900.0 && rhoSurfSand < 2000.0, "surface saturated sandstone density ~1936 kg/m^3");
    require(rho5kmSand > 2550.0 && rho5kmShaleCol > 2550.0 && rho10kmSandCol > 2550.0,
            "buried sediment bulk density climbs past 2550 kg/m^3 at 5 km depth");

    // Smooth C1 diagenesis onset at SedimentDiagenesisDepthM = 4000 m.
    require(petrology::sedimentDiagenesisShare(4000.0, sandParams.compactionScaleM,
                                               mantle::SilicateThermalDiffusivity, 1.0e14) == 0.0,
            "no diagenetic lithification at or above 4000 m");
    const double diagJustBelow = petrology::sedimentDiagenesisShare(4010.0, sandParams.compactionScaleM,
                                                                    mantle::SilicateThermalDiffusivity, 1.0e14);
    const double diagDeep = petrology::sedimentDiagenesisShare(7000.0, sandParams.compactionScaleM,
                                                               mantle::SilicateThermalDiffusivity, 1.0e14);
    require(diagJustBelow > 0.0 && diagJustBelow < 1.0e-4 && diagDeep > 100.0 * diagJustBelow,
            "diagenesis turns on smoothly above 4000 m without a discontinuous cliff");

    // L5 column loading produces nonlinear compaction-enhanced subsidence with exact conservation.
    auto p = planet::evolveStandardPlanet(42, 0.0);
    const double area = p.grid->area[0];
    p.lid.solidLid.assign(std::size_t(p.grid->cells), 80'000.0f);
    p.crust.basalt[0] = 7'000.0 * area;
    p.ledger.interiorBasalt -= p.crust.basalt[0];
    p.ocean.surfaceWater = 5'000.0 * area;
    p.ocean.marineCellM3.assign(std::size_t(p.grid->cells), 0.0);
    p.ocean.marineCellM3[0] = p.ocean.surfaceWater;
    p.ledger.waterInventory = p.ocean.surfaceWater;
    p.ledger.dissolvedWater = 0.0;
    p.topography.elevation.assign(std::size_t(p.grid->cells), 0.0f);
    p.climate.surfaceKelvin = 290.0;
    p.state.surfaceThermalResponse = 0.0;

    const auto bareLoad = tectonics::columnLoadAt(planet::planetColumnLoadView(p), 0);
    double subPerCompacted[3]{};
    const double loadsM[3] = {1000.0, 3000.0, 6000.0};
    for (int k = 0; k < 3; ++k) {
        const double delta = loadsM[k] * area - p.crust.sediment[0];
        p.crust.sediment[0] += delta;
        p.ledger.initialFelsic += delta;
        const auto load = tectonics::columnLoadAt(planet::planetColumnLoadView(p), 0);
        const auto comp = petrology::compactSedimentColumn(loadsM[k], 0.0, physics::LiquidEquivalentDensity);
        const double basementSubM = bareLoad.airyM - (load.airyM - comp.compactedThicknessM);
        subPerCompacted[k] = basementSubM / comp.compactedThicknessM;
    }
    require(subPerCompacted[0] > 0.5 && subPerCompacted[1] > subPerCompacted[0] && subPerCompacted[2] > subPerCompacted[1],
            "L5 sediment loading produces nonlinear compaction-enhanced basement subsidence per m of fill");
    require(tectonics::rockBudgetError(planet::planetRockBudgetInput(p)) < 1.0e-12 &&
            planet::waterBudgetError(p) < 1.0e-12,
            "L5 compaction column loading preserves rock and water budgets to < 1e-12");

    std::cout << "  Probe 1 (Athy/Sclater-Christie): rho_surf=" << rhoSurfSand
              << " kg/m3, rho_5km_local=" << rho5kmSand
              << " kg/m3, rho_5km_shale_col=" << rho5kmShaleCol
              << " kg/m3, sub/h_comp=[" << subPerCompacted[0] << ", " << subPerCompacted[1]
              << ", " << subPerCompacted[2] << "]\n";
}

void checkPoreWaterExpulsionConservation() {
    auto p = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
    const std::size_t n = std::size_t(p.grid->cells);
    const double area = p.grid->area[0];
    p.lid.solidLid.assign(n, 90'000.0f);
    p.climate.surfaceKelvin = 290.0;
    p.state.surfaceThermalResponse = 0.0;
    p.state.surfacePressurePa = 101325.0;
    p.state.boilingKelvin = 373.15;
    std::fill(p.topography.elevation.begin(), p.topography.elevation.end(), 500.0f);
    p.topography.elevation[0] = -4000.0f;

    // Place 6 km solid felsic sediment (compacted > 7.5 km, well past 4 km diagenesis onset).
    const double initSedM = 6000.0;
    p.crust.sediment[0] = initSedM * area;
    p.ledger.initialFelsic += p.crust.sediment[0];
    const double initOcean = 10'000.0 * area;
    p.ocean.surfaceWater = initOcean;
    p.ocean.marineCellM3.assign(n, 0.0);
    p.ocean.marineCellM3[0] = initOcean;
    p.ledger.waterInventory = initOcean;
    p.ledger.dissolvedWater = 0.0;
    ocean::solveSeaLevel({
        *p.grid, p.topography.elevation, p.ocean,
        {p.hydrology.freshwaterCellM3, p.hydrology.freshwaterLevel, p.hydrology.freshwaterVolume},
        0.0, p.ledger.waterInventory, {}});

    // Step 1: wet submarine sediment traps exact Athy pore water into alteredCrust.sedimentPoreWater
    // without fabricating phantom pore load before transfer or polluting basalt hydration (shallowWater).
    const auto compInit = petrology::compactSedimentColumn(initSedM, 0.0, physics::LiquidEquivalentDensity);
    const double expectedPoreVol = compInit.poreHeightM * area;
    const auto loadBeforeTransfer = tectonics::columnLoadAt(planet::planetColumnLoadView(p), 0);
    // Verify 1 m surface water cannot fabricate full pore load prior to conservative transfer.
    {
        auto thinWater = p;
        thinWater.ocean.marineCellM3[0] = 1.0 * area;
        thinWater.ocean.surfaceWater = thinWater.ocean.marineCellM3[0];
        thinWater.ledger.waterInventory = thinWater.ocean.surfaceWater;
        thinWater.ocean.marinePoolLevel.assign(n, ocean::DryWaterLevel);
        thinWater.ocean.marinePoolLevel[0] = double(thinWater.topography.elevation[0]) + 1.0;
        thinWater.ocean.oceanWet.assign(n, 0);
        const auto loadThinBefore = tectonics::columnLoadAt(planet::planetColumnLoadView(thinWater), 0);
        require(std::abs(loadThinBefore.airyM - loadBeforeTransfer.airyM) < 1.0e-9,
                "1 m surface water must not fabricate full sediment pore load prior to stepCrustWater");
        tectonics::stepCrustWater(planet::planetCrustWaterContext(thinWater), 1.0e5);
        require(!thinWater.crust.alteredCrust.empty()
                && thinWater.crust.alteredCrust[0].sedimentPoreWater <= 1.0 * area + 1.0
                && thinWater.crust.alteredCrust[0].sedimentPoreWater > 0.99 * area
                && thinWater.crust.alteredCrust[0].shallowWater == 0.0,
                "partial water supply fills sedimentPoreWater only up to available surface water without touching basalt shallowWater");
        const auto loadThinAfter = tectonics::columnLoadAt(planet::planetColumnLoadView(thinWater), 0);
        require(loadThinAfter.airyM < loadThinBefore.airyM && (loadThinBefore.airyM - loadThinAfter.airyM) < 1.0,
                "partial pore fill produces only proportional (~0.3 m) isostatic load, not full-column (~213 m) drop");
        require(planet::waterBudgetError(thinWater) < 1.0e-12, "partial pore fill conserves water to < 1e-12");
    }
    tectonics::stepCrustWater(planet::planetCrustWaterContext(p), 1.0e5);
    require(!p.crust.alteredCrust.empty() &&
            std::abs(p.crust.alteredCrust[0].sedimentPoreWater - expectedPoreVol) <= 1.0e-9 * expectedPoreVol &&
            p.crust.alteredCrust[0].shallowWater == 0.0,
            "fresh submerged sediment traps pore water into sedimentPoreWater without contaminating basalt shallowWater");
    const auto loadSaturated = tectonics::columnLoadAt(planet::planetColumnLoadView(p), 0);
    require(loadSaturated.airyM < loadBeforeTransfer.airyM - 50.0,
            "recorded saturated sedimentPoreWater produces physical isostatic load");
    require(planet::waterBudgetError(p) < 1.0e-12 &&
            tectonics::rockBudgetError(planet::planetRockBudgetInput(p)) < 1.0e-12,
            "pore-water trapping conserves global water and rock budgets to < 1e-12");

    // Step 2: burial diagenesis (> 4 km) lithifies sediment and expels exact excess pore water.
    const double surfBeforeDiag = p.ocean.surfaceWater;
    const double boundBeforeDiag = p.ledger.boundWater;
    tectonics::exchangeCrust(planet::planetCrustExchangeInput(p), 50.0e6);
    const double sedAfterM = p.crust.sediment[0] / area;
    const auto compAfter = petrology::compactSedimentColumn(sedAfterM, 0.0, physics::LiquidEquivalentDensity);
    require(p.crust.felsic[0] > 0.0 && sedAfterM < initSedM,
            "deeply buried sediment (> 4 km) lithifies smoothly into crystalline felsic rock");
    require(p.ocean.surfaceWater > surfBeforeDiag && p.ledger.boundWater < boundBeforeDiag,
            "diagenetic compaction expels excess pore water back to surface ocean");
    require(std::abs(p.crust.alteredCrust[0].sedimentPoreWater - compAfter.poreHeightM * area) <= 1.0e-9 * expectedPoreVol,
            "remaining pore water matches post-diagenesis compacted pore height");
    require(planet::waterBudgetError(p) < 1.0e-12 &&
            tectonics::rockBudgetError(planet::planetRockBudgetInput(p)) < 1.0e-12,
            "diagenetic pore-water expulsion preserves water and rock conservation to < 1e-12");

    // Step 3: direct compaction / sediment reduction triggers conservative expulsion in stepCrustWater.
    const double removedSed = 0.5 * p.crust.sediment[0];
    p.crust.sediment[0] -= removedSed;
    p.crust.felsic[0] += removedSed;
    const double surfBeforeStep2 = p.ocean.surfaceWater;
    tectonics::stepCrustWater(planet::planetCrustWaterContext(p), 1.0e5);
    const auto compFinal = petrology::compactSedimentColumn(p.crust.sediment[0] / area, 0.0, physics::LiquidEquivalentDensity);
    require(p.ocean.surfaceWater > surfBeforeStep2 &&
            std::abs(p.crust.alteredCrust[0].sedimentPoreWater - compFinal.poreHeightM * area) <= 1.0e-9 * expectedPoreVol &&
            planet::waterBudgetError(p) < 1.0e-12,
            "stepCrustWater expels excess pore water conservatively when pore volume shrinks");

    // Step 4 (P2 #4): subaerial pore-water expulsion on a dry continental cell routes into freshwater, not marineCellM3.
    const std::size_t dryCell = 1;
    p.topography.elevation[dryCell] = 500.0f;
    p.ocean.oceanWet[dryCell] = 0;
    p.ocean.marineCellM3[dryCell] = 0.0;
    const double dryExcess = 200.0 * p.grid->area[dryCell];
    p.crust.alteredCrust[dryCell].sedimentPoreWater = dryExcess;
    p.ledger.boundWater += dryExcess;
    p.ledger.waterInventory += dryExcess;
    const double freshBefore = p.hydrology.freshwaterVolume;
    tectonics::stepCrustWater(planet::planetCrustWaterContext(p), 1.0e5);
    require(p.ocean.marineCellM3[dryCell] == 0.0 && p.hydrology.freshwaterVolume > freshBefore
            && p.hydrology.freshwaterCellM3[dryCell] > 0.0 && planet::waterBudgetError(p) < 1.0e-12,
            "subaerial pore-water expulsion on dry land must route to freshwater rather than marineCellM3");

    std::cout << "  Probe 2 (Pore-water expulsion): trapped=" << (expectedPoreVol / area)
              << " m, expelled_diag=" << ((p.ocean.surfaceWater - surfBeforeDiag) / area)
              << " m, waterErr=" << planet::waterBudgetError(p)
              << ", rockErr=" << tectonics::rockBudgetError(planet::planetRockBudgetInput(p)) << '\n';
}

void checkTranstensionalPullApartSubsidence() {
    // Pure helper contract checks for #43 structural tagging.
    const double sHigh = 1.5e-7;
    require(tectonics::transtensionIntensity(0.5 * tectonics::TranstensionShearThreshold, 1.0e-9) == 0.0,
            "sub-threshold shear has zero transtension intensity");
    require(tectonics::transtensionIntensity(sHigh, 0.0) == 0.0,
            "pure strike-slip (divergence == 0) has zero transtension intensity");
    require(tectonics::transtensionIntensity(sHigh, -5.0e-8) == 0.0,
            "transpression (divergence < 0) has zero transtension intensity");
    require(tectonics::transtensionIntensity(sHigh, sHigh) == 0.0,
            "pure rift (divergence >= shearRate) has zero transtension intensity");
    const double paInt = tectonics::transtensionIntensity(sHigh, 6.0e-8);
    require(paInt > 0.20 && paInt < 0.80,
            "active releasing-bend transtension returns bounded positive intensity in (0, 1)");

    const auto makeBeltPlanet = [](double shear, double div) {
        auto p = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
        const std::size_t n = std::size_t(p.grid->cells);
        p.lid.solidLid.assign(n, 100'000.0f);
        p.lid.shearRate.assign(n, 0.0f);
        p.lid.divergence.assign(n, 0.0f);
        p.crust.cratonKeel.assign(n, 0.0f);
        p.climate.surfaceKelvin = 288.0;
        p.state.surfaceThermalResponse = 0.0;
        p.state.mantlePotentialKelvin = 1480.0;
        std::fill(p.mantle.temp.begin(), p.mantle.temp.end(), 0.0f);
        for (std::size_t i = 0; i < n; ++i) {
            const double a = p.grid->area[i];
            p.crust.felsic[i] = 35'000.0 * a;
            p.crust.basalt[i] = 5'000.0 * a;
            p.ledger.initialFelsic += p.crust.felsic[i];
            p.ledger.interiorBasalt -= p.crust.basalt[i];
        }
        p.lid.shearRate[0] = float(shear);
        p.lid.divergence[0] = float(div);
        return p;
    };

    auto pullApart = makeBeltPlanet(sHigh, 6.0e-8);
    auto pureStrikeSlip = makeBeltPlanet(sHigh, 0.0);
    auto transpression = makeBeltPlanet(sHigh, -6.0e-8);

    const double airyBefore = tectonics::columnLoadAt(planet::planetColumnLoadView(pullApart), 0).airyM;
    const double lidBefore = pullApart.lid.solidLid[0];

    tectonics::exchangeCrust(planet::planetCrustExchangeInput(pullApart), 5.0e6);
    tectonics::exchangeCrust(planet::planetCrustExchangeInput(pureStrikeSlip), 5.0e6);
    tectonics::exchangeCrust(planet::planetCrustExchangeInput(transpression), 5.0e6);

    const double airyPA = tectonics::columnLoadAt(planet::planetColumnLoadView(pullApart), 0).airyM;
    const double airySS = tectonics::columnLoadAt(planet::planetColumnLoadView(pureStrikeSlip), 0).airyM;
    const double airyTP = tectonics::columnLoadAt(planet::planetColumnLoadView(transpression), 0).airyM;

    require(pullApart.lid.solidLid[0] < pureStrikeSlip.lid.solidLid[0] - 5'000.0 &&
            pullApart.lid.solidLid[0] < transpression.lid.solidLid[0] - 5'000.0,
            "releasing-bend pull-apart thins the lithosphere locally relative to strike-slip and transpression");
    require(airyPA < airyBefore - 300.0 && airyPA < airySS - 300.0 && airyPA < airyTP - 300.0,
            "pull-apart cell subsides locally relative to pure strike-slip and transpression");
    require(pureStrikeSlip.lid.solidLid[0] == transpression.lid.solidLid[0] &&
            std::abs(airySS - airyTP) < 1.0e-9,
            "pure strike-slip and transpression do not undergo pull-apart thinning");
    require(tectonics::rockBudgetError(planet::planetRockBudgetInput(pullApart)) < 1.0e-12 &&
            planet::waterBudgetError(pullApart) < 1.0e-12,
            "pull-apart stretching conserves rock and water budgets to < 1e-12");

    std::cout << "  Probe 3 (Pull-apart subsidence): intensity=" << paInt
              << ", dLid=" << (pullApart.lid.solidLid[0] - lidBefore)
              << " m, dAiry=" << (airyPA - airyBefore)
              << " m (vs strike-slip=" << (airySS - airyBefore)
              << " m), rockErr=" << tectonics::rockBudgetError(planet::planetRockBudgetInput(pullApart)) << '\n';
}

void checkIntracratonicSagBasin() {
    const auto makeCratonPlanet = [](double underplateBasaltM, int level = 2) {
        auto p = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(level, level, level <= 5 ? level + 2 : (level == 6 ? 7 : level)));
        const std::size_t n = std::size_t(p.grid->cells);
        p.time = 2.0e9;
        p.lid.solidLid.assign(n, 160'000.0f);
        p.crust.cratonKeel.assign(n, 0.8f);
        p.crust.meltTime.assign(n, 0.0f);
        p.crust.underplateAnomalyK.assign(n, 0.0f);
        p.climate.surfaceKelvin = 288.0;
        p.state.surfaceThermalResponse = 0.0;
        p.state.mantlePotentialKelvin = 1480.0;
        std::fill(p.mantle.temp.begin(), p.mantle.temp.end(), 0.0f);
        p.crust.alteredCrust.assign(n, {});
        for (std::size_t i = 0; i < n; ++i) {
            const double a = p.grid->area[i];
            p.crust.felsic[i] = 35'000.0 * a;
            p.ledger.initialFelsic += p.crust.felsic[i];
        }
        const double a0 = p.grid->area[0];
        if (underplateBasaltM > 0.0) {
            p.crust.basalt[0] = underplateBasaltM * a0;
            p.ledger.interiorBasalt -= p.crust.basalt[0];
            // Emplaced mafic sill underplate thermal anomaly with trace catalytic water (~0.2 wt%).
            p.crust.underplateAnomalyK[0] = 750.0f;
            const double w = p.crust.basalt[0] * (petrology::BasaltDensity / physics::LiquidEquivalentDensity) * 0.002;
            p.crust.alteredCrust[0].buriedWater = w;
            p.ledger.boundWater += w;
            p.ledger.waterInventory += w;
        }
        return p;
    };

    auto sag = makeCratonPlanet(10'000.0);
    auto ref = makeCratonPlanet(0.0);
    const double area0 = sag.grid->area[0];
    const double airyInitial = tectonics::columnLoadAt(planet::planetColumnLoadView(sag), 0).airyM;

    for (int step = 0; step < 10; ++step) {
        sag.time += 10.0e6;
        ref.time += 10.0e6;
        tectonics::exchangeCrust(planet::planetCrustExchangeInput(sag), 10.0e6);
        tectonics::exchangeCrust(planet::planetCrustExchangeInput(ref), 10.0e6);
    }

    const double airyAfter = tectonics::columnLoadAt(planet::planetColumnLoadView(sag), 0).airyM;
    const double unloadedSagM = airyInitial - airyAfter;
    const double granuliteM = sag.crust.alteredCrust[0].granulite / area0;
    const double residueM = sag.crust.alteredCrust[0].residue / area0;
    // Sediment-filled amplification factor for ~2450 kg/m^3 compacted clastics over 3200 kg/m^3 asthenosphere.
    const double estSedimentFilledBasinM = unloadedSagM * (petrology::AsthenosphereDensity / (petrology::AsthenosphereDensity - 2450.0));

    require(granuliteM > 2'000.0 && residueM == 0.0 && sag.crust.basalt[0] < 10'000.0 * area0,
            "cratonic mafic underplate densifies into buoyant garnet granulite (separate from eclogite residue; Ito & Kennedy 1971)");
    require(unloadedSagM > 250.0 && estSedimentFilledBasinM > 1'000.0,
            "intracratonic mafic-underplate densification produces broad sag subsidence (~1-4 km sediment-filled)");
    require(sag.crust.cratonKeel[0] >= 0.79f && sag.lid.solidLid[0] >= 150'000.0f,
            "buoyant harzburgitic cratonKeel remains intact and stable during intracratonic sag");
    require(tectonics::rockBudgetError(planet::planetRockBudgetInput(sag)) < 1.0e-12 &&
            planet::waterBudgetError(sag) < 1.0e-12,
            "intracratonic sag densification conserves rock and water budgets to < 1e-12");

    // Item 5a (Ito & Kennedy 1971): thinning the lithosphere above garnet-granulite (~1.123 GPa,
    // 3200 kg/m^3 < 3300 kg/m^3 mantle) must NOT detach/founder granulite as eclogite residue.
    auto thinned = sag;
    thinned.lid.solidLid[0] = 60'000.0f;
    thinned.crust.cratonKeel[0] = 0.0f;
    const double interiorBeforeThin = thinned.ledger.interiorBasalt;
    const double granBeforeThin = thinned.crust.alteredCrust[0].granulite;
    thinned.time += 5.0e6;
    tectonics::exchangeCrust(planet::planetCrustExchangeInput(thinned), 5.0e6);
    require(thinned.crust.alteredCrust[0].granulite == granBeforeThin
            && thinned.ledger.interiorBasalt == interiorBeforeThin
            && tectonics::rockBudgetError(planet::planetRockBudgetInput(thinned)) < 1.0e-12,
            "buoyant garnet granulite at ~1.12 GPa must never founder as dense eclogite residue");

    // Verify multithreaded parallelFor execution (n = 2562 >= 1024) across all worker blocks is crash-free and bit-exact vs serial.
    auto parSerial = makeCratonPlanet(10'000.0, 4);
    for (std::size_t i = 256; i < std::size_t(parSerial.grid->cells); i += 256) {
        const double bVol = 10'000.0 * parSerial.grid->area[i];
        parSerial.crust.basalt[i] = bVol;
        parSerial.ledger.interiorBasalt -= bVol;
        parSerial.crust.underplateAnomalyK[i] = 750.0f;
        const double w = bVol * (petrology::BasaltDensity / physics::LiquidEquivalentDensity) * 0.002;
        parSerial.crust.alteredCrust[i].buriedWater = w;
        parSerial.ledger.boundWater += w;
        parSerial.ledger.waterInventory += w;
    }
    parSerial.time += 10.0e6;
    auto parMulti = parSerial;
    core::Workers workers(4);
    tectonics::exchangeCrust(planet::planetCrustExchangeInput(parSerial), 10.0e6, nullptr);
    tectonics::exchangeCrust(planet::planetCrustExchangeInput(parMulti), 10.0e6, &workers);
    for (std::size_t i = 0; i < std::size_t(parSerial.grid->cells); i += 256) {
        require(parSerial.crust.alteredCrust[i].granulite > 0.0
                && parSerial.crust.alteredCrust[i].residue == 0.0
                && parSerial.crust.alteredCrust[i].granulite == parMulti.crust.alteredCrust[i].granulite
                && parSerial.crust.basalt[i] == parMulti.crust.basalt[i],
                "multithreaded intracratonic sag must match serial execution bit-for-bit across all worker blocks");
    }

    // Verify surface erosion SurfaceExchange accounts for exposed garnet granulite removal accurately.
    auto granErode = makeCratonPlanet(0.0, 2);
    const std::size_t nE = std::size_t(granErode.grid->cells);
    granErode.crust.felsic[0] = 0.0;
    granErode.crust.basalt[0] = 0.0;
    granErode.crust.magmaShare.assign(nE, 0.0f);
    granErode.ocean.seaLevel = -1'000.0;
    granErode.hydrology.freshwaterLevel.assign(nE, -1.0e9);
    const double granStock0 = 5'000.0 * granErode.grid->area[0];
    granErode.crust.alteredCrust[0].granulite = granStock0;
    granErode.ledger.interiorBasalt -= granStock0;
    granErode.topography.elevation.assign(nE, 100.0f);
    granErode.topography.elevation[0] = 5'000.0f;
    granErode.climate.precipitation.assign(nE, 2.0f);
    granErode.climate.temperature.assign(nE, 288.0f);
    std::vector<tectonics::SurfaceExchange> exchange(nE);
    auto hydroCtx = planet::planetHydrologyContext(granErode);
    hydrology::erodeSurface(hydroCtx, 1.0e5, exchange);
    const double granRemoved = granStock0 - granErode.crust.alteredCrust[0].granulite;
    require(granRemoved > 0.0
            && std::abs(exchange[0].removedM3[1] - granRemoved) <= 1.0e-6 * granRemoved,
            "surface erosion must expose granulite and record removed granulite in SurfaceExchange mafic stock");

    std::cout << "  Probe 4 (Intracratonic sag): granulite=" << granuliteM
              << " m (residue=" << residueM << " m, thinnedFoundered=0), unloaded_sag=" << unloadedSagM
              << " m (sed-filled ~" << estSedimentFilledBasinM
              << " m), cratonKeel=" << sag.crust.cratonKeel[0]
              << ", lid=" << sag.lid.solidLid[0] << " m\n";
}

void checkDeepBurialDiagenesisStability() {
    // Regression lock against 1/H^2 runaway unlithified sediment pileup in convergent sutures:
    // burial diagenesis below SedimentDiagenesisDepthM (4000 m) equilibrates on the fixed
    // transition-horizon timescale z_d^2 / kappa (~0.53 Myr), so both lithified share and
    // lithified thickness increase strictly monotonically with burial depth across 4 -> 30 km.
    const auto sandParams = petrology::sedimentCompactionParams(1.0, 0.0);
    const double oneMyrSec = 1.0e6 * astronomy::JulianYear;
    const double depthsM[] = {4010.0, 7000.0, 12000.0, 20000.0, 30000.0};
    double prevShare = 0.0;
    double prevLithM = 0.0;
    for (double hM : depthsM) {
        const double share = petrology::sedimentDiagenesisShare(
            hM, sandParams.compactionScaleM, mantle::SilicateThermalDiffusivity, oneMyrSec);
        const double lithM = hM * share;
        require(share > prevShare && lithM > prevLithM,
                "deep-burial diagenesis share and lithified thickness must increase strictly monotonically with depth");
        prevShare = share;
        prevLithM = lithM;
    }
    const double share30km = petrology::sedimentDiagenesisShare(
        30'000.0, sandParams.compactionScaleM, mantle::SilicateThermalDiffusivity, oneMyrSec);
    require(share30km > 0.50,
            "30 km buried sediment column must lithify rapidly (>50%/Myr) rather than stalling at 1/H^2");

    // Walderhaug (1996) Arrhenius thermal sensitivity & exact 1-vs-64 substep invariance (Review #3).
    const double shareCold = petrology::sedimentDiagenesisShare(
        15'000.0, sandParams.compactionScaleM, mantle::SilicateThermalDiffusivity, oneMyrSec, 315.0, sandParams.surfacePorosity);
    const double shareRef = petrology::sedimentDiagenesisShare(
        15'000.0, sandParams.compactionScaleM, mantle::SilicateThermalDiffusivity, oneMyrSec, 390.0, sandParams.surfacePorosity);
    const double shareHot = petrology::sedimentDiagenesisShare(
        15'000.0, sandParams.compactionScaleM, mantle::SilicateThermalDiffusivity, oneMyrSec, 525.0, sandParams.surfacePorosity);
    require(shareCold > 0.0 && shareCold < 0.1 * shareRef && shareHot > shareRef,
            "Walderhaug (1996) Arrhenius diagenesis produces physically distinct cold vs reference vs hot rates");
    auto evolveSolidDiagenesis = [&](double burialK, int steps) {
        double hSolid = 15'000.0;
        const double dtSec = oneMyrSec / double(steps);
        for (int s = 0; s < steps; ++s) {
            const auto comp = petrology::compactSedimentColumn(hSolid, sandParams, 0.0);
            const double sh = petrology::sedimentDiagenesisShare(
                comp.compactedThicknessM, sandParams.compactionScaleM,
                mantle::SilicateThermalDiffusivity, dtSec, burialK, sandParams.surfacePorosity);
            hSolid *= (1.0 - sh);
        }
        return hSolid;
    };
    for (const double burialK : {315.0, 390.0, 525.0}) {
        const double h1 = evolveSolidDiagenesis(burialK, 1);
        const double h64 = evolveSolidDiagenesis(burialK, 64);
        require(std::abs(h1 - h64) <= 1.0e-11 * h64,
                "diagenesis integration must be analytically invariant between 1 and 64 substeps");
    }
    const double coldFinal = evolveSolidDiagenesis(315.0, 1);
    const double hotFinal = evolveSolidDiagenesis(525.0, 1);
    require(coldFinal > hotFinal + 5'000.0,
            "cold (315 K) vs hot (525 K) burial regimes leave physically distinct unlithified thicknesses after 1 Myr");

    // End-to-end Walderhaug (1996) burial-geotherm coupling in tectonics::exchangeCrust:
    // cold (Ts=230 K, Tp=1250 K) vs hot (Ts=430 K, Tp=1800 K) geotherms must produce distinct
    // diagenesis and exact substep invariance (1 vs 16 substeps) on a steady cratonic column.
    const auto runExchangeGeotherm = [](double ageYears, double keel, double surfaceK, double mantleK, int steps) {
        auto gp = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
        const std::size_t gn = std::size_t(gp.grid->cells);
        const double ga = gp.grid->area[0];
        gp.time = ageYears;
        gp.lid.solidLid.assign(gn, 250'000.0f);
        gp.crust.cratonKeel.assign(gn, float(keel));
        gp.climate.surfaceKelvin = surfaceK;
        gp.state.mantlePotentialKelvin = mantleK;
        gp.state.surfaceThermalResponse = 0.0;
        gp.topography.elevation.assign(gn, 1000.0f);
        gp.crust.felsic[0] = 35'000.0 * ga;
        gp.crust.sediment[0] = 15'000.0 * ga;
        gp.crust.alteredCrust.assign(gn, {});
        for (int s = 0; s < steps; ++s) {
            const double dt = 1.0e6 / double(steps);
            tectonics::exchangeCrust(planet::planetCrustExchangeInput(gp), dt);
        }
        return gp.crust.sediment[0] / ga;
    };
    const double cratCold1 = runExchangeGeotherm(4.54e9, 1.0, 230.0, 1250.0, 1);
    const double cratCold16 = runExchangeGeotherm(4.54e9, 1.0, 230.0, 1250.0, 16);
    const double cratHot1 = runExchangeGeotherm(4.54e9, 1.0, 430.0, 1800.0, 1);
    const double cratHot16 = runExchangeGeotherm(4.54e9, 1.0, 430.0, 1800.0, 16);
    const double modCold = runExchangeGeotherm(4.54e9, 0.0, 230.0, 1250.0, 1);
    const double modHot = runExchangeGeotherm(4.54e9, 0.0, 430.0, 1800.0, 1);
    const double hadCold = runExchangeGeotherm(0.0, 0.0, 230.0, 1250.0, 1);
    const double hadHot = runExchangeGeotherm(0.0, 0.0, 430.0, 1800.0, 1);
    require(cratCold1 > 14'000.0 && cratHot1 < 3'000.0
            && std::abs(cratCold1 - cratCold16) < 1.0e-6
            && std::abs(cratHot1 - cratHot16) < 0.05
            && modCold > modHot + 9'000.0
            && hadCold > hadHot + 1.0,
            "tectonics::exchangeCrust wires local burial geotherm into Walderhaug (1996) diagenesis with substep invariance");

    // End-to-end dynamical stability under sustained strong convergent-suture thickening
    // (c = 3.0e-7 /yr = 30%/Myr, representative of collisional belts): a 15 km initial sediment
    // column must converge monotonically to a bounded equilibrium (< 7 km) while conserving
    // exact rock and water mass (< 1e-13) and expelling pore water cleanly.
    auto p = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
    const std::size_t n = std::size_t(p.grid->cells);
    const double area = p.grid->area[0];
    p.lid.solidLid.assign(n, 250'000.0f);
    p.climate.surfaceKelvin = 290.0;
    p.state.surfaceThermalResponse = 0.0;
    p.state.surfacePressurePa = 101325.0;
    p.state.boilingKelvin = 373.15;
    p.topography.elevation.assign(n, 1000.0f);
    p.crust.felsic[0] = 35'000.0 * area;
    p.crust.sediment[0] = 15'000.0 * area;
    p.ledger.initialFelsic += p.crust.felsic[0] + p.crust.sediment[0];
    p.crust.alteredCrust.assign(n, {});
    const auto initComp = petrology::compactSedimentColumn(15'000.0, 0.0, physics::LiquidEquivalentDensity);
    p.crust.alteredCrust[0].sedimentPoreWater = initComp.poreHeightM * area;
    p.ledger.boundWater = p.crust.alteredCrust[0].sedimentPoreWater;
    p.ocean.surfaceWater = 1000.0 * area;
    p.ocean.marineCellM3.assign(n, 0.0);
    p.ocean.marineCellM3[1] = p.ocean.surfaceWater;
    p.ledger.waterInventory = p.ocean.surfaceWater + p.ledger.boundWater;
    p.ledger.dissolvedWater = 0.0;

    constexpr double ConvRatePerYr = 3.0e-7;
    constexpr double DtYears = 0.5e6;
    const double thickenFactor = core::exact::exp(ConvRatePerYr * DtYears);
    for (int step = 0; step < 40; ++step) {
        const double inflow = p.crust.sediment[0] * (thickenFactor - 1.0);
        p.crust.sediment[0] += inflow;
        p.ledger.initialFelsic += inflow;
        p.time += DtYears;
        tectonics::exchangeCrust(planet::planetCrustExchangeInput(p), DtYears);
    }
    const double finalSedM = p.crust.sediment[0] / area;
    const double finalFelM = p.crust.felsic[0] / area;
    const auto finalComp = petrology::compactSedimentColumn(finalSedM, 0.0, physics::LiquidEquivalentDensity);
    require(finalSedM < 7'000.0 && finalFelM > 50'000.0,
            "convergent-suture sediment column must stabilize below 7 km by lithifying excess into crystalline felsic crust");
    require(p.crust.alteredCrust[0].sedimentPoreWater <= finalComp.poreHeightM * area + 1.0e-6 * area,
            "diagenesis must expel excess pore water as deep sediment lithifies");
    require(tectonics::rockBudgetError(planet::planetRockBudgetInput(p)) < 1.0e-13
            && planet::waterBudgetError(p) < 1.0e-13,
            "convergent-suture burial diagenesis must conserve rock and water budgets to < 1e-13");

    // Verify 1-vs-4 worker bit-exactness of deep-burial diagenesis on an L4 grid (n = 2562 >= 1024).
    auto parSerial = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(4, 4, 6));
    const std::size_t n4 = std::size_t(parSerial.grid->cells);
    parSerial.lid.solidLid.assign(n4, 150'000.0f);
    parSerial.climate.surfaceKelvin = 290.0;
    parSerial.state.surfaceThermalResponse = 0.0;
    parSerial.crust.alteredCrust.assign(n4, {});
    for (std::size_t i = 0; i < n4; i += 128) {
        const double a = parSerial.grid->area[i];
        parSerial.crust.sediment[i] = (6'000.0 + double(i % 1024) * 20.0) * a;
        parSerial.ledger.initialFelsic += parSerial.crust.sediment[i];
    }
    auto parMulti = parSerial;
    core::Workers workers(4);
    tectonics::exchangeCrust(planet::planetCrustExchangeInput(parSerial), 1.0e6, nullptr);
    tectonics::exchangeCrust(planet::planetCrustExchangeInput(parMulti), 1.0e6, &workers);
    for (std::size_t i = 0; i < n4; i += 128) {
        require(parSerial.crust.sediment[i] == parMulti.crust.sediment[i]
                && parSerial.crust.felsic[i] == parMulti.crust.felsic[i],
                "deep-burial diagenesis must be bit-exact between 1 and 4 workers");
    }

    std::cout << "  Probe 5 (Deep-burial diagenesis stability): share_30km=" << share30km
              << ", suture_eq_sed=" << (finalSedM / 1000.0) << " km, felsic=" << (finalFelM / 1000.0)
              << " km, rockErr=" << tectonics::rockBudgetError(planet::planetRockBudgetInput(p))
              << ", waterErr=" << planet::waterBudgetError(p) << '\n';
}

void checkPureIntrusiveUnderplatingEndToEnd() {
    // Issue #48 Audit Finding 1 (Baird et al. 1995): pure intrusive underplating (zero eruption,
    // meltTime untouched) must start its own lower-crustal thermal relaxation through emplacement,
    // crust exchange, basin subsidence, and flexural topography without manually seeding meltTime.
    auto p = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
    const std::size_t n = std::size_t(p.grid->cells);
    const double a0 = p.grid->area[0];
    p.time = 2.0e9;
    p.state.magmaOceanClosed = true;
    p.state.lithosphereM = 150'000.0;
    p.lid.solidLid.assign(n, 150'000.0f);
    p.crust.cratonKeel.assign(n, 0.8f);
    p.crust.meltTime.assign(n, 0.0f);
    p.crust.underplateAnomalyK.assign(n, 0.0f);
    p.crust.primordialMafic.clear();
    p.climate.surfaceKelvin = 288.0;
    p.state.surfaceThermalResponse = 0.0;
    p.state.mantlePotentialKelvin = 1480.0;
    p.state.mantleHeatFlux = 0.25;
    p.state.cmbHeatFlux = 0.25;
    std::fill(p.mantle.temp.begin(), p.mantle.temp.end(), 0.0f);
    std::fill(p.mantle.divergence.begin(), p.mantle.divergence.end(), 0.0f);
    p.crust.alteredCrust.assign(n, {});
    for (std::size_t i = 0; i < n; ++i) {
        const double a = p.grid->area[i];
        p.crust.felsic[i] = 35'000.0 * a;
        p.crust.basalt[i] = 0.0;
        p.ledger.initialFelsic += p.crust.felsic[i];
    }
    p.ledger.interiorBasalt = p.ledger.initialBasalt;
    // Supply realistic mantle water (~0.05 wt% bulk, ~1.2 ocean masses) so mafic melt carries
    // catalytic H2O while stalling intrusively inside the thick cold cratonic lid.
    p.ledger.trappedWater = 2.0e18;
    p.ledger.dissolvedWater = 0.0;
    p.ocean.surfaceWater = 0.0;
    p.ledger.boundWater = 0.0;
    p.ledger.magmaticWater = 0.0;
    p.ledger.waterInventory = p.ledger.trappedWater;
    // Localized sub-cratonic convective mantle upwelling beneath cell 0 (no focused LIP dike swarm):
    // decompression melt stalls intrusively beneath the thick cold cratonic lid (0 eruption).
    p.mantle.plumes.clear();
    const auto& mb = p.mantle.spectralBasis();
    const geometry::Vec3 c0Dir = p.grid->centre[0];
    for (int j = 0; j < mb.nLat; ++j) {
        const double cosLat = mb.cosLat[std::size_t(j)];
        for (int i = 0; i < mb.nLon; ++i) {
            const geometry::Vec3 u{cosLat * mb.cosLon[std::size_t(i)], cosLat * mb.sinLon[std::size_t(i)], mb.mu[std::size_t(j)]};
            const double ang = std::acos(std::clamp(dot(u, c0Dir), -1.0, 1.0));
            const double w = core::exact::exp(-0.5 * (ang / 0.18) * (ang / 0.18));
            const std::size_t k = std::size_t(j) * std::size_t(mb.nLon) + std::size_t(i);
            p.mantle.temp[k] = float(380.0 * w);
            p.mantle.divergence[k] = float(2.5e-7 * w);
        }
    }

    // Emplacement phase: pure intrusive underplating with zero eruption.
    const double eruptedBefore = p.ledger.erupted;
    for (int step = 0; step < 12; ++step) {
        auto hpCtx = planet::planetHeatPipesContext(p);
        const auto hpRes = magmatism::stepHeatPipes(hpCtx, 1.0e6);
        planet::applyHeatPipeResult(p, hpRes);
        p.time += 1.0e6;
    }
    std::fill(p.mantle.temp.begin(), p.mantle.temp.end(), 0.0f);
    std::fill(p.mantle.divergence.begin(), p.mantle.divergence.end(), 0.0f);
    // Crystallize any remaining molten intrusion while mantle upwelling is off.
    for (int step = 0; step < 4; ++step) {
        auto hpCtx = planet::planetHeatPipesContext(p);
        const auto hpRes = magmatism::stepHeatPipes(hpCtx, 1.0e6);
        planet::applyHeatPipeResult(p, hpRes);
        p.time += 1.0e6;
    }

    const double emplacedBasaltM = p.crust.basalt[0] / a0;
    const float initUnderplateK = p.crust.underplateAnomalyK[0];
    require(p.ledger.erupted == eruptedBefore && p.crust.meltTime[0] == 0.0f,
            "pure intrusive underplating under thick craton must have zero eruption and leave meltTime untouched");
    require(emplacedBasaltM > 3'000.0 && initUnderplateK > 200.0f,
            "pure intrusive emplacement must build lower-crustal basalt and seed underplateAnomalyK directly");

    // Checkpoint round-trip must preserve underplateAnomalyK bit-for-bit.
    const auto bytes = planet::serializePlanet(p);
    const auto reloaded = planet::deserializePlanet(bytes);
    require(reloaded.has_value()
            && reloaded->crust.underplateAnomalyK.size() == n
            && reloaded->crust.underplateAnomalyK[0] == p.crust.underplateAnomalyK[0],
            "checkpoint round-trip must preserve crust.underplateAnomalyK bit-exact");

    // Negative control: identical craton with same basalt and an unrelated surface meltTime stamp
    // but zero underplateAnomalyK must NOT receive thermal-anomaly sag heating.
    auto staleMeltCtrl = p;
    staleMeltCtrl.crust.underplateAnomalyK.assign(n, 0.0f);
    staleMeltCtrl.crust.meltTime[0] = float(staleMeltCtrl.time);

    // Measure baseline flexural elevation right after emplacement, then relax over 100 Myr.
    const auto flexBefore = isostasy::updateElevation(planet::planetElevationContext(p));
    require(flexBefore.converged, "pre-sag flexural elevation solve must converge");
    const double elevBeforeSag = double(p.topography.elevation[0]);
    const double airyBeforeSag = tectonics::columnLoadAt(planet::planetColumnLoadView(p), 0).airyM;
    const double residueBeforeSag = p.crust.alteredCrust[0].residue;

    float prevAnomalyK = p.crust.underplateAnomalyK[0];
    for (int step = 0; step < 10; ++step) {
        p.time += 10.0e6;
        staleMeltCtrl.time += 10.0e6;
        tectonics::exchangeCrust(planet::planetCrustExchangeInput(p), 10.0e6);
        tectonics::exchangeCrust(planet::planetCrustExchangeInput(staleMeltCtrl), 10.0e6);
        require(p.crust.underplateAnomalyK[0] < prevAnomalyK,
                "underplateAnomalyK must decay monotonically on lithospheric diffusion timescale");
        prevAnomalyK = p.crust.underplateAnomalyK[0];
    }
    const auto flexAfter = isostasy::updateElevation(planet::planetElevationContext(p));
    require(flexAfter.converged, "post-sag flexural elevation solve must converge");
    const double elevAfterSag = double(p.topography.elevation[0]);
    const double airyAfterSag = tectonics::columnLoadAt(planet::planetColumnLoadView(p), 0).airyM;
    const double granM = p.crust.alteredCrust[0].granulite / a0;
    const double ctrlGranM = staleMeltCtrl.crust.alteredCrust[0].granulite / a0;

    require(granM > 1'000.0 && granM > 5.0 * ctrlGranM && p.crust.alteredCrust[0].residue <= residueBeforeSag + 1.0e-6,
            "pure underplating thermal anomaly drives garnet-granulite sag (no new eclogite residue) while unrelated meltTime alone does not");
    require(airyBeforeSag - airyAfterSag > 75.0 && elevBeforeSag - elevAfterSag > 50.0,
            "pure intrusive underplating produces real Airy and flexural basin subsidence");
    require(tectonics::rockBudgetError(planet::planetRockBudgetInput(p)) < 1.0e-12
            && planet::waterBudgetError(p) < 1.0e-12,
            "end-to-end pure underplating -> sag -> flexure conserves rock and water budgets to < 1e-12");

    std::cout << "  Probe 6 (Pure intrusive underplating end-to-end): basalt=" << emplacedBasaltM
              << " m, initAnomK=" << initUnderplateK << " -> " << p.crust.underplateAnomalyK[0]
              << " K, granulite=" << granM << " m (ctrl=" << ctrlGranM
              << " m), dElevFlex=" << (elevAfterSag - elevBeforeSag) << " m\n";
}

void checkFreshwaterBasinPoreUptakeAndClosure() {
    // Issue #48 Audit Finding 2: isolated freshwater lake (100 m over 500 m solid sediment, zero
    // initial pore water) must debit the lake for pore uptake without triggering marine basalt
    // hydration, expel excess pore water back to freshwater on compaction/burial, and close total water.
    auto p = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
    const std::size_t n = std::size_t(p.grid->cells);
    const double area = p.grid->area[0];
    p.lid.solidLid.assign(n, 90'000.0f);
    p.climate.surfaceKelvin = 290.0;
    p.state.surfaceThermalResponse = 0.0;
    p.state.surfacePressurePa = 101325.0;
    p.state.boilingKelvin = 373.15;
    p.topography.elevation.assign(n, 500.0f);
    p.topography.elevation[0] = 100.0f;

    // 500 m solid felsic sediment + 5 km basalt under 100 m isolated freshwater lake, zero ocean.
    p.crust.sediment[0] = 500.0 * area;
    p.crust.basalt[0] = 5'000.0 * area;
    p.ledger.initialFelsic += p.crust.sediment[0];
    p.ledger.interiorBasalt -= p.crust.basalt[0];
    p.crust.alteredCrust.clear();
    p.ocean.seaLevel = ocean::DryWaterLevel;
    p.ocean.oceanWet.assign(n, 0);
    p.ocean.marineCellM3.assign(n, 0.0);
    p.ocean.marinePoolLevel.assign(n, ocean::DryWaterLevel);
    const double lakeVol = 100.0 * area;
    p.hydrology.freshwaterCellM3.assign(n, 0.0);
    p.hydrology.freshwaterCellM3[0] = lakeVol;
    p.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);
    p.hydrology.freshwaterLevel[0] = double(p.topography.elevation[0]) + 100.0;
    p.hydrology.freshwaterVolume = lakeVol;
    p.ocean.surfaceWater = lakeVol;
    p.ledger.waterInventory = lakeVol;
    p.ledger.boundWater = 0.0;
    p.ledger.dissolvedWater = 0.0;

    // Step 1: freshwater uptake into sediment pores (capped by 100 m available lake stock; pore cap ~422 m).
    tectonics::stepCrustWater(planet::planetCrustWaterContext(p), 1.0e5);
    require(!p.crust.alteredCrust.empty()
            && std::abs(p.crust.alteredCrust[0].sedimentPoreWater - lakeVol) <= 1.0e-9 * lakeVol
            && p.crust.alteredCrust[0].shallowWater == 0.0
            && p.crust.alteredCrust[0].buriedWater == 0.0,
            "freshwater lake fills sedimentPoreWater up to local lake stock without triggering marine basalt hydration");
    require(p.hydrology.freshwaterCellM3[0] == 0.0 && p.hydrology.freshwaterVolume == 0.0
            && p.ocean.surfaceWater == 0.0 && p.ocean.marineCellM3[0] == 0.0,
            "freshwater lake debit drains local lake cleanly with zero ocean contamination");
    require(planet::waterBudgetError(p) < 1.0e-12,
            "freshwater pore uptake preserves total water mass closure to < 1e-12");

    // Step 2: compaction/lithification reduces pore cap below held 100 m -> excess returns to lake (not vapor or marine).
    const double lithVol = 450.0 * area;
    p.crust.sediment[0] -= lithVol;
    p.crust.felsic[0] += lithVol;
    const auto comp50 = petrology::compactSedimentColumn(50.0, 0.0, physics::LiquidEquivalentDensity);
    tectonics::stepCrustWater(planet::planetCrustWaterContext(p), 1.0e5);
    const double expectedReturned = lakeVol - comp50.poreHeightM * area;
    require(expectedReturned > 40.0 * area
            && std::abs(p.crust.alteredCrust[0].sedimentPoreWater - comp50.poreHeightM * area) <= 1.0e-9 * lakeVol
            && std::abs(p.hydrology.freshwaterCellM3[0] - expectedReturned) <= 1.0e-9 * lakeVol
            && std::abs(p.hydrology.freshwaterVolume - expectedReturned) <= 1.0e-9 * lakeVol
            && std::abs(p.ocean.surfaceWater - expectedReturned) <= 1.0e-9 * lakeVol
            && p.ocean.marineCellM3[0] == 0.0,
            "compaction expels excess freshwater pore stock back to local freshwater lake without vapor/marine leak");
    require(planet::waterBudgetError(p) < 1.0e-12 && tectonics::rockBudgetError(planet::planetRockBudgetInput(p)) < 1.0e-12,
            "freshwater pore expulsion preserves exact water and rock closure to < 1e-12");

    // Step 3: deeper isolated lake + deep burial diagenesis (> 4 km) through exchangeCrust expels back to lake.
    const double extraFresh = 2'000.0 * area;
    p.hydrology.freshwaterCellM3[0] += extraFresh;
    p.hydrology.freshwaterVolume += extraFresh;
    p.ocean.surfaceWater += extraFresh;
    p.ledger.waterInventory += extraFresh;
    const double addBurial = 6'950.0 * area; // brings sediment to 7000 m solid
    p.crust.sediment[0] += addBurial;
    p.ledger.initialFelsic += addBurial;
    tectonics::stepCrustWater(planet::planetCrustWaterContext(p), 1.0e5);
    const auto comp7km = petrology::compactSedimentColumn(7'000.0, 0.0, physics::LiquidEquivalentDensity);
    require(std::abs(p.crust.alteredCrust[0].sedimentPoreWater - comp7km.poreHeightM * area) <= 1.0e-9 * comp7km.poreHeightM * area
            && p.hydrology.freshwaterCellM3[0] > 100.0 * area,
            "deeper freshwater basin saturates buried sediment column while retaining remaining lake stock");
    const double freshBeforeDiag = p.hydrology.freshwaterCellM3[0];
    tectonics::exchangeCrust(planet::planetCrustExchangeInput(p), 50.0e6);
    require(p.hydrology.freshwaterCellM3[0] > freshBeforeDiag
            && p.ocean.marineCellM3[0] == 0.0
            && planet::waterBudgetError(p) < 1.0e-12
            && tectonics::rockBudgetError(planet::planetRockBudgetInput(p)) < 1.0e-12,
            "burial diagenesis under freshwater basin expels liberated pore water back to lake with < 1e-12 closure");

    std::cout << "  Probe 7 (Freshwater basin pore uptake & closure): lake_drained=100 m, returned_compact="
              << (expectedReturned / area) << " m, diag_lake_gain="
              << ((p.hydrology.freshwaterCellM3[0] - freshBeforeDiag) / area)
              << " m, waterErr=" << planet::waterBudgetError(p) << '\n';
}

void checkStratigraphicBurialGeometryAndStress() {
    // Issue #48 Audit Finding 3 (Sclater & Christie 1980): solid-equivalent StratigraphicUnit::thicknessM
    // must yield compacted geometric thickness h_geom = h_solid / (1 - phi), conserved grain + pore-water
    // overburden stress, and matching geometric depth for temperature and cementation.
    const double p0 = 101325.0;
    const double ts = 288.0;
    const double grad = 0.025;
    auto makeColumn = []() {
        tectonics::CellFabric cf{};
        tectonics::depositStratigraphicUnit(cf, {
            .unitId = 1, .lithology = tectonics::StratigraphicLithology::Hornfels,
            .grainClass = tectonics::StratigraphicGrainClass::FelsicFine,
            .depositionAgeYears = 1.0e8f, .thicknessM = 1.0, .porosity = 0.0f, .cementation = 0.9f,
        });
        tectonics::depositStratigraphicUnit(cf, {
            .unitId = 2, .lithology = tectonics::StratigraphicLithology::Mudstone,
            .grainClass = tectonics::StratigraphicGrainClass::FelsicFine,
            .depositionAgeYears = 2.0e8f, .thicknessM = 100.0, .porosity = 0.5f, .cementation = 0.2f,
        });
        return cf;
    };

    // Saturated case: 100 m solid Mudstone (rho_g = 2720 kg/m^3) at phi = 0.5 -> h_geom = 200 m,
    // h_pore = 100 m, layer mass = 100*2720 + 100*1000 = 372,000 kg/m^2, dP = 3.64932 MPa (~3.65 MPa).
    auto satCf = makeColumn();
    tectonics::updateStratigraphicBurialAndDiagenesis(satCf, ts, grad, p0, 0.0, {0, 1, 0}, 1.0e6, 1.0);
    const auto& topSat = satCf.strata[1];
    const auto& baseSat = satCf.strata[0];
    const double expectedLoad1 = physics::Gravity * (100.0 * 2720.0 + 100.0 * physics::LiquidEquivalentDensity);
    const double expectedLoad0 = physics::Gravity * (1.0 * 2750.0);
    const double expectedPMid1 = p0 + 0.5 * expectedLoad1;
    const double expectedPMid0 = p0 + expectedLoad1 + 0.5 * expectedLoad0;
    const double expectedTMid1 = ts + grad * 100.0; // midpoint of 200 m geometric layer
    const double expectedTMid0 = ts + grad * 200.5; // below 200 m geometric layer + 0.5 m
    require(std::abs(double(topSat.porosity) - 0.5) < 1.0e-6,
            "prior phi=0.5 below surface equilibrium (~0.536) is preserved irreversibly");
    require(std::abs(double(topSat.peakPressurePa) - expectedPMid1) <= 1.0e-4 * expectedPMid1
            && std::abs(double(baseSat.peakPressurePa) - expectedPMid0) <= 1.0e-4 * expectedPMid0,
            "saturated 100 m solid / phi=0.5 layer must contribute full ~3.65 MPa overburden, not ~1.82 MPa");
    require(std::abs(double(topSat.peakTempK) - expectedTMid1) < 1.0e-3
            && std::abs(double(baseSat.peakTempK) - expectedTMid0) < 1.0e-3,
            "burial temperature must use compacted geometric depth (100 m mid / 200.5 m base), not solid thickness");

    // Dry-pore case: geometric depth stays 200 m while overburden reflects conserved solid grains only.
    auto dryCf = makeColumn();
    tectonics::updateStratigraphicBurialAndDiagenesis(dryCf, ts, grad, p0, 0.0, {0, 1, 0}, 1.0e6, 0.0);
    const double expectedDryLoad1 = physics::Gravity * (100.0 * 2720.0);
    const double expectedDryPMid0 = p0 + expectedDryLoad1 + 0.5 * expectedLoad0;
    require(std::abs(double(dryCf.strata[0].peakPressurePa) - expectedDryPMid0) <= 1.0e-4 * expectedDryPMid0
            && std::abs(double(dryCf.strata[0].peakTempK) - expectedTMid0) < 1.0e-3,
            "dry pores preserve 200 m geometric burial depth while eliminating phantom pore-water mass");

    // Fresh uncompacted 1000 m solid Mudstone matches exact Sclater & Christie (1980) column integral.
    tectonics::CellFabric freshCf{};
    tectonics::depositStratigraphicUnit(freshCf, {
        .unitId = 3, .lithology = tectonics::StratigraphicLithology::Mudstone,
        .grainClass = tectonics::StratigraphicGrainClass::FelsicFine,
        .depositionAgeYears = 1.0e8f, .thicknessM = 1000.0, .porosity = 0.56f, .cementation = 0.15f,
    });
    tectonics::updateStratigraphicBurialAndDiagenesis(freshCf, ts, grad, p0, 0.0, {0, 1, 0}, 0.0, 1.0);
    const auto eqRef = petrology::compactSedimentColumn(
        1000.0, {petrology::ShalySandstoneSurfacePorosity, petrology::ShalySandstoneCompactionScaleM, 2720.0},
        physics::LiquidEquivalentDensity);
    const double freshGeomM = 1000.0 / (1.0 - double(freshCf.strata[0].porosity));
    const double freshExpectedT = ts + grad * (0.5 * eqRef.compactedThicknessM);
    const double freshExpectedP = p0 + 0.5 * physics::Gravity * (eqRef.solidMassKgM2 + eqRef.poreWaterMassKgM2);
    require(std::abs(double(freshCf.strata[0].porosity) - eqRef.meanPorosity) < 1.0e-5
            && std::abs(freshGeomM - eqRef.compactedThicknessM) < 0.05
            && std::abs(double(freshCf.strata[0].peakTempK) - freshExpectedT) < 1.0e-3
            && std::abs(double(freshCf.strata[0].peakPressurePa) - freshExpectedP) <= 1.0e-4 * freshExpectedP,
            "fresh stratigraphic unit matches exact Sclater & Christie (1980) compacted thickness, porosity, T, and P");

    std::cout << "  Probe 8 (Stratigraphic burial geometry & stress): satBaseP="
              << (baseSat.peakPressurePa * 1.0e-6) << " MPa (exp " << (expectedPMid0 * 1.0e-6)
              << " MPa), baseT=" << baseSat.peakTempK << " K (exp " << expectedTMid0
              << " K), fresh1kmGeom=" << freshGeomM << " m\n";
}

void checkPullApartGateAgreement() {
    // Issue #48 Audit Finding 4: BasinSubsidence and StructuralFabric must share one pull-apart
    // qualification gate so an unqualified cell (7 km felsic, damage 0.1, high shear/div) neither
    // subsides nor receives BoundaryClass::PullApart, while qualifying cells activate both.
    const double shear = 1.5e-7;
    const double div = 6.0e-8;
    require(tectonics::transtensionIntensity(shear, div) > 0.0
            && tectonics::pullApartBasinIntensity(80'000.0, 7'000.0, 0.1, shear, div) == 0.0
            && tectonics::pullApartBasinIntensity(80'000.0, 8'000.0, 0.1, shear, div) > 0.0
            && tectonics::pullApartBasinIntensity(80'000.0, 0.0, 0.30, shear, div) > 0.0,
            "shared pullApartBasinIntensity enforces >=8 km felsic or damage>0.25 gate consistently");

    const auto runCase = [&](double felsicM, double damage) {
        auto p = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
        const std::size_t n = std::size_t(p.grid->cells);
        const double a0 = p.grid->area[0];
        p.lid.solidLid.assign(n, 80'000.0f);
        p.lid.shearRate.assign(n, 0.0f);
        p.lid.divergence.assign(n, 0.0f);
        p.lid.velocity.assign(n, {});
        p.tectonics.damage.assign(n, 0.0f);
        p.crust.cratonKeel.assign(n, 0.0f);
        p.crust.magmaShare.assign(n, 0.0f);
        p.ocean.surfaceWater = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            const double a = p.grid->area[i];
            p.crust.felsic[i] = felsicM * a;
            p.crust.basalt[i] = 7'000.0 * a;
            p.ledger.initialFelsic += p.crust.felsic[i];
            p.ledger.interiorBasalt -= p.crust.basalt[i];
        }
        p.lid.shearRate[0] = float(shear);
        p.lid.divergence[0] = float(div);
        p.tectonics.damage[0] = float(damage);

        const double lidBefore = p.lid.solidLid[0];
        const double felsicBefore = p.crust.felsic[0] / a0;
        auto pTag = p;
        tectonics::stepBasinSubsidence(planet::planetCrustExchangeInput(p), 5.0e6, 5.0e6 * astronomy::JulianYear, 1.0);
        tectonics::updateStructuralFabric(planet::planetTectonicsContext(pTag), 5.0e6, {});
        const bool subsided = (p.lid.solidLid[0] < lidBefore - 100.0)
            || (felsicM > 0.0 && (p.crust.felsic[0] / a0) < felsicBefore - 10.0);
        const bool tagged = pTag.tectonics.fabric.cells[0].boundary == tectonics::BoundaryClass::PullApart;
        // Also check sequential exchange -> structuralFabric tagging when crust stays above 8 km or damaged.
        if (felsicM >= 12'000.0 || damage > 0.25) {
            tectonics::updateStructuralFabric(planet::planetTectonicsContext(p), 5.0e6, {});
            require(p.tectonics.fabric.cells[0].boundary == tectonics::BoundaryClass::PullApart,
                    "sequential stepBasinSubsidence -> updateStructuralFabric preserves PullApart tag");
        }
        return std::pair<bool, bool>{subsided, tagged};
    };

    const auto [unqualSub, unqualTag] = runCase(7'000.0, 0.1);
    const auto [edgeSub, edgeTag] = runCase(8'000.0, 0.1);
    const auto [contSub, contTag] = runCase(12'000.0, 0.1);
    const auto [dmgSub, dmgTag] = runCase(0.0, 0.30);

    require(!unqualSub && !unqualTag,
            "unqualified cell (7 km felsic, damage 0.1) must neither subside nor receive BoundaryClass::PullApart");
    require(edgeSub && edgeTag && contSub && contTag,
            "continental strike-slip cells (>= 8 km felsic, damage 0.1) must activate both pull-apart subsidence and tag");
    require(dmgSub && dmgTag,
            "mature damaged transform cell (0 km felsic, damage 0.30) must activate both pull-apart subsidence and tag");

    std::cout << "  Probe 9 (Pull-apart gate agreement): unqual=(" << unqualSub << "," << unqualTag
              << "), cont=(" << contSub << "," << contTag
              << "), damaged=(" << dmgSub << "," << dmgTag << ")\n";
}

void checkUnderplateStepSplitInvariance() {
    // Issue #48 Round-2 Finding 1: surviving molten intrusion with ZERO new magma inflow must
    // heat `underplateAnomalyK` strictly from enthalpy actually released by crystallization
    // during `dt`, never re-charging surviving `hot.intrusion.volume` across substeps.
    const auto makeCratonWithIntrusion = [](double existingBasaltM, double intrusionM) {
        auto p = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
        const std::size_t n = std::size_t(p.grid->cells);
        const double a0 = p.grid->area[0];
        p.time = 2.0e9;
        p.state.magmaOceanClosed = true;
        p.state.lithosphereM = 150'000.0;
        p.lid.solidLid.assign(n, 150'000.0f);
        p.crust.cratonKeel.assign(n, 0.8f);
        p.crust.meltTime.assign(n, 0.0f);
        p.crust.underplateAnomalyK.assign(n, 0.0f);
        p.crust.alteredCrust.assign(n, {});
        p.crust.magmaticCrust.assign(n, {});
        p.climate.surfaceKelvin = 288.0;
        p.state.surfaceThermalResponse = 0.0;
        p.state.mantlePotentialKelvin = 1480.0;
        p.state.surfacePressurePa = 101325.0;
        p.state.boilingKelvin = 373.15;
        std::fill(p.mantle.temp.begin(), p.mantle.temp.end(), 0.0f);
        std::fill(p.mantle.divergence.begin(), p.mantle.divergence.end(), 0.0f);
        for (std::size_t i = 0; i < n; ++i) {
            const double a = p.grid->area[i];
            p.crust.felsic[i] = 35'000.0 * a;
            p.crust.basalt[i] = 0.0;
            p.ledger.initialFelsic += p.crust.felsic[i];
        }
        p.crust.basalt[0] = existingBasaltM * a0;
        const double intrVol = intrusionM * a0;
        const double intrH = intrVol * petrology::BasaltDensity
            * (petrology::SilicateFusionJkg
               + petrology::SilicateHeatCapacity * (petrology::PrimordialSolidusK - p.climate.surfaceKelvin));
        p.crust.magmaticCrust[0].intrusion = {intrVol, intrH, 0.0, 0.0};
        return p;
    };

    const auto runEmplaceZeroInflow = [](planet::Planet p, double totalYears, int steps) {
        const std::size_t n = std::size_t(p.grid->cells);
        const double dtYears = totalYears / double(steps);
        const double seconds = dtYears * astronomy::JulianYear;
        const double diffDepth = std::sqrt(mantle::SilicateThermalDiffusivity * seconds);
        std::vector<magmatism::MeltSupply> zeroArrival(n);
        std::vector<double> emptyArcWater;
        std::vector<double> waterAtVent;
        std::vector<magmatism::ActiveVolcanicCell> active;
        for (int s = 0; s < steps; ++s) {
            magmatism::MeltTransfer transfer{};
            double localErupted = 0.0;
            auto hpCtx = planet::planetHeatPipesContext(p);
            magmatism::emplaceHeatPipesBlock(
                hpCtx, 0, 1, zeroArrival, emptyArcWater,
                0.0, 0.0, 0.0, dtYears, seconds, diffDepth,
                transfer, waterAtVent, localErupted, active);
            p.time += dtYears;
        }
        return p;
    };

    // Case 1: 8 km existing basalt + 2 km molten intrusion, ZERO inflow.
    const auto base = makeCratonWithIntrusion(8'000.0, 2'000.0);
    const double a0 = base.grid->area[0];

    // 1-year step vs 6 split substeps: almost zero crystallization -> tiny, step-invariant anomaly
    // (previously jumped from 161 K in 1 step to 567 K when split!).
    const auto yr1 = runEmplaceZeroInflow(base, 1.0, 1);
    const auto yr4 = runEmplaceZeroInflow(base, 1.0, 4);
    const auto yr6 = runEmplaceZeroInflow(base, 1.0, 6);
    const double k1yr_1 = double(yr1.crust.underplateAnomalyK[0]);
    const double k1yr_4 = double(yr4.crust.underplateAnomalyK[0]);
    const double k1yr_6 = double(yr6.crust.underplateAnomalyK[0]);
    require(k1yr_1 > 0.0 && k1yr_1 < 0.05,
            "1-year cooling of existing molten intrusion must produce tiny physical heating, not phantom ~161 K");
    require(std::abs(k1yr_4 - k1yr_1) <= 1.0e-4 * k1yr_1
            && std::abs(k1yr_6 - k1yr_1) <= 1.0e-4 * k1yr_1,
            "splitting 1-year zero-inflow emplacement into 4 or 6 substeps must preserve underplateAnomalyK");

    // 400 kyr: 1x400 kyr vs 2x200 kyr vs 4x100 kyr (previously jumped +51% from 159 K to 240 K).
    const auto ky1 = runEmplaceZeroInflow(base, 400'000.0, 1);
    const auto ky2 = runEmplaceZeroInflow(base, 400'000.0, 2);
    const auto ky4 = runEmplaceZeroInflow(base, 400'000.0, 4);
    const double k400_1 = double(ky1.crust.underplateAnomalyK[0]);
    const double k400_2 = double(ky2.crust.underplateAnomalyK[0]);
    const double k400_4 = double(ky4.crust.underplateAnomalyK[0]);
    const double cryst1 = (ky1.crust.basalt[0] - base.crust.basalt[0]) / a0;
    const double cryst2 = (ky2.crust.basalt[0] - base.crust.basalt[0]) / a0;
    const double cryst4 = (ky4.crust.basalt[0] - base.crust.basalt[0]) / a0;
    require(k400_1 > 1.0 && cryst1 > 50.0,
            "400 kyr crystallization of 2 km intrusion must release meaningful lower-crustal heat");
    require(k400_2 <= k400_1 && k400_4 <= k400_2,
            "splitting 400 kyr zero-inflow emplacement must never phantom-heat surviving melt upward");
    require(std::abs((k400_2 / cryst2) - (k400_1 / cryst1)) <= 0.005 * (k400_1 / cryst1)
            && std::abs((k400_4 / cryst4) - (k400_1 / cryst1)) <= 0.005 * (k400_1 / cryst1),
            "heating per crystallized meter must conserve enthalpy across 1, 2, and 4 substeps");

    // Conductive sill regime (50 m sill, Nu == 1): direct 1x400 kyr vs 2x200 kyr vs 4x100 kyr
    // step-splitting invariance on underplateAnomalyK itself (< 0.1% relative).
    const auto thinBase = makeCratonWithIntrusion(8'000.0, 50.0);
    const auto thin1 = runEmplaceZeroInflow(thinBase, 400'000.0, 1);
    const auto thin2 = runEmplaceZeroInflow(thinBase, 400'000.0, 2);
    const auto thin4 = runEmplaceZeroInflow(thinBase, 400'000.0, 4);
    const double kThin1 = double(thin1.crust.underplateAnomalyK[0]);
    const double kThin2 = double(thin2.crust.underplateAnomalyK[0]);
    const double kThin4 = double(thin4.crust.underplateAnomalyK[0]);
    require(kThin1 > 0.01
            && std::abs(kThin2 - kThin1) <= 1.0e-3 * kThin1
            && std::abs(kThin4 - kThin1) <= 1.0e-3 * kThin1,
            "conductive-regime 400 kyr underplate heating must be step-splitting invariant to < 0.1%");

    // Case 2: zero existing basalt + 2 km molten intrusion over 1 yr (1 vs 4 steps): must not jump to solidus.
    const auto bareBase = makeCratonWithIntrusion(0.0, 2'000.0);
    const auto bare1 = runEmplaceZeroInflow(bareBase, 1.0, 1);
    const auto bare4 = runEmplaceZeroInflow(bareBase, 1.0, 4);
    require(bare1.crust.underplateAnomalyK[0] > 0.0f && bare1.crust.underplateAnomalyK[0] < 0.1f
            && std::abs(double(bare4.crust.underplateAnomalyK[0]) - double(bare1.crust.underplateAnomalyK[0]))
                   <= 1.0e-4 * double(bare1.crust.underplateAnomalyK[0]),
            "zero-basalt craton with surviving intrusion must stay proportional to 1-year crystallized energy");

    // Case 3: full crystallization endpoint invariance (10x4 Myr vs 40x1 Myr) converges to exact enthalpy limit.
    const auto full10 = runEmplaceZeroInflow(base, 40.0e6, 10);
    const auto full40 = runEmplaceZeroInflow(base, 40.0e6, 40);
    require(full10.crust.magmaticCrust[0].intrusion.volume < 10.0 * a0
            && std::abs(double(full10.crust.underplateAnomalyK[0]) - double(full40.crust.underplateAnomalyK[0]))
                   <= 0.01 * double(full10.crust.underplateAnomalyK[0]),
            "complete intrusion crystallization converges to the same thermal anomaly independent of step count");

    std::cout << "  Probe 10 (Underplate step-split invariance): 1yr=[" << k1yr_1 << ", " << k1yr_4 << ", " << k1yr_6
              << "] K, 400kyr=[" << k400_1 << ", " << k400_2 << ", " << k400_4
              << "] K (cryst=" << cryst1 << " m), full=[" << full10.crust.underplateAnomalyK[0]
              << ", " << full40.crust.underplateAnomalyK[0] << "] K\n";
}

void checkStratigraphicPoreConservationAndWaterOverburden() {
    // Issue #48 Round-2 Finding 2: production `updateStructuralFabric` must
    // (a) conserve exact recorded `sedimentPoreWater` across lithology-specific strata (653.52 m,
    //     not 694.34 m on a 1 km felsic Mudstone), and
    // (b) include standing marine/freshwater overburden (`ocean::surfaceOverburden`, +29.43 MPa
    //     for 3 km of seawater) in both `cell.peakPressurePa` and stratigraphic unit pressures.
    const auto makeMudstonePlanet = [](double marineDepthM) {
        auto p = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
        const std::size_t n = std::size_t(p.grid->cells);
        const double area = p.grid->area[0];
        p.lid.solidLid.assign(n, 100'000.0f);
        p.lid.velocity.assign(n, {});
        p.crust.magmaShare.assign(n, 0.0f);
        p.climate.surfaceKelvin = 288.0;
        p.state.surfaceThermalResponse = 0.0;
        p.state.surfacePressurePa = 101325.0;
        p.state.boilingKelvin = 373.15;
        p.crust.geotherm.assign(n, 0.025f);
        p.crust.sediment.assign(n, 0.0);
        p.crust.basaltSediment.assign(n, 0.0);
        p.crust.sediment[0] = 1000.0 * area;
        p.crust.alteredCrust.assign(n, {});
        const auto bulkComp = petrology::compactSedimentColumn(1000.0, 0.0, physics::LiquidEquivalentDensity);
        p.crust.alteredCrust[0].sedimentPoreWater = bulkComp.poreHeightM * area;
        p.topography.elevation.assign(n, 500.0f);
        p.topography.elevation[0] = marineDepthM > 0.0 ? float(-marineDepthM) : 100.0f;
        p.ocean.marineCellM3.assign(n, 0.0);
        p.ocean.oceanWet.assign(n, 0);
        p.ocean.marinePoolLevel.assign(n, ocean::DryWaterLevel);
        p.hydrology.freshwaterCellM3.assign(n, 0.0);
        p.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);
        p.hydrology.freshwaterVolume = 0.0;
        if (marineDepthM > 0.0) {
            p.ocean.marineCellM3[0] = marineDepthM * area;
            p.ocean.surfaceWater = p.ocean.marineCellM3[0];
            p.ocean.seaLevel = 0.0;
            p.ocean.oceanWet[0] = 1;
        } else {
            p.ocean.surfaceWater = 0.0;
            p.ocean.seaLevel = ocean::DryWaterLevel;
        }
        p.tectonics.fabric.cells.assign(n, tectonics::CellFabric{});
        tectonics::depositStratigraphicUnit(p.tectonics.fabric.cells[0], {
            .unitId = 1, .lithology = tectonics::StratigraphicLithology::Hornfels,
            .grainClass = tectonics::StratigraphicGrainClass::FelsicFine,
            .depositionAgeYears = 1.0e8f, .thicknessM = 1.0, .porosity = 0.0f, .cementation = 0.9f,
        });
        tectonics::depositStratigraphicUnit(p.tectonics.fabric.cells[0], {
            .unitId = 2, .lithology = tectonics::StratigraphicLithology::Mudstone,
            .grainClass = tectonics::StratigraphicGrainClass::FelsicFine,
            .depositionAgeYears = 2.0e8f, .thicknessM = 1000.0, .porosity = 0.56f, .cementation = 0.15f,
        });
        return p;
    };

    auto pDry = makeMudstonePlanet(0.0);
    auto pMarine = makeMudstonePlanet(3000.0);
    const double area0 = pDry.grid->area[0];
    const double recordedPoreM = pDry.crust.alteredCrust[0].sedimentPoreWater / area0;
    const double p0 = pDry.state.surfacePressurePa;

    tectonics::updateStructuralFabric(planet::planetTectonicsContext(pDry), 1.0e6, {});
    tectonics::updateStructuralFabric(planet::planetTectonicsContext(pMarine), 1.0e6, {});

    const auto& dryCell = pDry.tectonics.fabric.cells[0];
    const auto& marCell = pMarine.tectonics.fabric.cells[0];
    const double expectedMudLoadPa = physics::Gravity * (1000.0 * 2720.0 + recordedPoreM * physics::LiquidEquivalentDensity);
    const double expectedBaseDryPa = p0 + expectedMudLoadPa + 0.5 * physics::Gravity * 2750.0;
    const double expectedTopDryPa = p0 + 0.5 * expectedMudLoadPa;
    const double inferredPoreM = (double(dryCell.strata[0].peakPressurePa) - p0
        - physics::Gravity * (1000.0 * 2720.0 + 0.5 * 2750.0))
        / (physics::Gravity * physics::LiquidEquivalentDensity);

    require(std::abs(recordedPoreM - 653.52) < 0.05,
            "1 km solid felsic sediment bulk pore capacity reference is ~653.52 m");
    require(std::abs(inferredPoreM - recordedPoreM) < 0.01,
            "stratigraphic overburden pore-water mass must match exact recorded sedimentPoreWater (~653.52 m, not 694.34 m)");
    require(std::abs(double(dryCell.strata[0].peakPressurePa) - expectedBaseDryPa) <= 1.0e-5 * expectedBaseDryPa
            && std::abs(double(dryCell.strata[1].peakPressurePa) - expectedTopDryPa) <= 1.0e-5 * expectedTopDryPa,
            "dry-surface Mudstone & Hornfels burial pressures must match exact grain + recorded pore-water load");

    const double expectedWaterLoadPa = physics::Gravity * physics::LiquidEquivalentDensity * 3000.0;
    const double dBasePa = double(marCell.strata[0].peakPressurePa) - double(dryCell.strata[0].peakPressurePa);
    const double dTopPa = double(marCell.strata[1].peakPressurePa) - double(dryCell.strata[1].peakPressurePa);
    const double dCellPa = double(marCell.peakPressurePa) - double(dryCell.peakPressurePa);
    require(std::abs(dBasePa - expectedWaterLoadPa) <= 1.0e-5 * expectedWaterLoadPa
            && std::abs(dTopPa - expectedWaterLoadPa) <= 1.0e-5 * expectedWaterLoadPa
            && std::abs(dCellPa - expectedWaterLoadPa) <= 1.0e-5 * expectedWaterLoadPa,
            "3 km marine water column must add exact rho_w * g * 3000 m (~29.43 MPa) to stratigraphic and cell peak pressure");

    // Multi-layer check (500 m Mudstone over 500 m Sandstone, total pore cap > 653.52 m):
    // total allocated pore water across both distinct lithologies still equals exact recorded stock.
    auto pMulti = makeMudstonePlanet(0.0);
    pMulti.tectonics.fabric.cells[0] = tectonics::CellFabric{};
    tectonics::depositStratigraphicUnit(pMulti.tectonics.fabric.cells[0], {
        .unitId = 1, .lithology = tectonics::StratigraphicLithology::Hornfels,
        .grainClass = tectonics::StratigraphicGrainClass::FelsicFine,
        .depositionAgeYears = 1.0e8f, .thicknessM = 1.0, .porosity = 0.0f, .cementation = 0.9f,
    });
    tectonics::depositStratigraphicUnit(pMulti.tectonics.fabric.cells[0], {
        .unitId = 2, .lithology = tectonics::StratigraphicLithology::Sandstone,
        .grainClass = tectonics::StratigraphicGrainClass::FelsicCoarse,
        .depositionAgeYears = 2.0e8f, .thicknessM = 500.0, .porosity = 0.49f, .cementation = 0.15f,
    });
    tectonics::depositStratigraphicUnit(pMulti.tectonics.fabric.cells[0], {
        .unitId = 3, .lithology = tectonics::StratigraphicLithology::Mudstone,
        .grainClass = tectonics::StratigraphicGrainClass::FelsicFine,
        .depositionAgeYears = 2.5e8f, .thicknessM = 500.0, .porosity = 0.56f, .cementation = 0.15f,
    });
    tectonics::updateStructuralFabric(planet::planetTectonicsContext(pMulti), 1.0e6, {});
    const double expectedMultiBasePa = p0
        + physics::Gravity * (500.0 * 2650.0 + 500.0 * 2720.0 + recordedPoreM * physics::LiquidEquivalentDensity + 0.5 * 2750.0);
    require(std::abs(double(pMulti.tectonics.fabric.cells[0].strata[0].peakPressurePa) - expectedMultiBasePa)
                <= 1.0e-5 * expectedMultiBasePa,
            "multi-layer Mudstone+Sandstone stack must conserve exact recorded sedimentPoreWater across all layers");

    // Low-porosity Evaporite cap check: saturation caps at 1.0 when recorded stock exceeds evaporite pore capacity.
    auto pEvap = makeMudstonePlanet(0.0);
    pEvap.tectonics.fabric.cells[0] = tectonics::CellFabric{};
    tectonics::depositStratigraphicUnit(pEvap.tectonics.fabric.cells[0], {
        .unitId = 1, .lithology = tectonics::StratigraphicLithology::Hornfels,
        .grainClass = tectonics::StratigraphicGrainClass::FelsicFine,
        .depositionAgeYears = 1.0e8f, .thicknessM = 1.0, .porosity = 0.0f, .cementation = 0.9f,
    });
    tectonics::depositStratigraphicUnit(pEvap.tectonics.fabric.cells[0], {
        .unitId = 2, .lithology = tectonics::StratigraphicLithology::Evaporite,
        .grainClass = tectonics::StratigraphicGrainClass::Chemical,
        .depositionAgeYears = 2.0e8f, .thicknessM = 1000.0, .porosity = 0.08f, .cementation = 0.5f,
    });
    tectonics::updateStructuralFabric(planet::planetTectonicsContext(pEvap), 1.0e6, {});
    const auto evapComp = petrology::compactSedimentColumn(1000.0, {0.08, 1500.0, 2160.0}, physics::LiquidEquivalentDensity);
    const double expectedEvapBasePa = p0
        + physics::Gravity * (1000.0 * 2160.0 + evapComp.poreHeightM * physics::LiquidEquivalentDensity + 0.5 * 2750.0);
    require(evapComp.poreHeightM < recordedPoreM
            && std::abs(double(pEvap.tectonics.fabric.cells[0].strata[0].peakPressurePa) - expectedEvapBasePa)
                   <= 1.0e-5 * expectedEvapBasePa,
            "low-porosity strata must cap allocated pore water at full layer pore capacity");

    std::cout << "  Probe 11 (Stratigraphic pore conservation & water overburden): recordedPore=" << recordedPoreM
              << " m, inferredPore=" << inferredPoreM << " m, dryBaseP=" << (dryCell.strata[0].peakPressurePa * 1.0e-6)
              << " MPa, marine3km_dP=" << (dBasePa * 1.0e-6) << " MPa (exp " << (expectedWaterLoadPa * 1.0e-6) << " MPa)\n";
}

} // namespace

void testBasinCompaction() {
    checkAthyCompactionAndBackstripping();
    checkPoreWaterExpulsionConservation();
    checkTranstensionalPullApartSubsidence();
    checkIntracratonicSagBasin();
    checkDeepBurialDiagenesisStability();
    checkPureIntrusiveUnderplatingEndToEnd();
    checkFreshwaterBasinPoreUptakeAndClosure();
    checkStratigraphicBurialGeometryAndStress();
    checkPullApartGateAgreement();
    checkUnderplateStepSplitInvariance();
    checkStratigraphicPoreConservationAndWaterOverburden();
}
