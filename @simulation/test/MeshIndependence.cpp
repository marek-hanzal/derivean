// Issue #64 ([MR-5]) Mandatory Mesh-Independence, Conservation & Temporal-Causality Suite.
// Enforces all three invariance classes from Epic #66:
//   Class 1: Same grid, different worker count (1 vs 4) -> bit-exact.
//   Class 2: Change of downstream CatchmentGrid -> bit-exact upstream TectonicGrid & SynopticGrid.
//   Class 3: 3-resolution operator convergence (identical physical constants), dt vs 2 * dt/2
//            time-step refinement, phase-shift invariance, and whole-Planet transactional rollback.
#include "astronomy/constant/Sky.hpp"
#include "carbon/fn/Carbon.hpp"
#include "carbon/fn/CarbonWeathering.hpp"
#include "channels/fn/ChannelEvolution.hpp"
#include "channels/type/Channels.hpp"
#include "channels/type/RiverWater.hpp"
#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"
#include "geomorphology/fn/Landform.hpp"
#include "glaciology/fn/GiaRelaxation.hpp"
#include "glaciology/fn/ShallowIceFlow.hpp"
#include "grid/fn/DetailGrid.hpp"
#include "grid/fn/GridRemap.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "grid/type/PlanetaryGrids.hpp"
#include "impacts/fn/Impacts.hpp"
#include "isostasy/fn/FlexuralSolver.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/Marine.hpp"
#include "ocean/fn/Ocean.hpp"
#include "physics/constant/Earth.hpp"
#include "planet/fn/Checkpoint.hpp"
#include "planet/fn/DeepEarthContext.hpp"
#include "planet/fn/Planet.hpp"
#include "planet/fn/PlanetInternal.hpp"
#include "planet/fn/SurfaceContext.hpp"
#include "planet/fn/TransactionalStep.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "planet/fn/WorldSnapshot.hpp"
#include "rheology/fn/Rheology.hpp"
#include "tectonics/fn/Tectonics.hpp"
#include "weather/constant/Weather.hpp"
#include "weather/fn/Climate.hpp"
#include "weather/fn/DirectionalOrography.hpp"
#include "weather/fn/SpectralAir.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <numbers>
#include <vector>

using namespace derivean;

namespace {

void require(bool ok, const char* msg, double a = 0.0, double b = 0.0) {
    if (ok) return;
    std::fprintf(stderr, "testMeshIndependence FAILED: %s (a=%.12g, b=%.12g)\n", msg, a, b);
    std::exit(1);
}

// 1. Unified control volumes & 9-category remapping (Jones 1999; Farhat et al. 1998):
//    < 1e-13 double stock conservation, resultant force + axial moment + mechanical work conservation,
//    and cached RemapPlan pointer reuse across L4 <-> L5 and L5 <-> L6.
void probe1UnifiedControlVolumesAndRemap() {
    const auto g4 = grid::cachedIcoGrid(4);
    const auto g5 = grid::cachedIcoGrid(5);
    const auto g6 = grid::cachedIcoGrid(6);
    const auto plan45a = grid::cachedRemapPlan(g4, g5);
    const auto plan45b = grid::cachedRemapPlan(g4, g5);
    const auto plan56 = grid::cachedRemapPlan(g5, g6);
    require(plan45a.get() == plan45b.get(), "cachedRemapPlan reuses cached matrix pointer");

    auto checkPair = [](const grid::IcoGrid& src, const grid::IcoGrid& dst, const grid::RemapPlan& plan) {
        const size_t nSrc = size_t(src.cells), nDst = size_t(dst.cells);
        const double r = geometry::PlanetRadius;
        std::vector<double> stock(nSrc), dstStock(nDst);
        std::vector<double> density(nSrc), dstDensity(nDst);
        std::vector<geometry::Vec3> fineForce(nDst), coarseForce(nSrc);
        std::vector<geometry::Vec3> coarseVel(nSrc), fineVel(nDst);
        const geometry::Vec3 omega{0.0, 0.0, 2.0e-8}; // rigid rotation for virtual work check
        double sumSrcStock = 0.0, sumSrcMass = 0.0;
        geometry::Vec3 sumFineForce{}, sumFineTorque{};
        for (size_t i = 0; i < nSrc; ++i) {
            const auto u = src.centre[i];
            const double val = 100.0 + 40.0 * u.x * u.x + 25.0 * u.z - 15.0 * u.y;
            stock[i] = val * src.area[i];
            density[i] = val;
            sumSrcStock += stock[i];
            sumSrcMass += density[i] * src.area[i];
            coarseVel[i] = cross(omega, u * r);
        }
        for (size_t j = 0; j < nDst; ++j) {
            const auto u = dst.centre[j];
            const geometry::Vec3 fRaw{1.0e15 * (0.4 + u.z), -0.8e15 * (0.3 - u.x), 0.6e15 * u.y};
            fineForce[j] = fRaw - u * dot(fRaw, u);
            sumFineForce = sumFineForce + fineForce[j];
            sumFineTorque = sumFineTorque + cross(u * r, fineForce[j]);
        }

        grid::remapExtensiveRaw(plan.srcToDst, stock, dstStock);
        grid::remapAreaDensityRaw(plan.srcToDst, density, dstDensity);
        grid::prolongTangentWorkConservingRaw(plan, coarseVel, fineVel);
        grid::restrictTangentForceWorkConservingRaw(plan, fineForce, coarseForce);

        double sumDstStock = 0.0, sumDstMass = 0.0, workCoarse = 0.0, workFine = 0.0;
        geometry::Vec3 sumCoarseForce{}, sumCoarseTorque{};
        for (size_t j = 0; j < nDst; ++j) {
            sumDstStock += dstStock[j];
            sumDstMass += dstDensity[j] * dst.area[j];
            workFine += dot(fineForce[j], fineVel[j]);
        }
        for (size_t i = 0; i < nSrc; ++i) {
            sumCoarseForce = sumCoarseForce + coarseForce[i];
            sumCoarseTorque = sumCoarseTorque + cross(src.centre[i] * r, coarseForce[i]);
            workCoarse += dot(coarseForce[i], coarseVel[i]);
        }

        const double stockErr = std::abs(sumDstStock - sumSrcStock) / std::max(1.0, sumSrcStock);
        const double massErr = std::abs(sumDstMass - sumSrcMass) / std::max(1.0, sumSrcMass);
        const double forceErr = length(sumCoarseForce - sumFineForce) / std::max(1.0, length(sumFineForce));
        const double torqueErr = length(sumCoarseTorque - sumFineTorque) / std::max(1.0, length(sumFineTorque));
        const double workErr = std::abs(workCoarse - workFine) / std::max(1.0, std::abs(workFine));
        require(stockErr < 1.0e-13, "Jones99 extensive stock conservation < 1e-13", stockErr);
        require(massErr < 1.0e-13, "Jones99 area-density integral conservation < 1e-13", massErr);
        require(torqueErr < 1.0e-12, "Farhat98 3D axial torque/moment conservation < 1e-12", torqueErr);
        require(workErr < 1.0e-13, "Farhat98 adjoint virtual-work conservation < 1e-13", workErr);
        require(forceErr < 1.0e-5, "Farhat98 resultant force consistency on curved S^2", forceErr);
    };

    checkPair(*g4, *g5, *plan45a);
    checkPair(*g5, *g6, *plan56);
    std::cout << "  [1] Unified control volumes & Jones99+Farhat98 remap (L4->L5->L6, <1e-13 stock & work) PASS\n";
}

// 2. Class 2 invariance: downstream CatchmentGrid change leaves upstream Tectonic/Synoptic bit-exact
//    across a full 200 Myr end-to-end evolution with condensed ocean, emerged land, active weathering,
//    and materialized landform + rivers at 2 distinct CatchmentGrid resolutions (162 vs 2,562 vertices),
//    plus zero double-counting of river erosion & causal dt/2 split commits.
void probe2CatchmentInvarianceAndCausalCommits(core::Workers& workers) {
    planet::Planet pA = planet::evolvePlanet(42, 200.0e6, grid::PlanetaryGridSpec{2, 2, 2}, &workers);
    planet::Planet pB = planet::evolvePlanet(42, 200.0e6, grid::PlanetaryGridSpec{2, 2, 4}, &workers);
    require(pA.grid->cells == pB.grid->cells, "Same TectonicGrid cell count");
    require(pA.ocean.surfaceWater > 1.0e17 && pA.landform && pB.landform
                && pA.landform->grid->centre.size() < pB.landform->grid->centre.size()
                && pA.riverWater && pB.riverWater
                && pA.riverWater->volumeM3 > 0.0
                && pA.riverWater->volumeM3 == pB.riverWater->volumeM3,
            "Class 2 non-vacuous: CatchmentGrid materialized distinct fine grids with identical reserved river budget",
            pA.landform ? double(pA.landform->grid->centre.size()) : 0.0,
            pB.landform ? double(pB.landform->grid->centre.size()) : 0.0);
    require(pA.crust == pB.crust, "Class 2: CatchmentGrid invariance on crust");
    require(pA.tectonics.nucleated == pB.tectonics.nucleated
                && pA.tectonics.damage == pB.tectonics.damage
                && pA.tectonics.faultPlasticSlipM == pB.tectonics.faultPlasticSlipM
                && pA.tectonics.slabBasalt == pB.tectonics.slabBasalt
                && pA.tectonics.slabPullMass == pB.tectonics.slabPullMass
                && pA.tectonics.slabThermalDeficitJ == pB.tectonics.slabThermalDeficitJ
                && pA.tectonics.slabWater == pB.tectonics.slabWater
                && pA.tectonics.underthrust == pB.tectonics.underthrust
                && pA.tectonics.arcSupply == pB.tectonics.arcSupply
                && pA.tectonics.fabric == pB.tectonics.fabric
                && pA.tectonics.lastForceError == pB.tectonics.lastForceError,
            "Class 2: CatchmentGrid invariance on tectonics");
    require(pA.lid == pB.lid, "Class 2: CatchmentGrid invariance on lid");
    require(pA.topography == pB.topography, "Class 2: CatchmentGrid invariance on topography");
    require(pA.ocean == pB.ocean, "Class 2: CatchmentGrid invariance on ocean");
    require(pA.climate == pB.climate, "Class 2: CatchmentGrid invariance on climate");
    require(pA.hydrology == pB.hydrology, "Class 2: CatchmentGrid invariance on hydrology");
    require(pA.ice == pB.ice, "Class 2: CatchmentGrid invariance on ice");
    require(pA.carbon == pB.carbon, "Class 2: CatchmentGrid invariance on carbon");
    require(pA.impacts.craters == pB.impacts.craters
                && pA.impacts.impactors && pB.impacts.impactors
                && pA.impacts.impactors->size() == pB.impacts.impactors->size(),
            "Class 2: CatchmentGrid invariance on impacts");
    require(pA.volcanism.vents.size() == pB.volcanism.vents.size(),
            "Class 2: upstream volcanic vent count invariant to CatchmentGrid");
    for (size_t k = 0; k < pA.volcanism.vents.size(); ++k) {
        require(pA.volcanism.vents[k].site.cell == pB.volcanism.vents[k].site.cell
                    && pA.volcanism.vents[k].site.unitDir == pB.volcanism.vents[k].site.unitDir,
                "Class 2: upstream volcanic vent locations invariant to CatchmentGrid");
    }
    require(pA.state == pB.state && pA.ledger == pB.ledger, "Class 2: CatchmentGrid invariance on state & ledger");

    // Verify composition x grain-size budget accounting on CatchmentGrid without double-counting erosion.
    hydrology::SedimentClassBudget b{};
    b.volumeM3 = {1.2e9, 0.8e9, 0.5e9, 0.3e9};
    require(std::abs(b.totalFelsicM3() - 2.0e9) < 1.0 && std::abs(b.totalBasaltM3() - 0.8e9) < 1.0
                && std::abs(b.totalM3() - 2.8e9) < 1.0,
            "Composition x grain-size budget sums cleanly");

    // Verify zero double-counting of materialized analytical river cuts on CatchmentGrid.
    {
        planet::Planet p = planet::evolvePlanet(6402, 0.0, grid::PlanetaryGridSpec{2, 2, 4});
        const auto& g = *p.grid;
        const size_t n = size_t(g.cells);
        p.crust.felsic.assign(n, 0.0);
        p.crust.sediment.assign(n, 0.0);
        p.crust.basaltSediment.assign(n, 0.0);
        p.crust.magmaShare.assign(n, 0.0f);
        p.climate.temperature.assign(n, 290.0f);
        p.climate.precipitation.assign(n, 2.0f);
        p.ocean.seaLevel = -5000.0;
        p.ocean.surfaceWater = 1.0;
        p.ocean.oceanWet.assign(n, 0);
        p.ocean.oceanMask.assign(n, 0.0f);
        p.ocean.marinePoolLevel.assign(n, ocean::DryWaterLevel);
        p.hydrology.freshwaterCellM3.assign(n, 0.0);
        p.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);
        p.hydrology.landformExchange.assign(n, tectonics::SurfaceExchange{});
        for (size_t i = 0; i < n; ++i) {
            const auto u = g.centre[i];
            p.topography.elevation[i] = float(500.0 + 3500.0 * u.x + 2500.0 * std::abs(u.z));
            p.crust.basalt[i] = 8000.0 * g.area[i] - 2.0e11;
            p.hydrology.landformExchange[i].removedM3[1] = 2.0e11;
        }
        p.time = 16.0e6;
        { auto ctx = planet::planetAdvanceLandformContext(p); geomorphology::advanceLandform(ctx, nullptr, 0.0); }
        require(p.landform && p.landform->channels && !p.landform->channels->cuts.empty(),
                "Landform materializes analytical river cuts");
        const auto cutByOwner = channels::channelCutBulkByOwner(g, *p.landform->channels);
        double totalCut = 0.0, reliefSum = 0.0;
        for (const auto& c : cutByOwner) totalCut += c[1];
        for (size_t v = 0; v < p.landform->grid->centre.size(); ++v)
            reliefSum += double(p.landform->relief[v][1]) * p.landform->grid->area[v];
        require(totalCut > 1.0e10 && std::abs(reliefSum - totalCut) <= 1.0e-5 * totalCut,
                "Materialized relief + analytical channel cuts conserve zero net double-erosion", reliefSum, totalCut);
    }

    // Causal weather/geology commit splitting including dt/2 halved geological step commits.
    planet::World base = planet::makeWorld(planet::evolvePlanet(6402, 10.0e6, grid::PlanetaryGridSpec::fromLevels(2, 2, 4)), 10.0e6, 16);
    const double probeCommit = planet::nextGeologyCommitSeconds(base, base.instant.seconds + 10.0e6 * astronomy::JulianYear);
    require(std::isfinite(probeCommit) && base.planet.nextStepYears > 0.0,
            "nextGeologyCommitSeconds computes natural next geological step", base.planet.nextStepYears);
    const double t0 = base.instant.seconds;
    const double step = weather::WeatherStepSeconds;
    const double commitOffsetSec = 1.5 * step; // splits cleanly inside interval 2 (mid-step commit)
    const double tEnd = t0 + 3.0 * step;

    for (double stepScale : {1.0, 0.5}) {
        auto setup = [&](planet::World w) {
            w.planet.nextStepYears = stepScale * base.planet.nextStepYears;
            w.planet.pendingYears = w.planet.nextStepYears - commitOffsetSec / astronomy::JulianYear;
            w.geologyOriginInitialized = false;
            return w;
        };

        planet::World smooth = setup(base);
        bool cSmooth = false;
        cSmooth = planet::advanceWorld(smooth, t0 + step, 8) || cSmooth;
        cSmooth = planet::advanceWorld(smooth, t0 + 2.0 * step, 8) || cSmooth;
        cSmooth = planet::advanceWorld(smooth, tEnd, 8) || cSmooth;

        planet::World halfStep = setup(base);
        bool cHalf = false;
        for (int k = 1; k <= 6; ++k)
            cHalf = planet::advanceWorld(halfStep, t0 + 0.5 * step * double(k), 8) || cHalf;

        planet::World jumped = setup(base);
        const bool cJumped = planet::advanceWorld(jumped, tEnd, 8);

        require(cSmooth && cHalf && cJumped, "All causal paths commit geological step", stepScale);
        require(smooth.planet.time == halfStep.planet.time && smooth.planet.time == jumped.planet.time
                    && smooth.planet.topography == halfStep.planet.topography
                    && smooth.planet.topography == jumped.planet.topography
                    && smooth.planet.crust == halfStep.planet.crust
                    && smooth.planet.crust == jumped.planet.crust,
                "Causal commit splitting (smooth == dt/2 half-steps == jump) bit-exact on Planet", stepScale);
        require(smooth.air.temperature == halfStep.air.temperature && smooth.air.temperature == jumped.air.temperature,
                "Causal commit splitting bit-exact on SpectralAir temperature", stepScale);
    }
    std::cout << "  [2] Class 2 CatchmentGrid invariance & causal dt/2 weather/geology commit split PASS\n";
}

// 3. Ocean per-basin + Godfrey (1989) island/strait resolution convergence, Leung & Ghan (1998)
//    directional rotated-ridge orography, and spatial reactive basalt weathering.
void probe3OceanOrographyAndCarbonGates() {
    // 3a. Godfrey (1989) island-rule transport across L4 vs L5 (identical physics & geometry).
    auto runIslandTransport = [](int level) -> double {
        const grid::IcoGrid g = grid::makeIcoGrid(level);
        const size_t n = size_t(g.cells);
        ocean::OceanState oc{};
        oc.seaLevel = 0.0;
        oc.surfaceWater = 1.2e18;
        oc.salinity = 35.0;
        oc.oceanWet.assign(n, 1);
        oc.marinePoolLevel.assign(n, ocean::DryWaterLevel);
        std::vector<float> elev(n, -3500.0f), precip(n, 1.0f);
        std::vector<geometry::Vec3> wind(n);
        for (size_t i = 0; i < n; ++i) {
            const auto u = g.centre[i];
            const auto f = geometry::geographicFrame(u);
            wind[i] = f.first * (12.0 * core::exact::sin(2.5 * u.z));
            const bool onContinent = u.z > 0.65;
            const bool onIsland = u.x > 0.65 && std::abs(u.y) < 0.35 && u.z > -0.10 && u.z < 0.30;
            if (onContinent || onIsland) {
                oc.oceanWet[i] = 0;
                elev[i] = 500.0f;
            }
        }
        ocean::OceanSolveInput in{
            .grid = g, .elevation = elev, .ocean = oc, .precipitation = precip,
            .timeYears = 4.5e9, .omega = 7.292115e-5, .surfaceKelvin = 288.0,
            .boilingKelvin = 373.15, .surfacePressurePa = 101325.0, .dryGases = {40.0, 21'000.0},
        };
        ocean::solveOcean(in, wind);
        require(oc.diagnostics.gyreConverged && oc.diagnostics.islandCount == 1,
                "Godfrey island gyre converged", double(level), oc.diagnostics.gyreRelativeResidual);
        std::vector<uint8_t> chanSides(n, 0);
        for (size_t i = 0; i < n; ++i)
            if (g.centre[i].x > 0.45 && g.centre[i].z > 0.15 && g.centre[i].z < 0.72)
                chanSides[i] = g.centre[i].y >= 0.0 ? 1 : 2;
        return ocean::measureOceanTransect(g, oc, elev, chanSides).volumeTransportM3S / 1.0e6;
    };
    const double q4 = runIslandTransport(4);
    const double q5 = runIslandTransport(5);
    require(std::abs(q4) > 1.0 && std::abs(q5) > 1.0 && (q4 * q5) > 0.0,
            "Godfrey island transport non-zero with consistent sign across L4 & L5", q4, q5);
    const double relIsland = std::abs(q4 - q5) / std::max(1.0, std::abs(q5));
    require(relIsland < 0.45, "Godfrey island transport consistent between L4 and L5", q4, q5);

    // 3b. Leung & Ghan (1998) directional rotated-ridge blocking (N-S ridge blocks zonal wind >> E-W ridge).
    const auto gTec = grid::cachedIcoGrid(5);
    const auto gSyn = grid::cachedIcoGrid(3);
    const auto plan = grid::cachedRemapPlan(gTec, gSyn);
    std::vector<float> hNS(size_t(gTec->cells), 0.0f), hEW(size_t(gTec->cells), 0.0f);
    for (int i = 0; i < gTec->cells; ++i) {
        const auto u = gTec->centre[size_t(i)];
        const double lon = core::exact::atan2(u.y, u.x);
        const double lat = core::exact::asin(std::clamp(u.z, -1.0, 1.0));
        if (std::abs(lat) < 0.45 && std::abs(lon) < 0.45) {
            hNS[size_t(i)] = float(1000.0 + 1800.0 * core::exact::sin(lon * 28.0));
            hEW[size_t(i)] = float(1000.0 + 1800.0 * core::exact::sin(lat * 28.0));
        }
    }
    const auto oroNS = weather::buildDirectionalOrography(*gTec, hNS, *gSyn, &plan->srcToDst);
    const auto oroEW = weather::buildDirectionalOrography(*gTec, hEW, *gSyn, &plan->srcToDst);
    const int probeCell = grid::locateCellUnit(*gSyn, {1.0, 0.0, 0.0});
    const geometry::Vec3 zonalWind{0.0, 1.0, 0.0};
    const double blockNS = weather::directionalRidgeBlocking(oroNS[size_t(probeCell)], zonalWind);
    const double blockEW = weather::directionalRidgeBlocking(oroEW[size_t(probeCell)], zonalWind);
    require(blockNS > 0.75 && blockEW < 0.65 && blockNS > blockEW + 0.15,
            "Directional orography distinguishes rotated N-S vs E-W ridges", blockNS, blockEW);

    // 3c. Spatial reactive basalt weathering kinetics (warm > 5x cold) + conservation.
    planet::Planet pWarm = planet::evolvePlanet(6403, 0.0, grid::PlanetaryGridSpec::fromLevels(3, 3, 5));
    pWarm.state.magmaOceanClosed = true;
    pWarm.state.co2Bar = 0.05;
    pWarm.state.surfacePressurePa = 101325.0;
    pWarm.climate.surfaceKelvin = 318.0;
    pWarm.state.boilingKelvin = 373.15;
    pWarm.ocean.surfaceWater = 1.3e18;
    pWarm.ocean.seaLevel = 0.0;
    const size_t n3 = size_t(pWarm.grid->cells);
    pWarm.ocean.oceanWet.assign(n3, 1);
    pWarm.ocean.marinePoolLevel.assign(n3, ocean::DryWaterLevel);
    pWarm.hydrology.freshwaterLevel.assign(n3, float(ocean::DryWaterLevel));
    pWarm.crust.magmaShare.assign(n3, 0.0f);
    pWarm.state.lithosphereM = 40'000.0;
    pWarm.lid.solidLid.assign(n3, 40'000.0f);
    pWarm.topography.elevation.assign(n3, -25.0f);
    pWarm.climate.temperature.assign(n3, 318.0f);
    pWarm.climate.precipitation.assign(n3, 1.0f);
    pWarm.crust.basalt.assign(n3, 7'000.0 * pWarm.grid->area[0]);
    pWarm.carbon.reactiveSeafloorCaCellMol.assign(n3, 2.0e17);
    pWarm.carbon.reactiveSeafloorCaMol = 2.0e17 * double(n3);
    planet::Planet pCold = pWarm;
    pCold.climate.surfaceKelvin = 276.0;
    pCold.climate.temperature.assign(n3, 276.0f);
    const auto cacheWarm = carbon::prepareCarbonWeathering(planet::planetCarbonView(pWarm));
    const auto cacheCold = carbon::prepareCarbonWeathering(planet::planetCarbonView(pCold));
    const auto rWarm = carbon::stepCarbonWeathering(cacheWarm, pWarm.carbon.reactiveSeafloorCaMol, 10'000.0, 7.2, 5.0e5);
    const auto rCold = carbon::stepCarbonWeathering(cacheCold, pCold.carbon.reactiveSeafloorCaMol, 10'000.0, 7.2, 5.0e5);
    require(rWarm.marineMol > 5.0 * rCold.marineMol && rCold.marineMol > 0.0,
            "Spatial reactive basalt weathering obeys Arrhenius warm/cold sensitivity", rWarm.marineMol, rCold.marineMol);
    std::cout << "  [3] Godfrey island (L4=" << q4 << " vs L5=" << q5 << " Sv), rotated orography & spatial basalt PASS\n";
}

// 4. 3-Resolution Operator Convergence (L3, L4, L5 — IDENTICAL physical constants) + 1v4 bit-exactness:
//    Flexure, Viscoplastic Lid + Thin-Sheet Validity, SubductionShadow, SIA+GIA, Moisture IMEX, Ocean Gyre.
void probe4ThreeResolutionConvergence(core::Workers& workers) {
    // 4a. Flexure (Watts 2001 / TS14) across L4, L5, L6 + GMG bounded iters + 1v4 bit-exactness.
    auto runFlexure = [&](int level, core::Workers* w, int& itersOut, double& bulgeOut) -> double {
        const auto g = grid::cachedIcoGrid(level);
        const size_t n = size_t(g->cells);
        constexpr double E = 70.0e9, Nu = 0.25, Te = 70'000.0, RhoM = 3300.0;
        const double D = E * Te * Te * Te / (12.0 * (1.0 - Nu * Nu));
        const double rigNorm = D / (RhoM * physics::Gravity);
        std::vector<double> rhs(n, 0.0), kNorm(n, 1.0), rig(n, rigNorm), sol(n, 0.0);
        std::vector<uint8_t> broken(g->edges.size(), 0);
        // Te = 70 km (alpha ~ 127 km) with SigmaM = 200 km is resolved on L4/L5/L6 while exercising
        // the 4th-order biharmonic operator strongly away from local Airy (-1000 m) with peripheral forebulge.
        constexpr double SigmaM = 200'000.0;
        for (size_t i = 0; i < n; ++i) {
            const double ang = core::exact::acos(std::clamp(g->centre[i].z, -1.0, 1.0));
            const double d = ang * geometry::PlanetRadius;
            rhs[i] = -1000.0 * core::exact::exp(-0.5 * (d / SigmaM) * (d / SigmaM));
        }
        isostasy::FlexWorkspace ws;
        const auto st = isostasy::solveFlexuralPlate(*g, ws, sol, rhs, kNorm, rig, broken, false, w);
        require(st.converged && st.relativeResidual < 1.0e-7 && st.iterations <= 25, "Flexure GMG-PCG converged rapidly", double(level), double(st.iterations));
        itersOut = st.iterations;
        bulgeOut = *std::max_element(sol.begin(), sol.end());
        return *std::min_element(sol.begin(), sol.end());
    };
    int it4 = 0, it5 = 0, it6 = 0, it6w = 0;
    double b4 = 0, b5 = 0, b6 = 0, b6w = 0;
    const double w4 = runFlexure(4, nullptr, it4, b4);
    const double w5 = runFlexure(5, nullptr, it5, b5);
    const double w6 = runFlexure(6, nullptr, it6, b6);
    const double w6w = runFlexure(6, &workers, it6w, b6w);
    require(w6 == w6w && b6 == b6w && it6 == it6w, "Class 1: Flexure 1-vs-4 workers bit-exact on L6", w6, w6w);
    require(w6 > -920.0 && w6 < -500.0 && b6 > 2.0, "Flexure exercises strong non-Airy biharmonic support & forebulge", w6, b6);
    require(std::abs(w5 - w6) < std::abs(w4 - w6) && std::abs(w5 - w6) / std::abs(w6) < 0.08,
            "Flexure peak deflection converges monotonically L4->L5->L6", std::abs(w4 - w6), std::abs(w5 - w6));

    // 4b. Viscoplastic lid + thin-sheet craton validity across L3, L4, L5 + 1v4 bit-exactness.
    auto runRheology = [&](int level, core::Workers* w) -> std::pair<double, double> {
        planet::Planet p = planet::evolvePlanet(6404, 0.0, grid::PlanetaryGridSpec::fromLevels(level, level, level <= 5 ? level + 2 : (level == 6 ? 7 : level)));
        const auto& g = *p.grid;
        const size_t n = size_t(g.cells);
        p.state.magmaOceanClosed = true;
        p.state.mantlePotentialKelvin = 1600.0;
        p.climate.surfaceKelvin = 288.0;
        p.state.lithosphereM = 95'000.0;
        p.tectonics.nucleated = true;
        p.lid.solidLid.assign(n, 70'000.0f);
        p.lid.velocity.assign(n, geometry::Vec3{});
        p.tectonics.damage.assign(n, 0.0f);
        p.crust.felsic.assign(n, 0.0);
        p.crust.basalt.assign(n, 0.0);
        p.crust.sediment.assign(n, 0.0);
        p.crust.basaltSediment.assign(n, 0.0);
        p.crust.cratonKeel.assign(n, 0.0f);
        p.crust.basement.assign(n, petrology::Basement::Oceanic);
        p.topography.elevation.assign(n, -3500.0f);
        for (size_t i = 0; i < n; ++i) {
            const auto u = g.centre[i];
            const double ang = core::exact::acos(std::clamp(u.x, -1.0, 1.0));
            const double wCraton = 1.0 / (1.0 + core::exact::exp((ang - 0.55) / 0.08));
            p.crust.cratonKeel[i] = float(0.95 * wCraton);
            p.lid.solidLid[i] = float(70'000.0 + 130'000.0 * wCraton);
            p.crust.felsic[i] = (38'000.0 * wCraton) * g.area[i];
            p.crust.basalt[i] = (7'000.0 * (1.0 - 0.4 * wCraton)) * g.area[i];
            p.topography.elevation[i] = float(-3500.0 + 4200.0 * wCraton);
            if (wCraton > 0.5) p.crust.basement[i] = petrology::Basement::Craton;
        }
        for (size_t k = 0; k < p.mantle.velEast.size(); ++k) {
            p.mantle.velEast[k] = 0.04;
            p.mantle.velNorth[k] = 0.0;
        }
        tectonics::TectonicsScratch sc;
        tectonics::solvePlateRheology(planet::planetTectonicsContext(p), 2.0e5, {}, w, sc);
        require(p.tectonics.lastSolveConverged, "Rheology converged on 3-res probe", double(level), p.tectonics.lastForceError);
        double rmsSum = 0.0, areaSum = 0.0, cratStrain = 0.0, cratArea = 0.0, ocnStrain = 0.0, ocnArea = 0.0;
        for (size_t i = 0; i < n; ++i) {
            const double v2 = dot(p.lid.velocity[i], p.lid.velocity[i]);
            rmsSum += v2 * g.area[i];
            areaSum += g.area[i];
            const double e = double(p.lid.strainRate[i]);
            if (p.crust.cratonKeel[i] > 0.7f) { cratStrain += e * g.area[i]; cratArea += g.area[i]; }
            else if (p.crust.cratonKeel[i] < 0.05f) { ocnStrain += e * g.area[i]; ocnArea += g.area[i]; }
        }
        const double rms = std::sqrt(rmsSum / areaSum);
        const double ratio = (cratStrain / std::max(1.0, cratArea)) / std::max(1.0e-30, ocnStrain / std::max(1.0, ocnArea));
        return {rms, ratio};
    };
    const auto [v3, r3] = runRheology(3, nullptr);
    const auto [v4, r4] = runRheology(4, nullptr);
    const auto [v5, r5] = runRheology(5, nullptr);
    const auto [v5w, r5w] = runRheology(5, &workers);
    require(v5 == v5w && r5 == r5w, "Class 1: Rheology 1-vs-4 workers bit-exact", v5, v5w);
    require(r3 < 0.20 && r4 < 0.20 && r5 < 0.20, "Thin-sheet craton rigidity preserved across L3/L4/L5", r4, r5);
    require(std::abs(v4 - v5) <= std::abs(v3 - v5) + 0.002 && std::abs(v4 - v5) / std::max(1e-6, v5) < 0.15,
            "Viscoplastic lid RMS velocity consistent across L3->L4->L5", v4, v5);

    // 4c. SubductionShadow pure SI reach across L4, L5, L6 (zero 1-ring distortion).
    auto checkShadow = [](int level, double lidM, double minChordM, double maxChordM) -> bool {
        planet::Planet p = planet::evolvePlanet(6404, 0.0, grid::PlanetaryGridSpec::fromLevels(level, level, level <= 5 ? level + 2 : (level == 6 ? 7 : level)));
        const auto& g = *p.grid;
        const size_t n = size_t(g.cells);
        p.state.magmaOceanClosed = true;
        p.state.mantlePotentialKelvin = 1580.0;
        p.climate.surfaceKelvin = 288.0;
        p.state.surfaceThermalResponse = 0.0;
        p.state.lithosphereM = lidM;
        p.lid.solidLid.assign(n, float(lidM));
        p.lid.velocity.assign(n, geometry::Vec3{});
        p.crust.magmaShare.assign(n, 0.0f);
        p.crust.felsic.assign(n, 0.0);
        p.crust.basalt.assign(n, 0.0);
        for (size_t i = 0; i < n; ++i) p.crust.basalt[i] = 6'000.0 * g.area[i];
        const int donor = 20;
        const int over = g.neighbors[size_t(donor)][0];
        const int e0 = g.cellEdges[size_t(donor)][0];
        const geometry::Vec3 dir0 = normalized(g.centre[size_t(over)] - g.centre[size_t(donor)]);
        int target = -1;
        for (int c = 0; c < g.cells; ++c) {
            if (c == donor || c == over) continue;
            const geometry::Vec3 step = g.centre[size_t(c)] - g.centre[size_t(donor)];
            const double chordM = length(step) * geometry::PlanetRadius;
            if (dot(step, dir0) < -0.5 * length(step) && chordM >= minChordM && chordM <= maxChordM) {
                target = c;
                break;
            }
        }
        require(target >= 0, "Found trailing test cell for SubductionShadow check", double(level));
        int targetEdge = -1;
        for (uint8_t k = 0; k < g.degree[size_t(target)]; ++k) {
            const int nb = g.neighbors[size_t(target)][k];
            if (nb != donor && nb != over) { targetEdge = g.cellEdges[size_t(target)][k]; break; }
        }
        p.lid.solidLid[size_t(target)] = float(std::max(lidM, 42'000.0));
        p.tectonics.damage.assign(n, 0.8f);
        p.tectonics.underthrust.clear();
        tectonics::SlabPathContact existing{};
        existing.donor = donor;
        existing.edge = e0;
        existing.path.signedAttachedKg = 1.0e20;
        tectonics::SlabPathParcel parcel{};
        parcel.farM = 250'000.0;
        parcel.intake.material.basalt = 1.0e12;
        existing.path.pending.push_back(parcel);
        p.tectonics.underthrust.push_back(existing);
        const auto& te = g.edges[size_t(targetEdge)];
        p.lid.velocity[size_t(target)] = te.normal * (te.left == target ? 0.05 : -0.05);
        std::vector<double> comp(g.edges.size(), 0.0), locClose(g.edges.size(), 0.0);
        comp[size_t(targetEdge)] = 5.0e12;
        locClose[size_t(targetEdge)] = 0.05;
        tectonics::subductCrust(planet::planetSubductionContext(p), 1.0e6, nullptr, comp, {}, {}, locClose);
        for (const auto& u : p.tectonics.underthrust)
            if (u.donor == target && u.edge == targetEdge) return true;
        return false;
    };
    // Thin plate (18 km -> pi*alpha ~ 115 km) must NOT shadow trailing cells > 200 km on L4, L5, or L6;
    // mature plate (85 km -> pi*alpha ~ 295 km) MUST shadow cells inside 260 km on L5 & L6.
    for (int lvl : {4, 5, 6})
        require(checkShadow(lvl, 18'000.0, 200'000.0, 520'000.0),
                "Thin-plate SubductionShadow does not block beyond SI reach", double(lvl));
    for (int lvl : {5, 6})
        require(!checkShadow(lvl, 85'000.0, 150'000.0, 260'000.0),
                "Mature-plate SubductionShadow blocks inside SI reach", double(lvl));

    // 4d. Shallow-Ice SIA + GIA + paleoglacial flowFluxVecM2 (Bueler et al. 2005) across L3, L4, L5 + 1v4 bit-exact.
    auto runSia = [&](int level, core::Workers* w, double& volErrOut, double& giaOut,
                      std::vector<geometry::Vec3>* flowVecOut = nullptr) -> double {
        const auto g = grid::cachedIcoGrid(level);
        const size_t n = size_t(g->cells);
        std::vector<float> bed(n, 500.0f);
        std::vector<uint8_t> wet(n, 0);
        std::vector<double> surfT(n, 250.0), geo(n, 0.055), h(n, 0.0);
        std::vector<float> flux(n, 0.0f);
        std::vector<geometry::Vec3> flowVec(n, geometry::Vec3{});
        constexpr double SigmaM = 1'100'000.0;
        double v0 = 0.0;
        for (size_t i = 0; i < n; ++i) {
            const double d = core::exact::acos(std::clamp(g->centre[i].z, -1.0, 1.0)) * geometry::PlanetRadius;
            const double val = 2400.0 * core::exact::exp(-0.5 * (d / SigmaM) * (d / SigmaM));
            h[i] = val > 10.0 ? val : 0.0;
            v0 += h[i] * g->area[i];
        }
        glaciology::ShallowIceScratch sc;
        const auto res = glaciology::stepShallowIceFlow(*g, bed, wet, 0.0, surfT, geo, h, flux, 5.0e4, sc, w, {}, flowVec);
        double v1 = res.calvedIceVolM3;
        glaciology::IceState ice{};
        ice.thicknessM.resize(n);
        ice.giaEffectiveLoadM.assign(n, 0.0f);
        for (size_t i = 0; i < n; ++i) {
            v1 += h[i] * g->area[i];
            ice.thicknessM[i] = float(h[i]);
        }
        glaciology::relaxGiaLoad(ice, 5.0e4, 1600.0, w);
        giaOut = double(*std::max_element(ice.giaEffectiveLoadM.begin(), ice.giaEffectiveLoadM.end()));
        volErrOut = std::abs(v1 - v0) / std::max(1.0, v0);
        if (flowVecOut) *flowVecOut = std::move(flowVec);
        return *std::max_element(h.begin(), h.end());
    };
    double eIce3 = 0, eIce4 = 0, eIce5 = 0, eIce5w = 0;
    double gia3 = 0, gia4 = 0, gia5 = 0, gia5w = 0;
    std::vector<geometry::Vec3> flow5, flow5w;
    const double hIce3 = runSia(3, nullptr, eIce3, gia3);
    const double hIce4 = runSia(4, nullptr, eIce4, gia4);
    const double hIce5 = runSia(5, nullptr, eIce5, gia5, &flow5);
    const double hIce5w = runSia(5, &workers, eIce5w, gia5w, &flow5w);
    require(hIce5 == hIce5w && gia5 == gia5w && flow5 == flow5w && !flow5.empty(),
            "Class 1: SIA + GIA + flowFluxVecM2 1-vs-4 workers bit-exact on L5", hIce5, hIce5w);
    require(eIce3 < 1e-12 && eIce4 < 1e-12 && eIce5 < 1e-12, "SIA ice volume conserved < 1e-12 across L3/L4/L5", eIce4, eIce5);
    require(std::abs(hIce4 - hIce5) < std::abs(hIce3 - hIce5) && std::abs(hIce4 - hIce5) / hIce5 < 0.05
                && std::abs(gia4 - gia5) < std::abs(gia3 - gia5),
            "SIA dome apex & GIA effective load converge monotonically L3->L4->L5",
            std::abs(hIce3 - hIce5), std::abs(hIce4 - hIce5));

    // 4e. Moisture IMEX diffusion across L3, L4, L5 (mass conservation + monotone convergence).
    auto runMoist = [&](int level, double& massErrOut) -> double {
        const auto g = grid::cachedIcoGrid(level);
        const size_t n = size_t(g->cells);
        std::vector<float> q(n, 0.0f);
        double m0 = 0.0;
        for (size_t i = 0; i < n; ++i) {
            q[i] = float(1.0 + 0.8 * core::exact::exp(-4.0 * g->centre[i].z * g->centre[i].z));
            m0 += double(q[i]) * g->area[i];
        }
        weather::diffuseMoistureImplicit(*g, q, 2.5e12, &workers);
        double m1 = 0.0;
        for (size_t i = 0; i < n; ++i) m1 += double(q[i]) * g->area[i];
        massErrOut = std::abs(m1 - m0) / m0;
        const int eq = grid::locateCellUnit(*g, {1.0, 0.0, 0.0});
        return double(q[size_t(eq)]);
    };
    double eM3 = 0, eM4 = 0, eM5 = 0;
    const double m3 = runMoist(3, eM3);
    const double m4 = runMoist(4, eM4);
    const double m5 = runMoist(5, eM5);
    require(eM3 < 1e-6 && eM4 < 1e-6 && eM5 < 1e-6, "Moisture IMEX conserves area-weighted mass across L3/L4/L5", eM4, eM5);
    require(std::abs(m4 - m5) < std::abs(m3 - m5) + 1e-4 && std::abs(m4 - m5) < 0.02,
            "Moisture IMEX equatorial value converges across L3->L4->L5", std::abs(m3 - m5), std::abs(m4 - m5));

    // 4f. Non-symmetric Stommel ocean gyre circulation across L3, L4, L5 + 1v4 bit-exact:
    //     Integrated subtropical gyre transport (Sverdrup balance) converges across L3->L4->L5,
    //     while peak western-boundary speed sharpens physically as mesh spacing approaches L_S = 100 km.
    auto runOceanGyre = [&](int level, core::Workers* w) -> std::pair<double, double> {
        const auto g = grid::cachedIcoGrid(level);
        const size_t n = size_t(g->cells);
        ocean::OceanState oc{};
        oc.seaLevel = 0.0; oc.surfaceWater = 1.0e18; oc.salinity = 35.0;
        oc.oceanWet.assign(n, 0);
        oc.marinePoolLevel.assign(n, ocean::DryWaterLevel);
        std::vector<float> elev(n, 500.0f), precip(n, 1.0f);
        for (size_t i = 0; i < n; ++i) {
            const auto u = g->centre[i];
            if (u.x > 0.15 && std::abs(u.z) < 0.72) { oc.oceanWet[i] = 1; elev[i] = -4000.0f; }
        }
        ocean::OceanSolveInput in{
            .grid = *g, .elevation = elev, .ocean = oc, .precipitation = precip,
            .timeYears = 4.5e9, .omega = 7.292115e-5, .surfaceKelvin = 288.0,
            .boilingKelvin = 373.15, .surfacePressurePa = 101325.0, .dryGases = {40.0, 21'000.0},
        };
        ocean::solveOcean(in, {}, w);
        require(oc.diagnostics.gyreConverged, "Ocean gyre converged across L3/L4/L5", double(level), oc.diagnostics.gyreRelativeResidual);
        // Sverdrup interior meridional transport across subtropical gyre midline z = 0.35 in eastern half (y > 0.05).
        std::vector<uint8_t> sides(n, 0);
        for (size_t i = 0; i < n; ++i)
            if (oc.oceanWet[i] && g->centre[i].y > 0.05) sides[i] = g->centre[i].z >= 0.35 ? 1 : 2;
        const double qSv = std::abs(ocean::measureOceanTransect(*g, oc, elev, sides).volumeTransportM3S) / 1.0e6;
        double maxSpeed = 0.0;
        for (size_t i = 0; i < n; ++i) if (oc.oceanWet[i]) maxSpeed = std::max(maxSpeed, length(oc.oceanCurrent[i]));
        return {qSv, maxSpeed};
    };
    const auto [qO3, uO3] = runOceanGyre(3, nullptr);
    const auto [qO4, uO4] = runOceanGyre(4, nullptr);
    const auto [qO5, uO5] = runOceanGyre(5, nullptr);
    const auto [qO5w, uO5w] = runOceanGyre(5, &workers);
    require(qO5 == qO5w && uO5 == uO5w, "Class 1: Ocean gyre 1-vs-4 workers bit-exact", qO5, qO5w);
    require(qO3 > 1.0 && qO4 > 1.0 && qO5 > 1.0 && std::abs(qO4 - qO5) / qO5 < 0.25 && uO5 > uO4,
            "Ocean gyre Sverdrup transport converges across L3/L4/L5 while WBC sharpens toward L_S", qO4, qO5);

    std::cout << "  [4] 3-res convergence (Flexure=" << w4 << "/" << w5 << "/" << w6
              << "m [bulge=" << b6 << "m], SIA=" << hIce3 << "/" << hIce4 << "/" << hIce5
              << "m, Moist=" << m3 << "/" << m4 << "/" << m5 << ", 1v4 bit-exact) PASS\n";
}

// 5. Impact phase-shift (cell-centre -> cell-edge) & resolution invariance (L4, L5, L6).
void probe5ImpactPhaseShiftInvariance() {
    constexpr double R = 40'000.0; // 40 km crater radius
    constexpr double DepthM = 2'500.0;
    const double physicalBowlArea = 0.5 * std::numbers::pi * (0.88 * R) * (0.88 * R);
    double refExcavated = -1.0;
    for (int level : {4, 5, 6}) {
        const auto g = grid::cachedIcoGrid(level);
        const int c0 = grid::locateCellUnit(*g, normalized(geometry::Vec3{0.6, 0.5, 0.62}));
        const geometry::Vec3 centreDir = g->centre[size_t(c0)];
        const geometry::Vec3 edgeDir = normalized(g->centre[size_t(c0)]
            + g->centre[size_t(g->neighbors[size_t(c0)][0])]
            + g->centre[size_t(g->neighbors[size_t(c0)][1])]);
        for (const geometry::Vec3& dir : {centreDir, edgeDir}) {
            planet::Planet p = planet::evolvePlanet(6405, 0.0, grid::PlanetaryGridSpec::fromLevels(level, level, level <= 5 ? level + 2 : (level == 6 ? 7 : level)));
            const size_t n = size_t(g->cells);
            p.crust.magmaShare.assign(n, 0.0f);
            p.crust.felsic.assign(n, 0.0);
            p.crust.basalt.assign(n, 0.0);
            p.crust.sediment.assign(n, 0.0);
            p.crust.basaltSediment.assign(n, 0.0);
            for (size_t i = 0; i < n; ++i) p.crust.felsic[i] = 30'000.0 * g->area[i];
            impacts::ImpactCrater cr{};
            cr.id = 64000ULL + uint64_t(level);
            cr.unitDir = dir;
            cr.formedAtYears = 1.0e6;
            cr.radiusM = R;
            cr.depthM = DepthM;
            cr.rimHeightM = 600.0;
            cr.ejectaRadiusM = 104'000.0;
            cr.cosReach = core::exact::cos(cr.ejectaRadiusM / geometry::PlanetRadius);
            cr.freshness = 1.0;
            p.impacts.craters.push_back(cr);
            auto ictx = planet::planetImpactContext(p);
            const bool didExc = impacts::applyCratersToPlanet(ictx);
            require(didExc, "40 km impact excavated conservatively", double(level));
            double excavated = 0.0, deposited = 0.0;
            for (size_t i = 0; i < n; ++i) {
                const double dFel = 30'000.0 * g->area[i] - p.crust.felsic[i];
                const double dSed = p.crust.sediment[i];
                require(!(dFel > 1.0 && dSed > 1.0), "Cavity and ejecta collar strictly disjoint", double(level));
                excavated += std::max(0.0, dFel);
                deposited += dSed;
            }
            const double massErr = std::abs(excavated - deposited) / std::max(1.0, excavated);
            require(massErr < 1.0e-10 && excavated > DepthM * physicalBowlArea,
                    "40 km crater conserves excavated->ejecta mass across centre/edge & L4/L5/L6", massErr, excavated);
            if (refExcavated < 0.0) refExcavated = excavated;
            require(std::abs(excavated - refExcavated) / refExcavated < 1.0e-10,
                    "Excavated volume invariant across phase shift & L4/L5/L6", excavated, refExcavated);
        }
    }
    std::cout << "  [5] Impact 40 km phase-shift (centre->edge) & L4/L5/L6 invariance (V="
              << (refExcavated / 1.0e9) << " km^3, <1e-12 err) PASS\n";
}

// 6. Time-step refinement (dt vs 2 * dt/2) & whole-Planet transactional rollback across all 4 modes.
void probe6TimeStepRefinementAndTransactionalRollback() {
    // 6a. SIA dt vs 2 * dt/2 quantitative convergence.
    const auto g4 = grid::cachedIcoGrid(4);
    const size_t n4 = size_t(g4->cells);
    std::vector<float> bed(n4, 400.0f);
    std::vector<uint8_t> wet(n4, 0);
    std::vector<double> surfT(n4, 248.0), geo(n4, 0.055), h1(n4, 0.0);
    for (size_t i = 0; i < n4; ++i) {
        const double d = core::exact::acos(std::clamp(g4->centre[i].z, -1.0, 1.0)) * geometry::PlanetRadius;
        if (d < 1'200'000.0) h1[i] = 2200.0 * (1.0 - (d / 1'200'000.0) * (d / 1'200'000.0));
    }
    std::vector<double> h2 = h1;
    std::vector<float> f1(n4, 0.0f), f2(n4, 0.0f);
    glaciology::ShallowIceScratch sc;
    glaciology::stepShallowIceFlow(*g4, bed, wet, 0.0, surfT, geo, h1, f1, 4.0e4, sc);
    glaciology::stepShallowIceFlow(*g4, bed, wet, 0.0, surfT, geo, h2, f2, 2.0e4, sc);
    glaciology::stepShallowIceFlow(*g4, bed, wet, 0.0, surfT, geo, h2, f2, 2.0e4, sc);
    double num = 0.0, den = 0.0;
    for (size_t i = 0; i < n4; ++i) {
        num += (h1[i] - h2[i]) * (h1[i] - h2[i]) * g4->area[i];
        den += h2[i] * h2[i] * g4->area[i];
    }
    const double dtRelErr = std::sqrt(num / std::max(1.0, den));
    require(dtRelErr < 0.05, "SIA dt vs 2 * dt/2 relative L2 error < 5%", dtRelErr);

    // 6a2. Moisture IMEX dt vs 2 * dt/2 quantitative convergence.
    std::vector<float> mq1(n4), mq2(n4);
    for (size_t i = 0; i < n4; ++i)
        mq1[i] = mq2[i] = float(1.0 + 0.8 * core::exact::exp(-4.0 * g4->centre[i].z * g4->centre[i].z));
    weather::diffuseMoistureImplicit(*g4, mq1, 1.0e12);
    weather::diffuseMoistureImplicit(*g4, mq2, 0.5e12);
    weather::diffuseMoistureImplicit(*g4, mq2, 0.5e12);
    double mNum = 0.0, mDen = 0.0;
    for (size_t i = 0; i < n4; ++i) {
        const double d = double(mq1[i]) - double(mq2[i]);
        mNum += d * d * g4->area[i];
        mDen += double(mq2[i]) * double(mq2[i]) * g4->area[i];
    }
    const double moistDtErr = std::sqrt(mNum / std::max(1.0, mDen));
    require(moistDtErr < 0.02, "Moisture IMEX dt vs 2 * dt/2 relative L2 error < 2%", moistDtErr);

    // 6b. Whole-Planet transactional rollback across all 4 modes (recovery, exhaustion, mid-retry cancel, flexure).
    planet::Planet base = planet::evolvePlanet(6406, 5.0e6, grid::PlanetaryGridSpec::fromLevels(3, 3, 5));
    const double dtReq = 5.0e4;
    planet::GeologicalStepBuffers buffers;

    // Mode 1: transient failure -> automatic dt/2 recovery commits cleanly.
    {
        planet::Planet p = base;
        auto fault = std::make_shared<planet::GeologyFaultInjection>();
        fault->kind = planet::GeologyFaultKind::RheologyNonConvergent;
        fault->remainingFailures = 1;
        p.faultInjection = fault;
        const auto st = planet::commitTransactionalStep(p, dtReq, nullptr, buffers);
        require(st.committed && st.retriesUsed == 1 && st.committedDtYears == 0.5 * dtReq,
                "Transactional step recovers cleanly via dt/2 on transient failure", st.committedDtYears, dtReq);
    }
    // Mode 2: permanent exhaustion -> exact Planet == before rollback.
    {
        planet::Planet p = base;
        auto fault = std::make_shared<planet::GeologyFaultInjection>();
        fault->kind = planet::GeologyFaultKind::CrustCflExhausted;
        fault->remainingFailures = -1;
        p.geologyPolicy.maxRetryHalvings = 2;
        p.faultInjection = fault;
        const planet::Planet before = p;
        const auto st = planet::commitTransactionalStep(p, dtReq, nullptr, buffers);
        require(!st.committed && st.reason == planet::GeologyFailureReason::CrustCflExhausted,
                "Permanent exhaustion reports CrustCflExhausted");
        p.lastGeologyStatus = before.lastGeologyStatus;
        require(p == before, "Whole-Planet rollback bit-exact after permanent exhaustion");
    }
    // Mode 3: cooperative cancel mid-retry -> exact Planet == before rollback.
    {
        planet::Planet p = base;
        std::atomic<bool> cancel{false};
        auto fault = std::make_shared<planet::GeologyFaultInjection>();
        fault->kind = planet::GeologyFaultKind::RheologyNonConvergent;
        fault->remainingFailures = 1;
        fault->triggerCancelAfterFailure = &cancel;
        p.faultInjection = fault;
        const planet::Planet before = p;
        const auto st = planet::commitTransactionalStep(p, dtReq, nullptr, buffers, &cancel);
        require(!st.committed && st.reason == planet::GeologyFailureReason::Cancelled,
                "Mid-retry cooperative cancellation aborts cleanly");
        p.lastGeologyStatus = before.lastGeologyStatus;
        require(p == before, "Whole-Planet rollback bit-exact after mid-retry cancel");
    }
    // Mode 4: flexure non-convergence -> exact Planet == before rollback.
    {
        planet::Planet p = base;
        auto fault = std::make_shared<planet::GeologyFaultInjection>();
        fault->kind = planet::GeologyFaultKind::FlexureNonConvergent;
        fault->remainingFailures = -1;
        p.geologyPolicy.maxRetryHalvings = 1;
        p.faultInjection = fault;
        const planet::Planet before = p;
        const auto st = planet::commitTransactionalStep(p, dtReq, nullptr, buffers);
        require(!st.committed && st.reason == planet::GeologyFailureReason::FlexureDidNotConverge,
                "Flexure non-convergence cleanly rejected by transactional step");
        p.lastGeologyStatus = before.lastGeologyStatus;
        require(p == before, "Whole-Planet rollback bit-exact after flexure non-convergence");
    }
    std::cout << "  [6] Time-step refinement (SIA dt vs 2*dt/2 err=" << (dtRelErr * 100.0)
              << "%) & 4-mode transactional rollback PASS\n";
}

// 7. Stage D SynopticClimate split ({4, 5, 5}) conservation & 1v4 bit-exactness, plus
//    #65 Desktop Performance & Memory SLO Gate on Standard {5, 5, 7} (Planet + World +
//    WorldSnapshot + RegionalFieldPatch footprint and advanceWorld live frame budget).
void probe7SynopticSplitAndDesktopSlo(core::Workers& workers) {
    // 7a. Stage D SynopticGrid climate split (synopticLevel=4 vs tectonicLevel=5):
    //     Verifies positive area-weighted precipitation, physical lapse-rate cooling on mountain peaks,
    //     exact marine SST preservation, zero dry-cell FreezeTemp coastal contamination, zero spurious
    //     tropopause-clamp inversion warming, updateMeanRain empty-oceanWet path, and 1v4 bit-exactness.
    planet::Planet p1 = planet::evolvePlanet(6501, 0.0, grid::PlanetaryGridSpec{4, 5, 5});
    const auto& g = *p1.grid;
    const size_t n = size_t(g.cells);
    p1.state.magmaOceanClosed = true;
    p1.climate.surfaceKelvin = 290.0;
    p1.climate.weatherDatumM = 0.0;
    p1.state.boilingKelvin = 373.15;
    p1.state.surfacePressurePa = 101'325.0;
    p1.state.co2Bar = 0.001;
    p1.ocean.surfaceWater = 1.35e18;
    p1.ocean.seaLevel = 0.0;
    p1.ocean.salinity = 35.0;
    p1.ocean.oceanWet.assign(n, 1);
    p1.ocean.marinePoolLevel.assign(n, ocean::DryWaterLevel);
    p1.ocean.seaSurfaceTemp.assign(n, 302.0f);
    p1.topography.elevation.assign(n, -3000.0f);
    p1.crust.magmaShare.assign(n, 0.0f);
    p1.mantleTemp.assign(n, 0.0f);
    int peakCell = -1, lowlandCell = -1, coastLandCell = -1, polarPeakCell = -1;
    for (size_t i = 0; i < n; ++i) {
        const auto u = g.centre[i];
        if (u.x > 0.35 && std::abs(u.z) < 0.45) {
            p1.ocean.oceanWet[i] = 0;
            p1.ocean.seaSurfaceTemp[i] = 271.35f; // dry-cell FreezeTemp sentinel (must not bleed into coastal SST!)
            const bool isPeak = (u.x > 0.92 && std::abs(u.z) < 0.12);
            p1.topography.elevation[i] = isPeak ? 4200.0f : 200.0f;
            if (isPeak && peakCell < 0) peakCell = int(i);
            if (!isPeak && lowlandCell < 0 && u.x > 0.70 && std::abs(u.z) < 0.12) lowlandCell = int(i);
            if (!isPeak && coastLandCell < 0 && u.x > 0.36 && u.x < 0.45 && std::abs(u.z) < 0.12) coastLandCell = int(i);
        } else if (u.z > 0.88) {
            // Polar high plateau (> tropopause clamp altitude) to test zero inversion-warming artifact.
            p1.ocean.oceanWet[i] = 0;
            p1.ocean.seaSurfaceTemp[i] = 271.35f;
            p1.topography.elevation[i] = 6500.0f;
            if (polarPeakCell < 0) polarPeakCell = int(i);
        }
    }
    require(peakCell >= 0 && lowlandCell >= 0 && coastLandCell >= 0 && polarPeakCell >= 0,
            "Stage D climate probe located peak, lowland, coastal & polar plateau cells");
    planet::Planet p4 = p1;
    // Reference unsplit L5 climate on identical TectonicGrid fields (synopticLevel == tectonicLevel == 5).
    planet::Planet pRef = p1;
    pRef.grids = grid::makePlanetaryGrids({5, 5, 5});
    { auto c1 = planet::planetClimateContext(p1); weather::finalizeClimate(c1, nullptr, nullptr); }
    { auto c4 = planet::planetClimateContext(p4); weather::finalizeClimate(c4, nullptr, &workers); }
    { auto cR = planet::planetClimateContext(pRef); weather::finalizeClimate(cR, nullptr, nullptr); }
    require(p1.climate.precipitation == p4.climate.precipitation
                && p1.climate.temperature == p4.climate.temperature,
            "Stage D SynopticClimate split is 1-vs-4 worker bit-exact");
    require(p1.climate.temperature[size_t(peakCell)] + 15.0f < p1.climate.temperature[size_t(lowlandCell)],
            "Stage D SynopticClimate applies fine TectonicGrid lapse-rate cooling on peaks",
            p1.climate.temperature[size_t(peakCell)], p1.climate.temperature[size_t(lowlandCell)]);
    require(std::abs(p1.climate.temperature[size_t(coastLandCell)] - pRef.climate.temperature[size_t(coastLandCell)]) < 3.0f
                && p1.climate.temperature[size_t(coastLandCell)] > 285.0f,
            "Stage D coastal land matches unsplit L5 climate without FreezeTemp SST bleed",
            p1.climate.temperature[size_t(coastLandCell)], pRef.climate.temperature[size_t(coastLandCell)]);
    require(std::abs(p1.climate.temperature[size_t(polarPeakCell)] - pRef.climate.temperature[size_t(polarPeakCell)]) < 3.0f
                && p1.climate.temperature[size_t(polarPeakCell)] < 255.0f,
            "Stage D polar high plateau matches unsplit L5 climate with zero tropopause-clamp warming",
            p1.climate.temperature[size_t(polarPeakCell)], pRef.climate.temperature[size_t(polarPeakCell)]);
    double meanPrecip = 0.0, areaSum = 0.0;
    size_t wetMarineChecked = 0;
    for (size_t i = 0; i < n; ++i) {
        require(std::isfinite(p1.climate.precipitation[i]) && p1.climate.precipitation[i] >= 0.0f,
                "Stage D remapped precipitation is finite and non-negative");
        if (ocean::marineWetAt(p1.ocean, p1.topography.elevation, i)) {
            require(p1.climate.temperature[i] == p1.ocean.seaSurfaceTemp[i],
                    "Stage D preserves exact marine SST on wet cells",
                    p1.climate.temperature[i], p1.ocean.seaSurfaceTemp[i]);
            ++wetMarineChecked;
        }
        meanPrecip += double(p1.climate.precipitation[i]) * g.area[i];
        areaSum += g.area[i];
    }
    require(wetMarineChecked > n / 2, "Stage D verified exact marine SST across ocean cells", double(wetMarineChecked));
    meanPrecip /= areaSum;
    require(meanPrecip > 0.3 && meanPrecip < 3.0, "Stage D global mean precipitation stays in Earth range", meanPrecip);

    // 7a-ii. updateMeanRain (oceanTemperature == nullptr, empty oceanWet fallback path):
    planet::Planet pRain1 = p1;
    pRain1.ocean.oceanWet.clear();
    planet::Planet pRain4 = pRain1;
    { auto c1 = planet::planetClimateContext(pRain1); weather::updateMeanRain(c1, nullptr); }
    { auto c4 = planet::planetClimateContext(pRain4); weather::updateMeanRain(c4, &workers); }
    require(pRain1.climate.precipitation == pRain4.climate.precipitation
                && pRain1.climate.temperature == pRain4.climate.temperature,
            "Stage D updateMeanRain (empty oceanWet) is 1-vs-4 worker bit-exact");
    double rainMean = 0.0;
    for (size_t i = 0; i < n; ++i) {
        rainMean += double(pRain1.climate.precipitation[i]) * g.area[i];
        if (ocean::marineWetAt(pRain1.ocean, pRain1.topography.elevation, i)) {
            const double cosLat = std::sqrt(std::max(0.0, 1.0 - g.centre[i].z * g.centre[i].z));
            const float expectedSst = float(ocean::equilibriumOceanSst(
                cosLat, pRain1.climate.surfaceKelvin, pRain1.state.boilingKelvin, pRain1.ocean.salinity));
            require(pRain1.climate.temperature[i] == expectedSst,
                    "Stage D updateMeanRain preserves exact equilibriumOceanSst on marine cells",
                    pRain1.climate.temperature[i], expectedSst);
        }
    }
    rainMean /= areaSum;
    require(rainMean > 0.3 && rainMean < 3.0, "Stage D updateMeanRain mean precip stays in Earth range", rainMean);

    // 7a-iii. Stage D inland freshwater preservation (zero marine cells, 100% of surfaceWater in warm inland freshwater sea):
    //         Must conservatively preserve freshwater onto SynopticGrid so open-water evaporation drives rain.
    planet::Planet pFresh1 = p1;
    pFresh1.ocean.oceanWet.assign(n, 0);
    pFresh1.ocean.marinePoolLevel.assign(n, ocean::DryWaterLevel);
    pFresh1.topography.elevation.assign(n, 200.0f);
    pFresh1.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);
    pFresh1.hydrology.freshwaterCellM3.assign(n, 0.0);
    double freshVol = 0.0;
    for (size_t i = 0; i < n; ++i) {
        const auto u = g.centre[i];
        if (u.x > 0.40 && std::abs(u.z) < 0.45) {
            pFresh1.hydrology.freshwaterLevel[i] = double(pFresh1.topography.elevation[i]) + 50.0;
            pFresh1.hydrology.freshwaterCellM3[i] = 50.0 * g.area[i];
            freshVol += pFresh1.hydrology.freshwaterCellM3[i];
        }
    }
    pFresh1.hydrology.freshwaterVolume = freshVol;
    pFresh1.ocean.surfaceWater = freshVol;
    planet::Planet pFresh4 = pFresh1;
    { auto c1 = planet::planetClimateContext(pFresh1); weather::finalizeClimate(c1, nullptr, nullptr); }
    { auto c4 = planet::planetClimateContext(pFresh4); weather::finalizeClimate(c4, nullptr, &workers); }
    require(pFresh1.climate.precipitation == pFresh4.climate.precipitation
                && pFresh1.climate.temperature == pFresh4.climate.temperature,
            "Stage D inland freshwater split climate is 1-vs-4 worker bit-exact");
    double freshRainMean = 0.0;
    for (size_t i = 0; i < n; ++i) freshRainMean += double(pFresh1.climate.precipitation[i]) * g.area[i];
    freshRainMean /= areaSum;
    require(freshRainMean > 0.05,
            "Stage D SynopticClimate preserves inland freshwater open-water evaporation & precipitation",
            freshRainMean);

    // 7a-iv. Narrow sub-50% freshwater lake (7 cells on L4 TectonicGrid mapped onto L3 SynopticGrid):
    //        Conservative fractional lake coverage must prevent evaporation cliff (split ~ unsplit).
    {
        planet::Planet pNarrowSplit = planet::evolvePlanet(6501, 0.0, grid::PlanetaryGridSpec{3, 4, 4});
        const auto& tg = *pNarrowSplit.grid;
        const size_t tn = size_t(tg.cells);
        pNarrowSplit.state.magmaOceanClosed = true;
        pNarrowSplit.climate.surfaceKelvin = 290.0;
        pNarrowSplit.climate.weatherDatumM = 0.0;
        pNarrowSplit.state.boilingKelvin = 373.15;
        pNarrowSplit.state.surfacePressurePa = 101325.0;
        pNarrowSplit.state.co2Bar = 0.001;
        pNarrowSplit.ocean.seaLevel = 0.0;
        pNarrowSplit.ocean.salinity = 35.0;
        pNarrowSplit.ocean.oceanWet.assign(tn, 0);
        pNarrowSplit.ocean.marinePoolLevel.assign(tn, ocean::DryWaterLevel);
        pNarrowSplit.topography.elevation.assign(tn, 100.0f);
        pNarrowSplit.crust.magmaShare.assign(tn, 0.0f);
        pNarrowSplit.mantleTemp.assign(tn, 0.0f);
        pNarrowSplit.hydrology.freshwaterLevel.assign(tn, ocean::DryWaterLevel);
        pNarrowSplit.hydrology.freshwaterCellM3.assign(tn, 0.0);
        pNarrowSplit.hydrology.freshwaterVolume = 0.0;
        int lakeCells = 0;
        for (size_t i = 0; i < tn; ++i) {
            if (tg.centre[i].x > 0.9 && std::abs(tg.centre[i].z) < 0.025) {
                pNarrowSplit.hydrology.freshwaterLevel[i] = 150.0;
                pNarrowSplit.hydrology.freshwaterCellM3[i] = 50.0 * tg.area[i];
                pNarrowSplit.hydrology.freshwaterVolume += pNarrowSplit.hydrology.freshwaterCellM3[i];
                ++lakeCells;
            }
        }
        pNarrowSplit.ocean.surfaceWater = pNarrowSplit.hydrology.freshwaterVolume;
        planet::Planet pNarrowSplit4 = pNarrowSplit;
        planet::Planet pNarrowUnsplit = pNarrowSplit;
        pNarrowUnsplit.grids = grid::makePlanetaryGrids({4, 4, 4});
        { auto c = planet::planetClimateContext(pNarrowUnsplit); weather::updateMeanRain(c, nullptr); }
        { auto c = planet::planetClimateContext(pNarrowSplit); weather::updateMeanRain(c, nullptr); }
        { auto c = planet::planetClimateContext(pNarrowSplit4); weather::updateMeanRain(c, &workers); }
        require(pNarrowSplit.climate.precipitation == pNarrowSplit4.climate.precipitation,
                "Stage D narrow sub-50% lake split climate is 1-vs-4 worker bit-exact");
        auto meanRain = [&](const planet::Planet& p) {
            double s = 0.0, a = 0.0;
            for (size_t i = 0; i < tn; ++i) { s += double(p.climate.precipitation[i]) * tg.area[i]; a += tg.area[i]; }
            return s / a;
        };
        const double unsplitRain = meanRain(pNarrowUnsplit);
        const double splitRain = meanRain(pNarrowSplit);
        const double relDiff = std::abs(splitRain - unsplitRain) / std::max(1.0e-9, unsplitRain);
        require(lakeCells > 0 && lakeCells <= 12 && unsplitRain > 0.03 && splitRain > 0.03 && relDiff < 0.15,
                "Stage D narrow sub-50% lake preserves open-water evaporation across split vs unsplit (<15% diff)",
                unsplitRain, splitRain);
    }

    // 7b. Desktop Performance & Memory SLO Gate on production Standard profile ({5, 5, 7}):
    //     Measure serialized Planet size (incl. #67 memory), zero-copy WorldSnapshot & RegionalFieldPatch
    //     latency, and live advanceWorld non-commit frame-step budget (< 16.6 ms per 60 Hz frame).
    require(planet::productionGridSpec() == grid::PlanetaryGridSpec::standard()
                && grid::PlanetaryGridSpec::standard() == grid::PlanetaryGridSpec{5, 5, 7},
            "Production profile matches verified desktop-SLO Standard {5, 5, 7}");
    planet::Planet stdP = planet::evolveStandardPlanet(6502, 1.0e6, &workers);
    const auto ckptBytes = planet::serializePlanet(stdP);
    const double ckptMb = double(ckptBytes.size()) / (1024.0 * 1024.0);
    require(ckptMb > 0.1 && ckptMb < 32.0, "Standard {5,5,7} Planet checkpoint stays compact (< 32 MB)", ckptMb);

    planet::World w = planet::makeWorld(std::move(stdP), 1.0e6, 42, &workers);
    const auto snap0 = planet::publishWorldSnapshot(w);
    const auto tPatch0 = std::chrono::steady_clock::now();
    const auto patch = planet::sampleRegionalPatch(w, {1.0, 0.0, 0.0}, 250'000.0);
    const double patchMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - tPatch0).count();
    require(snap0.materialMemory && snap0.structuralMemory && snap0.processMemory
                && patch.materialMemory == snap0.materialMemory && patch.structuralMemory == snap0.structuralMemory
                && patch.processMemory == snap0.processMemory && std::isfinite(patch.meanElevationM)
                && snap0.metadata.gridSpec == grid::PlanetaryGridSpec::standard()
                && snap0.metadata.physicsModelVersion == planet::PhysicsModelVersion,
            "Standard {5,5,7} WorldSnapshot & RegionalFieldPatch share immutable memory blocks cleanly");
    require(patchMs < 50.0, "RegionalFieldPatch 250 km build latency < 50 ms", patchMs);

    // Live frame-budget check:
    // (a) 60 non-commit 1/60s calendar ticks (1 simulated second at 1x) must average << 16.6 ms.
    const double baseSec = w.instant.seconds;
    const auto tAdv0 = std::chrono::steady_clock::now();
    for (int f = 1; f <= 60; ++f) planet::advanceWorld(w, baseSec + double(f) / 60.0, 1);
    const double advMeanMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - tAdv0).count() / 60.0;
    require(advMeanMs < 5.0, "Live advanceWorld 60 Hz non-commit tick latency << 16.6 ms frame budget", advMeanMs);

    // (b) Honest T42 Day-Time frame SLO gate: 8 completed synchronous T42 weather steps per advanceWorld call
    //     must stay strictly below the 16.6 ms 60 Hz desktop frame budget (and remain 1-vs-4 worker bit-exact).
    {
        auto w1 = w;
        auto w4 = w;
        const double targetSec = w1.air.timeSeconds + weather::WeatherStepSeconds;
        const bool g1 = planet::advanceWorld(w1, targetSec, 1, nullptr);
        const bool g4 = planet::advanceWorld(w4, targetSec, 1, &workers);
        require(g1 == g4 && w1.air.vorticity == w4.air.vorticity && w1.air.temperature == w4.air.temperature
                    && w1.air.moisture == w4.air.moisture && w1.air.precipitation == w4.air.precipitation
                    && w1.air.cloudCover == w4.air.cloudCover && w1.air.dust == w4.air.dust
                    && w1.air.waterLedger.oceanMassKg == w4.air.waterLedger.oceanMassKg
                    && w1.air.waterLedger.vapourMassKg == w4.air.waterLedger.vapourMassKg,
                "T42 advanceWorld is 1-vs-4 worker bit-exact across advection, moisture, and water ledger");
    }
    std::vector<double> t42BatchMs;
    t42BatchMs.reserve(9);
    for (int trial = 0; trial < 9; ++trial) {
        const double airBefore = w.air.timeSeconds;
        const auto tBatch0 = std::chrono::steady_clock::now();
        const bool geoChanged = planet::advanceWorld(w, airBefore + 8.0 * weather::WeatherStepSeconds, 8, &workers);
        t42BatchMs.push_back(std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - tBatch0).count());
        require(!geoChanged && w.air.timeSeconds - airBefore == 8.0 * weather::WeatherStepSeconds,
                "T42 Day-Time SLO gate executes 8 full synchronous weather steps per advanceWorld call",
                w.air.timeSeconds - airBefore);
    }
    std::sort(t42BatchMs.begin(), t42BatchMs.end());
    const double t42MedianMs = t42BatchMs[t42BatchMs.size() / 2];
    bool underSanitizer = false;
#if defined(__SANITIZE_ADDRESS__) || defined(__SANITIZE_THREAD__)
    underSanitizer = true;
#elif defined(__has_feature)
#if __has_feature(address_sanitizer) || __has_feature(thread_sanitizer)
    underSanitizer = true;
#endif
#endif
    if (!underSanitizer) {
        require(t42MedianMs < 16.6,
                "Standard {5,5,7} 8-step synchronous T42 advanceWorld median latency < 16.6 ms 60 Hz frame budget",
                t42MedianMs);
    }

    std::cout << "  [7] Stage D SynopticClimate (precip=" << meanPrecip << " m/yr, 1v4 bit-exact) & Desktop SLO "
              << "(ckpt=" << ckptMb << " MB, patch=" << patchMs << " ms, tick=" << advMeanMs
              << " ms, T42-8step=" << t42MedianMs << " ms) PASS\n";
}

} // namespace

void testMeshIndependence() {
    core::Workers workers(4);
    probe1UnifiedControlVolumesAndRemap();
    probe2CatchmentInvarianceAndCausalCommits(workers);
    probe3OceanOrographyAndCarbonGates();
    probe4ThreeResolutionConvergence(workers);
    probe5ImpactPhaseShiftInvariance();
    probe6TimeStepRefinementAndTransactionalRollback();
    probe7SynopticSplitAndDesktopSlo(workers);
    std::cout << "  [MR-5] testMeshIndependence (3 invariance classes, 3-res convergence, phase-shift, rollback & SLO) PASS\n";
}
