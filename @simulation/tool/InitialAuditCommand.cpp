// Phase 0.0 initial-condition audit CLI (304 lines): CHILI magma-ocean benchmark,
// melt-fraction comparison (20/50/100%), end-to-end geological energy balance,
// solidification time-step convergence, and initial thermal-perturbation sensitivity.
#include "planet/fn/SurfaceContext.hpp"
#include "Arguments.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "chronology/constant/Timeline.hpp"
#include "physics/constant/Earth.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "petrology/constant/Crust.hpp"
#include "rheology/fn/LidConductance.hpp"
#include "planet/fn/PlanetWater.hpp"
#include "carbon/fn/Carbon.hpp"
#include "radiation/fn/PlanetClouds.hpp"
#include "planet/fn/PlanetEvolution.hpp"
#include "planet/fn/PlanetHeat.hpp"
#include "magmatism/fn/HeatPipes.hpp"
#include "tectonics/fn/LidCooling.hpp"
#include "mantle/fn/Mantle.hpp"
#include "ocean/fn/Marine.hpp"
#include "planet/fn/Planet.hpp"
#include "tectonics/fn/Tectonics.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include "isostasy/fn/SurfaceElevation.hpp"
#include "planet/fn/DeepEarthContext.hpp"
#include "tectonics/fn/CrustCut.hpp"
#include "channels/type/RiverWater.hpp"
#include "ocean/fn/SeaLevel.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <vector>

using namespace derivean;
using namespace derivean::planet;

namespace {

constexpr double SphereArea = 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;
constexpr double EarthOceanM3 = 1.335e18; // Charette & Smith (2010)
constexpr double ChiliCo2Bar = 1.0e21 * physics::Gravity / (SphereArea * 1.0e5); // 1e21 kg CO2 (~196 bar)
// Bulk 0D thermal/volatile audits (CHILI magma-ocean cooling, energy balance, solidification dt convergence)
// intentionally use coarse icosahedral meshes because they verify global column conservation rather than spatial plates.
constexpr int BulkThermalAuditLevel = 2;
constexpr int EnergyBalanceAuditLevel = 3;

double meltFractionOf(double tpK) {
    const double melt = mantle::mantleMeltMassKgM2(tpK);
    const double total = melt + mantle::mantleSolidMassKgM2(tpK);
    return total > 0.0 ? melt / total : 0.0;
}

double magmaticEnthalpyJm2(const planet::Planet& p) {
    double sum = 0.0;
    for (const auto& m : p.crust.magmaticCrust)
        sum += m.intrusion.enthalpy + m.lava.enthalpy + m.felsic.enthalpy;
    return sum / SphereArea;
}

planet::Planet makeCustomStart(uint64_t seed, int level, double tpK, double waterM3, double co2Bar,
                             double albedo, double pertScale, core::Workers* workers,
                             bool totalCarbonInventory = false,
                             radiation::RadiativeBenchmarkOverride radBenchmark = {}) {
    const int catchLvl = level <= 5 ? level + 2 : (level == 6 ? 7 : level);
    planet::Planet p = evolvePlanet(seed, 0.0, grid::PlanetaryGridSpec::fromLevels(level, level, catchLvl), workers);
    p.radiativeBenchmark = radBenchmark;
    p.state.mantlePotentialKelvin = tpK;
    p.state.co2Bar = co2Bar;
    p.state.bondAlbedo = albedo;
    p.ledger.waterInventory = waterM3;
    p.ledger.dissolvedWater = p.ledger.trappedWater = p.ledger.boundWater = 0.0;
    p.ledger.slabWater = p.ledger.magmaticWater = p.ledger.escapedWater = 0.0;
    p.ocean.surfaceWater = 0.0;
    if (pertScale != 1.0) {
        for (double& v : p.mantle.temp) v *= pertScale;
    }
    { auto cctx = planet::planetCarbonContext(p); carbon::seedCarbon(cctx); }
    if (totalCarbonInventory) {
        // CHILI Protocol v1.0 prescribes 1e21 kg TOTAL planetary CO2 (atmosphere + mantle);
        // subtract the seeded mantle CO2 share from initial atmospheric CO2 (or scale mantle
        // down if target < mantle) so total inventory matches the protocol exactly.
        const double targetMol = carbon::atmosphericCarbonMol(planet::planetCarbonView(p));
        if (targetMol >= p.carbon.mantleMol) {
            const double atmShare = targetMol > 0.0 ? (targetMol - p.carbon.mantleMol) / targetMol : 0.0;
            p.state.co2Bar *= atmShare;
        } else {
            const double mantleScale = p.carbon.mantleMol > 0.0 ? targetMol / p.carbon.mantleMol : 0.0;
            p.state.co2Bar = 0.0;
            p.carbon.mantleMol *= mantleScale;
            p.carbon.equilibratingMol *= mantleScale;
        }
        p.carbon.inventoryMol = carbon::atmosphericCarbonMol(planet::planetCarbonView(p)) + p.carbon.mantleMol;
    }
    initializePlanetHeat(p);
    mantle::refreshMantleStokesVelocity(p.mantle, p.state.mantlePotentialKelvin, p.climate.surfaceKelvin);
    tectonics::stepTectonics(planetTectonicsContext(p), 0.0, {}, workers);
    isostasy::updateElevation(planetElevationContext(p), workers);
    ocean::solveSeaLevel({
        *p.grid, p.topography.elevation, p.ocean,
        {p.hydrology.freshwaterCellM3, p.hydrology.freshwaterLevel, p.hydrology.freshwaterVolume},
        p.riverWater ? p.riverWater->volumeM3 : 0.0, p.ledger.waterInventory,
        p.crust.primordialMafic.empty() ? std::span<const double>(p.crust.felsic) : std::span<const double>{}}, false);
    return p;
}

struct Summary {
    double felKm{}, cntPct{}, lndPct{}, lndMax{}, ocnMed{};
};

Summary summarize(const planet::Planet& p) {
    const auto& g = *p.grid;
    double area = 0.0, fel = 0.0, cnt = 0.0, lnd = 0.0;
    std::vector<double> landZ, ocnZ;
    const bool hasSea = p.ocean.surfaceWater > 0.0 && p.ocean.seaLevel > ocean::DryWaterLevel * 0.5;
    for (int i = 0; i < g.cells; ++i) {
        const double a = g.area[i];
        area += a;
        const double fM = p.crust.felsic[i] / a;
        fel += a * fM;
        if (fM > 8000.0) cnt += a;
        if (hasSea) {
            const double rel = p.topography.elevation[i] - p.ocean.seaLevel;
            if (!p.ocean.oceanWet[i]) { lnd += a; landZ.push_back(rel); }
            else ocnZ.push_back(rel);
        }
    }
    std::sort(landZ.begin(), landZ.end());
    std::sort(ocnZ.begin(), ocnZ.end());
    return {
        (fel / area) / 1000.0,
        100.0 * cnt / area,
        100.0 * lnd / area,
        landZ.empty() ? 0.0 : landZ.back(),
        ocnZ.empty() ? 0.0 : ocnZ[ocnZ.size() / 2],
    };
}

void runChiliBenchmark(uint64_t seed, core::Workers* workers) {
    // CHILI Protocol v1.0 (Lichtenberg et al. 2026, PSJ 7(5):108, DOI 10.3847/PSJ/ae593b):
    // constant Bond albedo A = 0.10 with cloud radiative effects disabled (clear-sky OLR only),
    // paired with fixed-albedo 0.30 sensitivity cases so caller-supplied albedo diverges cleanly.
    std::printf("\n=== EXP 1: CHILI EARTH BENCHMARK (Tp0=4000 K, melt=%.1f%%, CO2=%.1f bar, clouds=OFF) ===\n",
                100.0 * meltFractionOf(4000.0), ChiliCo2Bar);
    std::printf("  case               albedo   tSolid_kyr  tOcean_kyr  Tp_5Myr  Ts_5Myr  CO2_bar  surf%%  trap%%  wErr      cErr\n");
    struct Case { const char* name; double oceans; double albedo; bool disableClouds; };
    const Case cases[] = {
        {"1_EO_chili_0.10", 1.0, 0.10, true},
        {"3_EO_chili_0.10", 3.0, 0.10, true},
        {"5_EO_chili_0.10", 5.0, 0.10, true},
        {"1_EO_alb0.30",    1.0, 0.30, true},
        {"3_EO_alb0.30",    3.0, 0.30, true},
    };
    for (const auto& c : cases) {
        const radiation::RadiativeBenchmarkOverride radOverride{
            .fixedBondAlbedo = c.albedo,
            .disableClouds = c.disableClouds,
        };
        planet::Planet p = makeCustomStart(seed, BulkThermalAuditLevel, 4000.0, c.oceans * EarthOceanM3, ChiliCo2Bar, c.albedo, 1.0, workers, true, radOverride);
        double tSolid = -1.0, tOcean = -1.0;
        const auto cb = [&](const EvolutionProgress& ep) {
            if (tSolid < 0.0 && ep.magmaOceanClosed) tSolid = ep.currentYears;
            if (tOcean < 0.0 && ep.hasOcean) tOcean = ep.currentYears;
        };
        p = seekPlanet(p, 5.0 * chronology::Myr, workers, cb);
        const double surfPct = 100.0 * p.ocean.surfaceWater / p.ledger.waterInventory;
        const double trapPct = 100.0 * mantleWaterVolume(p) / p.ledger.waterInventory;
        std::printf("  %-18s  %4.2f   %10.1f  %10.1f  %7.1f  %7.1f  %7.2f  %5.1f  %5.1f  %.2e  %.2e\n",
                    c.name, p.state.bondAlbedo, tSolid / 1e3, tOcean / 1e3,
                    p.state.mantlePotentialKelvin, p.climate.surfaceKelvin, p.state.co2Bar,
                    surfPct, trapPct, waterBudgetError(p), carbon::carbonBudgetError(planet::planetCarbonView(p)));
    }
}

void runMeltFractionComparison(uint64_t seed, int level, core::Workers* workers) {
    std::printf("\n=== EXP 2: INITIAL MELT FRACTION (seed=%llu, L=%d, 1.45e18 m3 H2O, alb=0.30) ===\n",
                (unsigned long long)seed, level);
    const double temps[] = {2300.0, 3000.0, 4000.0};
    const double ages[] = {1e3, 1e4, 1e5, 5e5, 1e6, 10e6, 100e6, 1e9, 4.6e9};
    for (double tp0 : temps) {
        std::printf("\n  --- Tp0 = %.0f K (initial melt = %.1f%%) ---\n", tp0, 100.0 * meltFractionOf(tp0));
        std::printf("  ageMyr      TpK     TsK   co2Bar  surf%%  trap%%  lidKm  felKm  cnt%%  lnd%%  lndMax  ocnMed\n");
        planet::Planet p = makeCustomStart(seed, level, tp0, 1.45e18, 60.0, 0.30, 1.0, workers);
        double tSolid = -1.0, tOcean = -1.0;
        const auto cb = [&](const EvolutionProgress& ep) {
            if (tSolid < 0.0 && ep.magmaOceanClosed) tSolid = ep.currentYears;
            if (tOcean < 0.0 && ep.hasOcean) tOcean = ep.currentYears;
        };
        for (double age : ages) {
            p = seekPlanet(p, age, workers, cb);
            const auto s = summarize(p);
            std::printf("  %8.3f  %6.0f  %6.1f  %7.3f  %5.1f  %5.1f  %5.1f  %5.2f  %4.1f  %4.1f  %6.0f  %6.0f\n",
                        p.time / chronology::Myr, p.state.mantlePotentialKelvin, p.climate.surfaceKelvin, p.state.co2Bar,
                        100.0 * p.ocean.surfaceWater / p.ledger.waterInventory,
                        100.0 * mantleWaterVolume(p) / p.ledger.waterInventory,
                        p.state.lithosphereM / 1000.0, s.felKm, s.cntPct, s.lndPct, s.lndMax, s.ocnMed);
        }
        std::printf("  tSolid=%.1f kyr | tOcean=%.1f kyr | rockErr=%.2e waterErr=%.2e carbonErr=%.2e\n",
                    tSolid / 1e3, tOcean / 1e3, tectonics::rockBudgetError(planetRockBudgetInput(p)), waterBudgetError(p), carbon::carbonBudgetError(planet::planetCarbonView(p)));
    }
}

void runEnergyBalanceAudit(uint64_t seed, core::Workers* workers) {
    std::printf("\n=== EXP 3: END-TO-END ENERGY BALANCE AUDIT (Tp0=4000 K, L=%d coarse diagnostic) ===\n",
                EnergyBalanceAuditLevel);
    planet::Planet p = makeCustomStart(seed, EnergyBalanceAuditLevel, 4000.0, 1.45e18, 60.0, 0.30, 1.0, workers);
    // Walk through open magma ocean, lid quenching, ocean condensation, and heat-pipe volcanism.
    struct Phase { const char* label; double dtYr; int steps; };
    const Phase phases[] = {
        {"Open magma ocean (10x 5 kyr)", 5e3, 10},
        {"Deep cooling/closure (40x 20 kyr)", 2e4, 40},
        {"Early heat-pipes & plates (20x 1 Myr)", 1e6, 20},
    };
    for (const auto& ph : phases) {
        double maxRelErr = 0.0, sumDrift = 0.0, sumFlux = 0.0;
        double maxHpDiff = 0.0;
        for (int s = 0; s < ph.steps; ++s) {
            const double dtSec = ph.dtYr * astronomy::JulianYear;
            const double eMantle0 = mantle::mantleEnthalpyJm2(p.state.mantlePotentialKelvin);
            const double eSurf0 = surfaceEnthalpyJm2(p);
            const double eMag0 = magmaticEnthalpyJm2(p);

            applyHeatPipeResult(p, magmatism::stepHeatPipes(planetHeatPipesContext(p), ph.dtYr, workers));
            const double eMag1 = magmaticEnthalpyJm2(p);
            const double hpAccount = (p.state.magmaExtractionFlux - p.state.heatPipeFlux) * dtSec;
            const double hpDiff = std::abs((eMag1 - eMag0) - hpAccount);
            maxHpDiff = std::max(maxHpDiff, hpDiff);

            const auto cond = rheology::lidConductance(p.grid.get(), p.lid.solidLid, p.state.lithosphereM, workers);
            const auto flux = stepPlanetHeat(p, p.time + 0.5 * ph.dtYr, dtSec, cond);
            p.time += ph.dtYr;
            tectonics::stepTectonics(planetTectonicsContext(p), ph.dtYr, {flux.conductive * dtSec, flux.mantleBoundaryM}, workers);

            const double eMantle1 = mantle::mantleEnthalpyJm2(p.state.mantlePotentialKelvin);
            const double eSurf1 = surfaceEnthalpyJm2(p);
            const double eMag2 = magmaticEnthalpyJm2(p);
            const double dE = (eMantle1 - eMantle0) + (eSurf1 - eSurf0) + (eMag2 - eMag0);
            const double netBoundary = (flux.absorbed + flux.radiogenic - flux.outgoing) * dtSec;
            const double drift = dE - netBoundary;
            const double scale = std::max({std::abs(dE), std::abs(netBoundary), 1.0});
            maxRelErr = std::max(maxRelErr, std::abs(drift) / scale);
            sumDrift += drift;
            sumFlux += std::abs(netBoundary);
        }
        std::printf("  %-36s | endAge=%6.2f Myr Tp=%5.0f Ts=%5.1f | maxStepRelErr=%.3e cumRelErr=%.3e maxMagmaDiff=%.3e J/m2\n",
                    ph.label, p.time / chronology::Myr, p.state.mantlePotentialKelvin, p.climate.surfaceKelvin,
                    maxRelErr, sumFlux > 0.0 ? std::abs(sumDrift) / sumFlux : 0.0, maxHpDiff);
    }
}

void runStepConvergence(uint64_t seed, core::Workers* workers) {
    std::printf("\n=== EXP 4: SOLIDIFICATION TIME-STEP CONVERGENCE (Tp0=4000 K, 0->3 Myr, L=%d coarse diagnostic) ===\n",
                BulkThermalAuditLevel);
    std::printf("  mode             steps   tSolid_kyr  Tp_3Myr  Ts_3Myr  surf%%   co2Bar\n");
    const double dts[] = {25e3, 5e3, 1e3};
    for (double dt : dts) {
        planet::Planet p = makeCustomStart(seed, BulkThermalAuditLevel, 4000.0, 1.45e18, 60.0, 0.30, 1.0, workers);
        double tSolid = -1.0;
        const int nSteps = int(std::round(3.0e6 / dt));
        for (int s = 0; s < nSteps; ++s) {
            const auto cond = rheology::lidConductance(p.grid.get(), p.lid.solidLid, p.state.lithosphereM, workers);
            stepPlanetHeat(p, p.time + 0.5 * dt, dt * astronomy::JulianYear, cond);
            p.time += dt;
            if (tSolid < 0.0 && p.state.magmaOceanClosed) tSolid = p.time;
        }
        std::printf("  fixed_%5.0f_yr  %6d   %10.1f  %7.1f  %7.1f  %5.1f  %7.3f\n",
                    dt, nSteps, tSolid / 1e3, p.state.mantlePotentialKelvin, p.climate.surfaceKelvin,
                    100.0 * p.ocean.surfaceWater / p.ledger.waterInventory, p.state.co2Bar);
    }
    planet::Planet p = makeCustomStart(seed, BulkThermalAuditLevel, 4000.0, 1.45e18, 60.0, 0.30, 1.0, workers);
    double tSolid = -1.0;
    int steps = 0;
    p = seekPlanet(p, 3.0 * chronology::Myr, workers, [&](const EvolutionProgress& ep) {
        if (ep.currentYears > ep.startYears) ++steps;
        if (tSolid < 0.0 && ep.magmaOceanClosed) tSolid = ep.currentYears;
    });
    std::printf("  adaptive_full   %6d   %10.1f  %7.1f  %7.1f  %5.1f  %7.3f\n",
                steps, tSolid / 1e3, p.state.mantlePotentialKelvin, p.climate.surfaceKelvin,
                100.0 * p.ocean.surfaceWater / p.ledger.waterInventory, p.state.co2Bar);
}

void runPerturbationSensitivity(uint64_t seed, int level, core::Workers* workers) {
    std::printf("\n=== EXP 5: INITIAL THERMAL PERTURBATION SENSITIVITY (seed=%llu, L=%d, Tp0=4000 K) ===\n",
                (unsigned long long)seed, level);
    std::vector<std::vector<double>> fel46;
    const double scales[] = {0.25, 1.0, 2.0};
    for (double sc : scales) {
        planet::Planet p = makeCustomStart(seed, level, 4000.0, 1.45e18, 60.0, 0.30, sc, workers);
        p = seekPlanet(p, 1.0e9, workers);
        const auto s1 = summarize(p);
        p = seekPlanet(p, 4.6e9, workers);
        const auto s46 = summarize(p);
        fel46.push_back(p.crust.felsic);
        std::printf("  amp x%.2f | 1Gyr: fel=%.2f cnt=%.1f%% lnd=%.1f%% | 4.6Gyr: fel=%.2f cnt=%.1f%% lnd=%.1f%% max=%.0fm\n",
                    sc, s1.felKm, s1.cntPct, s1.lndPct, s46.felKm, s46.cntPct, s46.lndPct, s46.lndMax);
    }
    const auto corr = [](const std::vector<double>& a, const std::vector<double>& b) {
        double ma = 0.0, mb = 0.0;
        for (size_t i = 0; i < a.size(); ++i) { ma += a[i]; mb += b[i]; }
        ma /= a.size(); mb /= b.size();
        double num = 0.0, da = 0.0, db = 0.0;
        for (size_t i = 0; i < a.size(); ++i) {
            const double x = a[i] - ma, y = b[i] - mb;
            num += x * y; da += x * x; db += y * y;
        }
        return (da > 0.0 && db > 0.0) ? num / std::sqrt(da * db) : 0.0;
    };
    std::printf("  4.6 Gyr felsic spatial correlation: corr(0.25x, 1.0x)=%.3f | corr(1.0x, 2.0x)=%.3f\n",
                corr(fel46[0], fel46[1]), corr(fel46[1], fel46[2]));
}

} // namespace

int initialAuditCommand(const Arguments& arguments) {
    const uint64_t seed = arguments.seed();
    const int spatialLevel = std::clamp(int(arguments.number("level", grid::PlanetaryGridSpec::standard().tectonicLevel)), 2, 6);
    const std::string only = arguments.text("only", "");
    core::Workers workers;
    if (only.empty() || only == "chili") runChiliBenchmark(seed, &workers);
    if (only.empty() || only == "energy") runEnergyBalanceAudit(seed, &workers);
    if (only.empty() || only == "steps") runStepConvergence(seed, &workers);
    if (only.empty() || only == "melt") runMeltFractionComparison(seed, spatialLevel, &workers);
    if (only.empty() || only == "perturb") runPerturbationSensitivity(seed, spatialLevel, &workers);
    return 0;
}
