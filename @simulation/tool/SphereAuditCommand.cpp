// Planetary geology audit CLI (361 lines): runs deep-time evolution, prints
// physical Earth-reference diagnostics and renders equirectangular PNG maps.
#include "Arguments.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/service/Workers.hpp"
#include "diagnostics/fn/Png.hpp"
#include "geometry/constant/Sphere.hpp"
#include "sphere/constant/Crust.hpp"
#include "sphere/fn/IcoGrid.hpp"
#include "sphere/fn/MantleWater.hpp"
#include "sphere/fn/PlanetCarbon.hpp"
#include "sphere/fn/SphereColumnLoad.hpp"
#include "sphere/fn/SphereHypsometry.hpp"
#include "sphere/fn/SphereLid.hpp"
#include "sphere/fn/SphereMantle.hpp"
#include "sphere/fn/SphereMarine.hpp"
#include "sphere/fn/SpherePlanet.hpp"
#include "sphere/fn/SphereProfile.hpp"
#include "sphere/fn/SphereSubduction.hpp"
#include "sphere/fn/SphereSurface.hpp"
#include "sphere/fn/SphereTectonics.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <numbers>
#include <string>
#include <vector>

using namespace derivean::sim;

namespace {

void renderMap(const SpherePlanet& planet, const std::string& path, int mode) {
    constexpr int W = 360, H = 180;
    std::vector<uint8_t> rgb(size_t(W) * H * 3, 0);
    const IcoGrid& grid = *planet.grid;
    int32_t hint = -1;
    for (int y = 0; y < H; ++y) {
        const double lat = (0.5 - (y + 0.5) / H) * std::numbers::pi;
        const double cl = std::cos(lat), sl = std::sin(lat);
        for (int x = 0; x < W; ++x) {
            const double lon = ((x + 0.5) / W - 0.5) * 2.0 * std::numbers::pi;
            const Vec3 u{cl * std::cos(lon), cl * std::sin(lon), sl};
            const auto tri = locateTriangle(grid, u, hint);
            hint = tri.v[0];
            const int cell = tri.v[tri.w[1] > tri.w[0] ? (tri.w[2] > tri.w[1] ? 2 : 1) : (tri.w[2] > tri.w[0] ? 2 : 0)];
            uint8_t r = 0, g = 0, b = 0;
            if (mode == 0) {
                const bool hasOcean = planet.surfaceWater > 0.0 && planet.seaLevel > DryWaterLevel * 0.5;
                const bool wet = hasOcean && planet.oceanWet[cell] != 0;
                const double rel = planet.elevation[cell] - (hasOcean ? planet.seaLevel : -4000.0);
                if (planet.magmaShare[cell] > 0.5f) {
                    r = 255; g = 110; b = 30;
                } else if (wet) {
                    const double t = std::clamp(-rel / 6000.0, 0.0, 1.0);
                    r = uint8_t(30 * (1.0 - t)); g = uint8_t(110 * (1.0 - 0.7 * t)); b = uint8_t(200 - 110 * t);
                } else {
                    const double t = std::clamp(rel / 4000.0, 0.0, 1.0);
                    r = uint8_t(60 + 185 * t); g = uint8_t(145 + 75 * t - 60 * t * t); b = uint8_t(55 + 140 * t * t);
                }
            } else if (mode == 1) {
                const double fKm = (planet.felsic[cell] / grid.area[cell]) / 1000.0;
                const double t = std::clamp(fKm / 40.0, 0.0, 1.0);
                r = uint8_t(20 + 235 * t); g = uint8_t(25 + 180 * std::sqrt(t)); b = uint8_t(45 + 60 * (1.0 - t));
            } else if (mode == 2) {
                const double s = std::clamp(std::log10(std::max(1.0e-18, double(planet.strainRate[cell]) / JulianYear) + 1e-19) + 18.0, 0.0, 4.0) / 4.0;
                r = uint8_t(255 * s); g = uint8_t(220 * s * (1.0 - 0.5 * s)); b = uint8_t(120 * (1.0 - s));
            }
            const size_t idx = (size_t(y) * W + size_t(x)) * 3;
            rgb[idx] = r; rgb[idx + 1] = g; rgb[idx + 2] = b;
        }
    }
    writePng(path, W, H, rgb);
}

void printRow(const SpherePlanet& p, double wallSec) {
    const IcoGrid& grid = *p.grid;
    const int n = grid.cells;
    double area = 0.0, lidSum = 0.0, basSum = 0.0, felSum = 0.0, contArea = 0.0, landArea = 0.0;
    double landElev = 0.0, oceanElev = 0.0, oceanArea = 0.0, u2 = 0.0, deformArea = 0.0, subArea = 0.0;
    double pullSum = 0.0, dragSum = 0.0, slabVol = 0.0;
    double meanF = 0.0, meanD = 0.0;
    std::vector<double> basKm(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
        const double a = grid.area[i];
        area += a;
        const double lid = lithosphereDepthAt(p, size_t(i));
        const double bM = p.basalt[i] / a;
        const double fM = p.felsic[i] / a;
        basKm[size_t(i)] = bM / 1000.0;
        lidSum += a * lid;
        basSum += a * bM;
        felSum += a * fM;
        if (fM > 8000.0) contArea += a;
        const bool hasOcean = p.surfaceWater > 0.0 && p.seaLevel > DryWaterLevel * 0.5;
        const double rel = hasOcean ? p.elevation[i] - p.seaLevel : p.elevation[i];
        if (hasOcean && !p.oceanWet[i]) {
            landArea += a;
            landElev += a * rel;
        } else if (hasOcean) {
            oceanArea += a;
            oceanElev += a * rel;
        } else {
            landArea += a;
            landElev += a * rel;
        }
        const double v2 = dot(p.velocity[i], p.velocity[i]);
        u2 += a * v2;
        if (double(p.strainRate[i]) / JulianYear > 1.0e-15) deformArea += a;
        const auto load = sphereColumnLoadAt(p, size_t(i));
        if (!load.sinking.continental && load.sinking.eclogiteExcessKgM2 > 0.0) subArea += a;
        slabVol += slabVolumeAt(p, size_t(i));
        const Vec3 pull = slabPullForceAt(p, size_t(i));
        pullSum += length(pull);
        const auto ms = sampleMantleAt(p.mantle, grid.centre[i], (*p.mantleCellSamples)[i]);
        dragSum += a * BasalDrag * length(ms.velocity - p.velocity[i]) / JulianYear;
        meanF += a * fM;
        meanD += a * (-ms.divergence);
    }
    meanF /= area; meanD /= area;
    double cov = 0.0, vf = 0.0, vd = 0.0;
    for (int i = 0; i < n; ++i) {
        const double a = grid.area[i];
        const double df = p.felsic[i] / a - meanF;
        const auto ms = sampleMantleAt(p.mantle, grid.centre[i], (*p.mantleCellSamples)[i]);
        const double dd = -ms.divergence - meanD;
        cov += a * df * dd; vf += a * df * df; vd += a * dd * dd;
    }
    const double corr = (vf > 0.0 && vd > 0.0) ? cov / std::sqrt(vf * vd) : 0.0;
    std::sort(basKm.begin(), basKm.end());
    const double bP95 = basKm[size_t(0.95 * (n - 1))];
    const double liqPct = p.ledger.waterInventory > 0.0 ? 100.0 * p.surfaceWater / p.ledger.waterInventory : 0.0;
    std::printf("%7.1f %6.0f %6.1f %6.3f %6.3f %6.3f %5.1f %5.1f %5.1f %5.1f %5.1f %5.1f %5.1f %6.0f %6.0f %5.2f %5.2f %5.1f %5.1f %6.2f %5.2f %5.1f\n",
        p.time / 1e6, p.state.mantlePotentialKelvin, p.surfaceKelvin,
        p.state.mantleHeatFlux, p.state.heatPipeFlux, p.state.co2Bar, liqPct,
        lidSum / area / 1000.0, basSum / area / 1000.0, bP95, felSum / area / 1000.0,
        100.0 * contArea / area, 100.0 * landArea / area,
        landArea > 0.0 ? landElev / landArea : 0.0,
        oceanArea > 0.0 ? oceanElev / oceanArea : 0.0,
        100.0 * p.mantle.rmsSpeed, 100.0 * std::sqrt(u2 / area),
        100.0 * deformArea / area, 100.0 * subArea / area,
        dragSum > 0.0 ? pullSum / dragSum : 0.0, corr, wallSec);
    std::fflush(stdout);
}

} // namespace

int sphereAuditCommand(const Arguments& arguments) {
    const uint64_t seed = arguments.seed();
    const int level = int(arguments.number("level", 4));
    const double maxAge = arguments.number("max-age", 4.6e9);
    const std::string out = arguments.text("out", "");
    if (!out.empty()) std::filesystem::create_directories(out);
    const unsigned threads = unsigned(arguments.number("threads", 0));
    const bool enableProfile = arguments.number("profile", 0) != 0;
    const bool enableTrace = arguments.number("trace", 0) != 0;
    const bool checkHypso = arguments.number("check-hypsometry", 0) != 0;
    SphereProfile profile{};
    if (enableProfile) setActiveSphereProfile(&profile);
    Workers::setCurrentThreadHints(WorkerQos::Interactive, "terra-main");
    Workers workers(threads, WorkerQos::Interactive, "terra");

    std::vector<double> ages{0.0, 1e6, 2e6, 5e6, 10e6, 25e6, 50e6, 100e6, 200e6, 500e6,
                             1000e6, 1500e6, 2000e6, 2500e6, 3000e6, 3500e6, 4000e6, 4600e6};
    if (maxAge > 4600e6 + 1.0) {
        for (double extra : {5500e6, 6000e6, 6500e6, 7000e6, 8000e6, 9500e6, 11000e6, 11800e6, 12000e6, 12150e6, 12200e6})
            if (extra <= maxAge + 1.0) ages.push_back(extra);
        if (ages.back() < maxAge - 1.0) ages.push_back(maxAge);
    }

    std::printf("SphereAudit seed=%llu L=%d maxAge=%.3g\n", static_cast<unsigned long long>(seed), level, maxAge);
    std::printf("%7s %6s %6s %6s %6s %6s %5s %5s %5s %5s %5s %5s %5s %6s %6s %5s %5s %5s %5s %6s %5s %5s\n",
        "ageMyr", "TpK", "TsK", "qInt", "qHP", "co2", "liq%", "lidKm", "basKm", "bP95", "felKm",
        "cnt%", "lnd%", "lndM", "ocnM", "uMnt", "uLid", "def%", "sub%", "pl/dg", "corr", "sec");

    auto t0 = std::chrono::steady_clock::now();
    SpherePlanet planet = evolveSpherePlanet(seed, 0.0, level, &workers);
    printRow(planet, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());

    int traceStep = 0;
    double lastTraceYears = 0.0;
    EvolutionProgressCallback traceCb;
    if (enableTrace) {
        traceCb = [&](const EvolutionProgress& ev) {
            ++traceStep;
            const double dt = ev.currentYears - lastTraceYears;
            lastTraceYears = ev.currentYears;
            if (traceStep <= 60 || traceStep % 200 == 0) {
                const auto* p = ev.planet;
                std::fprintf(stderr, "  [trace #%d] t=%.4f Myr dt=%.1f yr Tp=%.1f Ts=%.1f qInt=%.3g qHP=%.3g lid=%.2f km closed=%d liq=%.3g uMnt=%.3g uLid=%.3g\n",
                    traceStep, ev.currentYears / 1e6, dt,
                    p ? p->state.mantlePotentialKelvin : 0.0, ev.surfaceKelvin,
                    p ? p->state.mantleHeatFlux : 0.0, p ? p->state.heatPipeFlux : 0.0,
                    p ? p->state.lithosphereM / 1e3 : 0.0, int(ev.magmaOceanClosed),
                    p ? p->surfaceWater : 0.0, p ? p->mantle.peakSpeed : 0.0, p ? p->peakLidSpeedMPerYear : 0.0);
                std::fflush(stderr);
            }
        };
    }

    for (size_t k = 1; k < ages.size(); ++k) {
        if (ages[k] > maxAge + 1.0) break;
        const auto s0 = std::chrono::steady_clock::now();
        planet = seekSpherePlanet(planet, ages[k], &workers, traceCb);
        const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - s0).count();
        printRow(planet, sec);
        if (!out.empty() && (ages[k] == 50e6 || ages[k] == 200e6 || ages[k] == 1000e6 || ages[k] == 2500e6 ||
                             ages[k] == 4600e6 || ages[k] == 7000e6 || ages[k] == maxAge)) {
            const int myr = int(std::lround(ages[k] / 1e6));
            renderMap(planet, out + "/elev-" + std::to_string(myr) + "myr.png", 0);
            renderMap(planet, out + "/felsic-" + std::to_string(myr) + "myr.png", 1);
            renderMap(planet, out + "/strain-" + std::to_string(myr) + "myr.png", 2);
        }
    }
    const double invW = planet.ledger.waterInventory > 0.0 ? 100.0 / planet.ledger.waterInventory : 0.0;
    double meanFarKm = 0.0, posPath = 0.0, deepSlabKm3 = 0.0, maxFelKm = 0.0;
    double ocnBasSum = 0.0, ocnAreaSum = 0.0, contFelSum = 0.0, contAreaSum = 0.0, sedSum = 0.0, totalAreaSum = 0.0;
    double divSq = 0.0, curlSq = 0.0;
    std::vector<double> ocnAgesMyr, landHeights, oceanDepths;
    const IcoGrid& g = *planet.grid;
    const bool hasOcean = planet.surfaceWater > 0.0 && planet.seaLevel > DryWaterLevel * 0.5;
    for (const auto& c : planet.tectonics.underthrust) {
        if (!c.path.pending.empty()) meanFarKm += c.path.pending.front().farM / 1000.0;
        if (c.path.signedAttachedKg > 0.0) posPath += 1.0;
    }
    if (!planet.tectonics.underthrust.empty()) meanFarKm /= planet.tectonics.underthrust.size();
    for (int i = 0; i < g.cells; ++i) {
        const double a = g.area[i];
        const double fKm = (planet.felsic[i] / a) / 1000.0;
        const double bKm = (planet.basalt[i] / a) / 1000.0;
        sedSum += planet.sediment[i] / 1000.0;
        totalAreaSum += a;
        deepSlabKm3 += slabVolumeAt(planet, size_t(i)) / 1e9;
        maxFelKm = std::max(maxFelKm, fKm);
        if (fKm >= 8.0) { contFelSum += a * fKm; contAreaSum += a; }
        else {
            ocnBasSum += a * bKm; ocnAreaSum += a;
            if (bKm > 1.0) ocnAgesMyr.push_back(double(planet.crustAge[i]) / 1e6);
        }
        if (hasOcean) {
            const double rel = planet.elevation[i] - planet.seaLevel;
            if (!planet.oceanWet[i]) landHeights.push_back(rel);
            else oceanDepths.push_back(rel);
        }
        // Voronoi divergence & radial curl (Helmholtz toroidal/poloidal ratio; Hager & O'Connell 1981).
        double divFlux = 0.0, curlFlux = 0.0;
        const Vec3 rHat = g.centre[i];
        for (int k = 0; k < g.degree[i]; ++k) {
            const IcoEdge& e = g.edges[g.cellEdges[i][k]];
            const int j = g.neighbors[i][k];
            const Vec3 vMid = (planet.velocity[i] + planet.velocity[j]) * 0.5;
            const Vec3 nOut = e.left == i ? e.normal : e.normal * -1.0;
            const Vec3 tCCW = cross(rHat, nOut);
            divFlux += dot(vMid, nOut) * e.length;
            curlFlux += dot(vMid, tCCW) * e.length;
        }
        const double div = divFlux / a, curl = curlFlux / a;
        divSq += a * div * div;
        curlSq += a * curl * curl;
    }
    const auto qAt = [](std::vector<double>& v, double q) {
        if (v.empty()) return 0.0;
        std::sort(v.begin(), v.end());
        return v[size_t(std::clamp(q, 0.0, 1.0) * double(v.size() - 1))];
    };
    const double totalMagma = planet.state.ridgeMagmaKm3Yr + planet.state.arcMagmaKm3Yr + planet.state.plumeMagmaKm3Yr;
    size_t nVents = planet.volcanicVents.size(), nDryVents = 0;
    for (const auto& v : planet.volcanicVents) if (!v.site.submarine) ++nDryVents;
    std::printf("Final budgets: rock=%.3e water=%.3e carbon=%.3e calcium=%.3e underthrust=%zu vents=%zu(dry=%zu)\n",
        budgetError(planet), waterBudgetError(planet), carbonBudgetError(planet), calciumBudgetError(planet),
        planet.tectonics.underthrust.size(), nVents, nDryVents);
    std::printf("Water split %%: surf=%.1f ice=%.1f vap=%.1f esc=%.1f mantle=%.1f bound=%.1f slab=%.1f magma=%.1f\n",
        planet.surfaceWater * invW, planet.ledger.iceSheetWater * invW, vaporWaterVolume(planet) * invW,
        planet.ledger.escapedWater * invW,
        mantleWaterVolume(planet) * invW, planet.ledger.boundWater * invW,
        planet.ledger.slabWater * invW, planet.ledger.magmaticWater * invW);
    std::printf("Subduction diag: meanFar=%.1f km (arcPath=248.5) posPath=%.0f/%zu deepSlab=%.3g km3 maxFel=%.1f km contFel=%.1f km ocnBas=%.1f km felSed=%.2f km\n",
        meanFarKm, posPath, planet.tectonics.underthrust.size(), deepSlabKm3, maxFelKm,
        contAreaSum > 0.0 ? contFelSum / contAreaSum : 0.0,
        ocnAreaSum > 0.0 ? ocnBasSum / ocnAreaSum : 0.0,
        totalAreaSum > 0.0 ? sedSum / totalAreaSum : 0.0);
    std::printf("Earth ref diag: ocnAge(q10/med/p95/max)=%.0f/%.0f/%.0f/%.0f Myr | magma(rdg/arc/plm)=%.2f/%.2f/%.2f km3/yr (plm %.1f%%) | tor/pol=%.2f | hypso lnd(Q25/Q50/Q75/Q95/max)=%.0f/%.0f/%.0f/%.0f/%.0f m ocn(min/Q50)=%.0f/%.0f m\n",
        qAt(ocnAgesMyr, 0.10), qAt(ocnAgesMyr, 0.50), qAt(ocnAgesMyr, 0.95), qAt(ocnAgesMyr, 1.0),
        planet.state.ridgeMagmaKm3Yr, planet.state.arcMagmaKm3Yr, planet.state.plumeMagmaKm3Yr,
        totalMagma > 0.0 ? 100.0 * planet.state.plumeMagmaKm3Yr / totalMagma : 0.0,
        divSq > 0.0 ? std::sqrt(curlSq / divSq) : 0.0,
        qAt(landHeights, 0.25), qAt(landHeights, 0.50), qAt(landHeights, 0.75),
        qAt(landHeights, 0.95), qAt(landHeights, 1.0),
        qAt(oceanDepths, 0.0), qAt(oceanDepths, 0.50));
    const SphereHypsometry hypso = measureSphereHypsometry(planet);
    const SphereHypsometryGate hypsoGate = checkSphereHypsometry(hypso);
    printSphereHypsometry(hypso, checkHypso ? &hypsoGate : nullptr);
    if (enableProfile) {
        setActiveSphereProfile(nullptr);
        const uint64_t totalUs = profile.mantleUs + profile.heatPipesUs + profile.planetHeatUs
            + profile.condensationUs + profile.rheologyUs + profile.subductionUs + profile.crustTransportUs
            + profile.crustExchangeUs + profile.elevationUs + profile.seaLevelUs + profile.publishMarineUs
            + profile.publishSurfaceUs + profile.climateUs + profile.riversUs + profile.coastsUs
            + profile.windUs + profile.crustWaterUs + profile.carbonUs + profile.impactsUs + profile.landformUs;
        const double invTotal = totalUs > 0 ? 100.0 / double(totalUs) : 0.0;
        const auto row = [&](const char* name, uint64_t us) {
            std::printf("  %-18s %9.1f ms (%5.1f%%)\n", name, double(us) / 1000.0, double(us) * invTotal);
        };
        std::printf("Profile (%llu geo steps, total %.2f s):\n",
            static_cast<unsigned long long>(profile.steps.load()), double(totalUs) / 1.0e6);
        row("rheology (total)", profile.rheologyUs);
        row("  lidAssemble", profile.lidAssembleUs);
        row("  lidSolve (CG)", profile.lidSolveUs);
        row("  lidStrain", profile.lidStrainUs);
        row("  lidForceErr", profile.lidForceErrUs);
        row("  lidContact", profile.lidContactUs);
        row("seaLevel", profile.seaLevelUs);
        row("  basinSort", profile.basinSortUs);
        row("  basinCatch", profile.basinCatchUs);
        row("  basinSpill", profile.basinSpillUs);
        row("  basinWrite", profile.basinWriteUs);
        row("publishMarine", profile.publishMarineUs);
        row("publishSurface", profile.publishSurfaceUs);
        row("crustTransport", profile.crustTransportUs);
        row("  ctPack", profile.ctPackUs);
        row("  ctShip", profile.ctShipUs);
        row("  ctGather", profile.ctGatherUs);
        row("landform", profile.landformUs);
        row("  lfAdvect", profile.landformAdvectUs);
        row("  lfRoute", profile.landformRouteUs);
        row("climate", profile.climateUs);
        row("heatPipes", profile.heatPipesUs);
        row("subduction", profile.subductionUs);
        row("  subPrep", profile.subPrepUs);
        row("  subPhase1", profile.subPhase1Us);
        row("  subPhase2", profile.subPhase2Us);
        row("  subFinish", profile.subFinishUs);
        row("rivers", profile.riversUs);
        row("elevation", profile.elevationUs);
        row("crustExchange", profile.crustExchangeUs);
        row("coasts", profile.coastsUs);
        row("wind", profile.windUs);
        row("crustWater", profile.crustWaterUs);
        row("planetHeat", profile.planetHeatUs);
        row("condensation", profile.condensationUs);
        row("mantle", profile.mantleUs);
        row("carbon", profile.carbonUs);
        row("impacts", profile.impactsUs);
        const uint64_t solves = profile.lidSolves.load();
        const uint64_t cgIters = profile.lidCgIters.load();
        std::printf("  Counters: lidSolves=%llu lidCgIters=%llu (avg %.1f/solve) mgRebuilds=%llu picard=%llu | flexCgIters=%llu | dynUpwind=%llu | crustSubsteps=%llu | seaLevelCalls=%llu\n",
            static_cast<unsigned long long>(solves), static_cast<unsigned long long>(cgIters),
            solves > 0 ? double(cgIters) / double(solves) : 0.0,
            static_cast<unsigned long long>(profile.mgRebuilds.load()),
            static_cast<unsigned long long>(profile.picardPasses.load()),
            static_cast<unsigned long long>(profile.flexCgIters.load()),
            static_cast<unsigned long long>(profile.dynamicUpwindSteps.load()),
            static_cast<unsigned long long>(profile.crustSubsteps.load()),
            static_cast<unsigned long long>(profile.seaLevelCalls.load()));
    }
    return (checkHypso && !hypsoGate.passed) ? 1 : 0;
}
