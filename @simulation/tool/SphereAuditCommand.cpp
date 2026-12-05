// Planetary geology audit CLI (595 lines): runs deep-time evolution, prints
// physical Earth-reference diagnostics, honeycomb/Nyquist terrain sensors,
// optional --fail-fast guardrails, and renders equirectangular PNG maps.
#include "planet/fn/SurfaceContext.hpp"
#include "Arguments.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/service/Workers.hpp"
#include "Png.hpp"
#include "geometry/constant/Sphere.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "petrology/constant/Crust.hpp"
#include "carbon/fn/CarbonWeathering.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "planet/fn/PlanetWater.hpp"
#include "carbon/fn/Carbon.hpp"
#include "geomorphology/fn/Hypsometry.hpp"
#include "geomorphology/fn/MacroDiagnostics.hpp"
#include "magmatism/fn/MeltSupply.hpp"
#include "mantle/fn/Mantle.hpp"
#include "ocean/fn/Marine.hpp"
#include "planet/fn/MacroDiagContext.hpp"
#include "profile/fn/StepProfile.hpp"
#include "planet/fn/Planet.hpp"
#include "tectonics/fn/ColumnLoad.hpp"
#include "tectonics/fn/LidCooling.hpp"
#include "tectonics/fn/Subduction.hpp"
#include "tectonics/fn/Tectonics.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include "planet/fn/DeepEarthContext.hpp"
#include "radiation/fn/WaterPhase.hpp"
#include "tectonics/fn/CrustCut.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <numbers>
#include <string>
#include <vector>
#if defined(__APPLE__) || defined(__linux__)
#include <sys/resource.h>
#endif

using namespace derivean;
using namespace derivean::planet;

namespace {

double currentPeakRssMb() {
#if defined(__APPLE__)
    struct rusage ru{};
    if (getrusage(RUSAGE_SELF, &ru) == 0) return double(ru.ru_maxrss) / (1024.0 * 1024.0);
#elif defined(__linux__)
    struct rusage ru{};
    if (getrusage(RUSAGE_SELF, &ru) == 0) return double(ru.ru_maxrss) / 1024.0;
#endif
    return 0.0;
}

} // namespace

namespace {

void renderMap(const planet::Planet& planet, const std::string& path, int mode) {
    constexpr int W = 360, H = 180;
    std::vector<uint8_t> rgb(size_t(W) * H * 3, 0);
    const grid::IcoGrid& grid = *planet.grid;
    int32_t hint = -1;
    for (int y = 0; y < H; ++y) {
        const double lat = (0.5 - (y + 0.5) / H) * std::numbers::pi;
        const double cl = std::cos(lat), sl = std::sin(lat);
        for (int x = 0; x < W; ++x) {
            const double lon = ((x + 0.5) / W - 0.5) * 2.0 * std::numbers::pi;
            const geometry::Vec3 u{cl * std::cos(lon), cl * std::sin(lon), sl};
            const auto tri = grid::locateTriangle(grid, u, hint);
            hint = tri.v[0];
            const int cell = tri.v[tri.w[1] > tri.w[0] ? (tri.w[2] > tri.w[1] ? 2 : 1) : (tri.w[2] > tri.w[0] ? 2 : 0)];
            uint8_t r = 0, g = 0, b = 0;
            if (mode == 0) {
                const bool hasOcean = planet.ocean.surfaceWater > 0.0 && planet.ocean.seaLevel > ocean::DryWaterLevel * 0.5;
                const bool wet = hasOcean && planet.ocean.oceanWet[cell] != 0;
                const double rel = planet.topography.elevation[cell] - (hasOcean ? planet.ocean.seaLevel : -4000.0);
                if (planet.crust.magmaShare[cell] > 0.5f) {
                    r = 255; g = 110; b = 30;
                } else if (wet) {
                    const double t = std::clamp(-rel / 6000.0, 0.0, 1.0);
                    r = uint8_t(30 * (1.0 - t)); g = uint8_t(110 * (1.0 - 0.7 * t)); b = uint8_t(200 - 110 * t);
                } else {
                    const double t = std::clamp(rel / 4000.0, 0.0, 1.0);
                    r = uint8_t(60 + 185 * t); g = uint8_t(145 + 75 * t - 60 * t * t); b = uint8_t(55 + 140 * t * t);
                }
            } else if (mode == 1) {
                const double fKm = (planet.crust.felsic[cell] / grid.area[cell]) / 1000.0;
                const double t = std::clamp(fKm / 40.0, 0.0, 1.0);
                r = uint8_t(20 + 235 * t); g = uint8_t(25 + 180 * std::sqrt(t)); b = uint8_t(45 + 60 * (1.0 - t));
            } else if (mode == 2) {
                const double s = std::clamp(std::log10(std::max(1.0e-18, double(planet.lid.strainRate[cell]) / astronomy::JulianYear) + 1e-19) + 18.0, 0.0, 4.0) / 4.0;
                r = uint8_t(255 * s); g = uint8_t(220 * s * (1.0 - 0.5 * s)); b = uint8_t(120 * (1.0 - s));
            }
            const size_t idx = (size_t(y) * W + size_t(x)) * 3;
            rgb[idx] = r; rgb[idx + 1] = g; rgb[idx + 2] = b;
        }
    }
    derivean::tool::writePng(path, W, H, rgb);
}

struct TerrainArtifactDiag {
    double maxSpikeM{};
    double p95SpikeM{};
    double nyquistPct{};
    double maxMagmaKm{};
    double maxLandElevM{};
    int landCells{};
};

TerrainArtifactDiag measureTerrainArtifacts(const planet::Planet& p) {
    TerrainArtifactDiag out;
    const grid::IcoGrid& g = *p.grid;
    const int n = g.cells;
    const bool hasOcean = p.ocean.surfaceWater > 0.0 && p.ocean.seaLevel > ocean::DryWaterLevel * 0.5;
    const bool hasMagma = p.crust.magmaticCrust.size() == size_t(n);
    std::vector<double> spikes;
    spikes.reserve(size_t(n / 4));
    std::vector<int8_t> signCell(size_t(n), 0);
    for (int i = 0; i < n; ++i) {
        if (hasMagma) {
            const auto& m = p.crust.magmaticCrust[size_t(i)];
            const double magKm = (m.intrusion.volume + m.felsic.volume + m.lava.volume) / g.area[size_t(i)] / 1000.0;
            out.maxMagmaKm = std::max(out.maxMagmaKm, magKm);
        }
        if (hasOcean && p.ocean.oceanWet[size_t(i)]) continue;
        ++out.landCells;
        const double ei = double(p.topography.elevation[size_t(i)]);
        const double rel = hasOcean ? ei - p.ocean.seaLevel : ei;
        out.maxLandElevM = std::max(out.maxLandElevM, rel);
        const uint8_t deg = g.degree[size_t(i)];
        if (deg == 0) continue;
        double nbMean = 0.0;
        int landNb = 0;
        for (uint8_t k = 0; k < deg; ++k) {
            const size_t nb = size_t(g.neighbors[size_t(i)][k]);
            if (hasOcean && p.ocean.oceanWet[nb]) continue;
            nbMean += double(p.topography.elevation[nb]);
            ++landNb;
        }
        if (landNb == 0) continue;
        nbMean /= double(landNb);
        const double dev = ei - nbMean;
        if (dev > 0.0 && landNb >= int(deg) - 1) {
            out.maxSpikeM = std::max(out.maxSpikeM, dev);
            spikes.push_back(dev);
        }
        if (dev > 250.0) signCell[size_t(i)] = 1;
        else if (dev < -250.0) signCell[size_t(i)] = -1;
    }
    if (!spikes.empty()) {
        std::sort(spikes.begin(), spikes.end());
        out.p95SpikeM = spikes[size_t(0.95 * double(spikes.size() - 1))];
    }
    int landEdges = 0, flipEdges = 0;
    for (const auto& e : g.edges) {
        if (hasOcean && (p.ocean.oceanWet[size_t(e.left)] || p.ocean.oceanWet[size_t(e.right)])) continue;
        ++landEdges;
        const int8_t sa = signCell[size_t(e.left)];
        const int8_t sb = signCell[size_t(e.right)];
        if (sa != 0 && sb != 0 && sa == -sb) ++flipEdges;
    }
    out.nyquistPct = landEdges > 0 ? 100.0 * double(flipEdges) / double(landEdges) : 0.0;
    return out;
}

std::string checkFailFastGuardrails(const planet::Planet& p, const TerrainArtifactDiag& td, double uLidCmYr, double felKm, double basMeanKm) {
    const double rErr = tectonics::rockBudgetError(planetRockBudgetInput(p)), wErr = waterBudgetError(p);
    const double cErr = carbon::carbonBudgetError(planet::planetCarbonView(p)), caErr = carbon::calciumBudgetError(planet::planetCarbonView(p));
    if (!std::isfinite(p.state.mantlePotentialKelvin) || !std::isfinite(p.climate.surfaceKelvin) || !std::isfinite(uLidCmYr))
        return "non-finite state detected";
    if (rErr > 1.0e-12 || wErr > 1.0e-12 || cErr > 1.0e-12 || caErr > 1.0e-12)
        return "conservation leak > 1e-12 (rock=" + std::to_string(rErr) + " water=" + std::to_string(wErr)
            + " carbon=" + std::to_string(cErr) + " calcium=" + std::to_string(caErr) + ")";
    const double ageMyr = p.time / 1.0e6;
    if (ageMyr >= 100.0 && td.maxMagmaKm > 15.0)
        return "stagnant magma spire (" + std::to_string(td.maxMagmaKm) + " km > 15 km)";
    if (ageMyr >= 100.0 && td.maxLandElevM > 11'000.0)
        return "extreme land elevation (" + std::to_string(td.maxLandElevM) + " m > 11000 m)";
    if (ageMyr >= 1'000.0 && ageMyr <= 5'000.0) {
        if (uLidCmYr > 20.0)
            return "runaway plate speed (" + std::to_string(uLidCmYr) + " cm/yr > 20 cm/yr)";
        if (p.state.mantlePotentialKelvin < 1490.0)
            return "mantle overcooled (" + std::to_string(p.state.mantlePotentialKelvin) + " K < 1490 K)";
        if (felKm < 1.5)
            return "continental felsic starvation (" + std::to_string(felKm) + " km < 1.5 km)";
        if (basMeanKm < 2.5)
            return "basalt crust starvation (" + std::to_string(basMeanKm) + " km < 2.5 km)";
    }
    return {};
}

void printRow(const planet::Planet& p, double wallSec, double* outULidCmYr = nullptr, double* outFelKm = nullptr, double* outOcnBasKm = nullptr) {
    const grid::IcoGrid& grid = *p.grid;
    const int n = grid.cells;
    double area = 0.0, lidSum = 0.0, basSum = 0.0, felSum = 0.0, contArea = 0.0, landArea = 0.0;
    double landElev = 0.0, oceanElev = 0.0, oceanArea = 0.0, u2 = 0.0, deformArea = 0.0, subArea = 0.0;
    double pullSum = 0.0, dragSum = 0.0, slabVol = 0.0;
    double meanF = 0.0, meanD = 0.0;
    std::vector<double> basKm(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
        const double a = grid.area[i];
        area += a;
        const double lid = tectonics::lithosphereDepthAt(p.lid, p.state.lithosphereM, size_t(i));
        const double bM = p.crust.basalt[i] / a;
        const double fM = p.crust.felsic[i] / a;
        basKm[size_t(i)] = bM / 1000.0;
        lidSum += a * lid;
        basSum += a * bM;
        felSum += a * fM;
        if (fM > 8000.0) contArea += a;
        const bool hasOcean = p.ocean.surfaceWater > 0.0 && p.ocean.seaLevel > ocean::DryWaterLevel * 0.5;
        const double rel = hasOcean ? p.topography.elevation[i] - p.ocean.seaLevel : p.topography.elevation[i];
        if (hasOcean && !p.ocean.oceanWet[i]) {
            landArea += a;
            landElev += a * rel;
        } else if (hasOcean) {
            oceanArea += a;
            oceanElev += a * rel;
        } else {
            landArea += a;
            landElev += a * rel;
        }
        const double v2 = dot(p.lid.velocity[i], p.lid.velocity[i]);
        u2 += a * v2;
        if (double(p.lid.strainRate[i]) / astronomy::JulianYear > 1.0e-15) deformArea += a;
        const auto load = tectonics::columnLoadAt(planetColumnLoadView(p), size_t(i));
        if (!load.sinking.continental && load.sinking.eclogiteExcessKgM2 > 0.0) subArea += a;
        slabVol += tectonics::slabVolumeAt(p.tectonics, size_t(i));
        const geometry::Vec3 pull = tectonics::slabPullForceAt(*p.grid, p.lid, p.tectonics, p.state.lithosphereM, size_t(i));
        pullSum += length(pull);
        const auto ms = mantle::sampleMantleAt(p.mantle, grid.centre[i], (*p.mantleCellSamples)[i]);
        dragSum += a * petrology::BasalDrag * length(ms.velocity - p.lid.velocity[i]) / astronomy::JulianYear;
        meanF += a * fM;
        meanD += a * (-ms.divergence);
    }
    meanF /= area; meanD /= area;
    double cov = 0.0, vf = 0.0, vd = 0.0;
    for (int i = 0; i < n; ++i) {
        const double a = grid.area[i];
        const double df = p.crust.felsic[i] / a - meanF;
        const auto ms = mantle::sampleMantleAt(p.mantle, grid.centre[i], (*p.mantleCellSamples)[i]);
        const double dd = -ms.divergence - meanD;
        cov += a * df * dd; vf += a * df * df; vd += a * dd * dd;
    }
    const double corr = (vf > 0.0 && vd > 0.0) ? cov / std::sqrt(vf * vd) : 0.0;
    std::sort(basKm.begin(), basKm.end());
    const double bP95 = basKm[size_t(0.95 * (n - 1))];
    const double liqPct = p.ledger.waterInventory > 0.0 ? 100.0 * p.ocean.surfaceWater / p.ledger.waterInventory : 0.0;
    const double uLidCmYr = 100.0 * std::sqrt(u2 / area);
    const double felMeanKm = felSum / area / 1000.0;
    const double basMeanKm = basSum / area / 1000.0;
    if (outULidCmYr) *outULidCmYr = uLidCmYr;
    if (outFelKm) *outFelKm = felMeanKm;
    if (outOcnBasKm) *outOcnBasKm = basMeanKm;
    std::printf("%7.1f %6.0f %6.1f %6.3f %6.3f %6.3f %5.1f %5.1f %5.1f %5.1f %5.1f %5.1f %5.1f %6.0f %6.0f %5.2f %5.2f %5.1f %5.1f %6.2f %5.2f %5.1f\n",
        p.time / 1e6, p.state.mantlePotentialKelvin, p.climate.surfaceKelvin,
        p.state.mantleHeatFlux, p.state.heatPipeFlux, p.state.co2Bar, liqPct,
        lidSum / area / 1000.0, basMeanKm, bP95, felMeanKm,
        100.0 * contArea / area, 100.0 * landArea / area,
        landArea > 0.0 ? landElev / landArea : 0.0,
        oceanArea > 0.0 ? oceanElev / oceanArea : 0.0,
        100.0 * p.mantle.rmsSpeed, uLidCmYr,
        100.0 * deformArea / area, 100.0 * subArea / area,
        dragSum > 0.0 ? pullSum / dragSum : 0.0, corr, wallSec);
    std::fflush(stdout);
}

} // namespace

int sphereAuditCommand(const Arguments& arguments) {
    const uint64_t seed = arguments.seed();
    const auto stdSpec = grid::PlanetaryGridSpec::standard();
    const int level = int(arguments.number("level", stdSpec.tectonicLevel));
    const bool useStandard = arguments.number("standard", 0) != 0;
    const int catchLvl = level <= 5 ? level + 2 : (level == 6 ? 7 : level);
    grid::PlanetaryGridSpec gridSpec = useStandard
        ? stdSpec
        : grid::PlanetaryGridSpec::fromLevels(level, level, catchLvl);
    if (arguments.number("synoptic", -1) >= 0) gridSpec.synopticLevel = int(arguments.number("synoptic", gridSpec.synopticLevel));
    if (arguments.number("tectonic", -1) >= 0) gridSpec.tectonicLevel = int(arguments.number("tectonic", gridSpec.tectonicLevel));
    if (arguments.number("catchment", -1) >= 0) gridSpec.catchmentLevel = int(arguments.number("catchment", gridSpec.catchmentLevel));
    const double maxAge = arguments.number("max-age", 4.6e9);
    const std::string out = arguments.text("out", "");
    if (!out.empty()) std::filesystem::create_directories(out);
    const unsigned threads = unsigned(arguments.number("threads", 0));
    const bool enableProfile = arguments.number("profile", 0) != 0;
    const bool enableTrace = arguments.number("trace", 0) != 0;
    const bool checkHypso = arguments.number("check-hypsometry", 0) != 0;
    const bool failFast = arguments.number("fail-fast", 0) != 0;
    profile::StepProfile profile{};
    if (enableProfile) profile::setActiveProfile(&profile);
    core::Workers::setCurrentThreadHints(core::WorkerQos::Interactive, "terra-main");
    core::Workers workers(threads, core::WorkerQos::Interactive, "terra");

    std::vector<double> ages{0.0, 1e6, 2e6, 5e6, 10e6, 25e6, 50e6, 100e6, 200e6, 500e6,
                             1000e6, 1500e6, 2000e6, 2500e6, 3000e6, 3500e6, 4000e6, 4600e6};
    if (maxAge > 4600e6 + 1.0) {
        for (double extra : {5500e6, 6000e6, 6500e6, 7000e6, 8000e6, 9500e6, 11000e6, 11800e6, 12000e6, 12150e6, 12200e6})
            if (extra <= maxAge + 1.0) ages.push_back(extra);
        if (ages.back() < maxAge - 1.0) ages.push_back(maxAge);
    }

    std::printf("SphereAudit seed=%llu spec=%d/%d/%d maxAge=%.3g threads=%u\n",
                static_cast<unsigned long long>(seed), gridSpec.synopticLevel, gridSpec.tectonicLevel,
                gridSpec.catchmentLevel, maxAge, threads);
    std::printf("%7s %6s %6s %6s %6s %6s %5s %5s %5s %5s %5s %5s %5s %6s %6s %5s %5s %5s %5s %6s %5s %5s\n",
        "ageMyr", "TpK", "TsK", "qInt", "qHP", "co2", "liq%", "lidKm", "basKm", "bP95", "felKm",
        "cnt%", "lnd%", "lndM", "ocnM", "uMnt", "uLid", "def%", "sub%", "pl/dg", "corr", "sec");

    const auto totalStart = std::chrono::steady_clock::now();
    auto t0 = totalStart;
    planet::Planet planet = evolvePlanet(seed, 0.0, gridSpec, &workers);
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
                    p ? p->ocean.surfaceWater : 0.0, p ? p->mantle.peakSpeed : 0.0, p ? p->lid.peakLidSpeedMPerYear : 0.0);
                std::fflush(stderr);
            }
        };
    }

    bool geologyHalted = false;
    for (size_t k = 1; k < ages.size(); ++k) {
        if (ages[k] > maxAge + 1.0) break;
        const auto s0 = std::chrono::steady_clock::now();
        planet = seekPlanet(planet, ages[k], &workers, traceCb);
        const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - s0).count();
        double rowULid = 0.0, rowFelKm = 0.0, rowBasKm = 0.0;
        printRow(planet, sec, &rowULid, &rowFelKm, &rowBasKm);
        if (!planet.lastGeologyStatus.committed) {
            const auto& gs = planet.lastGeologyStatus;
            std::fprintf(stderr, "GEOLOGY HALT at %.2f Myr: %s (retries=%d, lastDt=%.1f yr, forceErr=%.3g, flexRes=%.3g)\n",
                         planet.time / 1.0e6, geologyFailureReasonLabel(gs.reason),
                         gs.retriesUsed, gs.lastAttemptDtYears, gs.lastRheologyForceError, gs.lastFlexureResidual);
            std::fflush(stderr);
            geologyHalted = true;
            break;
        }
        if (failFast) {
            const TerrainArtifactDiag td = measureTerrainArtifacts(planet);
            const std::string failReason = checkFailFastGuardrails(planet, td, rowULid, rowFelKm, rowBasKm);
            if (!failReason.empty()) {
                std::fprintf(stderr, "FAIL-FAST ABORT at %.1f Myr: %s (maxSpike=%.0f m p95Spike=%.0f m nyq=%.1f%% maxMag=%.2f km)\n",
                             planet.time / 1.0e6, failReason.c_str(), td.maxSpikeM, td.p95SpikeM, td.nyquistPct, td.maxMagmaKm);
                std::fflush(stderr);
                if (enableProfile) profile::setActiveProfile(nullptr);
                return 2;
            }
        }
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
    const grid::IcoGrid& g = *planet.grid;
    const bool hasOcean = planet.ocean.surfaceWater > 0.0 && planet.ocean.seaLevel > ocean::DryWaterLevel * 0.5;
    for (const auto& c : planet.tectonics.underthrust) {
        if (!c.path.pending.empty()) meanFarKm += c.path.pending.front().farM / 1000.0;
        if (c.path.signedAttachedKg > 0.0) posPath += 1.0;
    }
    if (!planet.tectonics.underthrust.empty()) meanFarKm /= planet.tectonics.underthrust.size();
    for (int i = 0; i < g.cells; ++i) {
        const double a = g.area[i];
        const double fKm = (planet.crust.felsic[i] / a) / 1000.0;
        const double bKm = (planet.crust.basalt[i] / a) / 1000.0;
        sedSum += planet.crust.sediment[i] / 1000.0;
        totalAreaSum += a;
        deepSlabKm3 += tectonics::slabVolumeAt(planet.tectonics, size_t(i)) / 1e9;
        maxFelKm = std::max(maxFelKm, fKm);
        if (fKm >= 8.0) { contFelSum += a * fKm; contAreaSum += a; }
        else {
            ocnBasSum += a * bKm; ocnAreaSum += a;
            if (bKm > 1.0) ocnAgesMyr.push_back(double(planet.crust.crustAge[i]) / 1e6);
        }
        if (hasOcean) {
            const double rel = planet.topography.elevation[i] - planet.ocean.seaLevel;
            if (!planet.ocean.oceanWet[i]) landHeights.push_back(rel);
            else oceanDepths.push_back(rel);
        }
        // Voronoi divergence & radial curl (Helmholtz toroidal/poloidal ratio; Hager & O'Connell 1981).
        double divFlux = 0.0, curlFlux = 0.0;
        const geometry::Vec3 rHat = g.centre[i];
        for (int k = 0; k < g.degree[i]; ++k) {
            const grid::IcoEdge& e = g.edges[g.cellEdges[i][k]];
            const int j = g.neighbors[i][k];
            const geometry::Vec3 vMid = (planet.lid.velocity[i] + planet.lid.velocity[j]) * 0.5;
            const geometry::Vec3 nOut = e.left == i ? e.normal : e.normal * -1.0;
            const geometry::Vec3 tCCW = cross(rHat, nOut);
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
    size_t nVents = planet.volcanism.vents.size(), nDryVents = 0;
    for (const auto& v : planet.volcanism.vents) if (!v.site.submarine) ++nDryVents;
    std::printf("Final budgets: rock=%.3e water=%.3e carbon=%.3e calcium=%.3e underthrust=%zu vents=%zu(dry=%zu)\n",
        tectonics::rockBudgetError(planetRockBudgetInput(planet)), waterBudgetError(planet), carbon::carbonBudgetError(planet::planetCarbonView(planet)), carbon::calciumBudgetError(planet::planetCarbonView(planet)),
        planet.tectonics.underthrust.size(), nVents, nDryVents);
    std::printf("Water split %%: surf=%.1f ice=%.1f vap=%.1f esc=%.1f mantle=%.1f bound=%.1f slab=%.1f magma=%.1f\n",
        planet.ocean.surfaceWater * invW, planet.ledger.iceSheetWater * invW, vaporWaterVolume(planet) * invW,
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
    auto macroIn = planet::planetMacroDiagInput(planet);
    if (enableProfile) macroIn.totalCrustSubsteps = profile.crustSubsteps.load();
    const geomorphology::MacroDiagnostics macro = geomorphology::measureMacroDiagnostics(macroIn);
    const geomorphology::Hypsometry& hypso = macro.hypsometry;
    const geomorphology::HypsometryGate hypsoGate = geomorphology::checkHypsometry(hypso);
    geomorphology::printHypsometry(hypso, checkHypso ? &hypsoGate : nullptr);
    const geomorphology::MacroGateResult macroGate = geomorphology::checkMacroDiagnostics(
        macro, planet.time >= 1.0e9 ? geomorphology::MacroGateProfile::MatureEarth : geomorphology::MacroGateProfile::Genesis100Myr);
    geomorphology::printMacroDiagnostics(macro, checkHypso ? &macroGate : nullptr);
    const TerrainArtifactDiag td = measureTerrainArtifacts(planet);
    std::printf("Terrain diag: max1CellSpike=%.0f m (p95=%.0f m) | nyquist2Cell=%.1f%% | maxMagma=%.2f km (landCells=%d)\n",
        td.maxSpikeM, td.p95SpikeM, td.nyquistPct, td.maxMagmaKm, td.landCells);
    {
        double posDivKm2Yr = 0.0, riftDivKm2Yr = 0.0, intactDivKm2Yr = 0.0;
        double trenchAdjDivKm2Yr = 0.0, dipoleDivKm2Yr = 0.0, contDivKm2Yr = 0.0;
        double riftRidgeKm3Yr = 0.0, intactRidgeKm3Yr = 0.0, carbonSrcKm3Yr = 0.0;
        int posDivCells = 0, riftCells = 0;
        std::vector<uint8_t> trenchCell(size_t(g.cells), 0);
        for (const auto& c : planet.tectonics.underthrust) {
            const auto& e = g.edges[size_t(c.edge)];
            trenchCell[size_t(e.left)] = 1;
            trenchCell[size_t(e.right)] = 1;
        }
        const double basaltFrac = magmatism::mantleBasaltFraction(planet.ledger.initialBasalt, planet.ledger.interiorBasalt, planet.state.mantlePotentialKelvin);
        const double pot = planet.state.mantlePotentialKelvin;
        const double mantleMass = totalAreaSum * (mantle::mantleSolidMassKgM2(pot) + mantle::mantleMeltMassKgM2(pot));
        const double solidMass = totalAreaSum * mantle::mantleSolidMassKgM2(pot);
        const double wFrac = solidMass > 0.0
            ? std::clamp(planet.ledger.trappedWater * 1000.0 / solidMass, 0.0, 0.05) : 0.0;
        const auto wLookup = mantle::prepareMantleWaterLookup(wFrac);
        for (int i = 0; i < g.cells; ++i) {
            const double a = g.area[size_t(i)];
            const double posDiv = std::max(0.0, double(planet.lid.divergence[size_t(i)]));
            if (posDiv > 0.0) {
                ++posDivCells;
                const double dmg = planet.tectonics.damage.empty()
                    ? 0.0 : std::clamp(double(planet.tectonics.damage[size_t(i)]), 0.0, 1.0);
                const double dA = a * posDiv / 1.0e6;
                posDivKm2Yr += dA;
                riftDivKm2Yr += dA * dmg;
                intactDivKm2Yr += dA * (1.0 - dmg);
                if (dmg > 0.5) ++riftCells;
                if (planet.crust.felsic[size_t(i)] / a >= 8000.0) contDivKm2Yr += dA;
                bool adjTrench = trenchCell[size_t(i)] != 0;
                bool hasNegNbr = false;
                for (uint8_t k = 0; k < g.degree[size_t(i)]; ++k) {
                    const int nb = g.neighbors[size_t(i)][k];
                    if (trenchCell[size_t(nb)]) adjTrench = true;
                    if (double(planet.lid.divergence[size_t(nb)]) < -0.25 * posDiv) hasNegNbr = true;
                }
                if (adjTrench) trenchAdjDivKm2Yr += dA;
                if (hasNegNbr) dipoleDivKm2Yr += dA;
            }
            const auto ms = magmatism::mantleMeltSupply(planetMeltSupplyContext(planet), i, {}, 1.0, &wLookup, basaltFrac);
            riftRidgeKm3Yr += ms.ridgeOpenVolume / 1.0e9;
            intactRidgeKm3Yr += std::max(0.0, ms.magma.volume - ms.buoyantVolume - ms.ridgeOpenVolume) / 1.0e9;
            carbonSrcKm3Yr += ms.carbonSourceVolume / 1.0e9;
        }
        const double cPerM3 = mantleMass > 0.0 ? planet.carbon.mantleMol * petrology::BasaltDensity / mantleMass : 0.0;
        const double rawRidgeC = carbonSrcKm3Yr * 1.0e9 * cPerM3 / 1.0e12;
        const double steamCol = planet::vaporWaterVolume(planet) * physics::LiquidEquivalentDensity
            / (4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius);
        const double diagCarbonPa = radiation::gasPressures({planet.state.co2Bar * 1.0e5, planet.state.oxygenBar * 1.0e5}, steamCol).carbonPa;
        const double weatherTmol = carbon::weatherableCationsMol(planet::planetCarbonView(planet), diagCarbonPa, planet.carbon.oceanPH, 1.0, &workers) / 1.0e12;
        std::printf("Melt/Carbon diag: posDiv=%.2f km2/yr (rift=%.2f intact=%.2f trenchAdj=%.2f dipole=%.2f cont=%.2f, cells=%d rift>0.5=%d) | rdgVol(rift=%.2f intact=%.2f) km3/yr | basFrac=%.3f | rawC=%.1f Tmol/yr wthr(pH%.2f)=%.1f Tmol/yr | C(atm=%.2g mnt=%.2g carb=%.2g bur=%.2g slb=%.2g)\n",
            posDivKm2Yr, riftDivKm2Yr, intactDivKm2Yr, trenchAdjDivKm2Yr, dipoleDivKm2Yr, contDivKm2Yr,
            posDivCells, riftCells,
            riftRidgeKm3Yr, intactRidgeKm3Yr, basaltFrac, rawRidgeC, planet.carbon.oceanPH, weatherTmol,
            carbon::atmosphericCarbonMol(planet::planetCarbonView(planet)), planet.carbon.mantleMol, planet.carbon.carbonateMol,
            planet.carbon.buriedCarbonateMol, planet.carbon.slabMol);
    }
    if (enableProfile) {
        profile::setActiveProfile(nullptr);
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
    const double totalWallSec = std::chrono::duration<double>(std::chrono::steady_clock::now() - totalStart).count();
    const double totalAgeMyr = planet.time / 1.0e6;
    std::printf("SLO Summary: spec=%d/%d/%d age=%.2f Myr wall=%.2fs (%.1f ms/Myr) peakRSS=%.1f MB\n",
                gridSpec.synopticLevel, gridSpec.tectonicLevel, gridSpec.catchmentLevel,
                totalAgeMyr, totalWallSec, totalAgeMyr > 0.0 ? (1000.0 * totalWallSec / totalAgeMyr) : 0.0,
                currentPeakRssMb());
    if (geologyHalted) return 3;
    return (checkHypso && !hypsoGate.passed) ? 1 : 0;
}
