#include "geomorphology/fn/MacroDiagnostics.hpp"

#include "geomorphology/constant/EarthReference220km.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/Marine.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>

namespace derivean::geomorphology {
namespace {

// 250 m area-weighted elevation histogram separating abyssal oceanic basin (< -500 m, below the
// continental shelf break) and continental (>= 0 m) modes (Cogley 1984; Amante & Eakins 2009 ETOPO1).
void measureBimodalModes(const grid::IcoGrid& g, const MacroDiagInput& input, bool hasOcean, TectonicCrustDiag& out) {
    constexpr double BinWidthM = 250.0;
    constexpr double MinBinM = -10000.0;
    constexpr int NumBins = 88;
    constexpr int ZeroBin = 40;
    constexpr int ShelfBreakBin = ZeroBin - 2; // -500 m: excludes flooded continental shelf skirt [-500..0 m)
    std::array<double, NumBins> hist{};
    double totalArea = 0.0;
    for (int i = 0; i < g.cells; ++i) {
        const double rel = hasOcean
            ? double(input.topography.elevation[size_t(i)]) - input.ocean.seaLevel
            : double(input.topography.elevation[size_t(i)]);
        const int b = std::clamp(int(std::floor((rel - MinBinM) / BinWidthM)), 0, NumBins - 1);
        hist[size_t(b)] += g.area[size_t(i)];
        totalArea += g.area[size_t(i)];
    }
    if (!(totalArea > 0.0)) return;
    int bestOcean = 0, bestLand = ZeroBin;
    double bestOceanA = 0.0, bestLandA = 0.0;
    for (int b = 0; b < ShelfBreakBin; ++b) {
        if (hist[size_t(b)] > bestOceanA) { bestOceanA = hist[size_t(b)]; bestOcean = b; }
    }
    for (int b = ZeroBin; b < NumBins; ++b) {
        if (hist[size_t(b)] > bestLandA) { bestLandA = hist[size_t(b)]; bestLand = b; }
    }
    out.oceanModeM = MinBinM + (double(bestOcean) + 0.5) * BinWidthM;
    out.landModeM = MinBinM + (double(bestLand) + 0.5) * BinWidthM;
    out.bimodalPeakSeparationM = (bestOceanA > 0.0 && bestLandA > 0.0) ? (out.landModeM - out.oceanModeM) : 0.0;
    double minBetween = std::min(bestOceanA, bestLandA);
    for (int b = bestOcean + 1; b < bestLand; ++b) minBetween = std::min(minBetween, hist[size_t(b)]);
    out.isBimodal = hasOcean && bestOceanA > 0.01 * totalArea && bestLandA > 0.01 * totalArea
        && out.bimodalPeakSeparationM >= 1500.0
        && minBetween < 0.75 * std::min(bestOceanA, bestLandA);
}

void measureLargestContiguousLand(const grid::IcoGrid& g, const MacroDiagInput& input, bool hasOcean, OrogenBasinDiag& out) {
    const int n = g.cells;
    if (n <= 0 || int(input.topography.elevation.size()) != n) return;
    double totalArea = 0.0;
    std::vector<uint8_t> isLand(size_t(n), 0);
    for (int i = 0; i < n; ++i) {
        const size_t idx = size_t(i);
        totalArea += g.area[idx];
        const double elev = double(input.topography.elevation[idx]);
        const bool flooded = (hasOcean && input.ocean.oceanWet.size() == size_t(n) && input.ocean.oceanWet[idx] != 0)
            || (ocean::marineLevelAt(input.ocean, input.topography.elevation, idx) > elev)
            || (idx < input.ocean.marineCellM3.size() && input.ocean.marineCellM3[idx] > 0.0)
            || (idx < input.freshwaterLevel.size() && double(input.freshwaterLevel[idx]) > elev);
        if (!flooded) isLand[idx] = 1;
    }
    if (!(totalArea > 0.0)) return;
    std::vector<uint8_t> visited(size_t(n), 0);
    std::vector<int> queue;
    double bestArea = 0.0;
    int bestCells = 0;
    for (int i = 0; i < n; ++i) {
        if (!isLand[size_t(i)] || visited[size_t(i)]) continue;
        visited[size_t(i)] = 1;
        queue.clear();
        queue.push_back(i);
        double compArea = 0.0;
        for (size_t q = 0; q < queue.size(); ++q) {
            const int cur = queue[q];
            compArea += g.area[size_t(cur)];
            const uint8_t deg = g.degree[size_t(cur)];
            for (uint8_t k = 0; k < deg; ++k) {
                const int nb = g.neighbors[size_t(cur)][k];
                if (nb >= 0 && nb < n && isLand[size_t(nb)] && !visited[size_t(nb)]) {
                    visited[size_t(nb)] = 1;
                    queue.push_back(nb);
                }
            }
        }
        if (compArea > bestArea) {
            bestArea = compArea;
            bestCells = int(queue.size());
        }
    }
    out.largestContiguousLandShare = bestArea / totalArea;
    out.largestContiguousLandCells = bestCells;
}

} // namespace

MacroDiagnostics measureMacroDiagnostics(const MacroDiagInput& input) {
    MacroDiagnostics diag{};
    if (!input.grid || input.topography.elevation.empty()) return diag;
    const HypsometryInput hIn{
        input.grid, input.crust, input.lid, input.topography, input.ocean, input.lithosphereM, input.freshwaterLevel,
    };
    diag.hypsometry = measureHypsometry(hIn);
    diag.orogens = measureOrogensAndBasins(input, diag.hypsometry.hasOcean);
    measureLargestContiguousLand(*input.grid, input, diag.hypsometry.hasOcean, diag.orogens);
    diag.tectonics = measureTectonicDiagnostics(input, diag.hypsometry.hasOcean);
    measureBimodalModes(*input.grid, input, diag.hypsometry.hasOcean, diag.tectonics);
    diag.ageYears = input.ageYears;
    diag.mantlePotentialKelvin = input.mantlePotentialKelvin;
    diag.surfaceKelvin = input.surfaceKelvin;
    diag.co2Bar = input.co2Bar;
    diag.rockBudgetErr = input.rockBudgetErr;
    diag.waterBudgetErr = input.waterBudgetErr;
    diag.carbonBudgetErr = input.carbonBudgetErr;
    diag.calciumBudgetErr = input.calciumBudgetErr;
    diag.maxCrustSubsteps = input.maxCrustSubsteps;
    diag.totalCrustSubsteps = input.totalCrustSubsteps;
    diag.maxStepWallSec = input.maxStepWallSec;
    diag.peakStepPlateSpeedCmYr = std::max(input.peakStepPlateSpeedCmYr, diag.tectonics.maxPlateSpeedCmYr);
    diag.peakStepDivDt = input.peakStepDivDt;
    return diag;
}

MacroGateResult checkMacroDiagnostics(const MacroDiagnostics& d, MacroGateProfile profile) {
    MacroGateResult res{true, {}};
    const auto req = [&](bool ok, const char* msg) {
        if (!ok) {
            res.passed = false;
            res.failures.emplace_back(msg);
        }
    };

    // Universal conservation & local-pileup guardrails (Issue #45 Pass 2 finding).
    req(std::isfinite(d.surfaceKelvin) && std::isfinite(d.mantlePotentialKelvin) && std::isfinite(d.tectonics.rmsPlateSpeedCmYr),
        "non-finite planetary state");
    req(d.rockBudgetErr < 1.0e-12, "rock mass conservation error >= 1e-12");
    req(d.waterBudgetErr < 1.0e-12, "water mass conservation error >= 1e-12");
    req(d.carbonBudgetErr < 1.0e-12, "carbon mass conservation error >= 1e-12");
    req(d.calciumBudgetErr < 1.0e-12, "calcium mass conservation error >= 1e-12");
    req(d.tectonics.maxCellBasaltKm <= 120.0, "local per-cell basalt pileup > 120 km");
    req(d.tectonics.maxCellFelsicKm <= 120.0, "local per-cell felsic pileup > 120 km");
    req(d.tectonics.maxCellSedimentKm <= 40.0, "local per-cell sediment pileup > 40 km");
    req(d.tectonics.maxCellMagmaKm <= 15.0, "local per-cell stagnant magma spire > 15 km");
    req(d.tectonics.lastSolveConverged, "viscoplastic lid momentum solver failed to converge");

    if (profile == MacroGateProfile::Genesis100Myr) {
        // Dead-tectonics / zero-genesis regression gate (Issue #45).
        req(d.hypsometry.hasOcean, "early planet must condense a liquid ocean");
        req(d.tectonics.rmsMantleSpeedCmYr >= 1.0, "dead mantle convection (rmsMantleSpeed < 1 cm/yr)");
        req(d.tectonics.rmsPlateSpeedCmYr >= 1.0, "dead plate tectonics (rmsPlateSpeed < 1 cm/yr)");
        req(d.tectonics.underthrustCount > 0, "zero active subduction contacts");
        req(d.tectonics.ridgeMagmaKm3Yr + d.tectonics.arcMagmaKm3Yr + d.tectonics.plumeMagmaKm3Yr > 1.0,
            "zero active magmatic production");
        req(d.tectonics.activeVentCount > 0, "zero active volcanic vents");
        req(d.tectonics.maxCellFelsicKm > 0.5, "zero felsic crust nucleation");
        req(d.hypsometry.landShare > 0.001 && d.orogens.largestContiguousLandCells >= 1,
            "zero subaerial land nucleation (landShare <= 0.1% or 0 contiguous land cells)");
        req(d.co2Bar < 30.0, "runaway CO2 greenhouse (> 30 bar)");
        req(d.peakStepPlateSpeedCmYr < 200.0, "runaway plate velocity spike (>= 200 cm/yr)");
        return res;
    }

    if (profile == MacroGateProfile::RunawayCost) {
        // Runaway-velocity & worst-step CFL cost gate (seed 2026 @ ~77.5 Myr regression).
        req(d.peakStepPlateSpeedCmYr < 200.0, "non-physical plate velocity spike (>= 200 cm/yr)");
        req(d.tectonics.maxPlateSpeedCmYr < 200.0, "final plate speed spike (>= 200 cm/yr)");
        req(d.maxCrustSubsteps <= 64, "inner crust transport substep explosion (> 64 per step)");
        req(d.totalCrustSubsteps < 50'000, "cumulative crust transport substeps exploded (>= 50k)");
        req(d.peakStepDivDt < 10.0, "unbounded local divergence*dt ratio (>= 10)");
        req(d.co2Bar < 30.0, "runaway CO2 greenhouse (> 30 bar)");
        return res;
    }

    // MatureEarth: multi-Gyr emergent planetary macro-geomorphology envelope grounded on 220 km ETOPO1 reference.
    const auto hGate = checkHypsometry(d.hypsometry);
    for (const auto& f : hGate.failures) {
        res.passed = false;
        res.failures.push_back(f);
    }
    req(d.tectonics.isBimodal && d.tectonics.bimodalPeakSeparationM >= 1800.0,
        "elevation hypsometry is not genuinely bimodal (peak separation < 1800 m)");
    req(d.tectonics.contAreaShare >= 0.08 && d.tectonics.contMeanFelsicKm >= 12.0,
        "missing thick felsic continental crust (contArea < 8% or meanFelsic < 12 km)");
    req(d.tectonics.oceanMeanBasaltKm >= 2.5 && d.tectonics.oceanMeanBasaltKm <= 25.0,
        "oceanic basalt thickness outside 2.5-25 km");
    req(d.tectonics.platenessP1 >= 0.15, "collapsed plate-like localization (Tackley P1 < 0.15)");
    req(d.tectonics.rmsPlateSpeedCmYr >= 0.5 && d.tectonics.rmsPlateSpeedCmYr <= 25.0,
        "mature RMS plate velocity outside 0.5-25 cm/yr");
    req(d.tectonics.maxPlateSpeedCmYr < 150.0, "mature peak plate velocity spike (>= 150 cm/yr)");
    req(d.orogens.orogenBeltCount >= 1, "no connected >= 1000 m mountain belts");
    req(d.hypsometry.drySubZeroShare <= 0.25, "runaway dry below-sea-level basin (> 25% of land)");
    req(d.tectonics.oceanAgeDepthCorr < -0.10, "missing oceanic age-depth subsidence correlation");
    req(d.tectonics.topoLoadCorr > 0.25, "elevation decoupled from continental crustal load");
    req(d.tectonics.mantlePowerL2to6Share > 0.15, "mantle spectral power collapsed outside l=2..6");
    return res;
}

void printMacroDiagnostics(const MacroDiagnostics& d, const MacroGateResult* gate) {
    const auto& t = d.tectonics;
    const auto& o = d.orogens;
    std::printf("MacroDiag (age=%.0f Myr, Ts=%.1f K, Tp=%.0f K, CO2=%.3f bar):\n",
        d.ageYears / 1.0e6, d.surfaceKelvin, d.mantlePotentialKelvin, d.co2Bar);
    std::printf("  Bimodal: oceanMode=%.0f m landMode=%.0f m sep=%.0f m (%s) | Earth220km sep=%.0f m\n",
        t.oceanModeM, t.landModeM, t.bimodalPeakSeparationM, t.isBimodal ? "BIMODAL" : "UNIMODAL",
        EarthReference220kmBedrock.bimodalPeakSeparationM);
    std::printf("  Tectonics: P1=%.2f def=%.1f%% tor/pol=%.2f uLid=%.2f(max %.1f) uMnt=%.2f cm/yr | forceErr=%.2e\n",
        t.platenessP1, 100.0 * t.deformingAreaShare, t.toroidalPoloidalRatio,
        t.rmsPlateSpeedCmYr, t.maxPlateSpeedCmYr, t.rmsMantleSpeedCmYr, t.lastForceError);
    std::printf("  Crust/Corr: cont=%.1f%%(fel=%.1f km rho=%.0f) ocn(bas=%.1f km rho=%.0f) | ageDepthR=%.2f topoLoadR=%.2f topoConvR=%.2f\n",
        100.0 * t.contAreaShare, t.contMeanFelsicKm, t.contMeanDensityKgM3,
        t.oceanMeanBasaltKm, t.oceanMeanDensityKgM3,
        t.oceanAgeDepthCorr, t.topoLoadCorr, t.topoConvergenceCorr);
    std::printf("  Mantle SH: l=1 %.1f%% | l=2..6 %.1f%% | l1/l2..6=%.2f | vents=%d(dry=%d) trenches=%d\n",
        100.0 * t.mantlePowerL1Share, 100.0 * t.mantlePowerL2to6Share, t.mantleL1ToL26Ratio,
        t.activeVentCount, t.dryVentCount, t.underthrustCount);
    std::printf("  Orogens(>=1km): belts=%d share=%.1f%% maxLen=%.0f km w=%.0f km AR=%.1f peak=%.0f m | maxContigLand=%.2f%%(%dc) | rel1=%.0f/%.0f rel2=%.0f/%.0f m\n",
        o.orogenBeltCount, 100.0 * o.orogenCellShare, o.maxBeltLengthKm, o.meanBeltWidthKm,
        o.maxBeltAspectRatio, o.maxBeltPeakM,
        100.0 * o.largestContiguousLandShare, o.largestContiguousLandCells,
        o.localReliefP50M, o.localReliefP95M, o.regionalReliefP50M, o.regionalReliefP95M);
    std::printf("  Fabric/Basins: foreland=%.1f%% rift=%.1f%% pullApart=%.1f%% suture=%.1f%% arc=%.1f%% stable=%.1f%%\n",
        100.0 * o.forelandShare, 100.0 * o.riftShare, 100.0 * o.pullApartShare,
        100.0 * o.sutureShare, 100.0 * o.volcanicArcShare, 100.0 * o.stableInteriorShare);
    std::printf("  LocalExtrema: maxFel=%.1f maxBas=%.1f maxSed=%.2f maxMag=%.2f km | maxSpike=%.0f m nyq=%.1f%% | substeps=%llu(max %llu)\n",
        t.maxCellFelsicKm, t.maxCellBasaltKm, t.maxCellSedimentKm, t.maxCellMagmaKm,
        o.max1CellSpikeM, o.nyquist2CellPct,
        static_cast<unsigned long long>(d.totalCrustSubsteps),
        static_cast<unsigned long long>(d.maxCrustSubsteps));
    if (gate) {
        std::printf("  MacroGate: %s\n", gate->passed ? "PASS" : "FAIL");
        for (const auto& f : gate->failures) std::printf("    - %s\n", f.c_str());
    }
}

} // namespace derivean::geomorphology
