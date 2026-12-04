// Issue #45 [MG-3]: Multi-seed & multi-epoch emergent planetary macro-geomorphology
// validation suite, ETOPO1-on-L5 reference gates, dead-tectonics & seed-2026 runaway-cost
// regression gates, local pileup guardrails, and 1-vs-4 worker bit-exact determinism.
#include "core/service/Workers.hpp"
#include "geomorphology/constant/EarthL5Reference.hpp"
#include "geomorphology/fn/Hypsometry.hpp"
#include "geomorphology/fn/MacroDiagnostics.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "planet/fn/MacroDiagContext.hpp"
#include "planet/fn/Planet.hpp"
#include "profile/fn/StepProfile.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <vector>

using namespace derivean;

namespace {

void require(bool condition, const char* message) {
    if (condition) return;
    std::cerr << "FAIL [MacroGeomorphology]: " << message << '\n';
    std::exit(1);
}

void requireGate(const geomorphology::MacroGateResult& gate, const char* label) {
    if (gate.passed) return;
    std::cerr << "FAIL [MacroGeomorphology]: " << label << ':';
    for (const auto& f : gate.failures) std::cerr << "\n  - " << f;
    std::cerr << '\n';
    std::exit(1);
}

struct StepMonitor {
    profile::StepProfile* prof{nullptr};
    double lastYears{0.0};
    uint64_t lastSubsteps{0};
    std::chrono::steady_clock::time_point lastTime{std::chrono::steady_clock::now()};
    uint64_t maxCrustSubsteps{0};
    double maxStepWallSec{0.0};
    double peakPlateSpeedCmYr{0.0};
    double peakDivDt{0.0};

    void record(const planet::EvolutionProgress& ev) {
        const auto now = std::chrono::steady_clock::now();
        const double wall = std::chrono::duration<double>(now - lastTime).count();
        lastTime = now;
        maxStepWallSec = std::max(maxStepWallSec, wall);
        const double dt = std::max(0.0, ev.currentYears - lastYears);
        lastYears = ev.currentYears;
        if (prof) {
            const uint64_t cur = prof->crustSubsteps.load();
            maxCrustSubsteps = std::max(maxCrustSubsteps, cur - lastSubsteps);
            lastSubsteps = cur;
        }
        if (const auto* p = ev.planet) {
            peakPlateSpeedCmYr = std::max(peakPlateSpeedCmYr, 100.0 * p->lid.peakLidSpeedMPerYear);
            if (dt > 0.0 && !p->lid.divergence.empty()) {
                double maxDiv = 0.0;
                for (float d : p->lid.divergence) maxDiv = std::max(maxDiv, std::abs(double(d)));
                peakDivDt = std::max(peakDivDt, maxDiv * dt);
            }
        }
    }

    geomorphology::MacroDiagInput bind(const planet::Planet& p) const {
        auto in = planet::planetMacroDiagInput(p);
        in.maxCrustSubsteps = maxCrustSubsteps;
        in.totalCrustSubsteps = prof ? prof->crustSubsteps.load() : 0;
        in.maxStepWallSec = maxStepWallSec;
        in.peakStepPlateSpeedCmYr = peakPlateSpeedCmYr;
        in.peakStepDivDt = peakDivDt;
        return in;
    }
};

// Construct an Earth-like baseline MacroDiagnostics matching ETOPO1-on-L5 for synthetic rejection checks.
geomorphology::MacroDiagnostics makeEarthLikeBaseline() {
    const auto& ref = geomorphology::EarthL5Bedrock;
    geomorphology::MacroDiagnostics d{};
    d.ageYears = 4.6e9;
    d.mantlePotentialKelvin = 1600.0;
    d.surfaceKelvin = 288.0;
    d.co2Bar = 0.0004;
    auto& h = d.hypsometry;
    h.hasOcean = true;
    h.icoLevel = planet::DefaultGridLevel;
    h.landShare = ref.landShare;
    h.shelfShareOfOcean = ref.shelfShareOfOcean;
    h.shelfShareOfPlanet = ref.shelfShareOfPlanet;
    h.drySubZeroShare = ref.drySubZeroShare;
    h.endorheicShare = ref.endorheicShare;
    for (int i = 0; i < 7; ++i) h.bands[i] = ref.bands[i];
    h.meanLandM = ref.meanLandM;
    for (int i = 0; i < 3; ++i) h.landQuartilesM[i] = ref.landQuartilesM[i];
    h.landP95M = ref.landP95M;
    h.landMaxM = ref.landMaxM;
    h.meanOceanM = ref.meanOceanM;
    h.oceanMedianM = ref.oceanMedianM;
    h.oceanMinM = ref.oceanMinM;
    h.plains = ref.plains;
    h.lowlands = ref.lowlands;
    h.hills = ref.hills;
    h.plateaus = ref.plateaus;
    h.mountains = ref.mountains;
    d.orogens.largestContiguousLandShare = 0.08;
    d.orogens.largestContiguousLandCells = 800;
    d.orogens.orogenBeltCount = ref.orogenBeltCount;
    d.orogens.orogenCellShare = ref.orogenCellShare;
    d.orogens.maxBeltLengthKm = ref.maxBeltLengthKm;
    d.orogens.meanBeltWidthKm = ref.meanBeltWidthKm;
    d.orogens.maxBeltAspectRatio = ref.maxBeltAspectRatio;
    auto& t = d.tectonics;
    t.oceanModeM = ref.oceanModeM;
    t.landModeM = ref.landModeM;
    t.bimodalPeakSeparationM = ref.bimodalPeakSeparationM;
    t.isBimodal = true;
    t.platenessP1 = 0.72;
    t.rmsPlateSpeedCmYr = 4.5;
    t.maxPlateSpeedCmYr = 12.0;
    t.rmsMantleSpeedCmYr = 5.0;
    t.contAreaShare = 0.30;
    t.contMeanFelsicKm = 32.0;
    t.oceanMeanBasaltKm = 7.0;
    t.oceanAgeDepthCorr = -0.75;
    t.topoLoadCorr = 0.85;
    t.mantlePowerL2to6Share = 0.55;
    t.underthrustCount = 120;
    t.ridgeMagmaKm3Yr = 21.0;
    t.activeVentCount = 40;
    t.lastSolveConverged = true;
    t.maxCellFelsicKm = 68.0;
    t.maxCellBasaltKm = 25.0;
    t.maxCellSedimentKm = 10.0;
    t.maxCellMagmaKm = 1.5;
    d.maxCrustSubsteps = 4;
    d.totalCrustSubsteps = 800;
    d.peakStepPlateSpeedCmYr = 18.0;
    d.peakStepDivDt = 0.2;
    return d;
}

void probe1SyntheticDegenerateRejection() {
    const auto base = makeEarthLikeBaseline();
    require(geomorphology::checkMacroDiagnostics(base, geomorphology::MacroGateProfile::MatureEarthL5).passed,
            "ETOPO1-on-L5 Earth baseline must pass MatureEarthL5 gate");

    const auto mustFail = [&](const char* label, geomorphology::MacroGateProfile prof, auto mutate) {
        auto bad = base;
        mutate(bad);
        const auto res = geomorphology::checkMacroDiagnostics(bad, prof);
        if (res.passed) {
            std::cerr << "FAIL [MacroGeomorphology]: degenerate case unexpectedly passed: " << label << '\n';
            std::exit(1);
        }
    };

    using P = geomorphology::MacroGateProfile;
    mustFail("unimodal hypsometry", P::MatureEarthL5, [](auto& d) {
        d.tectonics.isBimodal = false;
        d.tectonics.bimodalPeakSeparationM = 500.0;
    });
    mustFail("<5% waterworld", P::MatureEarthL5, [](auto& d) { d.hypsometry.landShare = 0.02; });
    mustFail(">80% desert world", P::MatureEarthL5, [](auto& d) { d.hypsometry.landShare = 0.85; });
    mustFail("missing continental shelf", P::MatureEarthL5, [](auto& d) { d.hypsometry.shelfShareOfOcean = 0.002; });
    mustFail("broken bimodal crust", P::MatureEarthL5, [](auto& d) {
        d.tectonics.contAreaShare = 0.01;
        d.tectonics.contMeanFelsicKm = 2.0;
    });
    mustFail("collapsed P1 plateness", P::MatureEarthL5, [](auto& d) { d.tectonics.platenessP1 = 0.04; });
    mustFail("1509 km local basalt pileup at 1e-15 global rockErr", P::MatureEarthL5, [](auto& d) {
        d.rockBudgetErr = 1.0e-15;
        d.tectonics.maxCellBasaltKm = 1509.0;
    });
    mustFail("runaway km/yr plate velocity spike", P::RunawayCost, [](auto& d) {
        d.peakStepPlateSpeedCmYr = 100'000.0;
    });
    mustFail("CFL substep explosion", P::RunawayCost, [](auto& d) {
        d.maxCrustSubsteps = 200;
        d.totalCrustSubsteps = 120'000;
    });
    mustFail("rock conservation drift", P::MatureEarthL5, [](auto& d) { d.rockBudgetErr = 2.0e-11; });
    mustFail("water conservation drift", P::MatureEarthL5, [](auto& d) { d.waterBudgetErr = 2.0e-11; });
    mustFail("carbon conservation drift", P::MatureEarthL5, [](auto& d) { d.carbonBudgetErr = 2.0e-11; });
    mustFail("calcium conservation drift", P::MatureEarthL5, [](auto& d) { d.calciumBudgetErr = 2.0e-11; });
    mustFail("dead genesis tectonics + runaway CO2", P::Genesis100Myr, [](auto& d) {
        d.tectonics.rmsMantleSpeedCmYr = 0.0;
        d.tectonics.rmsPlateSpeedCmYr = 0.0;
        d.co2Bar = 45.0;
    });
    mustFail("zero contiguous subaerial land cluster", P::Genesis100Myr, [](auto& d) {
        d.hypsometry.landShare = 0.002;
        d.orogens.largestContiguousLandShare = 0.0;
        d.orogens.largestContiguousLandCells = 0;
    });
    // Item 4a: ETOPO1 hypsometry gate must reject mismatched spatial filter scales (e.g. 446 km, 112 km, 28 km).
    for (double wrongSpacingKm : {446.3, 111.6, 27.9}) {
        auto wrongScale = base.hypsometry;
        wrongScale.comparisonSpacingKm = wrongSpacingKm;
        const auto res = geomorphology::checkHypsometry(wrongScale);
        require(!res.passed && !res.failures.empty(),
                "ETOPO1 hypsometry gate must explicitly fail for mismatched spatial filter scales");
    }
    // Verify flooded isolated marine basins are never misclassified as dry land and never bridge separate islands.
    {
        planet::Planet flooded = planet::evolvePlanet(42, 0.0, 1);
        const size_t n = size_t(flooded.grid->cells);
        flooded.topography.elevation.assign(n, -500.0f);
        flooded.ocean.seaLevel = 0.0;
        flooded.ocean.oceanWet.assign(n, 0);
        flooded.ocean.oceanWet[0] = 1;
        flooded.ocean.marinePoolLevel.assign(n, -100.0);
        flooded.ocean.marinePoolLevel[0] = ocean::DryWaterLevel;
        flooded.ocean.marineCellM3.assign(n, 400.0 * flooded.grid->area[0]);
        flooded.ocean.surfaceWater = double(n) * 400.0 * flooded.grid->area[0];
        const auto dFlooded = geomorphology::measureMacroDiagnostics(planet::planetMacroDiagInput(flooded));
        require(dFlooded.hypsometry.landShare == 0.0 && dFlooded.orogens.largestContiguousLandCells == 0,
                "fully flooded planet with isolated marine basins must report 0% land and 0 contiguous land cells");

        // Place two dry islands separated by flooded isolated marine basins (non-adjacent cells on L1).
        const size_t islA = 1;
        size_t islB = 2;
        for (size_t c = 2; c < n; ++c) {
            bool adj = false;
            for (uint8_t k = 0; k < flooded.grid->degree[islA]; ++k)
                if (size_t(flooded.grid->neighbors[islA][k]) == c) adj = true;
            if (!adj) { islB = c; break; }
        }
        for (size_t c : {islA, islB}) {
            flooded.topography.elevation[c] = 500.0f;
            flooded.ocean.marinePoolLevel[c] = ocean::DryWaterLevel;
            flooded.ocean.marineCellM3[c] = 0.0;
        }
        const auto dIslands = geomorphology::measureMacroDiagnostics(planet::planetMacroDiagInput(flooded));
        require(dIslands.orogens.largestContiguousLandCells == 1 && dIslands.hypsometry.landShare > 0.0 && dIslands.hypsometry.landShare < 0.1,
                "flooded isolated marine basin between two islands must never merge them into one landmass");
    }
    std::cout << "  [Probe 1] ETOPO1-on-L5 baseline PASS + 15/15 degenerate worlds + flooded-basin isolation verified\n";
}

void probe2RealL5GenesisAndRunawayGates() {
    core::Workers workers(0, core::WorkerQos::Interactive, "macro-gates");
    const uint64_t seeds[3] = {42, 7, 2026};
    for (uint64_t seed : seeds) {
        profile::StepProfile prof{};
        StepMonitor mon{&prof};
        auto cb = [&](const planet::EvolutionProgress& ev) { mon.record(ev); };
        // Stage 1 (100 Myr): Hadean magma-ocean lockup, ~77.5 Myr runaway-cost window, early ocean
        // condensation, active seafloor spreading, subduction, CO2 drawdown (< 30 bar), and contiguous
        // subaerial land nucleation (largestContiguousLandShare > 0.02%).
        planet::Planet p100;
        {
            const profile::ScopedStepProfile profGuard(&prof);
            p100 = planet::evolvePlanet(seed, 1.0e8, planet::DefaultGridLevel, &workers, cb);
        }

        const auto diag100 = geomorphology::measureMacroDiagnostics(mon.bind(p100));
        const auto genGate100 = geomorphology::checkMacroDiagnostics(diag100, geomorphology::MacroGateProfile::Genesis100Myr);
        const auto costGate100 = geomorphology::checkMacroDiagnostics(diag100, geomorphology::MacroGateProfile::RunawayCost);
        std::printf("  [Probe 2/3] L5 seed=%llu @ 100 Myr:\n", static_cast<unsigned long long>(seed));
        geomorphology::printMacroDiagnostics(diag100, !genGate100.passed ? &genGate100 : &costGate100);
        requireGate(genGate100, "L5 100 Myr Genesis100Myr gate");
        requireGate(costGate100, "L5 100 Myr RunawayCost gate");

        // Stage 2 (200 Myr): sustained protocontinental growth, low steady CO2, and bounded CFL cost.
        planet::Planet p200;
        {
            const profile::ScopedStepProfile profGuard(&prof);
            p200 = planet::seekPlanet(p100, 2.0e8, &workers, cb);
        }

        const auto diag200 = geomorphology::measureMacroDiagnostics(mon.bind(p200));
        const auto genGate200 = geomorphology::checkMacroDiagnostics(diag200, geomorphology::MacroGateProfile::Genesis100Myr);
        const auto costGate200 = geomorphology::checkMacroDiagnostics(diag200, geomorphology::MacroGateProfile::RunawayCost);
        std::printf("  [Probe 2/3] L5 seed=%llu @ 200 Myr:\n", static_cast<unsigned long long>(seed));
        geomorphology::printMacroDiagnostics(diag200, !genGate200.passed ? &genGate200 : &costGate200);
        requireGate(genGate200, "L5 200 Myr Genesis100Myr gate");
        requireGate(costGate200, "L5 200 Myr RunawayCost gate");
        require(diag200.orogens.largestContiguousLandCells >= 2,
                "L5 200 Myr planet must grow multi-cell contiguous subaerial land (>= 2 cells)");
    }
}

void probe4WorkerDeterminism() {
    core::Workers w1(1, core::WorkerQos::Interactive, "macro-w1");
    core::Workers w4(4, core::WorkerQos::Interactive, "macro-w4");
    const planet::Planet base = planet::evolvePlanet(42, 1.0e7, planet::DefaultGridLevel, &w4);
    const planet::Planet p1 = planet::seekPlanet(base, 1.1e7, &w1);
    const planet::Planet p4 = planet::seekPlanet(base, 1.1e7, &w4);
    const auto d1 = geomorphology::measureMacroDiagnostics(planet::planetMacroDiagInput(p1));
    const auto d4 = geomorphology::measureMacroDiagnostics(planet::planetMacroDiagInput(p4));
    require(d1.hypsometry.landShare == d4.hypsometry.landShare
            && d1.hypsometry.meanOceanM == d4.hypsometry.meanOceanM
            && d1.tectonics.rmsPlateSpeedCmYr == d4.tectonics.rmsPlateSpeedCmYr
            && d1.tectonics.platenessP1 == d4.tectonics.platenessP1
            && d1.tectonics.mantlePowerL2to6Share == d4.tectonics.mantlePowerL2to6Share
            && d1.orogens.localReliefP95M == d4.orogens.localReliefP95M
            && d1.rockBudgetErr == d4.rockBudgetErr && d1.waterBudgetErr == d4.waterBudgetErr,
            "L5 evolution and MacroDiagnostics must be bit-exact across 1 vs 4 workers");
    std::cout << "  [Probe 4] L5 10->11 Myr 1-vs-4 workers bit-exact match verified\n";
}

} // namespace

void testMacroHypsometryContracts() {
    probe1SyntheticDegenerateRejection();
}

void testMacroGeomorphologyGates() {
    probe1SyntheticDegenerateRejection();
    probe2RealL5GenesisAndRunawayGates();
    probe4WorkerDeterminism();
}

void testMacroGeomorphologyEpochs() {
    core::Workers workers(0, core::WorkerQos::Interactive, "macro-epochs");
    const uint64_t seeds[3] = {42, 7, 2026};
    const double epochs[3] = {1.0e9, 2.5e9, 4.6e9};
    double landSum = 0.0, sepSum = 0.0, p1Sum = 0.0;
    for (uint64_t seed : seeds) {
        profile::StepProfile prof{};
        const profile::ScopedStepProfile profGuard(&prof);
        StepMonitor mon{&prof};
        auto cb = [&](const planet::EvolutionProgress& ev) { mon.record(ev); };
        planet::Planet p = planet::evolvePlanet(seed, 0.0, planet::DefaultGridLevel, &workers);
        for (double epoch : epochs) {
            p = planet::seekPlanet(p, epoch, &workers, cb);
            const auto diag = geomorphology::measureMacroDiagnostics(mon.bind(p));
            const auto costGate = geomorphology::checkMacroDiagnostics(diag, geomorphology::MacroGateProfile::RunawayCost);
            std::printf("  [Epoch] L5 seed=%llu @ %.1f Ga:\n", static_cast<unsigned long long>(seed), epoch / 1.0e9);
            geomorphology::printHypsometry(diag.hypsometry);
            const bool isFinal = epoch >= 4.5e9;
            const auto matGate = geomorphology::checkMacroDiagnostics(diag, geomorphology::MacroGateProfile::MatureEarthL5);
            geomorphology::printMacroDiagnostics(diag, isFinal ? &matGate : &costGate);
            requireGate(costGate, "deep-time L5 RunawayCost gate");
            if (isFinal) {
                requireGate(matGate, "4.6 Ga L5 MatureEarthL5 gate");
                landSum += diag.hypsometry.landShare;
                sepSum += diag.tectonics.bimodalPeakSeparationM;
                p1Sum += diag.tectonics.platenessP1;
            }
        }
    }
    std::printf("  [Multi-Seed 4.6 Ga Mean (n=3)] land=%.1f%% (EarthL5 %.1f%%) bimodalSep=%.0f m (EarthL5 %.0f m) P1=%.2f\n",
        100.0 * landSum / 3.0, 100.0 * geomorphology::EarthL5Bedrock.landShare,
        sepSum / 3.0, geomorphology::EarthL5Bedrock.bimodalPeakSeparationM, p1Sum / 3.0);
}
