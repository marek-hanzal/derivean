// Issue #45 [MG-3]: Multi-seed & multi-epoch emergent planetary macro-geomorphology
// validation suite, ETOPO1-on-L5 reference gates, dead-tectonics & seed-2026 runaway-cost
// regression gates, local pileup guardrails, and 1-vs-4 worker bit-exact determinism.
#include "core/service/Workers.hpp"
#include "geomorphology/constant/EarthL5Reference.hpp"
#include "geomorphology/fn/Hypsometry.hpp"
#include "geomorphology/fn/MacroDiagnostics.hpp"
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
    std::cout << "  [Probe 1] ETOPO1-on-L5 baseline PASS + 14/14 degenerate worlds deterministically rejected\n";
}

void probe2RealL5GenesisAndRunawayGates() {
    core::Workers workers(0, core::WorkerQos::Interactive, "macro-gates");
    const uint64_t seeds[3] = {42, 7, 2026};
    for (uint64_t seed : seeds) {
        profile::StepProfile prof{};
        profile::setActiveProfile(&prof);
        StepMonitor mon{&prof};
        auto cb = [&](const planet::EvolutionProgress& ev) { mon.record(ev); };
        const planet::Planet p = planet::evolvePlanet(seed, 1.0e8, planet::DefaultGridLevel, &workers, cb);
        profile::setActiveProfile(nullptr);

        const auto diag = geomorphology::measureMacroDiagnostics(mon.bind(p));
        const auto genGate = geomorphology::checkMacroDiagnostics(diag, geomorphology::MacroGateProfile::Genesis100Myr);
        const auto costGate = geomorphology::checkMacroDiagnostics(diag, geomorphology::MacroGateProfile::RunawayCost);
        std::printf("  [Probe 2/3] L5 seed=%llu @ 100 Myr:\n", static_cast<unsigned long long>(seed));
        geomorphology::printMacroDiagnostics(diag, !genGate.passed ? &genGate : &costGate);
        require(genGate.passed, "L5 100 Myr planet failed dead-tectonics / zero-genesis gate");
        require(costGate.passed, "L5 100 Myr planet failed runaway-velocity / worst-step cost gate");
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
        profile::setActiveProfile(&prof);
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
            require(costGate.passed, "deep-time L5 epoch violated runaway/cost/conservation/pileup guardrails");
            if (isFinal) {
                require(matGate.passed, "4.6 Ga L5 planet failed MatureEarthL5 macro-geomorphology gate");
                landSum += diag.hypsometry.landShare;
                sepSum += diag.tectonics.bimodalPeakSeparationM;
                p1Sum += diag.tectonics.platenessP1;
            }
        }
        profile::setActiveProfile(nullptr);
    }
    std::printf("  [Multi-Seed 4.6 Ga Mean (n=3)] land=%.1f%% (EarthL5 %.1f%%) bimodalSep=%.0f m (EarthL5 %.0f m) P1=%.2f\n",
        100.0 * landSum / 3.0, 100.0 * geomorphology::EarthL5Bedrock.landShare,
        sepSum / 3.0, geomorphology::EarthL5Bedrock.bimodalPeakSeparationM, p1Sum / 3.0);
}
