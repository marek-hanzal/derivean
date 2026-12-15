#include "Replay.hpp"
#include "planet-diagnostics-replay/CheckDiagnosticInventory.hpp"
#include "planet-diagnostics-replay/CheckMotionInventory.hpp"
#include "planet-diagnostics/fn/ReadPlanetMotion.hpp"
#include "planet-restart/RestartFiles.hpp"
#include "planet-restoration/fn/PlanetRestoration.hpp"
#include "planet-run/CheckPlanetDerivation.hpp"
#include "planet-run/CheckPlanetRefinement.hpp"
#include <algorithm>
#include <cstdio>
#include <limits>
#include <utility>

namespace derivean::engine::test::motionReplay {
namespace {
using std::filesystem::path;

void verify(const path& directory, unsigned step, const Snapshot& snapshot, bool record, bool restored = false) {
    checkTime(snapshot.sample->time, step, configuration.stepCount);
    require(snapshot.sample->matter->fields->revision == step + 1 && snapshot.initialPointCount == 200,
            "wrong publication revision or initial owner count");
    planetRestart::FieldEvidence state{directory / std::format("step-{}", step), record};
    planetRestart::observePlanet(state, snapshot);
    state.finish();
    if (step == 0 || restored) {
        checkInstant(snapshot);
        return;
    }
    planetRestart::FieldEvidence work{directory / std::format("interval-{}", step), record};
    observeReport(work, *snapshot.motion);
    work.finish();
}

PlanetHistory jumpAndContinue(Configuration options) {
    PlanetHistory history;
    planetRun::RunController<RecordedModel> run{RecordedModel{history}};
    accept(run.start(options));
    const auto initial = boundary(run, options, 0);
    accept(run.advance(5));
    const auto fifth = boundary(run, options, 5);
    accept(run.advance(1));
    const auto sixth = boundary(run, options, 6);
    require(history.size() == 7 && history.front() == initial.snapshot && history.at(5) == fifth.snapshot &&
                history.back() == sixth.snapshot,
            "jump skipped an intermediate publication");
    return history;
}

// Even bitwise-identical replays must reject the same invalid measurement on both routes.
// Bind a private report to a copy of the closing columns. Never write into a published snapshot.
void checkInvalidReports(const Snapshot& before, const Snapshot& after) {
    auto report = std::make_shared<simulation::motion::MotionReport>(*after.motion);
    Snapshot copy{after.runIdentity,
                  after.sample,
                  {after.material.begin(), after.material.end()},
                  after.mechanics,
                  after.layerByPoint,
                  after.reference,
                  after.version,
                  after.initialPointCount,
                  report};
    copy.lastInterval = after.lastInterval;
    checkInterval(before, copy);
    const auto rejectValue = [&](double& field, double fault, std::string_view expected) {
        const double original = std::exchange(field, fault);
        try {
            checkInterval(before, copy);
        } catch (const std::runtime_error& failure) {
            field = original;
            require(std::string_view(failure.what()).contains(expected), failure.what());
            return;
        }
        throw std::runtime_error(std::format("accepted corrupt {}", expected));
    };
    if (before.motion->substeps) {
        // A shared 1 kg m/s bias is well within the global budget. Exact endpoint subtraction still detects it.
        auto& endpoint = copy.lastInterval->endpointBalance->linearMomentumKilogramMetersPerSecond.coordinateX;
        const double original = endpoint;
        endpoint += 1;
        require(endpoint != original, "momentum bias was lost to rounding");
        rejectValue(report->balance.momentumResidualKilogramMetersPerSecond.coordinateX, endpoint, "momentum[0]");
        endpoint = original;
        std::puts("S10 | rejected shared 1 kg m/s momentum bias on moving interval PASS");
        return;
    }
    constexpr double invalid = std::numeric_limits<double>::quiet_NaN();
    auto& balance = report->balance;
    rejectValue(balance.energyAllowanceJoules, balance.energyExchangeJoules, "mechanical allowance");
    rejectValue(balance.momentumResidualKilogramMetersPerSecond.coordinateX, invalid, "linear momentum");
    rejectValue(balance.angularMomentumResidualKilogramSquareMetersPerSecond.coordinateY, invalid, "angular momentum");
    rejectValue(balance.centerOfMassResidualMeters.coordinateZ, 1, "center of mass");
    rejectValue(copy.lastInterval->endpointBalance->internalEnergyJoules, invalid, "endpoint internal change");
    rejectValue(copy.lastInterval->endpointBalance->resolvedKineticEnergyJoules, invalid, "endpoint kinetic change");
    rejectValue(report->work.back().gravityWorkJoules, invalid, "nonfinite work");
    rejectValue(report->acceleration.back().pressureMetersPerSecondSquared.coordinateY, invalid,
                "nonfinite acceleration");

    const auto owner = report->work.size() - 1;
    auto& load = report->work.at(owner).gravityLoadImpulseKilogramMetersPerSecond;
    const auto rejectLoad = [&](double& coordinate, double fault) {
        rejectValue(coordinate, fault, "nonfinite work");
        const auto original = std::exchange(coordinate, fault);
        const auto local = planetDiagnostics::readOwnerWork(copy, owner);
        const auto total = planetDiagnostics::readPlanetWork(copy);
        coordinate = original;
        require(!local && !total && local.error() == "nonfiniteOwnerWork" && total.error() == local.error(),
                "owner or total work accepted a nonfinite S05 load impulse");
    };
    constexpr double infinity = std::numeric_limits<double>::infinity();
    rejectLoad(load.coordinateX, invalid);
    rejectLoad(load.coordinateY, infinity);
    rejectLoad(load.coordinateZ, -infinity);

    // Independent arithmetic control. Give the load a small signed sum on all axes even if the
    // isolated planet's net load rounds to zero. Only the diagnostic reducers see this copy.
    for (auto& ownerWork : report->work) {
        ownerWork.gravityLoadImpulseKilogramMetersPerSecond = {};
    }
    report->work.at(0).gravityLoadImpulseKilogramMetersPerSecond = {0x1p60, -0x1p60, 0x1p60};
    report->work.at(1).gravityLoadImpulseKilogramMetersPerSecond = {1, -2, 3};
    load = {-0x1p60, 0x1p60, -0x1p60};
    const auto local = planetDiagnostics::readOwnerWork(copy, 1);
    const auto total = planetDiagnostics::readPlanetWork(copy);
    constexpr world::Vector3Double expected{1, -2, 3};
    require(local && total && local->gravityLoadImpulseKilogramMetersPerSecond == expected &&
                total->total.gravityLoadImpulseKilogramMetersPerSecond == expected,
            "S05 volume load impulse lost (1, -2, 3) kg m/s during reduction");

    // Even when every input is finite, the exact sum may lie beyond the binary64 range.
    constexpr double lowest = std::numeric_limits<double>::lowest();
    report->work.at(0).gravityLoadImpulseKilogramMetersPerSecond.coordinateY = lowest;
    rejectValue(load.coordinateY, lowest, "nonfinite total work");
    load.coordinateY = lowest;
    const auto overflow = planetDiagnostics::readPlanetWork(copy);
    require(!overflow && overflow.error() == "nonfiniteTotalWork" && planetDiagnostics::readOwnerWork(copy, owner) &&
                planetDiagnostics::readOwnerWork(copy, 0),
            "overflow hid a finite owner or published an invalid total");
}

void reference(const path& directory) {
    const auto history = jumpAndContinue(configuration);
    // No material or diagnostic reads until the unobserved route has committed the continuation.
    for (unsigned step = 0; step < history.size(); ++step) {
        if (step > 0) {
            checkInterval(*history[step - 1], *history[step]);
        }
        verify(directory, step, *history[step], true);
    }
    std::puts("S10 | +5 then +1, all seven publications recorded");
    std::fflush(stdout);
    checkInvalidReports(*history.front(), *history.at(1));
    checkInvalidReports(*history.at(1), *history.at(2));
    checkPlanetRefinement(*history.front(), *history.at(1));
    checkPlanetDerivation(*history.front());
}

void save(const path& directory) {
    const auto route = observeSingles(directory / "moving.planet");
    for (unsigned step = 0; step < route.size(); ++step) {
        verify(directory, step, *route.at(step).snapshot, false);
    }
    const auto& fifth = route.at(5);
    std::puts("S10 | five +1, passive reads, v2 at k=5 and further +1 PASS");
    std::fflush(stdout);
    checkDayTime(route, directory / "transition.planet");
    checkRollback(*fifth.snapshot, *route.at(6).snapshot);
}

void checkLongIntervals() {
    constexpr Configuration longRoot{.seed = 42, .surfaceRefinements = 0, .stepCount = 1'441'551'168'000'000ULL};
    planetRun::PlanetRun run;
    accept(run.start(longRoot));
    PlanetHistory singles{boundary(run, longRoot, 0).snapshot};
    for (unsigned step = 1; step <= 6; ++step) {
        accept(run.advance(1));
        const auto& current = singles.emplace_back(boundary(run, longRoot, step).snapshot);
        checkInterval(*singles.at(step - 1), *current);
        const auto& report = *current->motion;
        require(report.substeps > 1, "100 s did not exercise the stability limit");
        double peakPressure = 0;
        for (const auto& state : current->material) {
            peakPressure = std::max(peakPressure, state.pressurePascals);
        }
        std::puts(
            std::format("S10 | seed 42, {} owners, step {} at {} s | {} substeps, {} rejected, {}–{} s | peak {} Pa | "
                        "residual {} J vs {} J",
                        current->material.size(), step, current->sample->time.elapsedSeconds.str(), report.substeps,
                        report.rejectedSubsteps, report.shortestSubstepSeconds, report.longestSubstepSeconds,
                        peakPressure, report.balance.energyResidualJoules, report.balance.energyAllowanceJoules)
                .c_str());
        std::fflush(stdout);
    }
    const auto jumped = jumpAndContinue(longRoot);
    for (unsigned step = 0; step < singles.size(); ++step) {
        if (step > 0) {
            checkInterval(*jumped.at(step - 1), *jumped.at(step));
        }
        compareBoundary(*singles.at(step), *jumped.at(step), std::format("100 s root, step {}", step),
                        step ? BoundaryScope::interval : BoundaryScope::instant);
    }
    std::puts("S10 | seed 42, 200 initial owners, +5 and continued +1 vs single 100 s commands to 600 s PASS");
}

void resume(const path& directory) {
    const auto bytes = planetRestart::readSave(directory / "moving.planet");
    auto restored = checked(planetRestoration::decode(bytes, 1, 1));
    auto expected = configuration;
    expected.targetStep = 5;
    require(restored.phase == Phase::paused && restored.snapshot && restored.runIdentity != 1 &&
                restored.snapshot->runIdentity == restored.runIdentity && restored.configuration == expected &&
                restored.targetStep == 5 &&
                restored.origin == planetRun::Revision{1, 6, restored.snapshot->sample->time},
            "fresh process lost the saved clock, identity, configuration or revision");
    verify(directory, 5, *restored.snapshot, false, true);
    planetDiagnosticsReplay::readRepeatedly(*restored.snapshot);
    WorkQueue queue{1};
    advance(restored, queue);
    verify(directory, 6, *restored.snapshot, false);
    std::puts("S10 | fresh process, one worker, restored k=5 and further +1 PASS");
}
} // namespace
} // namespace derivean::engine::test::motionReplay

int main(int count, char** arguments) try {
    using namespace derivean::engine::test::motionReplay;
    if (count != 3 || !std::filesystem::is_directory(arguments[2])) {
        throw std::invalid_argument("expected reference|save|resume|limit|long and an existing test directory");
    }
    const std::string_view action = arguments[1];
    if (action == "reference") {
        reference(arguments[2]);
    } else if (action == "save") {
        save(arguments[2]);
    } else if (action == "resume") {
        resume(arguments[2]);
    } else if (action == "limit") {
        checkPressureLimit();
        derivean::engine::test::planetDiagnosticsReplay::checkCenterReference();
    } else if (action == "long") {
        checkLongIntervals();
    } else {
        throw std::invalid_argument("unknown motion replay action");
    }
    return 0;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "S10 motion replay failed | %s\n", failure.what());
    return 1;
}
