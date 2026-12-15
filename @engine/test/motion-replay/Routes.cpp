#include "Replay.hpp"
#include "planet-diagnostics-replay/CheckDiagnosticInventory.hpp"
#include "planet-restart/RestartFiles.hpp"
#include "planet-restoration/fn/PlanetRestoration.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include <cstdio>

namespace derivean::engine::test::motionReplay {
void advance(Status& status, WorkQueue& workers, const std::optional<ExactSeconds>& day, bool entering) {
    PlanetModel model;
    const auto before = status.snapshot;
    status.snapshot = checked(planetRun::computeBoundary(model, workers, status, {}, day, entering));
    status.targetStep = status.configuration.targetStep = status.snapshot->sample->time.step;
    if (entering || !before) {
        checkInstant(*status.snapshot);
    } else {
        checkInterval(*before, *status.snapshot);
    }
}

Status restore(const Status& saved) {
    const auto bytes = checked(planetRestoration::encode(saved));
    auto restored = checked(planetRestoration::decode(bytes, saved.runIdentity, 2));
    auto expected = saved.configuration;
    expected.targetStep = saved.snapshot->sample->time.step;
    require(restored.phase == Phase::paused && restored.snapshot && restored.runIdentity != saved.runIdentity &&
                restored.origin == planetRun::describeRevision(*saved.snapshot) &&
                restored.snapshot->runIdentity == restored.runIdentity && restored.configuration == expected,
            "restoration lost its origin, configuration or fresh identity");
    checkInstant(*restored.snapshot);
    compareBoundary(*saved.snapshot, *restored.snapshot, "restored instant", BoundaryScope::fieldsOnly);
    planetDiagnosticsReplay::readRepeatedly(*restored.snapshot);
    return restored;
}

Route serialRoute() {
    WorkQueue queue{1};
    Status current{.runIdentity = 1, .configuration = configuration, .phase = Phase::paused};
    Route route;
    for (unsigned step = 0; step <= 6; ++step) {
        advance(current, queue);
        checkTime(current.snapshot->sample->time, step, configuration.stepCount);
        route.push_back(current);
    }
    return route;
}

Route observeSingles(const std::filesystem::path& checkpoint) {
    planetRun::PlanetRun run;
    accept(run.start(configuration));
    Route route{boundary(run, configuration, 0)};
    const auto& initial = *route.front().snapshot;
    checkInstant(initial);
    planetDiagnosticsReplay::readRepeatedly(initial);
    for (unsigned step = 1; step <= 6; ++step) {
        accept(run.advance(1));
        if (step == 1) {
            // Retain exactly one published view even if the worker has already started another trial.
            const auto view = run.read().snapshot;
            planetDiagnosticsReplay::readRepeatedly(*view);
        }
        const auto current = boundary(run, configuration, step);
        checkInterval(*route.back().snapshot, *current.snapshot);
        route.push_back(current);
        if (step == 5) {
            planetDiagnosticsReplay::readRepeatedly(*current.snapshot);
            if (!checkpoint.empty()) {
                planetRestart::writeSave(checkpoint, checked(planetRestoration::encode(current)));
            }
            require(run.read().snapshot == current.snapshot, "passive reads or save replaced the planet");
        }
        std::printf("S10 +1 | step %u at %llu s | owners=%zu accepted=%zu rejected=%zu\n", step,
                    static_cast<unsigned long long>(step * intervalSeconds), current.snapshot->material.size(),
                    current.snapshot->motion->substeps, current.snapshot->motion->rejectedSubsteps);
        std::fflush(stdout);
    }
    planetDiagnosticsReplay::checkInventory(*route.front().snapshot);
    planetDiagnosticsReplay::checkInventory(*route.at(5).snapshot);
    const auto& first = *route.at(1).snapshot->lastInterval;
    std::puts(std::format(
                  "S09j interval | revision {} -> {}, repairs={} parents={} unresolved={} internal change={} J, "
                  "S05 estimate change={} J, S05 remap allowance={} J",
                  first.before.revision, first.after.revision, first.counts.spatialRepairs, first.counts.refinedParents,
                  first.counts.deferredRefinements, first.endpointBalance->internalEnergyJoules,
                  first.gravitationalPotentialEnergyChangeJoules, first.gravitationalRemapAllowanceJoules.value_or(0))
                  .c_str());
    return route;
}

void checkDayContinuation(const Status& firstDay, const Snapshot& secondDay) {
    auto day = restore(firstDay);
    WorkQueue queue{2};
    advance(day, queue, ExactSeconds{1, 128});
    compareBoundary(secondDay, *day.snapshot, "restored Day Time continuation");
}
} // namespace derivean::engine::test::motionReplay
