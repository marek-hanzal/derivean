#include "ReplayTrial.hpp"
#include "material-geometry/fn/ScaledInteger.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "planet-diagnostics-replay/CheckMotionInventory.hpp"
#include "planet-motion/fn/AdvanceMotion.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <cstdio>
#include <limits>

namespace derivean::engine::test::motionReplay {
namespace {
namespace motion = simulation::motion;
namespace physical = simulation::refinement;
constexpr double unlimited = std::numeric_limits<double>::infinity();
constexpr double massKilograms = 722.96618139221391;

// The S04 frames from BoostContact.cpp. The gap fixes the input only. Read the actual
// contact offset from one isolated trial and compare the dimensionless S03 cut at the Day Time epoch.
Snapshot approachingPair(double originMeters, double driftMetersPerSecond = 0) {
    constexpr double speedMetersPerSecond = 2;
    constexpr double halfGapMeters = 2.e-6 + (10 * 27.246e9 / (6 * massKilograms)) * 1.e-6 * 1.e-6;
    std::vector<world::MaterialPointInput> owners;
    for (double side : {-1., 1.}) {
        const double height = 1.5 + side * halfGapMeters;
        const world::MaterialVolume extent{{{{originMeters, originMeters, height},
                                             {originMeters + 1, originMeters, height},
                                             {originMeters, originMeters + 1, height},
                                             {originMeters, originMeters, height + side}}}};
        owners.push_back({extent,
                          {{simulation::thermodynamics::ironComponent, 0.3 * massKilograms},
                           {simulation::thermodynamics::forsteriteComponent, 0.7 * massKilograms}},
                          2127681698.9937918,
                          world::scaleVector({driftMetersPerSecond, driftMetersPerSecond, -side * speedMetersPerSecond},
                                             massKilograms)});
    }
    const auto matter = checked(world::makeMatterView(owners, 2, {{{-1, -1, 0}, {15, 3, 3}}, 2, 200}));
    auto initial = motion::advanceMotion(matter, 3, 0);
    require(initial && initial->matter == matter,
            initial ? "instantaneous evaluation replaced matter" : initial.error().reason);
    const auto last = simulation::time::deepTimeBoundary(1, 1).value();
    const auto start = simulation::time::enterDayTime(last).value();
    auto sample = std::make_shared<const seededPlanet::Store::Sample>(matter, start, std::monostate{});
    return {1,
            sample,
            std::move(initial->material),
            std::move(initial->mechanics),
            {0, 0},
            checked(world::measureSurfaceReference(matter)),
            simulation::initialMixing::algorithmVersion,
            2,
            std::make_shared<const motion::MotionReport>(std::move(initial->report))};
}

void checkBoostedImpact(WorkQueue& workers) {
    // Match the two binary64 intervals in BoostContact.cpp. Impact can straddle their boundary.
    const ExactSeconds duration{world::rationalCoordinate(1.e-6)};
    const auto next = [&](const Snapshot& before) {
        const auto prepared = simulation::time::prepareDayTimeSample(before.sample->time, duration).value();
        auto after = checked(PlanetModel::advance(before, prepared, workers));
        require(after->sample->time == prepared.after, "wrong Day Time boundary at impact");
        checkInterval(before, *after);
        compareDirect(before, *after, unlimited);
        return after;
    };
    const auto change = [&](double driftMetersPerSecond) {
        const auto start = approachingPair(0, driftMetersPerSecond);
        const auto first = next(start);
        const auto last = next(*first);
        const auto momentum = [](const Snapshot& snapshot) {
            return snapshot.sample->matter->fields->momentumKilogramMetersPerSecond.at(0).coordinateX;
        };
        return momentum(*last) - momentum(start);
    };
    // Apply the S04 speed scale from docs/motion-boost.md to the stored owner momentum.
    constexpr double speedScaleMetersPerSecond = 512;
    constexpr double allowance =
        512 * std::numeric_limits<double>::epsilon() * speedScaleMetersPerSecond * massKilograms;
    const auto stationary = change(0);
    const auto moving = change(128);
    compare(moving, stationary, "owner 0 change in X momentum at 128 m/s drift (kg m/s)", allowance);
    std::puts(std::format("S10 | owner 0 change in X momentum at 0 and 128 m/s drift | {} and {} kg m/s PASS",
                          stationary, moving)
                  .c_str());
}

void checkAngularBias(const Snapshot& source, Snapshot copy) {
    // Change only a private receipt. Keep the two endpoint inventories unchanged.
    copy.lastInterval->endpointBalance->angularMomentumKilogramMetersSquaredPerSecond.coordinateZ += 1.e-6;
    const auto& start = *source.sample->matter->fields;
    try {
        planetDiagnosticsReplay::checkEndpointMotion(start, start, copy);
    } catch (const std::runtime_error& failure) {
        require(std::string_view(failure.what()).contains("angular momentum[2]"), failure.what());
        return;
    }
    throw std::runtime_error("accepted a 1e-6 kg m²/s angular momentum bias");
}

void checkImpact(WorkQueue& workers, double originMeters) {
    constexpr double seconds = 0x1p-19;
    const auto source = approachingPair(originMeters);
    checkInstant(source);
    const auto trial = motion::advanceMotion(source.sample->matter, 3, seconds, motion::recoverMotionMaterial, {},
                                             {.maximumSubsteps = 1});
    require(!trial && trial.error().retrySeconds && trial.error().reason.contains("contact"),
            trial ? "impact did not require a cut" : trial.error().reason);
    const auto offset = ExactSeconds{world::rationalCoordinate(*trial.error().retrySeconds)};
    const ExactSeconds duration{1, 1 << 19};
    seededPlanet::Store store{*source.sample};
    const auto base = store.read();
    auto attempt = beginTrial(store, source, unlimited, {}, {}, duration);
    pauseUntil(attempt, workers, [&] {
        return attempt.counts.subdivisions == 1;
    });
    const auto root = simulation::time::prepareDayTimeSample(base->time, duration).value().physical;
    const auto& group = attempt.groups.at(0);
    const auto child = simulation::time::physicalInterval(root, group.roots.at(0).interval).value();
    const auto sibling = simulation::time::physicalInterval(root, group.pending.at(0).at(0).interval).value();
    require(offset > 0 && offset < duration && offset != duration / 2 && child.beginSeconds == totalSeconds &&
                child.durationSeconds == offset && sibling.beginSeconds == totalSeconds + offset &&
                sibling.durationSeconds == duration - offset && store.read() == base &&
                attempt.bindings.history.coveredSeconds == 0 && attempt.bindings.history.report.work.empty() &&
                attempt.counts.acceptedIntervals == 0,
            std::format("expected the first contact cut at {} s, got {} s", offset.str(), child.durationSeconds.str()));
    std::puts(std::format("S10 | X,Y origin {} m, contact offset {} s, {} s", originMeters, offset.str(),
                          *trial.error().retrySeconds)
                  .c_str());
    const auto outcome = execution::executeSample(attempt, workers);
    require(outcome == execution::ExecutionStatus::committed && attempt.published &&
                attempt.published->time.elapsedSeconds == totalSeconds + duration &&
                attempt.bindings.history.coveredSeconds == duration,
            outcome ? "incomplete impact interval" : outcome.error().reason);
    const auto published = checkPublication(attempt, source);
    require(published.motion->work.at(0).pressureImpulseKilogramMetersPerSecond.coordinateZ < 0 &&
                published.motion->work.at(1).pressureImpulseKilogramMetersPerSecond.coordinateZ > 0,
            "impact did not deliver opposite impulses");
    const auto& balance = published.motion->balance;
    std::puts(std::format("S10 | momentum residual {} kg m/s, angular Z {} kg m²/s, energy {} J within {} J",
                          world::computeVectorLength(balance.momentumResidualKilogramMetersPerSecond),
                          balance.angularMomentumResidualKilogramSquareMetersPerSecond.coordinateZ,
                          balance.energyResidualJoules, balance.energyAllowanceJoules)
                  .c_str());
    compareDirect(source, published, unlimited);
    checkAngularBias(source, published);
}

std::vector<physical::RefinementCandidate> splitOnRetry(const world::MatterView& matter,
                                                        const simulation::graph::CalculationContext& context) {
    if (context.physicalInterval.durationSeconds != ExactSeconds{1, 2} || matter->fields->extents.size() != 1) {
        return {};
    }
    const auto volume = world::materialVolumeCubicMeters(matter->fields->extents.front());
    const auto support = matter->layout.coverage;
    return {{{"pressure control",
              context.area,
              context.interval,
              {support, support},
              {"owner volume", "m^3", "compression", 0, volume / 2},
              {physical::ActivitySource::internalEvolution, volume, true, "prescribed local resolution"},
              {physical::RefinementAxis::space, {}},
              true},
             {1, 0},
             {}}};
}

void checkRepairedLimit(const Snapshot& source, WorkQueue& workers) {
    seededPlanet::Store store{*source.sample};
    const auto base = store.read();
    auto attempt = beginTrial(store, source, unlimited, {.maximumSubdivisions = 1}, splitOnRetry);
    pauseUntil(attempt, workers, [&] {
        return attempt.counts.subdivisions == 1;
    });
    const auto* earlier = attempt.bindings.unresolvedMaterialTrial();
    require(earlier && attempt.bindings.stage && attempt.bindings.stage->matter == base->matter,
            "missing the original pressure trial");
    const auto reason = earlier->reason;
    pauseUntil(attempt, workers, [&] {
        return attempt.counts.spatialRepairs == 1;
    });
    require(!attempt.bindings.unresolvedMaterialTrial() && !attempt.bindings.stage && attempt.working &&
                attempt.working->matter->fields->extents.size() == 2 && store.read() == base,
            "repair retained an S04 trial or a stage from superseded matter");
    const auto repaired = attempt.working->matter;
    const auto direct =
        motion::advanceMotion(repaired, 2, 0.5, motion::recoverMotionMaterial, {}, {.maximumSubsteps = 1});
    require(!direct && direct.error().materialLimit && direct.error().elapsedSeconds == 0.25,
            "expected the repaired midpoint to exceed the pressure domain");
    const auto outcome = execution::executeSample(attempt, workers);
    const auto* failure = attempt.bindings.unresolvedMaterialTrial();
    require(!outcome && failure && failure->reason != reason && failure->reason.contains(direct.error().reason) &&
                failure->occurrence.interval == outcome.error().occurrence.interval &&
                outcome.error().reason.contains("sample subdivision limit exhausted") && attempt.bindings.stage &&
                attempt.bindings.stage->matter == repaired && !attempt.working && !attempt.lease &&
                !attempt.published && store.read() == base,
            std::format("missing pressure failure after repair: {} | {}", outcome ? "accepted" : outcome.error().reason,
                        failure ? failure->reason : "no S04"));
    std::puts(std::format("S10 | recomputed pressure limit after repair | {} PASS", failure->reason).c_str());
}
} // namespace

void checkScheduling(const Snapshot& compression) {
    WorkQueue workers{1};
    checkRepairedLimit(compression, workers);
    checkImpact(workers, 0);
    checkImpact(workers, 2);
    checkBoostedImpact(workers);
}

void compareDirect(const Snapshot& source, const Snapshot& published, double maximumSeconds) {
    const auto& report = *published.motion;
    const auto elapsed = published.sample->time.elapsedSeconds - source.sample->time.elapsedSeconds;
    auto direct = motion::advanceMotion(source.sample->matter, source.sample->matter->fields->revision + 1,
                                        elapsed.convert_to<double>(), motion::recoverMotionMaterial, {},
                                        {.maximumSubstepSeconds = maximumSeconds});
    require(direct.has_value(), direct ? "" : direct.error().reason);
    const auto& measured = direct->report;
    const auto bound = std::isfinite(maximumSeconds) ? std::format("test limit {} s", maximumSeconds) : "default";
    std::puts(std::format("S10 | {} s, {}, direct accepted={} rejected={} vs S03 accepted={} rejected={}",
                          report.elapsedSeconds, bound, measured.substeps, measured.rejectedSubsteps, report.substeps,
                          report.rejectedSubsteps)
                  .c_str());
    // The isolated calculation owns no clock. Compare the independently checked S03 boundary
    // and its motion columns at the same instant, without manufacturing an interval receipt.
    const auto sample =
        std::make_shared<const seededPlanet::Store::Sample>(direct->matter, published.sample->time, std::monostate{});
    const Snapshot endpoint{source.runIdentity,
                            sample,
                            std::move(direct->material),
                            std::move(direct->mechanics),
                            source.layerByPoint,
                            checked(world::measureSurfaceReference(direct->matter)),
                            source.version,
                            source.initialPointCount,
                            std::make_shared<const motion::MotionReport>(std::move(direct->report))};
    compareBoundary(published, endpoint, "direct and S03", BoundaryScope::fieldsOnly);
    compareReports(report, *endpoint.motion, "direct and S03");
}
} // namespace derivean::engine::test::motionReplay
