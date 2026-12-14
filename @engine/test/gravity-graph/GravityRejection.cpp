#include "GravityCycle.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include <array>
#include <cmath>
#include <cstdio>
#include <format>

namespace derivean::engine::test::gravityControl {
namespace {
void requireUnchanged(const GravityFrame& original) {
    auto [reading, decision] = binding::sample({original.matter->fields}, {original.field}, {spheres::probeMeters});
    require(reading.value.has_value(), decision.value.reason);
    compareReading(*reading.value, original.reading);
}

void reject(Store& store, WorkQueue& queue, const GravityFrame& original, Request request, std::string_view node,
            std::string_view reason) {
    const auto before = store.read();
    Observations observations;
    auto attempt = beginTurn(store, observations, request);
    const auto result = execution::executeSample(attempt, queue);
    require(!result, "invalid gravity sample published");
    const auto& failure = result.error();
    if (!node.empty()) {
        require(Control::plan.nodes.at(failure.occurrence.node).name == node, failure.reason);
    }
    require(failure.reason.contains(reason), failure.reason);
    require(!attempt.published && !attempt.working && !attempt.lease && store.read() == before &&
                before->matter == original.matter,
            "rejection changed the published sample or retained a trial");
    for (const auto& trial : observations.trials) {
        require(trial.expired(), "rejected gravity still alive");
    }
    if (node == "integrateGravity") {
        require(observations.trials.size() == 1 && observations.energiesJoules.empty() &&
                    observations.forcesNewtons.empty(),
                "mechanical rejection must discard the trial field without exposing energy or force");
    }
    if (request.corruptProjection) {
        require(observations.readings.size() == 1, "late rejection did not exercise the downstream read");
    } else {
        require(observations.readings.empty(), "invalid gravity supplied a downstream reading");
    }
    requireUnchanged(original);
    std::printf("S05 rejected | %s\n", failure.reason.c_str());
}

void replacePaused(Store& store, WorkQueue& queue, const GravityFrame& original) {
    Observations observations;
    auto attempt = beginTurn(store, observations);
    require(execute(attempt, queue, 2) == execution::ExecutionStatus::paused && observations.trials.size() == 1,
            "gravity was not paused with an assembly");
    const auto& fields = original.matter->fields;
    // Simulate restoring a different world at exactly the same revision and clock.
    auto other = checked(world::makeMatterView(spheres::ironSpheres(spheres::Configuration::alongY), fields->revision,
                                               original.matter->layout));
    store.replace({other, store.read()->time, {}});
    const auto replacement = store.read();
    const auto stale = execution::executeSample(attempt, queue);
    require(!stale && stale.error().reason.contains("superseded") && store.read() == replacement &&
                !attempt.published && observations.trials.front().expired(),
            "paused gravity survived a session change");
    const auto restored = frame(other);
    require(restored.field->fields != fields && restored.field->fields->revision == fields->revision &&
                restored.reading.accelerationMetersPerSecondSquared !=
                    original.reading.accelerationMetersPerSecondSquared,
            "restored a stale reading by revision number");
    const auto [sample, validity] = binding::sample({other->fields}, {original.field}, {spheres::probeMeters});
    const auto [mechanics, available] = binding::integrate({fields}, {restored.field});
    require(!sample.value && !mechanics.value && validity.value.action == CalculationAction::reject &&
                available.value.action == CalculationAction::reject && validity.value.reason.contains("identical") &&
                available.value.reason.contains("identical"),
            "mixed gravity identities accepted");
    requireUnchanged(original);
    const auto rebuilt = checked(world::rebuildIndex(other, other->layout));
    auto [retained, decision] = binding::sample({rebuilt->fields}, {restored.field}, {spheres::probeMeters});
    require(retained.value.has_value(), decision.value.reason);
    compareReading(*retained.value, restored.reading);
}

// Both finite bodies are covered at the start. Only the quarter turn brings their broad faces
// within 0.2 mm, exhausting adaptive pair refinement while the point query remains resolvable.
void checkRefinementLimit(const clock::SampleTime& time, WorkQueue& queue) {
    auto points = spheres::ironSpheres(spheres::Configuration::alongX);
    points.resize(2);
    for (std::size_t index = 0; index < points.size(); ++index) {
        auto& point = points[index];
        const double originalVolume = materialVolumeCubicMeters(point.extent);
        const double faceMeters = index == 0 ? -0.0001 : 0.0001;
        const double apexMeters = index == 0 ? -0.0021 : 0.0021;
        point.extent.cornersMeters = {
            world::Vector3Double{1, 0, faceMeters}, {2, 0, faceMeters}, {1, 1, faceMeters}, {1, 0, apexMeters}};
        const double fraction = materialVolumeCubicMeters(point.extent) / originalVolume;
        point.components.front().kilograms *= fraction;
        point.internalEnergyJoules *= fraction;
    }
    const auto close = checked(world::makeMatterView(points, 2, spheres::sphereLayout()));
    const auto remote = frame(close);
    require(remote.reading.potentialJoulesPerKilogram < 0, "missing probe on the close pair");
    for (auto& corner : points.back().extent.cornersMeters) {
        corner = {corner.coordinateY, -corner.coordinateX, corner.coordinateZ};
    }
    auto initial = checked(world::makeMatterView(points, 1, spheres::sphereLayout()));
    Store store{{initial, time, {}}};
    const auto original = frame(initial);
    const auto resolved = checked(gravityMechanics(original.field));
    require(resolved.volumes.size() == 2, "initial pair not resolved");
    reject(store, queue, original, {.firstPoint = 1}, "integrateGravity", "refinement budget");
}

// Numerical range only. The initial system fits, then its mutual binding exceeds the remaining
// range even at the largest possible separation. See docs/gravity-graph.md for the bounds.
void checkEnergyOverflow(const clock::SampleTime& time, WorkQueue& queue) {
    constexpr double lengthMeters = 2.29e62;
    constexpr double baseMeters = 16 * lengthMeters;
    constexpr double limitMeters = 20 * lengthMeters;
    constexpr world::SpatialLayout layout{
        {{-limitMeters, -limitMeters, -limitMeters}, {limitMeters, limitMeters, limitMeters}}, limitMeters, 128};
    auto point = spheres::ironSpheres(spheres::Configuration::alongX).front();
    const double originalVolume = materialVolumeCubicMeters(point.extent);
    point.extent.cornersMeters = {world::Vector3Double{baseMeters, 0, lengthMeters},
                                  {baseMeters + lengthMeters, 0, lengthMeters},
                                  {baseMeters, lengthMeters, lengthMeters},
                                  {baseMeters, 0, 2 * lengthMeters}};
    const double fraction = materialVolumeCubicMeters(point.extent) / originalVolume;
    point.components.front().kilograms *= fraction;
    point.internalEnergyJoules *= fraction;
    std::array points{point, point};
    for (auto& corner : points.front().extent.cornersMeters) {
        corner.coordinateZ = -corner.coordinateZ;
    }
    const auto moved = frame(checked(world::makeMatterView(points, 2, layout)));
    const double massKilograms = moved.field->massesKilograms.front();
    const double energyScaleJoules =
        simulation::gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared * massKilograms /
        lengthMeters * massKilograms;
    const double limit = std::numeric_limits<double>::max() / energyScaleJoules;
    require(2 * 1.57 + 1.0 / 20 < limit && limit < 2 * 1.53 + 1 / std::sqrt(18.0),
            std::format("Energy range for {} kg and {} m must straddle the binary64 limit of {} Gm²/L", massKilograms,
                        lengthMeters, limit));
    for (auto& corner : points.back().extent.cornersMeters) {
        corner = {corner.coordinateY, -corner.coordinateX, corner.coordinateZ};
    }
    auto initial = checked(world::makeMatterView(points, 1, layout));
    Store store{{initial, time, {}}};
    const auto original = frame(initial);
    const auto before = checked(gravityMechanics(original.field));
    require(moved.reading.accelerationMetersPerSecondSquared != original.reading.accelerationMetersPerSecondSquared,
            "overflow control did not move the source relative to the probe");
    reject(store, queue, original, {.firstPoint = 1}, "integrateGravity", "Unrepresentable total gravitational energy");
    compare(checked(gravityMechanics(original.field)).potentialEnergyJoules, before.potentialEnergyJoules,
            "retained system energy J");
}

void checkEmpty(std::uint64_t revision) {
    const auto [missing, failure] = binding::assemble({});
    require(!missing.value && failure.value.action == CalculationAction::reject && !failure.value.reason.empty(),
            "absent matter became available gravity");
    const binding::Sources empty{checked(world::assembleMaterialFields({}, revision))};
    const auto [field, assembled] = binding::assemble(empty);
    require(field.value != nullptr, assembled.value.reason);
    const auto [reading, decision] = binding::sample(empty, field, {spheres::probeMeters});
    require(reading.value.has_value(), decision.value.reason);
    compareReading(*reading.value, {});
    require(!binding::validateProjection({}, {}) && binding::validateProjection(field.value, {}),
            "empty and unavailable fields treated alike");
}
} // namespace

void checkGravityRejections(clock::TimeMode mode, const GravityFrame& target) {
    auto store = initialStore(mode);
    const auto original = frame(store.read()->matter);
    WorkQueue queue{mode == clock::TimeMode::DeepTime ? 1u : 2u};
    checkEmpty(original.matter->fields->revision);
    checkRefinementLimit(store.read()->time, queue);
    checkEnergyOverflow(store.read()->time, queue);
    reject(store, queue, original, {.firstPoint = 1}, "turn", "invalid starting point");
    reject(store, queue, original, {.positionMeters = {std::numeric_limits<double>::quiet_NaN(), 0, 0}},
           "sampleGravity", "non-finite gravity probe");
    // Finite input, but the nonzero acceleration is below the positive binary64 range.
    reject(store, queue, original, {.positionMeters = {1e200, 0, 0}}, "sampleGravity",
           "outside normal floating-point range");
    reject(store, queue, original, {.corruptProjection = true}, {}, "projected point 39");
    Observations observations;
    auto accepted = advance(store, queue, observations, {});
    compareMatter(*accepted.matter->fields, *target.matter->fields);
    compareReading(accepted.reading, target.reading);
    requireUnchanged(original);

    auto session = initialStore(mode);
    replacePaused(session, queue, frame(session.read()->matter));
}
} // namespace derivean::engine::test::gravityControl
