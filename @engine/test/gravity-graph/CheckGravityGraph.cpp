#include "CheckGravityGraph.hpp"
#include "GravityCycle.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "thermodynamic-graph/schema/ThermodynamicReading.hpp"
#include <chrono>
#include <cstdio>

namespace derivean::engine::test {
namespace gravityControl {
void checkClosePair();
void checkGravityRejections(clock::TimeMode mode, const GravityFrame& target);

namespace {
using Configuration = spheres::Configuration;
using enum clock::TimeMode;

void compareVector(const world::Vector3Double& actual, world::Vector3Double expected, std::string_view quantity,
                   double tolerance) {
    compare(actual.coordinateX, expected.coordinateX, std::format("{} X", quantity), tolerance);
    compare(actual.coordinateY, expected.coordinateY, std::format("{} Y", quantity), tolerance);
    compare(actual.coordinateZ, expected.coordinateZ, std::format("{} Z", quantity), tolerance);
}

void checkInventory(const GravityFrame& frame, Configuration configuration) {
    const auto& fields = frame.matter->fields;
    const auto revision = configuration == Configuration::alongX ? 1u : 2u;
    const auto expected = checked(world::assembleMaterialFields(spheres::ironSpheres(configuration), revision));
    compareMatter(*fields, *expected);
    require(frame.field->fields == fields && frame.readings->fields == fields &&
                frame.field->massesKilograms.size() == fields->extents.size(),
            "gravity, material and thermal state must share one identity");
    auto [reading, decision] = binding::sample({fields}, {frame.field}, {spheres::probeMeters});
    require(reading.value.has_value(), decision.value.reason);
    compareReading(*reading.value, frame.reading);
    for (std::size_t point = 0; point < fields->extents.size(); ++point) {
        const auto* thermal = simulation::thermal::stateAt(frame.readings, fields, point);
        require(thermal != nullptr, "missing thermal point");
        compare(thermal->internalEnergyJoules, fields->internalEnergyJoules[point], "internal J");
        compare(frame.field->massesKilograms[point],
                world::componentMassKilograms(world::pointComponents(*fields, point)), "source kg");
    }
}

double sphereMass(const GravityFrame& frame) {
    const auto& fields = *frame.matter->fields;
    std::array<world::CompensatedSum, 2> masses{};
    const auto count = fields.extents.size() / 2;
    require(count == 20 && fields.extents.size() == 2 * count, "unexpected gravity control resolution");
    for (std::size_t point = 0; point < fields.extents.size(); ++point) {
        world::accumulate(masses[point / count], world::componentMassKilograms(world::pointComponents(fields, point)));
    }
    compare(combined(masses[0]), combined(masses[1]), "opposed mass kg");
    return combined(masses[0]);
}

constexpr auto gravitationalConstant =
    simulation::gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;

// Newton, Book I, section XII. See docs/gravity-graph.md for independent shape allowances.
void checkProbe(const GravityCycle& cycle) {
    const auto& [first, second] = cycle.frames;
    const double potential = gravitationalConstant * sphereMass(first) / cycle.separationHalfMeters;
    const double scale = potential / cycle.separationHalfMeters;
    const double far = scale / (5 * std::sqrt(5.0));
    const auto& initial = first.reading.accelerationMetersPerSecondSquared;
    const auto& moved = second.reading.accelerationMetersPerSecondSquared;
    compareVector(initial, {-2 * far, -scale - far, 0}, "first probe m/s^2", 0.0011 * scale);
    compareVector(moved, {-scale - far, -2 * far, 0}, "turned probe m/s^2", 0.0011 * scale);
    compare(first.reading.potentialJoulesPerKilogram, -(1 + 1 / std::sqrt(5.0)) * potential, "probe potential J/kg",
            0.00016 * potential);
    compare(initial.coordinateZ, 0, "initial probe Z m/s^2", 1e-10 * scale);
    compareVector(moved, {initial.coordinateY, initial.coordinateX, 0}, "probe symmetry m/s^2", 1e-10 * scale);
    compare(computeVectorLength(initial), computeVectorLength(moved), "probe magnitude m/s^2", 1e-10 * scale);
    compare(second.reading.potentialJoulesPerKilogram, first.reading.potentialJoulesPerKilogram,
            "turned potential J/kg", 1e-10 * potential);
    std::printf("S05 | probe (%.9g, %.9g, %.9g) m, %.12g kg each | (%.12g, %.12g, %.12g) to "
                "(%.12g, %.12g, %.12g) m/s^2, %.12g J/kg\n",
                cycle.probeMeters.coordinateX, cycle.probeMeters.coordinateY, cycle.probeMeters.coordinateZ,
                sphereMass(first), initial.coordinateX, initial.coordinateY, initial.coordinateZ, moved.coordinateX,
                moved.coordinateY, moved.coordinateZ, first.reading.potentialJoulesPerKilogram);
}

auto mechanics(const GravityFrame& frame) {
    auto [result, decision] = binding::integrate({frame.matter->fields}, {frame.field});
    require(result.value && result.value->field == frame.field &&
                result.value->volumes.size() == frame.matter->fields->extents.size(),
            decision.value.reason);
    return std::move(result.value);
}

void checkForces(const GravityCycle& both, const Observations& rotated, const GravityFrame& single,
                 const Observations& shifted) {
    const auto initial = mechanics(both.frames[0]);
    const auto turned = mechanics(both.frames[1]);
    const auto moved = mechanics(single);
    const double mass = sphereMass(both.frames.front());
    const double energyScale = gravitationalConstant * mass * mass / both.separationHalfMeters;
    const double forceScale = energyScale / both.separationHalfMeters;
    const double diagonal = forceScale / std::sqrt(8.0);
    compareVector(negativeSphereForce(*initial), {forceScale / 4, 0, 0}, "initial force N", 0.00002 * forceScale);
    compareVector(negativeSphereForce(*turned), {0, forceScale / 4, 0}, "turned force N", 0.00002 * forceScale);
    compareVector(negativeSphereForce(*moved), {diagonal, diagonal, 0}, "remote force N", 0.0002 * forceScale);
    compareVector(rotated.forcesNewtons.front(), negativeSphereForce(*turned), "turned trial N", 0);
    compareVector(shifted.forcesNewtons.front(), negativeSphereForce(*moved), "remote trial N", 0);
    compare(rotated.energiesJoules.front(), turned->potentialEnergyJoules, "turned trial J");
    compare(shifted.energiesJoules.front(), moved->potentialEnergyJoules, "single trial J");
    for (std::size_t point = 0; point < initial->volumes.size(); ++point) {
        const double selfEnergy = initial->volumes[point].selfEnergyJoules;
        compare(turned->volumes[point].selfEnergyJoules, selfEnergy,
                std::format("rotated self energy at point {} J", point), 1e-9 * std::abs(selfEnergy));
        compare(moved->volumes[point].selfEnergyJoules, selfEnergy,
                std::format("single turn self energy at point {} J", point), 1e-9 * std::abs(selfEnergy));
    }
    const double change = moved->potentialEnergyJoules - initial->potentialEnergyJoules;
    compare(change, (0.5 - 1 / std::sqrt(2.0)) * energyScale, "external change J", 0.00006 * energyScale);
    std::printf("S05 | gravity %.12g J, both turned %.12g J, positive only %.12g J (change %.12g J) | "
                "negative sphere force (%.12g, %.12g, %.12g) N after positive turn\n",
                initial->potentialEnergyJoules, turned->potentialEnergyJoules, moved->potentialEnergyJoules, change,
                shifted.forcesNewtons.front().coordinateX, shifted.forcesNewtons.front().coordinateY,
                shifted.forcesNewtons.front().coordinateZ);
    std::printf("S05 | both turned, change %.12g J, internal change 0 J\n",
                turned->potentialEnergyJoules - initial->potentialEnergyJoules);
    compare(turned->potentialEnergyJoules, initial->potentialEnergyJoules, "rotated energy J", 1e-9 * energyScale);
}

double medianMicroseconds(std::size_t count, auto operation) {
    std::array<double, 5> times{};
    operation();
    for (auto& time : times) {
        const auto start = std::chrono::steady_clock::now();
        for (std::size_t repetition = 0; repetition < count; ++repetition) {
            operation();
        }
        const std::chrono::duration<double, std::micro> elapsed = std::chrono::steady_clock::now() - start;
        time = elapsed.count() / count;
    }
    std::ranges::sort(times);
    return times[times.size() / 2];
}

void measureGravity(const GravityCycle& cycle) {
    const auto& [first, second] = cycle.frames;
    const auto assembly = [](const GravityFrame& frame) {
        return medianMicroseconds(128, [&] {
            auto [field, decision] = binding::assemble({frame.matter->fields});
            require(field.value && field.value->fields == frame.matter->fields, decision.value.reason);
        });
    };
    const auto query = medianMicroseconds(32, [&] {
        auto [reading, decision] = binding::sample({second.matter->fields}, {second.field}, {cycle.probeMeters});
        require(reading.value.has_value(), decision.value.reason);
    });
    std::printf("S05 | %zu points, one thread, median field assembly %.3f us, rebuild %.3f us, probe %.3f us\n",
                first.field->massesKilograms.size(), assembly(first), assembly(second), query);
}

void compareReplay(const GravityCycle& reference, const Observations& original, clock::TimeMode mode,
                   std::size_t workers, Request request) {
    Observations replay;
    const auto repeated = run(mode, workers, request, replay);
    for (std::size_t stage = 0; stage < reference.frames.size(); ++stage) {
        compareMatter(*repeated.frames[stage].matter->fields, *reference.frames[stage].matter->fields);
        compareReading(repeated.frames[stage].reading, reference.frames[stage].reading);
    }
    compareVector(replay.forcesNewtons.front(), original.forcesNewtons.front(), "replay force N", 0);
    compare(replay.energiesJoules.front(), original.energiesJoules.front(), "replay gravity J");
}

void checkCycles() {
    Observations rotated;
    const auto start = std::chrono::steady_clock::now();
    const auto both = run(DayTime, 2, {}, rotated);
    const std::chrono::duration<double, std::milli> elapsed = std::chrono::steady_clock::now() - start;
    std::printf("S05 | two threads, Day Time cycle including thermal reads %.3f ms\n", elapsed.count());
    checkInventory(both.frames[0], Configuration::alongX);
    checkInventory(both.frames[1], Configuration::alongY);
    checkProbe(both);
    measureGravity(both);

    Observations shifted;
    const Request moveOne{.firstPoint = 20};
    const auto single = run(DeepTime, 1, moveOne, shifted);
    checkInventory(single.frames[1], Configuration::movePositiveOnly);
    for (auto mode : {DeepTime, DayTime}) {
        for (auto workers : {1u, 2u}) {
            compareReplay(both, rotated, mode, workers, {.repeat = true});
            if (mode != DeepTime || workers != 1) {
                compareReplay(single, shifted, mode, workers, moveOne);
            }
        }
        checkGravityRejections(mode, both.frames.back());
    }
    checkForces(both, rotated, single.frames[1], shifted);
    checkClosePair();
}
} // namespace
} // namespace gravityControl

bool checkGravityGraph() try {
    gravityControl::checkCycles();
    std::puts("S05 | private gravity, remote response, replay and rollback PASS");
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "S05 gravity graph failed: %s\n", failure.what());
    return false;
}
} // namespace derivean::engine::test
