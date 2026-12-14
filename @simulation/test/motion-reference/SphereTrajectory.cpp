#include "motion-reference/SphereTrajectory.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "motion-reference/Compare.hpp"
#include "motion-reference/ReferenceGas.hpp"
#include "motion-reference/SphereConditions.hpp"
#include "planet-motion/fn/AdvanceMotion.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <chrono>
#include <cstdio>

namespace derivean::simulation::test::motionReference {
namespace {
constexpr double intervalSeconds = 150;
using Timer = std::chrono::steady_clock;

SphereSample advance(const world::MaterialFields& initial, const world::MatterView& current, unsigned interval,
                     double maximumSubstepSeconds) {
    const double seconds = interval == 0 ? 0 : intervalSeconds;
    auto result = motion::advanceMotion(current, interval, seconds, recoverReferenceGas, {}, {maximumSubstepSeconds});
    if (!result) {
        const auto& error = result.error();
        throw std::runtime_error(
            "Mechanical step at " + std::to_string(intervalSeconds * interval - seconds + error.elapsedSeconds) +
            " s, point " + (error.point ? std::to_string(*error.point) : "unspecified") + " failed: " + error.reason);
    }
    const auto& report = result->report;
    if (!result->matter || !result->matter->fields || result->matter->fields->revision != interval ||
        !(report.longestSubstepSeconds <= maximumSubstepSeconds) ||
        (seconds > 0 && (report.substeps == 0 || !(report.shortestSubstepSeconds > 0)))) {
        throw std::runtime_error("Missing sphere endpoint or invalid physical subdivision");
    }
    compare("covered duration", report.elapsedSeconds, seconds, 1e-12, "s");
    auto reading = readSphere(initial, *result, interval * intervalSeconds);
    return {std::move(*result), std::move(reading)};
}

double energyResidualJoules(const SphereReading& start, const SphereReading& end) {
    return (end.kineticJoules - start.kineticJoules) + (end.internalJoules - start.internalJoules) +
           (end.potentialJoules - start.potentialJoules);
}

double exchangeJoules(const SphereReading& start, const SphereReading& end) {
    return 0.5 *
           (std::abs(end.internalJoules - start.internalJoules) + std::abs(end.kineticJoules - start.kineticJoules) +
            std::abs(end.potentialJoules - start.potentialJoules));
}

void verifyBalances(const SphereTrajectory& trajectory, world::Vector3Double velocity) {
    const auto& start = trajectory.front().reading;
    const auto expectedMomentum = scaleVector(velocity, massKilograms);
    double peakMomentum = 0, peakMoment = 0, peakCenter = 0, peakResidual = 0, peakFraction = 0;
    const auto* previous = &start;
    double sumExchangeJoules = 0;
    for (const auto& sample : trajectory) {
        const auto& current = sample.reading;
        const double momentum =
            computeVectorLength(subtractVectors(current.momentumKilogramMetersPerSecond, expectedMomentum));
        const double moment = computeVectorLength(current.angularMomentumKilogramSquareMetersPerSecond);
        const double center =
            computeVectorLength(subtractVectors(current.centerMeters, scaleVector(velocity, current.seconds)));
        const double exchange = exchangeJoules(*previous, current);
        const double residual = std::abs(energyResidualJoules(*previous, current));
        const double floorJoules = 1e-11 * bindingEnergyJoules();
        sumExchangeJoules += exchange;
        compare("sphere momentum", momentum, 0, 1e-10 * massKilograms * velocityScaleMetersPerSecond(), "kg m/s");
        compare("sphere angular momentum", moment, 0,
                1e-10 * massKilograms * velocityScaleMetersPerSecond() * initialRadiusMeters(), "kg m^2/s");
        compare("sphere center", center, 0, 1e-10 * initialRadiusMeters(), "m");
        compare("sphere interval energy", residual, 0, floorJoules + 1e-3 * exchange, "J");
        compare("sphere cumulative energy", energyResidualJoules(start, current), 0,
                floorJoules + 1e-3 * sumExchangeJoules, "J");
        peakMomentum = std::max(peakMomentum, momentum);
        peakMoment = std::max(peakMoment, moment);
        peakCenter = std::max(peakCenter, center);
        peakResidual = std::max(peakResidual, residual);
        peakFraction = std::max(peakFraction, residual / (exchange + floorJoules));
        previous = &current;
    }
    std::printf("peak |P| error %.8g kg m/s |L| %.8g kg m^2/s center error %.8g m energy residual %.8g J "
                "fraction %.8g cumulative %.8g J exchange %.8g J\n",
                peakMomentum, peakMoment, peakCenter, peakResidual, peakFraction,
                energyResidualJoules(start, *previous), sumExchangeJoules);
}
} // namespace

double longestSubstepSeconds(const SphereTrajectory& trajectory) {
    double longest = 0;
    for (const auto& sample : trajectory) {
        longest = std::max(longest, sample.state.report.longestSubstepSeconds);
    }
    return longest;
}

SphereTrajectory followSphere(const SphereInventory& inventory, double maximumSubstepSeconds, unsigned intervals) {
    const auto start = Timer::now();
    const auto initial = initialSphere(inventory);
    const auto velocity = inventory.velocityMetersPerSecond;
    std::printf("sphere b=%g angular=%u radial=%u count=%zu boost=(%g,%g,%g) m/s limit=%g s\n",
                inventory.pressureMultiplier, inventory.angularLevel, inventory.radialLayers,
                initial->fields->extents.size(), velocity.coordinateX, velocity.coordinateY, velocity.coordinateZ,
                maximumSubstepSeconds);
    std::fflush(stdout);
    compare("initial sphere mass", world::componentMassKilograms(initial->fields->components), massKilograms,
            1e-14 * massKilograms, "kg");
    SphereTrajectory trajectory;
    trajectory.reserve(intervals + 1);
    auto current = initial;
    std::size_t accepted = 0, rejected = 0;
    for (unsigned interval = 0; interval <= intervals; ++interval) {
        const auto& sample =
            trajectory.emplace_back(advance(*initial->fields, current, interval, maximumSubstepSeconds));
        current = sample.state.matter;
        accepted += sample.state.report.substeps;
        rejected += sample.state.report.rejectedSubsteps;
        std::printf("t=%g s R=%.12g m dR/dt=%.10g m/s substeps=%zu rejected=%zu\n", sample.reading.seconds,
                    sample.reading.radiusMeters, sample.reading.speedMetersPerSecond, sample.state.report.substeps,
                    sample.state.report.rejectedSubsteps);
        std::fflush(stdout);
    }
    std::printf("span %g s longest %.8g s accepted %zu rejected %zu wall %.6g s\n", intervals * intervalSeconds,
                longestSubstepSeconds(trajectory), accepted, rejected,
                std::chrono::duration<double>(Timer::now() - start).count());
    verifyBalances(trajectory, velocity);
    return trajectory;
}
} // namespace derivean::simulation::test::motionReference
