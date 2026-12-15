#include "motion-reference/SphereTrajectory.hpp"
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
using Timer = std::chrono::steady_clock;

SphereSample endpoint(const world::MaterialFields& initial, motion::MotionResult result, std::size_t revision,
                      double durationSeconds, double elapsedSeconds, double maximumSubstepSeconds) {
    const auto& report = result.report;
    if (!result.matter || !result.matter->fields || result.matter->fields->revision != revision ||
        !(report.longestSubstepSeconds <= maximumSubstepSeconds) ||
        (durationSeconds > 0 &&
         (report.substeps == 0 ||
          !(report.shortestSubstepSeconds > 0 && report.shortestSubstepSeconds <= report.longestSubstepSeconds)))) {
        throw std::runtime_error("Missing sphere endpoint or invalid physical subdivision");
    }
    compare("covered duration", report.elapsedSeconds, durationSeconds, 1e-12, "s");
    auto reading = readSphere(initial, result, elapsedSeconds);
    return {std::move(result), std::move(reading)};
}

SphereSample advance(const world::MaterialFields& initial, const world::MatterView& current, std::size_t interval,
                     double maximumSubstepSeconds) {
    const double seconds = interval == 0 ? 0 : intervalSeconds;
    auto result = motion::advanceMotion(current, interval, seconds, recoverReferenceGas, {}, {maximumSubstepSeconds});
    if (!result) {
        const auto& error = result.error();
        throw std::runtime_error(
            "Mechanical step at " + std::to_string(intervalSeconds * interval - seconds + error.elapsedSeconds) +
            " s, point " + (error.point ? std::to_string(*error.point) : "unspecified") + " failed: " + error.reason);
    }
    return endpoint(initial, std::move(*result), interval, seconds, interval * intervalSeconds, maximumSubstepSeconds);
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

double longestSubstepSeconds(const SphereTrajectory& trajectory) {
    double longest = 0;
    for (const auto& sample : trajectory) {
        longest = std::max(longest, sample.state.report.longestSubstepSeconds);
    }
    return longest;
}

} // namespace

SphereTrajectory followSphere(const SphereInventory& inventory, std::span<const double> limitsSeconds) {
    if (limitsSeconds.empty()) {
        throw std::invalid_argument("No observation intervals for sphere motion");
    }
    const auto intervals = limitsSeconds.size();
    const auto start = Timer::now();
    const auto initial = initialSphere(inventory);
    const auto velocity = inventory.velocityMetersPerSecond;
    std::printf("sphere b=%g angular=%u radial=%u count=%zu boost=(%g,%g,%g) m/s limit=%g s\n",
                inventory.pressureMultiplier, inventory.angularLevel, inventory.radialLayers,
                initial->fields->extents.size(), velocity.coordinateX, velocity.coordinateY, velocity.coordinateZ,
                std::ranges::max(limitsSeconds));
    std::fflush(stdout);
    SphereTrajectory trajectory;
    trajectory.reserve(intervals + 1);
    auto current = initial;
    std::size_t accepted = 0, rejected = 0;
    for (std::size_t interval = 0; interval <= intervals; ++interval) {
        const double limitSeconds = interval == 0 ? intervalSeconds : limitsSeconds[interval - 1];
        const auto& sample = trajectory.emplace_back(advance(*initial->fields, current, interval, limitSeconds));
        current = sample.state.matter;
        const auto& report = sample.state.report;
        accepted += report.substeps;
        rejected += report.rejectedSubsteps;
        std::printf(
            "t=%g s R=%.12g m dR/dt=%.10g m/s substeps=%zu rejected=%zu shortest=%.17g s longest=%.17g s cap=%.17g s\n",
            sample.reading.seconds, sample.reading.radiusMeters, sample.reading.speedMetersPerSecond, report.substeps,
            report.rejectedSubsteps, report.shortestSubstepSeconds, report.longestSubstepSeconds, limitSeconds);
        std::fflush(stdout);
    }
    std::printf("span %g s longest %.8g s accepted %zu rejected %zu wall %.6g s\n", intervals * intervalSeconds,
                longestSubstepSeconds(trajectory), accepted, rejected,
                std::chrono::duration<double>(Timer::now() - start).count());
    verifyBalances(trajectory, velocity);
    return trajectory;
}

// Keep the three mesh histories on identical time boundaries. A rejected trial leaves them all unchanged.
void compareSphereMeshes(double multiplier) {
    const auto start = Timer::now();
    const std::array meshes{SphereInventory{1, 2, multiplier, {}}, SphereInventory{0, 4, multiplier, {}},
                            SphereInventory{0, 2, multiplier, {}}};
    std::array<SphereTrajectory, meshes.size()> trajectories;
    constexpr double limitSeconds = 30;
    for (std::size_t mesh = 0; mesh < meshes.size(); ++mesh) {
        const auto initial = initialSphere(meshes[mesh]);
        trajectories[mesh].push_back(advance(*initial->fields, initial, 0, limitSeconds));
    }
    double elapsedSeconds = 0;
    double seconds = limitSeconds;
    unsigned revision = 1;
    unsigned rejections = 0;
    while (elapsedSeconds < intervalSeconds) {
        const double next = elapsedSeconds + seconds;
        if (!(next > elapsedSeconds && next - elapsedSeconds == seconds) ||
            revision > motion::MotionLimits{}.maximumSubsteps) {
            throw std::runtime_error("No common representable interval for the sphere meshes");
        }
        std::array<motion::MotionResult, meshes.size()> trials;
        bool accepted = true;
        for (std::size_t mesh = 0; mesh < meshes.size(); ++mesh) {
            const auto& previous = trajectories[mesh].back().state.matter;
            auto trial =
                motion::advanceMotion(previous, revision, seconds, recoverReferenceGas, {}, {.maximumSubsteps = 1});
            if (!trial) {
                if (!trial.error().retrySeconds) {
                    throw std::runtime_error("Sphere mesh at " + std::to_string(elapsedSeconds) +
                                             " s failed: " + trial.error().reason);
                }
                accepted = false;
                break;
            }
            if (trial->report.substeps != 1 || trial->report.elapsedSeconds != seconds) {
                throw std::runtime_error("Time partition changed during the sphere mesh comparison");
            }
            trials[mesh] = std::move(*trial);
        }
        if (!accepted) {
            ++rejections;
            seconds *= 0.5;
            continue;
        }
        for (std::size_t mesh = 0; mesh < meshes.size(); ++mesh) {
            auto& history = trajectories[mesh];
            history.push_back(endpoint(*history.front().state.matter->fields, std::move(trials[mesh]), revision,
                                       seconds, next, seconds));
        }
        std::printf("matched mesh b=%g t=%g s step=%g s\n", multiplier, next, seconds);
        std::fflush(stdout);
        ++revision;
        elapsedSeconds = next;
        seconds = std::min({limitSeconds, 2 * seconds, intervalSeconds - elapsedSeconds});
    }
    std::printf("matched meshes b=%g accepted %u rejected %u wall %.6g s\n", multiplier, revision - 1, rejections,
                std::chrono::duration<double>(Timer::now() - start).count());
    for (std::size_t mesh = 0; mesh < meshes.size(); ++mesh) {
        std::printf("mesh b=%g angular=%u radial=%u\n", multiplier, meshes[mesh].angularLevel,
                    meshes[mesh].radialLayers);
        verifyBalances(trajectories[mesh], {});
        checkSphereProfiles(trajectories[mesh], meshes[mesh]);
    }
}
} // namespace derivean::simulation::test::motionReference
