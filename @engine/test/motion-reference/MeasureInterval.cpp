#include "Conservation.hpp"
#include "Evolution.hpp"
#include "motion-balance/fn/IntegrateMotion.hpp"
#include "planet-motion/fn/AdvanceMotion.hpp"
#include <chrono>
#include <cstdio>
#include <ctime>

namespace derivean::engine::test::motionReference {
MotionResult measureInterval(const world::MatterView& initial, double initialPotential, double startSeconds,
                             double durationSeconds, double maximumSeconds) {
    namespace motion = simulation::motion;
    const auto& fields = *initial->fields;
    const auto clock = std::chrono::steady_clock::now();
    const auto process = std::clock();
    auto result = motion::advanceMotion(initial, fields.revision + 1, durationSeconds, motion::recoverMotionMaterial,
                                        {}, {.maximumSubstepSeconds = maximumSeconds});
    const auto wallSeconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - clock).count();
    const auto processorSeconds = static_cast<double>(std::clock() - process) / CLOCKS_PER_SEC;
    if (!result) {
        const auto& error = result.error();
        throw std::runtime_error(std::format("step at {} s, point {}, {} s wall. {}",
                                             startSeconds + error.elapsedSeconds,
                                             error.point.value_or(fields.extents.size()), wallSeconds, error.reason));
    }
    const auto& report = result->report;
    const auto& balance = report.balance;
    const auto& matter = result->matter;
    require(matter && matter->fields && matter->fields->revision == fields.revision + 1 && result->mechanics.field &&
                matter->fields == result->mechanics.field->fields &&
                matter->fields->componentOffsets == fields.componentOffsets &&
                matter->fields->components == fields.components && report.work.size() == fields.extents.size() &&
                report.acceleration.size() == fields.extents.size() &&
                result->material.size() == fields.extents.size() &&
                matter->fields->extents.size() == fields.extents.size(),
            "motion lost the material correspondence, a constituent or an endpoint column");
    compare(report.elapsedSeconds, durationSeconds, "physical coverage s");
    require(report.substeps && report.shortestSubstepSeconds > 0 &&
                report.shortestSubstepSeconds <= report.longestSubstepSeconds &&
                report.longestSubstepSeconds <= maximumSeconds,
            "invalid substep accounting");
    const double limit = motion::MotionLimits{}.maximumRelativeError;
    std::println("local motion indicator={:.13g} limit={:.13g}", report.maximumRelativeError, limit);
    compare(report.maximumRelativeError, 0, "maximum local motion indicator", limit);
    const auto& current = *matter->fields;
    const auto integral = motion::integrateMotion(current);
    if (!integral) {
        throw std::runtime_error(integral.error());
    }
    conservation::check(fields, initialPotential, current, result->mechanics.potentialEnergyJoules, durationSeconds,
                        &report);
    const auto peak = std::ranges::max_element(result->material, {},
                                               &simulation::thermodynamics::ThermodynamicState::pressurePascals);
    std::println("S04 endpoint seconds={} pressure-Pa={:.13g} T-K={:.11g} max-owner={}", startSeconds + durationSeconds,
                 peak->pressurePascals, peak->temperatureKelvin, peak - result->material.begin());
    std::println("start-s={} covered-s={} substeps={} rejected={} shortest-s={} longest-s={} wall-s={:.9g} "
                 "cpu-s={:.9g} material-index-B={} kinetic-J={:.12g} energy-error-J={:.12g} exchange-J={:.12g} "
                 "linear-error-kg*m/s={:.12g} angular-error-kg*m^2/s={:.12g} center-error-m={:.12g}",
                 startSeconds, report.elapsedSeconds, report.substeps, report.rejectedSubsteps,
                 report.shortestSubstepSeconds, report.longestSubstepSeconds, wallSeconds, processorSeconds,
                 world::materialStorageBytes(current) + world::indexStorageBytes(*matter),
                 integral->kineticEnergyJoules, balance.energyResidualJoules, balance.energyExchangeJoules,
                 computeVectorLength(balance.momentumResidualKilogramMetersPerSecond),
                 computeVectorLength(balance.angularMomentumResidualKilogramSquareMetersPerSecond),
                 computeVectorLength(balance.centerOfMassResidualMeters));
    std::fflush(stdout);
    return std::move(*result);
}
} // namespace derivean::engine::test::motionReference
