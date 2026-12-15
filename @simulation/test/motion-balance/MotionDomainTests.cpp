#include "SimulationTestSupport.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "motion-balance/fn/IntegrateMotion.hpp"
#include "planet-motion/fn/AdvanceMotion.hpp"
#include "planet-motion/fn/MotionLayout.hpp"
#include "planet-motion/fn/TransferMotion.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <array>
#include <format>
#include <limits>
#include <optional>

namespace derivean::simulation::test {
namespace {
using world::MaterialFieldQuantity;
using world::Vector3Double;

constexpr world::MaterialVolume support{{Vector3Double{}, {1, 2, 0}, {0, 1, 0}, {0, 1, 6}}};
constexpr world::SpatialLayout layout{{{0, 0, 0}, {1, 2, 6}}, 1, 100};

// The alternative provider admits these fields so a failure in S04 cannot hide a missing S05 guard.
std::expected<motion::MotionMaterial, motion::MotionError> zeroPressure(const world::MaterialFields& fields,
                                                                        std::stop_token) {
    motion::MotionMaterial material;
    material.states.resize(fields.extents.size());
    material.soundSpeedMetersPerSecond.resize(fields.extents.size());
    return material;
}

// Identical diagnostics isolate the decision to retry from the text of the failure.
template <bool unsupported>
std::expected<motion::MotionMaterial, motion::MotionError> failTrial(const world::MaterialFields& fields,
                                                                     std::stop_token cancellation) {
    if (fields.revision == 475) {
        return std::unexpected(motion::MotionError{.reason = "trial failed", .point = 0, .materialLimit = unsupported});
    }
    return zeroPressure(fields, cancellation);
}

void checkLastRetry(int& failures, const world::MatterView& translating) {
    // At 1/4 m/s the midpoint of 1/4 s is displaced by 1/32 m. After 24 halvings
    // it reaches 2^-29 m exactly. At that trial a terminal error must supersede the earlier S04 limit.
    const auto provider = [](const world::MaterialFields& fields, std::stop_token cancellation) {
        if (fields.extents.front().cornersMeters.front().coordinateZ > 0x1p-29) {
            return failTrial<true>(fields, cancellation);
        }
        return failTrial<false>(fields, cancellation);
    };
    const auto result = motion::advanceMotion(translating, 475, 0.25, provider);
    requireSimulationCondition(failures,
                               !result && result.error().elapsedSeconds == 0x1p-27 && !result.error().materialLimit &&
                                   !result.error().retrySeconds && result.error().reason == "trial failed",
                               "report terminal midpoint failure at 2^-27 s after 24 material limits");
}

void checkResolutionLimit(int& failures) {
    // The remote owner is the 1 m pressure control in PressureWork.cpp. Compress a separate
    // owner with the PressureLimit.cpp inventory scaled by 10^-18 and 0.16% more volume.
    constexpr double origin = 3'600'000;
    constexpr double end = origin + 1;
    constexpr double mass = 722.96618139221391;
    constexpr double volume = 6.254761551164114e17 * 1.0016e-18;
    using namespace thermodynamics;
    const world::MaterialPointInput quiet{
        {{{{origin, origin, origin}, {end, origin, origin}, {origin, end, origin}, {origin, origin, end}}}},
        {{ironComponent, 0.3 * mass}, {forsteriteComponent, 0.7 * mass}},
        2127681698.9937918,
        {}};
    constexpr double iron = 1.1883210513340912e21 * 1e-18;
    constexpr double rock = 2.777573089290909e21 * 1e-18;
    constexpr double gradient = (iron + rock) / volume * -400'000;
    const world::MaterialPointInput compressed{{{{Vector3Double{}, {1, 0, 0}, {0, 1, 0}, {0, 0, 6 * volume}}}},
                                               {{ironComponent, iron}, {forsteriteComponent, rock}},
                                               3.0499630805429234e28 * 1e-18,
                                               {},
                                               {{MaterialFieldQuantity::momentumX, 0, {gradient, 0, 0}},
                                                {MaterialFieldQuantity::momentumY, 0, {0, gradient, 0}},
                                                {MaterialFieldQuantity::momentumZ, 0, {0, 0, gradient}}}};
    const auto index = motion::motionLayout(std::array{quiet.extent, compressed.extent});
    const auto start = world::makeMatterView(std::array{quiet, compressed}, 474, index.value());
    requireSimulationCondition(failures, start.has_value(), "store compressed and quiet owners for the 2 ns trial");
    if (!start) {
        return;
    }
    const auto result = motion::advanceMotion(*start, 475, 2.e-9);
    const auto description = std::format("expected coordinate limit after S04 limit at 0.5 ns, got {}",
                                         result ? "accepted" : result.error().reason);
    constexpr double materialSeconds = 5.e-10;
    requireSimulationCondition(failures,
                               !result && result.error().point == 0 && result.error().coordinateLimit &&
                                   !result.error().materialLimit && !result.error().retrySeconds &&
                                   result.error().elapsedSeconds > 0 && result.error().elapsedSeconds < materialSeconds,
                               description.c_str());
    if (result) {
        return;
    }
    const auto singleTrial = [&](double seconds) {
        return motion::advanceMotion(*start, 475, seconds, motion::recoverMotionMaterial, {}, {.maximumSubsteps = 1});
    };
    const auto material = singleTrial(materialSeconds);
    const auto resolution = singleTrial(result.error().elapsedSeconds);
    requireSimulationCondition(failures,
                               !material && material.error().materialLimit && material.error().point == 1 &&
                                   material.error().elapsedSeconds == materialSeconds && !resolution &&
                                   resolution.error().coordinateLimit &&
                                   result.error().reason.starts_with(resolution.error().reason) &&
                                   result.error().reason.contains(std::format("point 1, +{} s", materialSeconds)) &&
                                   result.error().reason.contains(material.error().reason),
                               description.c_str());
}

void checkTrialFailure(int& failures, const world::MaterialPointInput& owner, double failureSeconds) {
    const auto start = world::makeMatterView(std::array{owner}, 474, layout);
    requireSimulationCondition(failures, start.has_value(), "store the trial failure control");
    if (!start) {
        return;
    }
    if (owner.momentumKilogramMetersPerSecond.coordinateZ != 0) {
        checkLastRetry(failures, *start);
    }
    constexpr double durationSeconds = 0.25;
    for (bool unsupported : {false, true}) {
        const auto provider = unsupported ? failTrial<true> : failTrial<false>;
        const auto result = motion::advanceMotion(*start, 475, durationSeconds, provider, {}, {.maximumSubsteps = 1});
        const auto retry = unsupported ? std::optional{0.5 * durationSeconds} : std::nullopt;
        const auto describe = [](std::optional<double> seconds) {
            return seconds ? std::format("{} s", *seconds) : "no cut";
        };
        const auto description =
            std::format("trial failure at {} s | expected {}, got {}", failureSeconds, describe(retry),
                        result ? "accepted" : describe(result.error().retrySeconds));
        requireSimulationCondition(failures,
                                   !result && result.error().reason == "trial failed" && result.error().point == 0 &&
                                       result.error().elapsedSeconds == failureSeconds &&
                                       result.error().retrySeconds == retry &&
                                       result.error().materialLimit == unsupported,
                                   description.c_str());
    }
}

void checkMotionDomain(int& failures, const world::MatterView& start) {
    for (double durationSeconds : {0., 0.0001}) {
        const auto production = motion::advanceMotion(start, 475, durationSeconds);
        requireSimulationCondition(failures,
                                   !production && production.error().point == 0 &&
                                       production.error().reason.contains("spatial S04") &&
                                       !production.error().retrySeconds && production.error().elapsedSeconds == 0,
                                   "S04 rejects the 5,3,4,4 kg/m^3 density traces at owner zero before motion");
        const auto alternative = motion::advanceMotion(start, 475, durationSeconds, zeroPressure);
        requireSimulationCondition(failures,
                                   !alternative && alternative.error().reason.contains("S05 gravity") &&
                                       !alternative.error().retrySeconds && alternative.error().elapsedSeconds == 0,
                                   "S05 rejects nonuniform mass before the inertia solve even with zero pressure");
    }
    const auto& fields = *start->fields;
    requireSimulationCondition(
        failures,
        fields.revision == 474 && fields.extents.front().cornersMeters == support.cornersMeters &&
            fields.components.front().kilograms == 4 && fields.internalEnergyJoules.front() == 100 &&
            fields.momentumKilogramMetersPerSecond.front() == Vector3Double{} &&
            world::fieldGradient(world::pointFieldGradients(fields, 0), MaterialFieldQuantity::componentMass) ==
                Vector3Double{0, -1, 0},
        "a rejected advance leaves the initial inventory and the density gradient intact");
}

void checkSpatialTransfer(int& failures, const world::MatterView& start) {
    const auto transfer = motion::transferMotion(start);
    requireSimulationCondition(failures,
                               transfer && *transfer && (*transfer)->fields && (*transfer)->fields != start->fields,
                               "a passive transfer rewrites the affine conserved fields");
    if (!transfer || !*transfer || !(*transfer)->fields) {
        return;
    }
    const auto& fields = *(*transfer)->fields;
    requireSimulationCondition(
        failures,
        fields.revision == 474 && fields.extents.front().cornersMeters == support.cornersMeters &&
            fields.components == start->fields->components && fields.internalEnergyJoules.front() == 100 &&
            fields.momentumKilogramMetersPerSecond.front() == Vector3Double{0, 0, 1},
        "passive transfer retains 4 kg, 100 J and 1 kg m/s along Z on the same support");
    const auto checkTrace = [&](Vector3Double position) {
        const double density = 5 - position.coordinateY;
        const double momentum = 3 - 2 * position.coordinateY;
        const auto trace = world::sampleMaterialField(fields, 0, position);
        const auto location =
            std::format("trace at ({}, {}, {}) m", position.coordinateX, position.coordinateY, position.coordinateZ);
        requireSimulationCondition(failures, trace && trace->velocityMetersPerSecond, location.c_str());
        if (!trace || !trace->velocityMetersPerSecond) {
            return;
        }
        // All density samples are dyadic. Only their ratio requires one binary64 division.
        const auto actualMomentum = trace->momentumKilogramMetersPerSecondPerCubicMeter;
        const auto velocity = *trace->velocityMetersPerSecond;
        const auto values =
            std::format("{} | expected {}, {}, {} along Z, measured {}, {}, {} (kg/m^3, kg/(m^2 s), m/s)", location,
                        density, momentum, momentum / density, trace->densityKilogramsPerCubicMeter,
                        actualMomentum.coordinateZ, velocity.coordinateZ);
        requireSimulationCondition(failures,
                                   trace->densityKilogramsPerCubicMeter == density &&
                                       actualMomentum == Vector3Double{0, 0, momentum} &&
                                       velocity == Vector3Double{0, 0, momentum / density},
                                   values.c_str());
    };
    for (const auto corner : support.cornersMeters) {
        checkTrace(corner);
    }
    checkTrace({0.125, 0.5, 0.75});
    const auto integral = motion::integrateMotion(fields);
    requireSimulationCondition(failures, integral.has_value(), "read the transferred motion integrals");
    if (integral) {
        // Powell and Abel (2015), Eq. 3.3. Mean y² = 11/10, mean xy = 3/10, volume = 1 m³.
        const auto angular = integral->angularMomentumKilogramSquareMetersPerSecond;
        constexpr double tolerance = 4 * std::numeric_limits<double>::epsilon();
        requireSimulationNear(failures, "integral of y(3-2y)", angular.coordinateX, 0.8, tolerance, "kg m^2/s");
        requireSimulationNear(failures, "integral of -x(3-2y)", angular.coordinateY, -0.15, tolerance, "kg m^2/s");
    }
}
} // namespace

int runMotionDomainChecks() {
    int failures = 0;
    world::MaterialPointInput owner{support, {{0, 4}}, 100, {}};
    // At rest the midpoint reuses the start. Translation first needs the provider after half the drift.
    checkResolutionLimit(failures);
    checkTrialFailure(failures, owner, 0.25);
    auto translating = owner;
    translating.momentumKilogramMetersPerSecond.coordinateZ = 1;
    checkTrialFailure(failures, translating, 0.125);
    const auto uniform = world::makeMatterView(std::array{owner}, 474, layout);
    requireSimulationCondition(failures, uniform && motion::advanceMotion(*uniform, 475, 0, zeroPressure),
                               "S05 accepts the constant 4 kg/m^3 control at zero duration");
    owner.fieldGradients.push_back({MaterialFieldQuantity::componentMass, 0, {0, -1, 0}});
    const auto resting = world::makeMatterView(std::array{owner}, 474, layout);
    requireSimulationCondition(failures, resting.has_value(), "store the nonuniform 1 m^3 owner at rest");
    if (resting) {
        checkMotionDomain(failures, *resting);
    }
    owner.momentumKilogramMetersPerSecond.coordinateZ = 1;
    owner.fieldGradients.push_back({MaterialFieldQuantity::momentumZ, 0, {0, -2, 0}});
    const auto moving = world::makeMatterView(std::array{owner}, 474, layout);
    requireSimulationCondition(failures, moving.has_value(), "store independent affine momentum and mass densities");
    if (moving) {
        checkSpatialTransfer(failures, *moving);
    }
    return failures;
}
} // namespace derivean::simulation::test
