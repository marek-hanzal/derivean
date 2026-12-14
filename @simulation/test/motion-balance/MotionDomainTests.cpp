#include "SimulationTestSupport.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "motion-balance/fn/IntegrateMotion.hpp"
#include "planet-motion/fn/AdvanceMotion.hpp"
#include "planet-motion/fn/TransferMotion.hpp"
#include <array>
#include <format>
#include <limits>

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
