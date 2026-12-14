#include "CheckMotionReadings.hpp"
#include "CheckDiagnosticInventory.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "material-geometry/fn/RoundRational.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "planet-diagnostics/fn/ReadPlanetInventory.hpp"
#include "planet-diagnostics/fn/ReadPlanetMotion.hpp"
#include "planet-motion/fn/MotionVelocities.hpp"
#include <limits>

namespace derivean::engine::test::planetDiagnosticsReplay {
namespace {
using planetDiagnostics::MotionMaximum;
using simulation::motion::MotionWork;
using world::Vector3Double;
using ExactNumber = boost::multiprecision::cpp_rational;

double length(Vector3Double vector) {
    return std::hypot(vector.coordinateX, vector.coordinateY, vector.coordinateZ);
}

void compareWork(const MotionWork& reading, const MotionWork& expected, std::string_view label) {
    compare(reading.pressureWorkJoules, expected.pressureWorkJoules, std::format("{} pressure work J", label));
    compare(reading.gravityWorkJoules, expected.gravityWorkJoules, std::format("{} gravity work J", label));
    require(reading.pressureImpulseKilogramMetersPerSecond == expected.pressureImpulseKilogramMetersPerSecond &&
                reading.gravityImpulseKilogramMetersPerSecond == expected.gravityImpulseKilogramMetersPerSecond,
            std::format("{} pressure or gravity impulse differs in kg m/s", label));
    require(reading.gravityLoadImpulseKilogramMetersPerSecond == expected.gravityLoadImpulseKilogramMetersPerSecond,
            std::format("{} S05 volume load impulse differs in kg m/s", label));
}

auto referenceMaxima(const planetRun::Snapshot& snapshot) {
    checkAcceleration(snapshot);
    const auto& fields = *snapshot.sample->matter->fields;
    const auto velocities = simulation::motion::motionVelocities(fields);
    require(velocities && velocities->size() == fields.extents.size(), "incomplete S01 velocity traces");
    const auto count = fields.extents.size();
    const auto maximum = [&](auto value, bool corners = false) {
        const std::size_t width = corners ? 4 : 1;
        MotionMaximum best{.magnitude = -1};
        for (std::size_t index = 0; index < count * width; ++index) {
            const auto vector = value(index / width, index % width);
            const auto speed = length(vector);
            require(std::isfinite(speed), "nonfinite S01 velocity or S10 acceleration");
            if (speed > best.magnitude) {
                best = {index / width, vector, speed, corners ? std::optional{index % width} : std::nullopt};
            }
        }
        return best;
    };
    const auto mean = maximum([&](std::size_t owner, std::size_t) {
        const auto [first, second, third] = fields.momentumKilogramMetersPerSecond.at(owner);
        const auto mass = snapshot.mechanics.field->massesKilograms.at(owner);
        return Vector3Double{first / mass, second / mass, third / mass};
    });
    const auto corner = maximum(
        [&](std::size_t owner, std::size_t vertex) {
            return velocities->at(owner).at(vertex);
        },
        true);
    const auto& acceleration = snapshot.motion->acceleration;
    const auto component = [&](auto select) {
        return maximum([&](std::size_t owner, std::size_t) {
            const auto& [pressure, gravity] = acceleration.at(owner);
            return select(pressure, gravity);
        });
    };
    return planetDiagnostics::PlanetMotion{mean, corner, component([](auto pressure, auto) {
                                               return pressure;
                                           }),
                                           component([](auto, auto gravity) {
                                               return gravity;
                                           }),
                                           component([](auto pressure, auto gravity) {
                                               return world::addVectors(pressure, gravity);
                                           })};
}

void compareMaxima(const planetDiagnostics::PlanetMotion& actual, const planetDiagnostics::PlanetMotion& expected) {
    const auto check = [](const MotionMaximum& reading, const MotionMaximum& source, std::string_view label) {
        compare(reading.magnitude, source.magnitude, label);
        require(reading.point == source.point && reading.corner == source.corner && reading.vector == source.vector,
                std::format("{} wrong direction or location, expected owner {} and corner {}", label, source.point,
                            source.corner ? std::to_string(*source.corner) : "none"));
    };
    check(actual.meanVelocityMetersPerSecond, expected.meanVelocityMetersPerSecond, "mean speed m/s");
    check(actual.cornerVelocityMetersPerSecond, expected.cornerVelocityMetersPerSecond, "corner speed m/s");
    check(actual.pressureAccelerationMetersPerSecondSquared, expected.pressureAccelerationMetersPerSecondSquared,
          "pressure acceleration m/s²");
    check(actual.gravityAccelerationMetersPerSecondSquared, expected.gravityAccelerationMetersPerSecondSquared,
          "gravity acceleration m/s²");
    check(actual.resultantAccelerationMetersPerSecondSquared, expected.resultantAccelerationMetersPerSecondSquared,
          "resultant acceleration m/s²");
}
} // namespace

void checkHomogeneousMotion(const world::MaterialFields& fields, const planetDiagnostics::PlanetInventory& inventory) {
    require(inventory.resolvedMotion &&
                inventory.homogeneousMotion.has_value() == !world::hasMaterialFieldGradients(fields),
            "motion inventory availability disagrees with the stored gradients");
    if (inventory.homogeneousMotion) {
        const auto& reading = *inventory.homogeneousMotion;
        const auto& resolved = *inventory.resolvedMotion;
        compare(reading.kineticEnergyJoules, resolved.kineticEnergyJoules, "homogeneous kinetic energy J");
        require(world::finitePosition(reading.angularMomentumKilogramMetersSquaredPerSecond) &&
                    reading.angularMomentumKilogramMetersSquaredPerSecond ==
                        resolved.angularMomentumKilogramMetersSquaredPerSecond,
                "homogeneous and resolved angular momenta differ in kg m²/s");
    }
}

void checkRemapAllowance(double openingPotential, std::optional<double> allowanceJoules, std::size_t refinedParents) {
    require(allowanceJoules.has_value() == (refinedParents != 0), "S05 allowance must accompany each remap only");
    if (allowanceJoules) {
        // docs/planet-adaptation.md, Derived values and physical limits.
        constexpr double fraction = 2e-4 + 1e-10 + 1024 * std::numeric_limits<double>::epsilon();
        compare(*allowanceJoules, fraction * std::abs(openingPotential), "S05 remap allowance J");
    }
}

void checkAcceleration(const planetRun::Snapshot& snapshot) {
    const auto count = snapshot.sample->matter->fields->extents.size();
    require(count > 0 && snapshot.motion && snapshot.motion->acceleration.size() == count,
            "incomplete acceleration column");
    for (std::size_t owner = 0; owner < count; ++owner) {
        const auto& [pressure, gravity] = snapshot.motion->acceleration[owner];
        require(world::finitePosition(pressure) && world::finitePosition(gravity) &&
                    world::finitePosition(world::addVectors(pressure, gravity)),
                std::format("nonfinite acceleration m/s² on owner {}", owner));
    }
}

planetDiagnostics::PlanetWork sumWork(const planetRun::Snapshot& snapshot) {
    using world::rationalCoordinate;
    using world::roundRationalToBinary64;
    const auto count = snapshot.sample->matter->fields->extents.size();
    require(snapshot.motion && snapshot.motion->work.size() == count, "incomplete motion work column");
    const auto& work = snapshot.motion->work;
    for (std::size_t owner = 0; owner < count; ++owner) {
        const auto& [pressure, gravity, pressureImpulse, gravityImpulse, gravityLoadImpulse] = work[owner];
        require(std::isfinite(pressure) && std::isfinite(gravity) && world::finitePosition(pressureImpulse) &&
                    world::finitePosition(gravityImpulse) && world::finitePosition(gravityLoadImpulse),
                std::format("nonfinite work J or impulse kg m/s on owner {}", owner));
    }
    const auto sum = [&](auto term) {
        ExactNumber total = 0;
        for (const auto& owner : work) {
            total += rationalCoordinate(term(owner));
        }
        const double result = roundRationalToBinary64(total);
        require(std::isfinite(result), "nonfinite total work J or impulse kg m/s");
        return result;
    };
    const auto impulse = [&](auto member) {
        const auto axis = [&](auto coordinate) {
            return sum([&](const auto& owner) {
                return (owner.*member).*coordinate;
            });
        };
        return Vector3Double{axis(&Vector3Double::coordinateX), axis(&Vector3Double::coordinateY),
                             axis(&Vector3Double::coordinateZ)};
    };
    return {{sum([](const auto& owner) {
                 return owner.pressureWorkJoules;
             }),
             sum([](const auto& owner) {
                 return owner.gravityWorkJoules;
             }),
             impulse(&MotionWork::pressureImpulseKilogramMetersPerSecond),
             impulse(&MotionWork::gravityImpulseKilogramMetersPerSecond),
             impulse(&MotionWork::gravityLoadImpulseKilogramMetersPerSecond)},
            sum([](const auto& owner) {
                return std::abs(owner.pressureWorkJoules);
            }),
            sum([](const auto& owner) {
                return std::abs(owner.gravityWorkJoules);
            })};
}

void readRepeatedly(const planetRun::Snapshot& snapshot) {
    const auto maxima = referenceMaxima(snapshot);
    const auto& fields = *snapshot.sample->matter->fields;
    const auto count = fields.extents.size();
    const auto& interval = snapshot.lastInterval;
    const auto expected = interval ? std::optional{sumWork(snapshot)} : std::nullopt;
    const auto duration = planetDiagnostics::readMotionDuration(snapshot);
    require(interval
                ? duration && *duration == interval->after.time.elapsedSeconds - interval->before.time.elapsedSeconds
                : !duration && snapshot.motion->work.empty(),
            "work has stale or missing duration");
    for (std::size_t owner = 0; owner <= count; ++owner) {
        const auto reading = planetDiagnostics::readOwnerWork(snapshot, owner);
        require(reading.has_value() == (interval && owner < count), "wrong owner work availability");
        if (reading) {
            compareWork(*reading, snapshot.motion->work.at(owner), std::format("owner {}", owner));
        }
    }
    for (unsigned read = 0; read < 32; ++read) {
        const auto inventory = planetDiagnostics::readPlanetInventory(snapshot);
        const auto motion = planetDiagnostics::readPlanetMotion(snapshot);
        const auto work = planetDiagnostics::readPlanetWork(snapshot);
        require(motion && work.has_value() == expected.has_value() && inventory.material &&
                    inventory.material->materialOwnerCount == count && snapshot.material.size() == count &&
                    inventory.thermodynamics && inventory.gravitationalPotentialEnergyJoules,
                std::format("passive read {} lost its committed inventory at revision {}", read, fields.revision));
        checkHomogeneousMotion(fields, inventory);
        compareMaxima(*motion, maxima);
        if (expected) {
            compareWork(work->total, expected->total, "whole planet");
            compare(work->absolutePressureWorkJoules, expected->absolutePressureWorkJoules, "absolute pressure work J");
            compare(work->absoluteGravityWorkJoules, expected->absoluteGravityWorkJoules, "absolute gravity work J");
        }
    }
}
} // namespace derivean::engine::test::planetDiagnosticsReplay
