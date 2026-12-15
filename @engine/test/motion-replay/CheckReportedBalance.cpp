#include "Replay.hpp"
#include "material-geometry/fn/RoundRational.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "planet-diagnostics-replay/CheckMotionReadings.hpp"
#include "planet-motion/fn/CheckMotionBalance.hpp"
#include "planet-motion/fn/MotionVelocities.hpp"
#include <limits>
#include <map>

namespace derivean::engine::test::motionReplay {
namespace {
using planetDiagnostics::PlanetWork;
using world::Vector3Double;

// The independent limits follow docs/motion-balance.md and docs/spatial-accuracy.md.
constexpr double relativeBalance = 1e-10;
constexpr double relativeWork = 0.001;
constexpr double epsilon = std::numeric_limits<double>::epsilon();

double magnitude(Vector3Double vector) {
    return std::hypot(vector.coordinateX, vector.coordinateY, vector.coordinateZ);
}

struct Scales {
    double momentum = 0;
    double radius = 0;
    double internal = 0;
    double kinetic = 0;
    double mass = 0;
};

Scales measureScales(const Snapshot& snapshot) {
    const auto& fields = *snapshot.sample->matter->fields;
    const auto velocities = simulation::motion::motionVelocities(fields);
    require(velocities && velocities->size() == fields.extents.size(), "incomplete boundary velocity field");
    Scales scales;
    for (std::size_t owner = 0; owner < fields.extents.size(); ++owner) {
        const auto mass = snapshot.mechanics.field->massesKilograms.at(owner);
        const auto momentum = fields.momentumKilogramMetersPerSecond.at(owner);
        double variation = 0;
        double speed = 0;
        for (std::size_t corner = 0; corner < 4; ++corner) {
            const auto velocity = velocities->at(owner).at(corner);
            require(world::finitePosition(velocity), "nonfinite boundary velocity m/s");
            speed = std::max(speed, magnitude(velocity));
            const auto difference = world::subtractVectors(world::scaleVector(velocity, mass), momentum);
            variation = std::max(variation, magnitude(difference));
            scales.radius = std::max(scales.radius, magnitude(fields.extents[owner].cornersMeters[corner]));
        }
        scales.mass += mass;
        scales.momentum += magnitude(momentum) + variation;
        scales.internal += std::abs(fields.internalEnergyJoules.at(owner));
        scales.kinetic += 0.5 * mass * speed * speed;
    }
    require(scales.mass > 0 && std::isfinite(scales.mass) && std::isfinite(scales.momentum) &&
                std::isfinite(scales.radius) && std::isfinite(scales.internal) && std::isfinite(scales.kinetic),
            "invalid endpoint scale");
    return scales;
}

void checkMass(const Snapshot& before, const planetInterval::EndpointBalance& endpoint, double remap) {
    std::map<std::uint32_t, double> kilograms;
    for (const auto& [key, mass] : before.sample->matter->fields->components) {
        kilograms[key] += mass;
    }
    for (const auto& [key, change] : endpoint.components) {
        require(kilograms.contains(key), "duplicate or unexpected endpoint component");
        compare(change, 0, std::format("component {} residual kg", key), remap * kilograms.at(key));
        kilograms.erase(key);
    }
    require(kilograms.empty(), "missing endpoint component");
}

// Accumulate the opening S01 momenta and owner masses as exact rationals. A rounded total
// divided by a rounded mass would change the reference velocity of a nearly stationary body.
Vector3Double centerVelocity(const Snapshot& before) {
    using world::rationalCoordinate;
    boost::multiprecision::cpp_rational mass = 0;
    for (double kilograms : before.mechanics.field->massesKilograms) {
        require(kilograms > 0 && std::isfinite(kilograms), "invalid opening mass in kg");
        mass += rationalCoordinate(kilograms);
    }
    const auto& momenta = before.sample->matter->fields->momentumKilogramMetersPerSecond;
    const auto velocity = [&](auto coordinate) {
        boost::multiprecision::cpp_rational momentum = 0;
        for (const auto& owner : momenta) {
            require(std::isfinite(owner.*coordinate), "invalid opening momentum in kg m/s");
            momentum += rationalCoordinate(owner.*coordinate);
        }
        return world::roundRationalToBinary64(momentum / mass);
    };
    return {velocity(&Vector3Double::coordinateX), velocity(&Vector3Double::coordinateY),
            velocity(&Vector3Double::coordinateZ)};
}

double translatedGravityWork(const Snapshot& before, const Snapshot& after) {
    const auto [first, second, third] = centerVelocity(before);
    boost::multiprecision::cpp_rational absoluteWork = 0;
    for (const auto& owner : after.motion->work) {
        const auto [alongFirst, alongSecond, alongThird] = owner.gravityLoadImpulseKilogramMetersPerSecond;
        const double carried = first * alongFirst + second * alongSecond + third * alongThird;
        const double relative = owner.gravityWorkJoules - carried;
        require(std::isfinite(relative), "nonfinite gravity work in the center frame in J");
        absoluteWork += world::rationalCoordinate(std::abs(relative));
    }
    const double result = world::roundRationalToBinary64(absoluteWork);
    require(std::isfinite(result), "unrepresentable absolute gravity work in the center frame in J");
    return result;
}

void checkEnergy(const Snapshot& before, const Snapshot& after, const PlanetWork& work, const Scales& opening,
                 double remap, const std::string& label) {
    const auto& balance = after.motion->balance;
    const auto& interval = *after.lastInterval;
    const auto& endpoint = *interval.endpointBalance;
    // Only the work scale is translation-limited. Signed changes and work stay in the planet frame.
    const auto gravityExchange = std::min(work.absoluteGravityWorkJoules, translatedGravityWork(before, after));
    const auto exchange = std::max(work.absolutePressureWorkJoules, gravityExchange);
    require(exchange > 0 && work.absoluteGravityWorkJoules > 0, label + "no gravitational work on moving matter");
    compare(balance.energyExchangeJoules, exchange, label + "work scale J");
    compare(balance.energyAllowanceJoules, relativeWork * exchange, label + "mechanical allowance J");
    compare(balance.energyResidualJoules, 0, label + "energy residual J", balance.energyAllowanceJoules);
    compare(balance.internalEnergyChangeJoules, work.total.pressureWorkJoules, label + "pressure work J",
            relativeWork * work.absolutePressureWorkJoules);
    compare(balance.kineticEnergyChangeJoules, work.total.gravityWorkJoules - work.total.pressureWorkJoules,
            label + "net kinetic work J", balance.energyAllowanceJoules);
    compare(balance.potentialEnergyChangeJoules, -work.total.gravityWorkJoules, label + "gravitational work J",
            relativeWork * gravityExchange);

    const double internal = endpoint.internalEnergyJoules;
    const double kinetic = endpoint.resolvedKineticEnergyJoules;
    const double potential = interval.gravitationalPotentialEnergyChangeJoules;
    compare(balance.internalEnergyChangeJoules, internal, label + "endpoint internal change J",
            remap * opening.internal);
    compare(balance.kineticEnergyChangeJoules, kinetic, label + "endpoint kinetic change J", remap * opening.kinetic);
    // Each signed change rounds separately on the receipt. The motion residual rounds only after summation.
    const auto rounding = 4 * epsilon * (std::abs(internal) + std::abs(kinetic) + std::abs(potential));
    const auto transferred =
        remap * (opening.internal + opening.kinetic) + interval.gravitationalRemapAllowanceJoules.value_or(0);
    compare(balance.energyResidualJoules, internal + kinetic + potential, label + "endpoint energy residual J",
            rounding + transferred);
}

void checkTransport(const Snapshot& before, const Snapshot& after, const PlanetWork& work, const Scales& opening,
                    double remap, const std::string& label) {
    const auto closing = measureScales(after);
    const auto& report = *after.motion;
    const auto& balance = report.balance;
    const auto& interval = *after.lastInterval;
    const auto& endpoint = *interval.endpointBalance;
    double pressure = 0;
    double gravity = 0;
    double load = 0;
    for (const auto& owner : report.work) {
        pressure += magnitude(owner.pressureImpulseKilogramMetersPerSecond);
        gravity += magnitude(owner.gravityImpulseKilogramMetersPerSecond);
        load += magnitude(owner.gravityLoadImpulseKilogramMetersPerSecond);
    }
    const double momentum = opening.momentum + closing.momentum;
    const double impulse = pressure + gravity;
    constexpr double storage = 32 * epsilon;
    const auto bounded = [&](Vector3Double value, double allowance, std::string_view quantity) {
        require(std::isfinite(allowance) && allowance >= 0, std::format("{}invalid {} allowance", label, quantity));
        compare(magnitude(value), 0, std::format("{}{}", label, quantity), allowance);
    };
    bounded(work.total.pressureImpulseKilogramMetersPerSecond, relativeBalance * pressure,
            "net pressure impulse kg m/s");
    bounded(work.total.gravityImpulseKilogramMetersPerSecond, relativeBalance * gravity, "net gravity impulse kg m/s");
    require(load > 0, label + "no source gravity load impulse on the moving planet");
    bounded(work.total.gravityLoadImpulseKilogramMetersPerSecond, relativeBalance * load,
            "net S05 volume load impulse kg m/s");
    const auto linear = balance.momentumResidualKilogramMetersPerSecond;
    const auto angular = balance.angularMomentumResidualKilogramSquareMetersPerSecond;
    bounded(linear, storage * momentum + relativeBalance * impulse, "linear momentum kg m/s");
    bounded(world::subtractVectors(linear, endpoint.linearMomentumKilogramMetersPerSecond), remap * opening.momentum,
            "endpoint linear momentum kg m/s");
    bounded(world::subtractVectors(angular, endpoint.angularMomentumKilogramMetersSquaredPerSecond),
            remap * opening.radius * opening.momentum, "endpoint angular momentum kg m²/s");
    // All vertex arms are at most the diameter. Bound each mass-weighted displacement by the largest
    // recorded displacement. This also covers a changed partition without pairing unrelated owners.
    const auto radius = std::max(opening.radius, closing.radius);
    const auto origin = before.sample->matter->fields->extents.front().cornersMeters.front();
    const auto centered = world::subtractVectors(angular, world::computeCrossProduct(origin, linear));
    bounded(centered, radius * (2 * relativeBalance * (momentum + impulse) + 0.5 * epsilon * momentum),
            "centered angular momentum kg m²/s");
    require(interval.maximumCornerDisplacement.has_value(), label + "missing corner displacement");
    const auto distance = interval.maximumCornerDisplacement->distanceMeters;
    require(distance > 0 && distance <= 2 * radius, label + "invalid maximum displacement m");
    const auto drift = report.elapsedSeconds * (momentum + impulse) / closing.mass;
    bounded(balance.centerOfMassResidualMeters, relativeBalance * (drift + distance) + 2 * storage * radius,
            "center of mass transport m");
}

} // namespace

void checkReportedBalance(const Snapshot& before, const Snapshot& after, const std::string& label) {
    const auto& report = *after.motion;
    require(report.maximumRelativeError >= 0 && report.maximumRelativeError <= relativeWork,
            std::format("{}relative motion error {} exceeds {}", label, report.maximumRelativeError, relativeWork));
    const auto work = planetDiagnosticsReplay::sumWork(after);
    const auto opening = measureScales(before);
    const double remap = after.lastInterval->counts.refinedParents == 0 ? 0 : relativeBalance;
    checkMass(before, *after.lastInterval->endpointBalance, remap);
    checkEnergy(before, after, work, opening, remap, label);
    checkTransport(before, after, work, opening, remap, label);
    if (remap == 0) {
        // Re-run the local owner identities on the published fields. After remapping the original owners and
        // motion owners differ, so this check only applies to matching partitions.
        const auto checked = simulation::motion::checkMotionBalance(before.mechanics, after.mechanics,
                                                                    report.elapsedSeconds, report.work);
        require(checked.has_value(), checked ? "" : checked.error().reason);
        require(checked->centerOfMassResidualMeters == report.balance.centerOfMassResidualMeters,
                label + "reported center of mass residual differs from endpoint transport");
    }
}
} // namespace derivean::engine::test::motionReplay
