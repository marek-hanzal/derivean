#include "motion-balance/fn/CheckMomentum.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/EndpointSum.hpp"
#include "motion-balance/constant/BalanceAccuracy.hpp"
#include "motion-balance/fn/CheckResidual.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace derivean::simulation::motion::detail {
namespace {
using world::Vector3Double;
constexpr std::array coordinates{&Vector3Double::coordinateX, &Vector3Double::coordinateY, &Vector3Double::coordinateZ};

double magnitude(Vector3Double vector) {
    return std::hypot(vector.coordinateX, vector.coordinateY, vector.coordinateZ);
}

Vector3Double combined(const std::array<world::EndpointSum, 3>& sums) {
    return {world::combined(sums[0]), world::combined(sums[1]), world::combined(sums[2])};
}

double longestArm(const world::MaterialVolume& extent, Vector3Double origin) {
    double radius = 0;
    for (const auto corner : extent.cornersMeters) {
        radius = std::max(radius, magnitude(world::subtractVectors(corner, origin)));
    }
    return radius;
}
} // namespace

std::expected<void, std::string> recordMomentum(MomentumAccounting& accounting, const world::MaterialFields& start,
                                                const world::MaterialFields& end, std::uint32_t point,
                                                const OwnerMotion& initial, const OwnerMotion& final,
                                                const MotionWork& work, double durationSeconds) {
    const auto opening = start.momentumKilogramMetersPerSecond[point];
    const auto closing = end.momentumKilogramMetersPerSecond[point];
    const auto pressure = work.pressureImpulseKilogramMetersPerSecond;
    const auto gravity = work.gravityImpulseKilogramMetersPerSecond;
    const auto residual =
        world::subtractVectors(world::subtractVectors(closing, opening), world::addVectors(pressure, gravity));
    const auto momentumScale = magnitude(opening) + magnitude(closing) +
                               initial.maximumMomentumVariationKilogramMetersPerSecond +
                               final.maximumMomentumVariationKilogramMetersPerSecond;
    const auto impulseScale = magnitude(pressure) + magnitude(gravity);
    if (auto local =
            checkResidual("owner momentum minus impulses", magnitude(residual),
                          storageTolerance * momentumScale + relativeBalanceTolerance * impulseScale, "kg m/s");
        !local) {
        return local;
    }

    accounting.absoluteMomentum += momentumScale;
    accounting.absolutePressureImpulse += magnitude(pressure);
    accounting.absoluteGravityImpulse += magnitude(gravity);
    accounting.absoluteGravityLoad += magnitude(work.gravityLoadImpulseKilogramMetersPerSecond);
    const auto& before = start.extents[point];
    const auto& after = end.extents[point];
    const auto origin = start.extents.front().cornersMeters.front();
    const double arm = std::max(longestArm(before, origin), longestArm(after, origin));
    accounting.absoluteAngularMomentum += arm * (momentumScale + impulseScale);
    const double mass = initial.massKilograms;
    world::accumulate(accounting.mass, mass);
    for (std::size_t axis = 0; axis < coordinates.size(); ++axis) {
        const auto coordinate = coordinates[axis];
        world::accumulate(accounting.openingMomentum[axis], opening.*coordinate);
        world::accumulate(accounting.gravityLoad[axis], work.gravityLoadImpulseKilogramMetersPerSecond.*coordinate);
        world::accumulate(accounting.linearChange[axis], -(opening.*coordinate));
        world::accumulate(accounting.linearChange[axis], closing.*coordinate);
        world::accumulate(accounting.pressureImpulse[axis], pressure.*coordinate);
        world::accumulate(accounting.gravityImpulse[axis], gravity.*coordinate);
        const double transport = -(opening.*coordinate) * durationSeconds;
        if (!std::isfinite(transport)) {
            return std::unexpected("unrepresentable first-moment transport in kg m");
        }
        auto& center = accounting.centerTransport[axis];
        world::accumulate(center, transport);
        world::accumulate(center, -(initial.massMomentAboutCentroidKilogramMeters.*coordinate));
        world::accumulate(center, final.massMomentAboutCentroidKilogramMeters.*coordinate);
    }
    double coordinateScale = 0;
    // Same material corner slots. Difference first to avoid subtracting two planetary mass moments.
    for (std::size_t corner = 0; corner < before.cornersMeters.size(); ++corner) {
        const auto position = before.cornersMeters[corner];
        const auto nextPosition = after.cornersMeters[corner];
        const auto movement = world::scaleVector(world::subtractVectors(nextPosition, position), 0.25 * mass);
        if (!world::finitePosition(movement)) {
            return std::unexpected("unrepresentable first-moment change in kg m");
        }
        for (std::size_t axis = 0; axis < coordinates.size(); ++axis) {
            world::accumulate(accounting.centerTransport[axis], movement.*coordinates[axis]);
        }
        const double openingRadius = magnitude(position);
        const double closingRadius = magnitude(nextPosition);
        coordinateScale = std::max({coordinateScale, openingRadius, closingRadius});
        accounting.centerTransportAllowance += relativeBalanceTolerance * magnitude(movement) +
                                               storageTolerance * 0.25 * mass * (openingRadius + closingRadius);
    }
    // A barycentric position is a convex combination of the four rounded corners. Propagate
    // one rounding per endpoint through the arm, separate from the local moment sum.
    constexpr double unitRoundoff = 0.5 * std::numeric_limits<double>::epsilon();
    accounting.angularCoordinateAllowance += unitRoundoff * coordinateScale * momentumScale;
    accounting.centerTransportAllowance += relativeBalanceTolerance * durationSeconds * (impulseScale + momentumScale);
    return {};
}

std::expected<void, std::string> checkMomentum(MotionBalance& result, const MomentumAccounting& accounting,
                                               Vector3Double originMeters) {
    const double mass = world::combined(accounting.mass);
    if (!(mass > 0) || !std::isfinite(mass)) {
        return std::unexpected("invalid total mass in kg");
    }
    const double storage = storageTolerance * accounting.absoluteMomentum;
    const auto impulse = [&](std::string_view quantity, const auto& terms, double scale) {
        return checkResidual(quantity, magnitude(combined(terms)), relativeBalanceTolerance * scale, "kg m/s");
    };
    if (auto pressure = impulse("pressure impulse", accounting.pressureImpulse, accounting.absolutePressureImpulse);
        !pressure) {
        return pressure;
    }
    if (auto gravity = impulse("gravity impulse", accounting.gravityImpulse, accounting.absoluteGravityImpulse);
        !gravity) {
        return gravity;
    }
    if (auto load = impulse("gravity load impulse", accounting.gravityLoad, accounting.absoluteGravityLoad); !load) {
        return load;
    }
    result.momentumResidualKilogramMetersPerSecond = combined(accounting.linearChange);
    if (auto momentum = checkResidual("momentum", magnitude(result.momentumResidualKilogramMetersPerSecond),
                                      storage + relativeBalanceTolerance * (accounting.absolutePressureImpulse +
                                                                            accounting.absoluteGravityImpulse),
                                      "kg m/s");
        !momentum) {
        return momentum;
    }
    // The reported moment uses the planet origin. Check it also about a nearby fixed point so translation
    // of an isolated fixture cannot inflate the arm used for the accuracy test.
    const auto centered = world::subtractVectors(
        result.angularMomentumResidualKilogramSquareMetersPerSecond,
        world::computeCrossProduct(originMeters, result.momentumResidualKilogramMetersPerSecond));
    if (auto angular = checkResidual("angular momentum", magnitude(centered),
                                     relativeBalanceTolerance * accounting.absoluteAngularMomentum +
                                         accounting.angularCoordinateAllowance,
                                     "kg m^2/s");
        !angular) {
        return angular;
    }
    result.centerOfMassResidualMeters = world::scaleVector(combined(accounting.centerTransport), 1 / mass);
    return checkResidual("center of mass", magnitude(result.centerOfMassResidualMeters),
                         accounting.centerTransportAllowance / mass, "m");
}
} // namespace derivean::simulation::motion::detail
