#include "CheckMotionInventory.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "material-geometry/fn/RoundRational.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter/fn/MaterialFields.hpp"
#include <array>
#include <limits>

namespace derivean::engine::test::planetDiagnosticsReplay {
namespace {
using ExactNumber = boost::multiprecision::cpp_rational;

std::array<double, 3> coordinates(world::Vector3Double value) {
    return {value.coordinateX, value.coordinateY, value.coordinateZ};
}

struct Total {
    ExactNumber amount{};
    ExactNumber absoluteSum{};

    void add(const ExactNumber& value, int sign) {
        amount += sign * value;
        absoluteSum += abs(value);
    }

    void check(double actual, unsigned roundingCount, std::string_view label) const {
        const double allowance =
            roundingCount * std::numeric_limits<double>::epsilon() * world::roundRationalToBinary64(absoluteSum);
        compare(actual, world::roundRationalToBinary64(amount), label, allowance);
    }
};

struct Totals {
    Total kinetic;
    std::array<Total, 3> linear;
    std::array<Total, 3> angular;
    std::array<Total, 3> orbitalAndLocal;
};

using ExactVector = std::array<ExactNumber, 3>;

struct Center {
    ExactNumber mass{};
    ExactVector firstMoment{};
    ExactVector momentum{};
    ExactVector absoluteMomentum{};
    double radius = 0;
};

void addMoment(std::array<Total, 3>& angular, const ExactVector& position, const ExactVector& momentum, int sign) {
    for (unsigned axis = 0; axis < 3; ++axis) {
        const auto first = (axis + 1) % 3;
        const auto second = (axis + 2) % 3;
        angular[axis].add(position[first] * momentum[second], sign);
        angular[axis].add(position[second] * momentum[first], -sign);
    }
}

// Integrate the affine trace directly from its coefficients in the fixed planet frame.
// The five-point quadrature is derived in docs/motion-replay.md from Powell & Abel (2015), Eq. 3.3.
Center integrate(Totals& totals, const world::MaterialFields& fields, int sign) {
    Center body;
    using world::rationalCoordinate;
    using enum world::MaterialFieldQuantity;
    constexpr std::array quantities{momentumX, momentumY, momentumZ};
    for (std::uint32_t owner = 0; owner < fields.extents.size(); ++owner) {
        ExactNumber mass{};
        for (const auto& component : world::pointComponents(fields, owner)) {
            require(std::isfinite(component.kilograms), "nonfinite source mass in kg");
            mass += rationalCoordinate(component.kilograms);
        }
        require(mass > 0, "inventory reference needs positive mass");
        // S05 assigns one binary64 mass per owner. Round each exact constituent sum only once.
        const auto ownerMass = rationalCoordinate(world::roundRationalToBinary64(mass));
        body.mass += ownerMass;
        const auto& extent = fields.extents[owner];
        const auto volume = rationalCoordinate(world::materialVolumeCubicMeters(extent));
        const auto gradients = world::pointFieldGradients(fields, owner);
        require(std::ranges::none_of(gradients,
                                     [](const auto& gradient) {
                                         return gradient.quantity == componentMass;
                                     }),
                "affine replay reference requires uniform component density");
        ExactNumber squaredMomentum{};
        ExactVector momentum{};
        ExactVector center{};
        require(world::finitePosition(fields.momentumKilogramMetersPerSecond.at(owner)), "nonfinite momentum kg m/s");
        for (unsigned axis = 0; axis < 3; ++axis) {
            momentum[axis] = rationalCoordinate(coordinates(fields.momentumKilogramMetersPerSecond.at(owner))[axis]);
            totals.linear[axis].add(momentum[axis], sign);
            body.momentum[axis] += momentum[axis];
            body.absoluteMomentum[axis] += abs(momentum[axis]);
            for (const auto corner : extent.cornersMeters) {
                const double position = coordinates(corner)[axis];
                require(std::isfinite(position), "nonfinite corner position m");
                body.radius = std::max(body.radius, std::abs(position));
                center[axis] += rationalCoordinate(position) / 4;
            }
            body.firstMoment[axis] += ownerMass * center[axis];
        }
        // Separate center motion and internal variation for the roundoff scale. Their products
        // can cancel before a planet-frame cross product is formed. Keep both exact integrals.
        addMoment(totals.orbitalAndLocal, center, momentum, sign);
        const auto sample = [&](const ExactVector& position, int weight) {
            ExactVector contribution{}, offset{}, relative{};
            for (unsigned axis = 0; axis < 3; ++axis) {
                const auto derivative = coordinates(world::fieldGradient(gradients, quantities[axis]));
                ExactNumber value = momentum[axis];
                for (unsigned direction = 0; direction < 3; ++direction) {
                    value +=
                        volume * rationalCoordinate(derivative[direction]) * (position[direction] - center[direction]);
                }
                contribution[axis] = value * weight / 20;
                offset[axis] = position[axis] - center[axis];
                relative[axis] = (value - momentum[axis]) * weight / 20;
                squaredMomentum += contribution[axis] * value;
            }
            addMoment(totals.angular, position, contribution, sign);
            addMoment(totals.orbitalAndLocal, offset, relative, sign);
        };
        sample(center, 16);
        for (const auto corner : extent.cornersMeters) {
            sample({rationalCoordinate(corner.coordinateX), rationalCoordinate(corner.coordinateY),
                    rationalCoordinate(corner.coordinateZ)},
                   1);
        }
        // Round each rational quotient once, keeping the sum dyadic even for unrelated owner masses.
        const auto energy = world::roundRationalToBinary64(squaredMomentum / (2 * mass));
        totals.kinetic.add(rationalCoordinate(energy), sign);
    }
    require(body.mass > 0, "empty affine reference");
    return body;
}

void checkTotals(const Totals& totals, world::Vector3Double momentum, double kineticEnergy,
                 world::Vector3Double angularMomentum, const std::string& label, bool opening) {
    totals.kinetic.check(kineticEnergy, 12, label + (opening ? " endpoint kinetic change J" : " kinetic energy J"));
    for (unsigned axis = 0; axis < 3; ++axis) {
        totals.linear[axis].check(coordinates(momentum)[axis], opening ? 0 : 4,
                                  std::format("{} momentum[{}] kg m/s", label, axis));
        const auto& separated = totals.orbitalAndLocal[axis];
        require(separated.amount == totals.angular[axis].amount, label + " angular integrals disagree");
        separated.check(coordinates(angularMomentum)[axis], 32,
                        std::format("{} angular momentum[{}] kg m²/s", label, axis));
    }
}

ExactNumber centerResidual(const Center& opening, const Center& closing, const ExactNumber& duration, unsigned axis) {
    // A remap can change the sum of rounded owner masses. A common origin must cancel even then.
    const ExactNumber predicted = (opening.firstMoment[axis] + opening.momentum[axis] * duration) / opening.mass;
    return closing.firstMoment[axis] / closing.mass - predicted;
}

// Exact planet-frame first moments work even when the populations on the two boundaries differ.
// Only the public-to-private transfer may spend the remap budget.
void checkTransport(const Center& opening, const Center& closing, const planetRun::Snapshot& after,
                    double relativeTransfer) {
    using world::roundRationalToBinary64;
    const auto& report = *after.motion;
    const auto& interval = *after.lastInterval;
    require(relativeTransfer > 0 || opening.mass == closing.mass, "motion changed mass on a fixed partition");
    require(interval.maximumCornerDisplacement.has_value(), "missing displacement for center transport");
    const double distance = interval.maximumCornerDisplacement->distanceMeters;
    const auto duration = world::rationalCoordinate(report.elapsedSeconds);
    const auto recorded = coordinates(report.balance.centerOfMassResidualMeters);
    for (unsigned axis = 0; axis < 3; ++axis) {
        const ExactNumber residual = centerResidual(opening, closing, duration, axis);
        const double drift = roundRationalToBinary64(opening.absoluteMomentum[axis] * duration / opening.mass);
        // Corner subtraction, product, time product, rounded mass and reciprocal, final product.
        const double rounding = 8 * std::numeric_limits<double>::epsilon() * (distance + drift);
        compare(recorded[axis], roundRationalToBinary64(residual),
                std::format("revision {} center of mass transport[{}] m", interval.after.revision, axis),
                rounding + relativeTransfer * (opening.radius + drift));
    }
}
} // namespace

void checkCenterReference() {
    // At 2^30 m a mass difference of one binary64 step would introduce a spurious drift of about 2^-22 m.
    Center opening;
    opening.mass = 1;
    opening.firstMoment[0] = 1U << 30U;
    opening.momentum[0] = 2;
    Center closing;
    closing.mass = 1 + world::rationalCoordinate(0x1p-52);
    for (const double offset : {0., 0.25}) {
        closing.firstMoment[0] = closing.mass * (opening.firstMoment[0] + 1 + world::rationalCoordinate(offset));
        const auto residual = centerResidual(opening, closing, ExactNumber{1, 2}, 0);
        compare(world::roundRationalToBinary64(residual), offset, "translated remap center residual m");
    }
}

void checkMotionInventory(const world::MaterialFields& fields, world::Vector3Double momentum, double kineticEnergy,
                          world::Vector3Double angularMomentum) {
    Totals totals;
    integrate(totals, fields, 1);
    checkTotals(totals, momentum, kineticEnergy, angularMomentum, std::format("revision {} inventory", fields.revision),
                false);
}

world::Vector3Double checkEndpointMotion(const world::MaterialFields& opening, const world::MaterialFields& motionStart,
                                         const planetRun::Snapshot& after) {
    const auto& fields = *after.sample->matter->fields;
    Totals closing;
    const auto final = integrate(closing, fields, 1);
    auto difference = closing;
    auto initial = integrate(difference, opening, -1);
    const auto& balance = *after.lastInterval->endpointBalance;
    checkTotals(difference, balance.linearMomentumKilogramMetersPerSecond, balance.resolvedKineticEnergyJoules,
                balance.angularMomentumKilogramMetersSquaredPerSecond, std::format("revision {}", fields.revision),
                true);
    if (&opening != &motionStart) {
        checkTransport(initial, final, after, 1e-10);
        auto physical = closing;
        initial = integrate(physical, motionStart, -1);
        const auto& motion = after.motion->balance;
        checkTotals(physical, motion.momentumResidualKilogramMetersPerSecond, motion.kineticEnergyChangeJoules,
                    motion.angularMomentumResidualKilogramSquareMetersPerSecond,
                    std::format("revision {} post-repair", fields.revision), true);
    }
    checkTransport(initial, final, after, 0);
    const auto velocity = [&](unsigned axis) {
        return world::roundRationalToBinary64(initial.momentum[axis] / initial.mass);
    };
    return {velocity(0), velocity(1), velocity(2)};
}
} // namespace derivean::engine::test::planetDiagnosticsReplay
