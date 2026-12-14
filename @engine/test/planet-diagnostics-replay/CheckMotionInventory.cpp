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
};

using ExactVector = std::array<ExactNumber, 3>;

void addMoment(Totals& totals, const ExactVector& position, const ExactVector& momentum, int sign) {
    for (unsigned axis = 0; axis < 3; ++axis) {
        const auto first = (axis + 1) % 3;
        const auto second = (axis + 2) % 3;
        totals.angular[axis].add(position[first] * momentum[second], sign);
        totals.angular[axis].add(position[second] * momentum[first], -sign);
    }
}

// Integrate the affine trace directly from its coefficients in the fixed planet frame.
// The five-point quadrature is derived in docs/motion-replay.md from Powell & Abel (2015), Eq. 3.3.
void integrate(Totals& totals, const world::MaterialFields& fields, int sign) {
    using world::rationalCoordinate;
    using enum world::MaterialFieldQuantity;
    constexpr std::array quantities{momentumX, momentumY, momentumZ};
    for (std::uint32_t owner = 0; owner < fields.extents.size(); ++owner) {
        ExactNumber mass{};
        for (const auto& component : world::pointComponents(fields, owner)) {
            mass += rationalCoordinate(component.kilograms);
        }
        require(mass > 0, "inventory reference needs positive mass");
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
        for (unsigned axis = 0; axis < 3; ++axis) {
            momentum[axis] = rationalCoordinate(coordinates(fields.momentumKilogramMetersPerSecond.at(owner))[axis]);
            totals.linear[axis].add(momentum[axis], sign);
            for (const auto corner : extent.cornersMeters) {
                center[axis] += rationalCoordinate(coordinates(corner)[axis]) / 4;
            }
        }
        const auto sample = [&](const ExactVector& position, int weight) {
            ExactVector contribution{};
            for (unsigned axis = 0; axis < 3; ++axis) {
                const auto derivative = coordinates(world::fieldGradient(gradients, quantities[axis]));
                ExactNumber value = momentum[axis];
                for (unsigned direction = 0; direction < 3; ++direction) {
                    value +=
                        volume * rationalCoordinate(derivative[direction]) * (position[direction] - center[direction]);
                }
                contribution[axis] = value * weight / 20;
                squaredMomentum += contribution[axis] * value;
            }
            addMoment(totals, position, contribution, sign);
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
}
} // namespace

void checkMotionInventory(const world::MaterialFields& fields, world::Vector3Double momentum, double kineticEnergy,
                          world::Vector3Double angularMomentum, const world::MaterialFields* opening) {
    Totals totals;
    if (opening) {
        integrate(totals, *opening, -1);
    }
    integrate(totals, fields, 1);
    const auto label = std::format("revision {} {}", fields.revision, opening ? "endpoint change" : "inventory");
    totals.kinetic.check(kineticEnergy, 12, label + " kinetic energy J");
    for (unsigned axis = 0; axis < 3; ++axis) {
        totals.linear[axis].check(coordinates(momentum)[axis], opening ? 0 : 4,
                                  std::format("{} momentum[{}] kg m/s", label, axis));
        totals.angular[axis].check(coordinates(angularMomentum)[axis], 32,
                                   std::format("{} angular momentum[{}] kg m²/s", label, axis));
    }
}
} // namespace derivean::engine::test::planetDiagnosticsReplay
