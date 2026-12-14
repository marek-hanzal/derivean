#pragma once
#include "Site.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "planet-motion/schema/MotionReport.hpp"

namespace derivean::engine::test::motionReference {
namespace conservation {
using world::CompensatedSum;

struct VectorSum {
    std::array<CompensatedSum, 3> components{};

    void add(Vector3Double value) {
        accumulate(components[0], value.coordinateX);
        accumulate(components[1], value.coordinateY);
        accumulate(components[2], value.coordinateZ);
    }

    Vector3Double value() const {
        return {combined(components[0]), combined(components[1]), combined(components[2])};
    }
};

struct Totals {
    VectorSum momentum;
    VectorSum angular;
    VectorSum firstMoment;
    CompensatedSum kinetic;
    double radius{};
    double mass{};
};

// For constant mass density, the covariance of the position is the sum of the four
// corner-offset outer products divided by 20. Integrate both quadratic terms directly.
inline Totals totals(const world::MaterialFields& fields) {
    Totals result{};
    using enum world::MaterialFieldQuantity;
    for (std::uint32_t point = 0; point < fields.extents.size(); ++point) {
        const auto& volume = fields.extents[point];
        const auto center = volumeCentroid(volume);
        const auto cubicMeters = materialVolumeCubicMeters(volume);
        const auto mass = massKilograms(fields, point);
        const auto momentum = fields.momentumKilogramMetersPerSecond.at(point);
        const auto gradients = world::pointFieldGradients(fields, point);
        require(std::ranges::none_of(gradients,
                                     [](const auto& entry) {
                                         return entry.quantity == componentMass;
                                     }),
                "quadratic inventory needs uniform component densities");
        result.mass += mass;
        result.momentum.add(momentum);
        result.firstMoment.add(scaleVector(center, mass));
        result.angular.add(computeCrossProduct(center, momentum));
        accumulate(result.kinetic, computeDotProduct(momentum, momentum) / (2 * mass));
        for (auto corner : volume.cornersMeters) {
            result.radius = std::max(result.radius, computeVectorLength(corner));
            const auto offset = subtractVectors(corner, center);
            const auto variation = [&](auto quantity) {
                return cubicMeters * computeDotProduct(offset, world::fieldGradient(gradients, quantity));
            };
            const Vector3Double change{variation(momentumX), variation(momentumY), variation(momentumZ)};
            accumulate(result.kinetic, computeDotProduct(change, change) / (40 * mass));
            result.angular.add(scaleVector(computeCrossProduct(offset, change), .05));
        }
    }
    return result;
}

// Sum endpoint changes before rounding the planetary totals. This reference follows
// the same material owners between samples and rejects a repartition explicitly.
inline double check(const world::MaterialFields& before, double initialPotential, const world::MaterialFields& after,
                    double finalPotential, double seconds, const simulation::motion::MotionReport* report = nullptr,
                    double previousBudget = 0) {
    require(before.components == after.components && before.componentOffsets == after.componentOffsets &&
                before.extents.size() == after.extents.size(),
            "initial material support or constituents changed");
    const auto opening = totals(before);
    const auto closing = totals(after);
    const double kinetic = combined(closing.kinetic) - combined(opening.kinetic);
    const double potential = finalPotential - initialPotential;
    CompensatedSum thermal{}, absolute{};
    for (std::size_t point = 0; point < before.extents.size(); ++point) {
        const double change = after.internalEnergyJoules.at(point) - before.internalEnergyJoules.at(point);
        accumulate(thermal, change);
        accumulate(absolute, std::abs(change));
    }
    const double exchange = std::max({combined(absolute), std::abs(kinetic), std::abs(potential)});
    const double residual = combined(thermal) + potential + kinetic;
    const double allowance = report ? 1.e-3 * exchange : previousBudget;
    const auto momentum = computeVectorLength(subtractVectors(closing.momentum.value(), opening.momentum.value()));
    const auto angular = computeVectorLength(subtractVectors(closing.angular.value(), opening.angular.value()));
    const auto transport = subtractVectors(closing.firstMoment.value(), opening.firstMoment.value());
    const double center =
        computeVectorLength(subtractVectors(transport, scaleVector(opening.momentum.value(), seconds))) / opening.mass;
    const double radius = std::max(opening.radius, closing.radius);
    const double impulse = seconds * std::abs(initialPotential) / radius;
    const double linearLimit = 1.e-10 * impulse;
    const double angularLimit = radius * linearLimit;
    const double centerLimit = 128 * std::numeric_limits<double>::epsilon() * radius;
    std::println(
        "balance seconds={} U-change-J={:.12g} K-change-J={:.12g} Omega-change-J={:.12g} residual-J={:.12g}/{:.12g} "
        "exchange-J={:.12g} linear-kg*m/s={:.12g}/{:.12g} angular-kg*m^2/s={:.12g}/{:.12g} center-m={:.12g}/{:.12g}",
        seconds, combined(thermal), kinetic, potential, residual, allowance, exchange, momentum, linearLimit, angular,
        angularLimit, center, centerLimit);
    require(std::isfinite(exchange) && std::isfinite(allowance) && allowance >= 0, "invalid energy scale");
    compare(residual, 0, "independent energy change J", allowance);
    compare(momentum, 0, "independent momentum change kg m/s", linearLimit);
    compare(angular, 0, "independent angular change kg m²/s", angularLimit);
    compare(center, 0, "independent center drift m", centerLimit);
    if (report) {
        const auto& balance = report->balance;
        compare(balance.energyResidualJoules, 0, "reported energy residual J", allowance);
        compare(computeVectorLength(balance.momentumResidualKilogramMetersPerSecond), 0,
                "reported momentum residual kg m/s", linearLimit);
        compare(computeVectorLength(balance.angularMomentumResidualKilogramSquareMetersPerSecond), 0,
                "reported angular residual kg m²/s", angularLimit);
        compare(computeVectorLength(balance.centerOfMassResidualMeters), 0, "reported center drift m", centerLimit);
    }
    return allowance;
}
} // namespace conservation
} // namespace derivean::engine::test::motionReference
