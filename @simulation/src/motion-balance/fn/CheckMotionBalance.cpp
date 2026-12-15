#include "planet-motion/fn/CheckMotionBalance.hpp"
#include "material-geometry/fn/RoundRational.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/EndpointSum.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "motion-balance-integral/fn/AccumulateOwnerMotion.hpp"
#include "motion-balance-integral/fn/MeasureOwnerMotion.hpp"
#include "motion-balance/fn/CheckEnergy.hpp"
#include "motion-balance/fn/CheckMomentum.hpp"
#include <algorithm>
#include <cmath>
#include <exception>
#include <format>

namespace derivean::simulation::motion {
namespace {
bool validEndpoint(const gravity::GravityMechanics& mechanics) {
    if (!mechanics.field || !mechanics.field->fields || !detail::validMotionColumns(*mechanics.field->fields) ||
        !std::isfinite(mechanics.potentialEnergyJoules) || mechanics.potentialEnergyJoules > 0) {
        return false;
    }
    const auto size = mechanics.field->fields->extents.size();
    return mechanics.volumes.size() == size && mechanics.field->massesKilograms.size() == size;
}

world::Vector3Double centerVelocity(const detail::MomentumAccounting& momentum) {
    // checkMomentum has certified positive mass and finite inputs. The integer units cancel.
    const world::Integer mass(momentum.mass.units);
    const auto velocity = [&](std::size_t axis) {
        return world::roundRatioToBinary64(world::Integer(momentum.openingMomentum[axis].units), mass);
    };
    return {velocity(0), velocity(1), velocity(2)};
}

bool validWork(const MotionWork& work) {
    return std::isfinite(work.pressureWorkJoules) && std::isfinite(work.gravityWorkJoules) &&
           world::finitePosition(work.pressureImpulseKilogramMetersPerSecond) &&
           world::finitePosition(work.gravityImpulseKilogramMetersPerSecond) &&
           world::finitePosition(work.gravityLoadImpulseKilogramMetersPerSecond);
}
} // namespace

std::expected<MotionBalance, MotionError> checkMotionBalance(const gravity::GravityMechanics& start,
                                                             const gravity::GravityMechanics& end,
                                                             double durationSeconds,
                                                             std::span<const MotionWork> work) try {
    if (!std::isfinite(durationSeconds) || durationSeconds < 0 || !validEndpoint(start) || !validEndpoint(end)) {
        return std::unexpected(
            MotionError{"motion balance requires complete mechanics and a finite nonnegative duration"});
    }
    const auto& before = *start.field->fields;
    const auto& after = *end.field->fields;
    const auto count = before.extents.size();
    const auto failure = [&](const std::string& reason, std::optional<std::size_t> point = {}) {
        return std::unexpected(MotionError{reason, point, durationSeconds});
    };
    if (count != after.extents.size() || (work.size() != count && !(durationSeconds == 0 && work.empty()))) {
        return failure("motion balance requires a work entry for every persistent material owner");
    }

    // Retest finite-duration quadrature errors on a shorter drift. An impulse has no such interval.
    const auto residual = [&](const std::string& reason, std::optional<std::size_t> point = {}) {
        return std::unexpected(MotionError{.reason = reason,
                                           .point = point,
                                           .elapsedSeconds = durationSeconds,
                                           .shorterStepMayHelp = durationSeconds > 0});
    };
    detail::MotionIntegralSums motion;
    detail::MomentumAccounting momentum;
    detail::EnergyAccounting energy;
    for (std::uint32_t point = 0; point < count; ++point) {
        // Closed Lagrangian motion retains keys and kilograms exactly. Local equality implies global equality
        // of each constituent, even for traces that would round away in a sum of unlike masses.
        if (!std::ranges::equal(world::pointComponents(before, point), world::pointComponents(after, point))) {
            return failure("motion changed the owner's component keys or mass in kg", point);
        }
        if (durationSeconds == 0 && before.extents[point].cornersMeters != after.extents[point].cornersMeters) {
            return failure("instantaneous impulse moved material corners", point);
        }
        const MotionWork exchange = work.empty() ? MotionWork{} : work[point];
        if (!validWork(exchange)) {
            return failure("nonfinite motion work or impulse", point);
        }
        const auto measure = [&](const gravity::GravityMechanics& endpoint,
                                 double sign) -> std::expected<detail::OwnerMotion, std::string> {
            const auto& fields = *endpoint.field->fields;
            auto owner = detail::measureOwnerMotion(fields, point);
            if (!owner) {
                return owner;
            }
            if (owner->massKilograms != endpoint.field->massesKilograms[point]) {
                return std::unexpected("gravity and material masses differ in kg");
            }
            if (!detail::accumulateOwnerMotion(motion, *owner, fields.extents[point],
                                               fields.momentumKilogramMetersPerSecond[point], {}, sign)) {
                return std::unexpected("unrepresentable angular momentum in kg m^2/s");
            }
            return owner;
        };
        const auto initial = measure(start, -1);
        if (!initial) {
            return failure(initial.error(), point);
        }
        const auto final = measure(end, 1);
        if (!final) {
            return failure(final.error(), point);
        }
        if (auto local = detail::recordEnergy(energy, *initial, *final, before.internalEnergyJoules[point],
                                              after.internalEnergyJoules[point], exchange);
            !local) {
            return residual(local.error(), point);
        }
        if (auto local =
                detail::recordMomentum(momentum, before, after, point, *initial, *final, exchange, durationSeconds);
            !local) {
            return residual(local.error(), point);
        }
    }

    MotionBalance result;
    const auto change = detail::finishMotionIntegral(motion);
    if (!change) {
        return failure(change.error());
    }
    result.angularMomentumResidualKilogramSquareMetersPerSecond = change->angularMomentumKilogramSquareMetersPerSecond;
    if (auto vectors = detail::checkMomentum(result, momentum, before.extents.front().cornersMeters.front());
        !vectors) {
        return residual(vectors.error());
    }
    // One fixed frame over the checked interval, including across reversals. Translation
    // couples to the S05 volume load, not to the acceleration after shared-node reactions.
    const auto translation = centerVelocity(momentum);
    if (!world::finitePosition(translation)) {
        return failure("unrepresentable center velocity in m/s");
    }
    for (std::size_t point = 0; point < work.size(); ++point) {
        const auto& owner = work[point];
        const auto carried = world::computeDotProduct(translation, owner.gravityLoadImpulseKilogramMetersPerSecond);
        if (!std::isfinite(carried)) {
            return residual("unrepresentable translational gravity work in J", point);
        }
        const double relative = owner.gravityWorkJoules - carried;
        if (!std::isfinite(relative)) {
            return residual("unrepresentable relative gravity work in J", point);
        }
        world::accumulate(energy.absoluteRelativeGravityWork, std::abs(relative));
    }
    if (auto scalar = detail::checkEnergy(result, energy, motion.kineticEnergy, start.potentialEnergyJoules,
                                          end.potentialEnergyJoules);
        !scalar) {
        return residual(scalar.error());
    }
    return result;
} catch (const std::exception& exception) {
    return std::unexpected(
        MotionError{std::format("motion balance failed: {}", exception.what()), {}, durationSeconds});
}
} // namespace derivean::simulation::motion
