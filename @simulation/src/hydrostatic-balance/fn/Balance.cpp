#include "hydrostatic-balance/fn/Balance.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "gravity/fn/Gravity.hpp"
#include "hydrostatic-balance/fn/PressureForces.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <format>
#include <stdexcept>

namespace derivean::simulation::hydrostatic {
namespace {
double sphericalAcceleration(const balance::OccupiedShell& shell) {
    return gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared * shell.enclosedMassKilograms /
           shell.outerRadiusMeters / shell.outerRadiusMeters;
}

// Compare point readings at the same positions. Neither the sphere nor these probes supplies a body force.
std::expected<void, BalanceError> compareField(BalanceDiagnostics& diagnostics, const gravity::GravityView& field,
                                               std::span<const balance::OccupiedShell> shells) {
    const auto center = gravityAt(field, {});
    if (!center) {
        return std::unexpected(BalanceError{center.error()});
    }
    diagnostics.maximumFieldDifferenceMetersPerSecondSquared =
        computeVectorLength(center->accelerationMetersPerSecondSquared);
    diagnostics.equivalentRadiusMeters = shells.back().outerRadiusMeters;
    for (const auto& shell : shells) {
        const double strength = sphericalAcceleration(shell);
        for (const auto surface : {shell.closestSurfaceMeters, shell.farthestSurfaceMeters}) {
            const double radius = computeVectorLength(surface);
            if (!(radius > 0) || !std::isfinite(radius)) {
                return std::unexpected(BalanceError{"invalid shell radius", shell.firstPoint});
            }
            const auto outward = scaleVector(surface, 1 / radius);
            const auto sample = gravityAt(field, scaleVector(outward, shell.outerRadiusMeters));
            if (!sample) {
                return std::unexpected(BalanceError{sample.error(), shell.firstPoint});
            }
            const auto difference =
                addVectors(sample->accelerationMetersPerSecondSquared, scaleVector(outward, strength));
            const double error = computeVectorLength(difference);
            if (!(strength > 0) || !std::isfinite(error)) {
                return std::unexpected(BalanceError{"unresolved gravity comparison", shell.firstPoint});
            }
            diagnostics.maximumRelativeRadiusError =
                std::max(diagnostics.maximumRelativeRadiusError, std::abs(radius / shell.outerRadiusMeters - 1));
            diagnostics.maximumFieldDifferenceMetersPerSecondSquared =
                std::max(diagnostics.maximumFieldDifferenceMetersPerSecondSquared, error);
        }
    }
    return {};
}

} // namespace

std::expected<BalanceDiagnostics, BalanceError> balance::measureForces(
    const gravity::GravityView& field, std::span<const world::Vector3Double> gravityForcesNewtons,
    std::span<const world::Vector3Double> pressureForcesNewtons, std::span<const OccupiedShell> shells,
    double maximumRelativeForceResidual) {
    if (!field || shells.empty() || gravityForcesNewtons.empty() ||
        gravityForcesNewtons.size() != field->massesKilograms.size() ||
        pressureForcesNewtons.size() != gravityForcesNewtons.size()) {
        return std::unexpected(BalanceError{"incomplete hydrostatic loads"});
    }
    if (!(maximumRelativeForceResidual > 0 && maximumRelativeForceResidual < 1)) {
        return std::unexpected(BalanceError{"relative force tolerance must be between zero and one"});
    }
    BalanceDiagnostics diagnostics;
    world::CompensatedSum squaredResidual;
    for (std::size_t point = 0; point < gravityForcesNewtons.size(); ++point) {
        const auto gravityForce = gravityForcesNewtons[point];
        const auto pressureForce = pressureForcesNewtons[point];
        const double weight = computeVectorLength(gravityForce);
        const double thrust = computeVectorLength(pressureForce);
        // Every tetrahedron has a centroid away from the origin. A zero load has no testable direction.
        if (!(weight > 0 && thrust > 0 && std::isfinite(weight) && std::isfinite(thrust))) {
            return std::unexpected(BalanceError{"unresolved gravitational or pressure force in newtons", point});
        }
        const auto outward = scaleVector(gravityForce, -1 / weight);
        const auto direction = scaleVector(pressureForce, 1 / thrust);
        const double angle = std::atan2(computeVectorLength(computeCrossProduct(outward, direction)),
                                        computeDotProduct(outward, direction));
        const double residual = computeVectorLength(addVectors(gravityForce, pressureForce));
        const double relative = residual / weight;
        const double acceleration = residual / field->massesKilograms[point];
        if (!std::isfinite(relative) || !std::isfinite(acceleration) || !std::isfinite(angle)) {
            return std::unexpected(BalanceError{"unrepresentable force residual", point});
        }
        if (relative > diagnostics.maximumRelativeForceResidual) {
            diagnostics.maximumRelativeForceResidual = relative;
            diagnostics.worstPoint = point;
        }
        diagnostics.maximumRelativeForceMagnitudeError =
            std::max(diagnostics.maximumRelativeForceMagnitudeError, std::abs(thrust / weight - 1));
        diagnostics.maximumDirectionErrorRadians = std::max(diagnostics.maximumDirectionErrorRadians, angle);
        diagnostics.maximumResidualMetersPerSecondSquared =
            std::max(diagnostics.maximumResidualMetersPerSecondSquared, acceleration);
        accumulate(squaredResidual, residual * acceleration);
    }
    diagnostics.relativeRootMeanSquareResidual =
        std::sqrt(combined(squaredResidual) / shells.back().enclosedMassKilograms) /
        sphericalAcceleration(shells.back());
    if (!std::isfinite(diagnostics.relativeRootMeanSquareResidual)) {
        return std::unexpected(BalanceError{"unrepresentable mass-weighted residual"});
    }
    if (auto comparison = compareField(diagnostics, field, shells); !comparison) {
        return std::unexpected(comparison.error());
    }
    if (diagnostics.maximumRelativeForceResidual > maximumRelativeForceResidual) {
        return std::unexpected(BalanceError{std::format("relative force residual {} exceeds {} at point {}",
                                                        diagnostics.maximumRelativeForceResidual,
                                                        maximumRelativeForceResidual, diagnostics.worstPoint),
                                            diagnostics.worstPoint, diagnostics});
    }
    return diagnostics;
}

std::expected<HydrostaticBalance, BalanceError> assessHydrostaticBalance(
    const std::shared_ptr<const world::MaterialFields>& fields, std::span<const std::size_t> layerByPoint,
    std::span<const double> recoveredPressurePascals, double maximumRelativeForceResidual,
    std::stop_token cancellation) try {
    if (!fields || layerByPoint.empty() || layerByPoint.size() != fields->extents.size() ||
        recoveredPressurePascals.size() != layerByPoint.size()) {
        return std::unexpected(BalanceError{"missing or inconsistent hydrostatic point columns"});
    }
    if (world::hasMaterialFieldGradients(*fields)) {
        return std::unexpected(BalanceError{"hydrostatic balance requires homogeneous matter at rest"});
    }
    if (!(maximumRelativeForceResidual > 0 && maximumRelativeForceResidual < 1)) {
        return std::unexpected(BalanceError{"relative force tolerance must be between zero and one"});
    }
    for (std::size_t point = 0; point < recoveredPressurePascals.size(); ++point) {
        if (!(recoveredPressurePascals[point] > 0) || !std::isfinite(recoveredPressurePascals[point])) {
            return std::unexpected(BalanceError{"invalid recovered pressure in pascals", point});
        }
    }
    const auto field = gravity::assembleGravityField(fields);
    if (!field) {
        return std::unexpected(BalanceError{field.error()});
    }
    const auto shells = balance::measureShells(**field, layerByPoint);
    if (!shells) {
        return std::unexpected(shells.error());
    }
    auto forces = balance::pressureForces(**field, *shells, recoveredPressurePascals);
    if (!forces) {
        return std::unexpected(forces.error());
    }
    auto mechanics = gravityMechanicsWithDiagnostics(*field, cancellation);
    if (!mechanics) {
        const auto& error = mechanics.error();
        return std::unexpected(BalanceError{error.reason, error.point, {}, error.otherPoint});
    }
    std::vector<world::Vector3Double> gravityForcesNewtons;
    gravityForcesNewtons.reserve(mechanics->volumes.size());
    for (const auto& volume : mechanics->volumes) {
        gravityForcesNewtons.push_back(volume.forceNewtons);
    }
    const auto diagnostics =
        balance::measureForces(*field, gravityForcesNewtons, *forces, *shells, maximumRelativeForceResidual);
    if (!diagnostics) {
        return std::unexpected(diagnostics.error());
    }
    return HydrostaticBalance{std::move(*mechanics), std::move(*forces), std::move(gravityForcesNewtons), *diagnostics};
} catch (const std::bad_alloc&) {
    return std::unexpected(BalanceError{"hydrostatic balance allocation failed"});
} catch (const std::length_error&) {
    return std::unexpected(BalanceError{"hydrostatic balance storage capacity exceeded"});
}
} // namespace derivean::simulation::hydrostatic
