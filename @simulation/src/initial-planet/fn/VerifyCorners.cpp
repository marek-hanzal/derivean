#include "initial-planet/fn/VerifyCorners.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <cmath>
#include <format>

namespace derivean::simulation::initialPlanet {
std::expected<hydrostatic::CornerResidual, std::string> verifyCorners(
    std::span<const motion::CornerVectors> accelerationMetersPerSecondSquared,
    std::span<const motion::CornerVectors> gravityMetersPerSecondSquared,
    std::span<const hydrostatic::balance::OccupiedShell> shells, double maximumRelativeForceResidual) {
    const auto count = accelerationMetersPerSecondSquared.size();
    if (count != gravityMetersPerSecondSquared.size() || shells.size() < 2 || shells[1].firstPoint == 0 ||
        shells[1].firstPoint >= count || !(maximumRelativeForceResidual > 0 && maximumRelativeForceResidual < 1)) {
        return std::unexpected("Incomplete S07 corner accelerations, shell map or invalid force limit");
    }
    const auto& surface = shells.back();
    if (!(surface.outerRadiusMeters > 0 && std::isfinite(surface.outerRadiusMeters))) {
        return std::unexpected("S07 requires a positive finite occupied radius");
    }
    const double surfaceGravity = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared *
                                  surface.enclosedMassKilograms / surface.outerRadiusMeters / surface.outerRadiusMeters;
    if (!(surfaceGravity > 0 && std::isfinite(surfaceGravity))) {
        return std::unexpected("S07 requires a finite surface gravity scale");
    }
    hydrostatic::CornerResidual result;
    for (std::size_t point = 0; point < count; ++point) {
        const auto& corners = accelerationMetersPerSecondSquared[point];
        for (std::size_t corner = 0; corner < corners.size(); ++corner) {
            // The one central node has zero gravity in the spherical solution. Use the same GM/R²
            // as the S06 acceleration norm there. Every other node must resolve its own gravity.
            const bool center = point < shells[1].firstPoint && corner == 0;
            const double weight = computeVectorLength(gravityMetersPerSecondSquared[point][corner]);
            const double scale = center ? surfaceGravity : weight;
            const double magnitude = computeVectorLength(corners[corner]);
            if (!(scale > 0 && std::isfinite(weight) && std::isfinite(magnitude / scale))) {
                return std::unexpected(
                    std::format("Unresolved S07 acceleration {} m/s² or gravity {} m/s² at point {} corner {}",
                                magnitude, weight, point, corner));
            }
            const double relative = magnitude / scale;
            if (relative > result.maximumRelativeResidual) {
                result.maximumRelativeResidual = relative;
                result.worstPoint = point;
                result.worstCorner = corner;
            }
            result.maximumAccelerationMetersPerSecondSquared =
                std::max(result.maximumAccelerationMetersPerSecondSquared, magnitude);
        }
    }
    if (result.maximumRelativeResidual > maximumRelativeForceResidual) {
        return std::unexpected(std::format(
            "S07 relative corner residual {} exceeds {} at point {} corner {}, maximum acceleration {} m/s²",
            result.maximumRelativeResidual, maximumRelativeForceResidual, result.worstPoint, result.worstCorner,
            result.maximumAccelerationMetersPerSecondSquared));
    }
    return result;
}
} // namespace derivean::simulation::initialPlanet
