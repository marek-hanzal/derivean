#pragma once
#include "gravity-interaction/schema/GravityBody.hpp"
#include "gravity-interaction/schema/GravityInteraction.hpp"
#include "gravity-interaction/schema/QuadratureNode.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include <algorithm>
#include <limits>

namespace derivean::simulation::gravity {
template <std::size_t cornerCount>
world::Vector3Double quadraturePosition(const std::array<world::Vector3Double, cornerCount>& corners,
                                        const QuadratureNode<cornerCount>& node) {
    auto position = corners.front();
    for (std::size_t index = 1; index < cornerCount; ++index) {
        position = addVectors(position,
                              scaleVector(subtractVectors(corners[index], corners.front()), node.coordinates[index]));
    }
    return position;
}

inline void accumulateInteraction(GravityInteraction& total, const GravityInteraction& term, double factor = 1.0) {
    total.energyJoules += factor * term.energyJoules;
    total.forceOnFirstNewtons = addVectors(total.forceOnFirstNewtons, scaleVector(term.forceOnFirstNewtons, factor));
    total.firstTorqueNewtonMeters =
        addVectors(total.firstTorqueNewtonMeters, scaleVector(term.firstTorqueNewtonMeters, factor));
    total.secondTorqueNewtonMeters =
        addVectors(total.secondTorqueNewtonMeters, scaleVector(term.secondTorqueNewtonMeters, factor));
}

inline void accumulateForce(GravityInteraction& total, world::Vector3Double force, world::Vector3Double firstArm,
                            world::Vector3Double secondArm) {
    total.forceOnFirstNewtons = addVectors(total.forceOnFirstNewtons, force);
    total.firstTorqueNewtonMeters = addVectors(total.firstTorqueNewtonMeters, computeCrossProduct(firstArm, force));
    total.secondTorqueNewtonMeters = addVectors(total.secondTorqueNewtonMeters, computeCrossProduct(force, secondArm));
}

inline GravityInteraction exchanged(GravityInteraction result) {
    result.forceOnFirstNewtons = scaleVector(result.forceOnFirstNewtons, -1.0);
    std::swap(result.firstTorqueNewtonMeters, result.secondTorqueNewtonMeters);
    return result;
}

inline bool resolvedNumbers(const GravityInteraction& result) {
    return std::isnormal(result.energyJoules) && result.energyJoules < 0 &&
           finitePosition(result.forceOnFirstNewtons) && finitePosition(result.firstTorqueNewtonMeters) &&
           finitePosition(result.secondTorqueNewtonMeters);
}

inline double interactionDifference(GravityInteraction coarse, const GravityInteraction& fine, const GravityBody& first,
                                    const GravityBody& second, const GravityInteraction& scale) {
    accumulateInteraction(coarse, fine, -1.0);
    const double energyChange = std::abs(coarse.energyJoules / scale.energyJoules);
    // Squaring a valid force or residual can overflow or underflow before the ratio is formed.
    const auto magnitude = [](world::Vector3Double vector) {
        return std::hypot(vector.coordinateX, vector.coordinateY, vector.coordinateZ);
    };
    const double forceScale = magnitude(scale.forceOnFirstNewtons);
    if (!std::isnormal(forceScale)) {
        return std::numeric_limits<double>::infinity();
    }
    const double forceChange = magnitude(coarse.forceOnFirstNewtons) / forceScale;
    const double firstTorqueChange = magnitude(coarse.firstTorqueNewtonMeters) / forceScale / first.radiusMeters;
    const double secondTorqueChange = magnitude(coarse.secondTorqueNewtonMeters) / forceScale / second.radiusMeters;
    return std::max({energyChange, forceChange, firstTorqueChange, secondTorqueChange});
}

// Per interaction, relative to |energy|, |force| and |force| times each body's radius.
inline constexpr double integrationTolerance = 1.0e-4;
} // namespace derivean::simulation::gravity
