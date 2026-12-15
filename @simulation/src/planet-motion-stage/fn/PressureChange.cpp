#include "material-geometry/fn/VolumeGeometry.hpp"
#include "planet-motion-stage/fn/StepResolution.hpp"
#include <algorithm>

namespace derivean::simulation::motion {
namespace {
double pressureDifference(const MotionStage& start, const MotionStage& middle, const MotionStage& end,
                          std::size_t point, double seconds) {
    const auto& volume = start.matter->fields->extents[point];
    const auto planes = volumePlanes(volume);
    double flux = 0;
    for (std::size_t corner = 1; corner < 4; ++corner) {
        const auto relative = [&](const MotionStage& stage) {
            const auto& acceleration = stage.forces.accelerationMetersPerSecondSquared[point];
            return subtractVectors(acceleration[corner], acceleration.front());
        };
        const auto initial = relative(start);
        const auto finalChange = subtractVectors(relative(end), initial);
        const auto midpointChange = subtractVectors(relative(middle), initial);
        const auto difference = subtractVectors(finalChange, scaleVector(midpointChange, 4));
        flux += computeDotProduct(planes[corner].inward, difference);
    }
    const double cubicMeters = materialVolumeCubicMeters(volume);
    const double density = start.gravity.mechanics.field->massesKilograms[point] / cubicMeters;
    const double speed = start.material.soundSpeedMetersPerSecond[point];
    // Linearizing two half steps about the same initial geometry gives a displacement
    // difference of h² (3a₀ − 4aₘ + a₁)/16. See docs/motion-reference.md.
    const double strain = (seconds * seconds / 16) * std::abs(flux / (6 * cubicMeters));
    return density * speed * speed * strain;
}
} // namespace

std::optional<std::size_t> unresolvedPressureChange(const MotionStage& start, const MotionStage& middle,
                                                    const MotionStage& end, double seconds,
                                                    double maximumRelativeError) {
    // Separate patches can acquire a unilateral reaction, even with zero initial normal speed.
    // The smooth estimate requires a single connected mesh and unchanged corner correspondence.
    const auto& components = start.mesh.components;
    if (std::ranges::any_of(components,
                            [&](auto component) {
                                return component != components.front();
                            }) ||
        start.mesh.nodes != middle.mesh.nodes || start.mesh.nodes != end.mesh.nodes) {
        return {};
    }
    LocatedValue largest{};
    double maximumChange = 0;
    for (std::size_t point = 0; point < start.mesh.nodes.size(); ++point) {
        const double change = end.material.states[point].pressurePascals - start.material.states[point].pressurePascals;
        maximumChange = std::max(maximumChange, std::abs(change));
        const double difference = pressureDifference(start, middle, end, point, seconds);
        if (!std::isfinite(difference)) {
            return point;
        }
        if (difference > largest.first) {
            largest = {difference, point};
        }
    }
    // Two S04 recoveries each allow 0.05 Pa. Resolve the increment to ten times the
    // relative work tolerance, comparing directly in Pa even around a pressure reversal.
    constexpr double resolutionPascals = 2 * 0.05;
    if (largest.first > (10 * maximumRelativeError) * maximumChange + resolutionPascals) {
        return largest.second;
    }
    return {};
}
} // namespace derivean::simulation::motion
