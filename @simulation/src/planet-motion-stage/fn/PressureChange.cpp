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
    const auto& components = start.mesh.components;
    std::vector<bool> smooth(components.size(), true);
    for (const auto* stage : {&start, &middle, &end}) {
        for (const auto point : stage->forces.reactionPoints) {
            smooth[components[point]] = false;
        }
    }
    // Changing a shared face invalidates that connected body's acceleration comparison.
    // Neighbours stay comparable when the unrelated nodes of another body are renumbered.
    for (std::size_t point = 0; point < components.size(); ++point) {
        if (start.mesh.neighbors[point] != middle.mesh.neighbors[point] ||
            start.mesh.neighbors[point] != end.mesh.neighbors[point]) {
            smooth[components[point]] = false;
        }
    }
    std::vector<LocatedValue> largest(components.size());
    std::vector<double> maximumChange(components.size());
    for (std::size_t point = 0; point < components.size(); ++point) {
        const auto component = components[point];
        if (!smooth[component]) {
            continue;
        }
        const double change = end.material.states[point].pressurePascals - start.material.states[point].pressurePascals;
        maximumChange[component] = std::max(maximumChange[component], std::abs(change));
        const double difference = pressureDifference(start, middle, end, point, seconds);
        if (!std::isfinite(difference)) {
            return point;
        }
        if (difference > largest[component].first) {
            largest[component] = {difference, point};
        }
    }
    // Estimate the effect of halving this time step. The pressure increment gets one fewer
    // significant digit than the pressure work integral (docs/motion-reference.md).
    // Two independent S04 pressure recoveries each allow 0.05 Pa.
    constexpr double resolutionPascals = 2 * 0.05;
    for (std::size_t component = 0; component < largest.size(); ++component) {
        if (largest[component].first > (10 * maximumRelativeError) * maximumChange[component] + resolutionPascals) {
            return largest[component].second;
        }
    }
    return {};
}
} // namespace derivean::simulation::motion
