#include "planet-motion-stage/fn/StepResolution.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include <algorithm>
#include <limits>

namespace derivean::simulation::motion {
namespace {
double inverseLength(const world::MaterialVolume& volume) {
    double squaredArea = 0;
    for (const auto& plane : volumePlanes(volume)) {
        squaredArea += computeVectorLengthSquared(plane.inward);
    }
    return std::sqrt(squaredArea) / (6 * materialVolumeCubicMeters(volume));
}

double variation(const CornerVectors& values) {
    double maximum = 0;
    for (std::size_t first = 0; first < 4; ++first) {
        for (std::size_t second = first + 1; second < 4; ++second) {
            maximum = std::max(maximum, computeVectorLength(subtractVectors(values[first], values[second])));
        }
    }
    return maximum;
}
} // namespace

LocatedValue stableDuration(const MotionStage& stage) {
    LocatedValue limit{std::numeric_limits<double>::infinity(), 0};
    for (std::size_t point = 0; point < stage.mesh.nodes.size(); ++point) {
        const double spatialRate = inverseLength(stage.matter->fields->extents[point]);
        const double acousticRate = stage.material.soundSpeedMetersPerSecond[point] * spatialRate;
        const double deformationRate = variation(stage.mesh.velocities[point]) * spatialRate;
        const double accelerationRate = variation(stage.forces.accelerationMetersPerSecondSquared[point]) * spatialRate;
        // P1 pressure eigenfrequency <= sqrt(20) c ||grad N||. Also bound relative swept deformation.
        const double frequency = std::max({3 * acousticRate, 10 * deformationRate, std::sqrt(5 * accelerationRate)});
        if (!std::isfinite(frequency)) {
            return {0, point};
        }
        if (frequency > 0 && 1 / frequency < limit.first) {
            limit = {1 / frequency, point};
        }
    }
    return limit;
}

LocatedValue motionError(const MotionStage& start, const MotionStage& middle, const MotionStage& end,
                         double durationSeconds, std::span<const MotionWork> work) {
    if (work.size() != start.mesh.nodes.size()) {
        return {std::numeric_limits<double>::infinity(), work.size()};
    }
    LocatedValue worst{};
    for (std::size_t point = 0; point < start.mesh.nodes.size(); ++point) {
        const auto& volume = start.matter->fields->extents[point];
        const double spatialRate = inverseLength(volume);
        const double soundSpeed = start.material.soundSpeedMetersPerSecond[point];
        const double signal = std::max(soundSpeed, variation(start.mesh.velocities[point]));
        const double velocityScale = std::max(signal, 1 / (durationSeconds * spatialRate));
        double relative = 0;
        for (std::size_t corner = 0; corner < 4; ++corner) {
            const auto first = start.forces.accelerationMetersPerSecondSquared[point][corner];
            const auto center = middle.forces.accelerationMetersPerSecondSquared[point][corner];
            const auto last = end.forces.accelerationMetersPerSecondSquared[point][corner];
            const auto trapezoid = scaleVector(addVectors(first, last), 0.5);
            // Difference between the midpoint impulse and the endpoint trapezoid, and position jerk.
            const double impulse = computeVectorLength(subtractVectors(center, trapezoid)) * durationSeconds;
            const double position =
                computeVectorLength(subtractVectors(last, first)) * durationSeconds * durationSeconds / 12;
            relative = std::max({relative, impulse / velocityScale, position * spatialRate});
        }
        // Compare the compatible swept volume against the actual cubic determinant change.
        const auto& halfVolume = middle.matter->fields->extents[point];
        const auto& nextVolume = end.matter->fields->extents[point];
        const auto planes = volumePlanes(halfVolume);
        double swept = 0;
        for (std::size_t corner = 0; corner < 4; ++corner) {
            const auto delta = subtractVectors(nextVolume.cornersMeters[corner], volume.cornersMeters[corner]);
            swept += computeDotProduct(planes[corner].inward, delta) / 6;
        }
        const double initial = materialVolumeCubicMeters(volume);
        const double change = materialVolumeCubicMeters(nextVolume) - initial;
        relative = std::max(relative, std::abs(change - swept) / initial);
        // A rounded drift can lose motion even when the velocity work balances kinetic energy.
        // Compare each receipt with the volume actually stored, before cancellation across owners.
        const double geometricWork = -middle.material.states[point].pressurePascals * change;
        const double compatibleWork = work[point].pressureWorkJoules;
        if (!std::isfinite(geometricWork) || !std::isfinite(compatibleWork) ||
            (geometricWork > 0) != (compatibleWork > 0) || (geometricWork < 0) != (compatibleWork < 0)) {
            return {std::numeric_limits<double>::infinity(), point};
        }
        if (geometricWork != 0) {
            relative = std::max(relative, std::abs((compatibleWork - geometricWork) / geometricWork));
        }
        if (!std::isfinite(relative)) {
            return {std::numeric_limits<double>::infinity(), point};
        }
        if (relative > worst.first) {
            worst = {relative, point};
        }
    }
    return worst;
}
} // namespace derivean::simulation::motion
