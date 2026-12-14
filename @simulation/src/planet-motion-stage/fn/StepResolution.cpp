#include "planet-motion-stage/fn/StepResolution.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include <algorithm>
#include <format>
#include <limits>
#include <numeric>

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

double volumeRate(const MotionStage& stage, std::size_t point) {
    const auto planes = volumePlanes(stage.matter->fields->extents[point]);
    const auto& velocity = stage.mesh.velocities[point];
    double rate = 0;
    for (std::size_t corner = 1; corner < 4; ++corner) {
        rate += computeDotProduct(planes[corner].inward, subtractVectors(velocity[corner], velocity.front()));
    }
    return rate / 6;
}

// Estimate a return stroke before its work cancels the opposite stroke. Linear interpolation of
// the endpoint volume rates gives a triangular area on either side of the zero.
double reversalError(const MotionStage& start, const MotionStage& end, std::size_t point, double seconds) {
    const double initial = volumeRate(start, point);
    const double final = volumeRate(end, point);
    if (!std::isfinite(initial) || !std::isfinite(final)) {
        return std::numeric_limits<double>::infinity();
    }
    if (initial == 0 || final == 0 || (initial < 0) == (final < 0)) {
        return 0;
    }
    const auto& nearest = std::abs(initial) < std::abs(final) ? start : end;
    const double smaller = std::min(std::abs(initial), std::abs(final));
    const double excursion = 0.5 * seconds * smaller * (smaller / std::abs(final - initial));
    const double volume = materialVolumeCubicMeters(nearest.matter->fields->extents[point]);
    const double speed = nearest.material.soundSpeedMetersPerSecond[point];
    const double density = nearest.gravity.mechanics.field->massesKilograms[point] / volume;
    const double pressure = nearest.material.states[point].pressurePascals;
    // At fixed entropy the fractional volume excursion changes pressure by about rho c² |dV|/V.
    const double sensitivity = pressure > 0 ? std::max(1.0, density * speed * speed / pressure) : 1;
    return sensitivity * (excursion / volume);
}

double tripleProduct(world::Vector3Double first, world::Vector3Double second, world::Vector3Double third) {
    return computeDotProduct(first, orientedAreaVector(second, third));
}

// Replace one edge column at a time. Form edge increments from the stored displacements first,
// since two large, separately rounded volume determinants can differ by only a few spacings.
double volumeChange(const world::MaterialVolume& initial, const world::MaterialVolume& final,
                    const CornerVectors& displacement) {
    const auto edge = [](const auto& vertices, std::size_t corner) {
        return subtractVectors(vertices[corner], vertices.front());
    };
    const auto& before = initial.cornersMeters;
    const auto& after = final.cornersMeters;
    const double orientation = tripleProduct(edge(before, 1), edge(before, 2), edge(before, 3));
    const double change = tripleProduct(edge(displacement, 1), edge(before, 2), edge(before, 3)) +
                          tripleProduct(edge(after, 1), edge(displacement, 2), edge(before, 3)) +
                          tripleProduct(edge(after, 1), edge(after, 2), edge(displacement, 3));
    return std::copysign(1., orientation) * change / 6;
}

double storageResolution(world::Vector3Double endpoint, world::Vector3Double normal) {
    double allowance = 0;
    for (const auto axis :
         {&world::Vector3Double::coordinateX, &world::Vector3Double::coordinateY, &world::Vector3Double::coordinateZ}) {
        const double magnitude = std::abs(endpoint.*axis);
        const double larger = std::nextafter(magnitude, std::numeric_limits<double>::infinity());
        allowance += std::abs(normal.*axis) * (larger - magnitude) * 0.5;
    }
    return allowance;
}

std::expected<double, MotionError> pressureError(const MotionStage& start, const MotionStage& middle,
                                                 const MotionStage& end, std::size_t point, double seconds,
                                                 double spatialRate, double work) {
    const auto& volume = start.matter->fields->extents[point];
    const auto& nextVolume = end.matter->fields->extents[point];
    const auto planes = volumePlanes(middle.matter->fields->extents[point]);
    CornerVectors displacement;
    double swept = 0;
    double resolution = 0;
    for (std::size_t corner = 0; corner < 4; ++corner) {
        const auto endpoint = nextVolume.cornersMeters[corner];
        displacement[corner] = subtractVectors(endpoint, volume.cornersMeters[corner]);
        const auto relative = subtractVectors(displacement[corner], displacement.front());
        swept += computeDotProduct(planes[corner].inward, relative) / 6;
        resolution += storageResolution(endpoint, planes[corner].inward) / 6;
    }
    const double change = volumeChange(volume, nextVolume, displacement);
    const double pressure = middle.material.states[point].pressurePascals;
    const double geometricWork = -pressure * change;
    if (!std::isfinite(geometricWork) || !std::isfinite(work) || !std::isfinite(resolution) || !std::isfinite(swept) ||
        !std::isfinite(pressure * resolution)) {
        return std::numeric_limits<double>::infinity();
    }
    const double error = std::abs(change - swept);
    if (pressure == 0) {
        return work == 0 ? error / materialVolumeCubicMeters(volume) : std::numeric_limits<double>::infinity();
    }
    const double reversal = reversalError(start, end, point, seconds);
    if ((change < 0) != (work > 0) || (change > 0) != (work < 0)) {
        // A genuine turn can hide large compression and expansion in one trial. Retry it.
        // On a single stroke below coordinate resolution, shortening loses still more motion.
        if (reversal == 0 && std::abs(change) <= resolution && std::abs(work) <= pressure * resolution) {
            return std::unexpected(MotionError{
                std::format("Pressure work {} J conflicts with volume change {} m^3 at {} Pa below coordinate "
                            "resolution {} m^3",
                            work, change, pressure, resolution),
                point, seconds});
        }
        return std::numeric_limits<double>::infinity();
    }
    if (change == 0) {
        return reversal;
    }
    // Only the projection of the coordinate spacing can excuse a difference between the
    // compatible work (kinetic identity) and the work of the actually stored displacements.
    if (geometricWork == 0) {
        return std::numeric_limits<double>::infinity();
    }
    const double mismatch = std::max(0., std::abs(work + pressure * swept) - pressure * resolution);
    const double mean =
        std::midpoint(start.material.states[point].pressurePascals, end.material.states[point].pressurePascals);
    // Compare the predicted pressure to the endpoint trapezoid in volume. Allocate its
    // relative budget over one inverse acoustic frequency. See docs/motion-work.md.
    const double acousticRate = std::sqrt(20.) * start.material.soundSpeedMetersPerSecond[point] * spatialRate;
    const double fraction = acousticRate > 0 ? std::min(1., seconds * acousticRate) : 1.;
    const double quadrature = std::abs(pressure - mean) / pressure;
    return std::max({reversal, error / std::abs(change), mismatch / std::abs(geometricWork), quadrature / fraction});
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

std::expected<LocatedValue, MotionError> motionError(const MotionStage& start, const MotionStage& middle,
                                                     const MotionStage& end, double durationSeconds,
                                                     std::span<const MotionWork> work) {
    if (work.size() != start.mesh.nodes.size()) {
        return std::unexpected(MotionError{"Missing local pressure work", {}, durationSeconds});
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
        auto workError =
            pressureError(start, middle, end, point, durationSeconds, spatialRate, work[point].pressureWorkJoules);
        if (!workError) {
            return std::unexpected(std::move(workError.error()));
        }
        if (!std::isfinite(relative) || !std::isfinite(*workError)) {
            return LocatedValue{std::numeric_limits<double>::infinity(), point};
        }
        relative = std::max(relative, *workError);
        if (relative > worst.first) {
            worst = {relative, point};
        }
    }
    return worst;
}
} // namespace derivean::simulation::motion
