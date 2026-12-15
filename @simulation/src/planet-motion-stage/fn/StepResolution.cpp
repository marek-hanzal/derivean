#include "planet-motion-stage/fn/StepResolution.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "world-time/fn/ExactSum.hpp"
#include <algorithm>
#include <format>
#include <limits>
#include <numeric>
#include <optional>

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
std::pair<double, double> reversalError(const MotionStage& start, const MotionStage& end, std::size_t point,
                                        double seconds) {
    const double initial = volumeRate(start, point);
    const double final = volumeRate(end, point);
    if (!std::isfinite(initial) || !std::isfinite(final)) {
        return {std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity()};
    }
    if (initial == 0 || final == 0 || (initial < 0) == (final < 0)) {
        return {};
    }
    const auto& nearest = std::abs(initial) < std::abs(final) ? start : end;
    const double smaller = std::min(std::abs(initial), std::abs(final));
    const auto stroke = [=](double rate) {
        return 0.5 * seconds * rate * (rate / std::abs(final - initial));
    };
    const double volume = materialVolumeCubicMeters(nearest.matter->fields->extents[point]);
    const double speed = nearest.material.soundSpeedMetersPerSecond[point];
    const double density = nearest.gravity.mechanics.field->massesKilograms[point] / volume;
    const double pressure = nearest.material.states[point].pressurePascals;
    // At fixed entropy the fractional volume excursion changes pressure by about rho c² |dV|/V.
    const double sensitivity = pressure > 0 ? std::max(1.0, density * speed * speed / pressure) : 1;
    // Only the first stroke is reachable from the starting geometry by shortening the trial.
    return {sensitivity * (stroke(smaller) / volume), stroke(initial)};
}

double tripleProduct(world::Vector3Double first, world::Vector3Double second, world::Vector3Double third) {
    return computeDotProduct(first, orientedAreaVector(second, third));
}

// Replace one edge column at a time. Form edge increments from the stored displacements first,
// since two large, separately rounded volume determinants can differ by only a few spacings.
double volumeChange(const world::MaterialVolume& initial, const world::MaterialVolume& final,
                    const CornerVectors& increments) {
    const auto edge = [](const auto& vertices, std::size_t corner) {
        return subtractVectors(vertices[corner], vertices.front());
    };
    const auto& before = initial.cornersMeters;
    const auto& after = final.cornersMeters;
    const double orientation = tripleProduct(edge(before, 1), edge(before, 2), edge(before, 3));
    const double change = tripleProduct(increments[1], edge(before, 2), edge(before, 3)) +
                          tripleProduct(edge(after, 1), increments[2], edge(before, 3)) +
                          tripleProduct(edge(after, 1), edge(after, 2), increments[3]);
    return std::copysign(1., orientation) * change / 6;
}

std::expected<double, MotionError> pressureError(const MotionStage& start, const MotionStage& middle,
                                                 const MotionStage& end, std::size_t point, double seconds,
                                                 double spatialRate, double work, double maximumRelativeError) {
    const auto& volume = start.matter->fields->extents[point];
    const auto& nextVolume = end.matter->fields->extents[point];
    using world::Vector3Double;
    const auto planes = volumePlanes(middle.matter->fields->extents[point]);
    // The projected spacing for a rigid translation also depends on the rounded endpoint faces.
    const auto firstPlanes = work == 0 ? volumePlanes(volume) : planes;
    const auto lastPlanes = work == 0 ? volumePlanes(nextVolume) : planes;
    CornerVectors increments{};
    double resolution = 0;
    double turnResolution = std::numeric_limits<double>::infinity();
    for (const auto axis : {&Vector3Double::coordinateX, &Vector3Double::coordinateY, &Vector3Double::coordinateZ}) {
        // Subtract the common displacement before rounding its small differences. TwoSum
        // retains the low part even when the translation carries corners through zero.
        const auto [base, remainder] =
            world::exactSum(nextVolume.cornersMeters.front().*axis, -(volume.cornersMeters.front().*axis));
        for (std::size_t corner = 0; corner < 4; ++corner) {
            const double endpoint = nextVolume.cornersMeters[corner].*axis;
            const auto [shift, residual] = world::exactSum(endpoint, -(volume.cornersMeters[corner].*axis));
            increments[corner].*axis = (shift - base) + (residual - remainder);
            const double normal =
                std::max({std::abs(planes[corner].inward.*axis), std::abs(firstPlanes[corner].inward.*axis),
                          std::abs(lastPlanes[corner].inward.*axis)});
            if (normal == 0 || (shift == 0 && start.mesh.velocities[point][corner].*axis == 0 &&
                                end.mesh.velocities[point][corner].*axis == 0)) {
                continue;
            }
            const double magnitude = std::abs(endpoint);
            const double larger = std::nextafter(magnitude, std::numeric_limits<double>::infinity());
            const double projected = normal * (larger - magnitude) / 12;
            resolution += projected;
            turnResolution = std::min(turnResolution, projected);
        }
    }
    double swept = 0;
    for (std::size_t corner = 1; corner < 4; ++corner) {
        swept += computeDotProduct(planes[corner].inward, increments[corner]) / 6;
    }
    const double change = volumeChange(volume, nextVolume, increments);
    const double pressure = middle.material.states[point].pressurePascals;
    const double geometricWork = -pressure * change;
    if (!std::isfinite(geometricWork) || !std::isfinite(work) || !std::isfinite(resolution) || !std::isfinite(swept) ||
        !std::isfinite(pressure * resolution)) {
        return std::numeric_limits<double>::infinity();
    }
    const double error = std::abs(change - swept);
    const auto [reversal, firstStroke] = reversalError(start, end, point, seconds);
    const double initialPressure = start.material.states[point].pressurePascals;
    const double finalPressure = end.material.states[point].pressurePascals;
    if (pressure == 0) {
        if (work != 0 || initialPressure > 0 || finalPressure > 0) {
            return std::numeric_limits<double>::infinity();
        }
        return std::max(reversal, error / materialVolumeCubicMeters(volume));
    }
    // Accept zero work only if neither estimate resolves a volume change.
    if (work == 0) {
        const bool unresolved = std::abs(change) <= resolution && std::abs(swept) <= resolution;
        return unresolved ? reversal : std::numeric_limits<double>::infinity();
    }
    const double discrepancy = std::abs(work + pressure * swept);
    const bool unresolved = std::abs(change) <= resolution || std::abs(work) <= pressure * resolution;
    const bool inaccurate = unresolved && discrepancy > maximumRelativeError * std::abs(geometricWork);
    if (change == 0 || (change < 0) != (work > 0) || inaccurate) {
        if (firstStroke <= turnResolution && std::abs(change) <= resolution &&
            std::abs(work) <= pressure * resolution) {
            return std::unexpected(MotionError{
                .reason =
                    std::format("Pressure work {} J conflicts with volume change {} m^3 at {} Pa below coordinate "
                                "resolution {} m^3",
                                work, change, pressure, resolution),
                .point = point,
                .elapsedSeconds = seconds,
                .coordinateLimit = true});
        }
        return std::numeric_limits<double>::infinity();
    }
    if (geometricWork == 0) {
        return std::numeric_limits<double>::infinity();
    }
    const double mismatch = unresolved ? discrepancy : std::max(0., discrepancy - pressure * resolution);
    // Compare the predicted pressure to the endpoint trapezoid in volume. Allocate its
    // relative budget over one inverse acoustic frequency. See docs/motion-work.md.
    const double acousticRate = std::sqrt(20.) * start.material.soundSpeedMetersPerSecond[point] * spatialRate;
    const double fraction = acousticRate > 0 ? std::min(1., seconds * acousticRate) : 1.;
    const double mean = std::midpoint(initialPressure, finalPressure);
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
                                                     std::span<const MotionWork> work, double maximumRelativeError) {
    if (work.size() != start.mesh.nodes.size()) {
        return std::unexpected(MotionError{"Missing local pressure work", {}, durationSeconds});
    }
    LocatedValue worst{};
    std::optional<MotionError> coordinateLimit;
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
        auto workError = pressureError(start, middle, end, point, durationSeconds, spatialRate,
                                       work[point].pressureWorkJoules, maximumRelativeError);
        if (!workError && !coordinateLimit) {
            coordinateLimit.emplace(std::move(workError.error()));
        }
        if (!std::isfinite(relative) || (workError && !std::isfinite(*workError))) {
            return LocatedValue{std::numeric_limits<double>::infinity(), point};
        }
        relative = std::max(relative, workError.value_or(0.));
        if (relative > worst.first) {
            worst = {relative, point};
        }
    }
    if (worst.first <= maximumRelativeError) {
        if (const auto point = unresolvedPressureChange(start, middle, end, durationSeconds, maximumRelativeError)) {
            return LocatedValue{std::numeric_limits<double>::infinity(), *point};
        }
    }
    // Every owner shares the step. Resolve a retryable discrepancy before reporting the
    // first coordinate limit on an otherwise accurate trajectory.
    if (coordinateLimit && worst.first <= maximumRelativeError) {
        return std::unexpected(std::move(*coordinateLimit));
    }
    return worst;
}
} // namespace derivean::simulation::motion
