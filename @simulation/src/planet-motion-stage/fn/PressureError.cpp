#include "planet-motion-stage/fn/PressureError.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "world-time/fn/ExactSum.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <limits>
#include <numeric>
#include <utility>

namespace derivean::simulation::motion {
namespace {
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
    const double difference = std::abs(final - initial);
    const double excursion = 0.5 * seconds * smaller * (smaller / difference);
    const double volume = materialVolumeCubicMeters(nearest.matter->fields->extents[point]);
    const double speed = nearest.material.soundSpeedMetersPerSecond[point];
    const double density = nearest.gravity.mechanics.field->massesKilograms[point] / volume;
    const double pressure = nearest.material.states[point].pressurePascals;
    // At fixed entropy the fractional volume excursion changes pressure by about rho c² |dV|/V.
    const double sensitivity = pressure > 0 ? std::max(1.0, density * speed * speed / pressure) : 1;
    return {sensitivity * (excursion / volume), std::abs(initial) / difference};
}

bool resolvesTurn(const MotionStage& start, const MotionStage& end, std::size_t point,
                  const std::array<world::BoundaryPlane, 4>& planes, double seconds, double turnFraction) {
    if (turnFraction == 0) {
        return false;
    }
    const auto& initial = start.mesh.velocities[point];
    const auto& final = end.mesh.velocities[point];
    const auto& corners = start.matter->fields->extents[point].cornersMeters;
    world::CompensatedSum initialRate, finalRate;
    using world::Vector3Double;
    for (const auto axis : {&Vector3Double::coordinateX, &Vector3Double::coordinateY, &Vector3Double::coordinateZ}) {
        // The volume gradient sums to zero. Distribute positive loads over the opposite
        // loads so each term depends only on a relative velocity (motion-work.md).
        double negativeSum = 0;
        for (const auto& plane : planes) {
            negativeSum += std::max(0., -(plane.inward.*axis));
        }
        for (std::size_t positive = 0; positive < 4; ++positive) {
            const double positiveGradient = planes[positive].inward.*axis;
            if (positiveGradient <= 0) {
                continue;
            }
            for (std::size_t negative = 0; negative < 4; ++negative) {
                const double negativeMagnitude = -(planes[negative].inward.*axis);
                if (negativeMagnitude <= 0) {
                    continue;
                }
                const double first = initial[positive].*axis - initial[negative].*axis;
                const double last = final[positive].*axis - final[negative].*axis;
                const bool turns = first != 0 && last != 0 && (first < 0) != (last < 0);
                const double pairFraction = turns ? first / (first - last) : 0;
                // A pair can turn before its displacement resolves, then contribute
                // a visible return stroke by the time the whole volume turns.
                const auto visibleAt = [&](double fraction, double relativeAverage) {
                    const double time = seconds * fraction;
                    const double stroke = time * relativeAverage;
                    const auto visible = [&](std::size_t corner, double relative) {
                        const double origin = corners[corner].*axis;
                        const double before = initial[corner].*axis;
                        const double after = final[corner].*axis;
                        // Remove the velocity shared at a relative turn at both
                        // sample times so common drift cannot expose a hidden stroke.
                        const double average = turns ? (pairFraction - 0.5 * fraction) * (before - after)
                                                     : std::lerp(before, after, 0.5 * fraction);
                        return origin + relative != origin && origin + time * average != origin;
                    };
                    return visible(positive, stroke) || visible(negative, -stroke);
                };
                if ((turns && visibleAt(pairFraction, first * 0.5)) ||
                    visibleAt(turnFraction, std::lerp(first, last, 0.5 * turnFraction))) {
                    const double weight = positiveGradient * (negativeMagnitude / negativeSum);
                    accumulate(initialRate, weight * first);
                    accumulate(finalRate, weight * last);
                }
            }
        }
    }
    const double before = combined(initialRate);
    const double after = combined(finalRate);
    return before != 0 && after != 0 && (before < 0) != (after < 0);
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

bool uniformTranslation(const MotionStage& start, const MotionStage& end, std::size_t point, double seconds) {
    const auto& initial = start.mesh.velocities[point];
    const auto& final = end.mesh.velocities[point];
    const auto& before = start.matter->fields->extents[point].cornersMeters;
    const auto& after = end.matter->fields->extents[point].cornersMeters;
    const auto shift = scaleVector(initial.front(), seconds);
    for (std::size_t corner = 0; corner < 4; ++corner) {
        if (initial[corner] != initial.front() || final[corner] != initial.front() ||
            addVectors(before[corner], shift) != after[corner]) {
            return false;
        }
    }
    return true;
}
} // namespace

std::expected<double, MotionError> pressureError(const MotionStage& start, const MotionStage& middle,
                                                 const MotionStage& end, std::size_t point, double seconds,
                                                 double spatialRate, double work, double maximumRelativeError) {
    const auto& volume = start.matter->fields->extents[point];
    const auto& nextVolume = end.matter->fields->extents[point];
    using world::Vector3Double;
    const auto planes = volumePlanes(middle.matter->fields->extents[point]);
    const auto firstPlanes = work == 0 ? volumePlanes(volume) : planes;
    const auto lastPlanes = work == 0 ? volumePlanes(nextVolume) : planes;
    constexpr double infinity = std::numeric_limits<double>::infinity();
    CornerVectors increments{};
    double resolution = 0;
    for (const auto axis : {&Vector3Double::coordinateX, &Vector3Double::coordinateY, &Vector3Double::coordinateZ}) {
        // Subtract the common displacement before rounding its small differences. TwoSum
        // retains the low part even when the translation carries corners through zero.
        const auto [base, remainder] =
            world::exactSum(nextVolume.cornersMeters.front().*axis, -(volume.cornersMeters.front().*axis));
        for (std::size_t corner = 0; corner < 4; ++corner) {
            const double origin = volume.cornersMeters[corner].*axis;
            const double endpoint = nextVolume.cornersMeters[corner].*axis;
            const double initial = start.mesh.velocities[point][corner].*axis;
            const double final = end.mesh.velocities[point][corner].*axis;
            const auto [shift, residual] = world::exactSum(endpoint, -origin);
            increments[corner].*axis = (shift - base) + (residual - remainder);
            const double normal =
                std::max({std::abs(planes[corner].inward.*axis), std::abs(firstPlanes[corner].inward.*axis),
                          std::abs(lastPlanes[corner].inward.*axis)});
            if (normal == 0 || (shift == 0 && initial == 0 && final == 0)) {
                continue;
            }
            const double magnitude = std::abs(endpoint);
            const double projected = normal * (std::nextafter(magnitude, infinity) - magnitude) / 12;
            resolution += projected;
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
        return infinity;
    }
    const auto [reversal, turnFraction] = reversalError(start, end, point, seconds);
    if (!std::isfinite(turnFraction)) {
        return infinity;
    }
    const double error = std::abs(change - swept);
    const double initialPressure = start.material.states[point].pressurePascals;
    const double finalPressure = end.material.states[point].pressurePascals;
    if (pressure == 0) {
        if (work != 0 || initialPressure > 0 || finalPressure > 0) {
            return infinity;
        }
        return std::max(reversal, error / materialVolumeCubicMeters(volume));
    }
    if (work == 0) {
        // A common displacement known at every corner proves the exact motion directly.
        // Its rounded determinant and the sum of projected spacings need not round alike.
        const double measured = std::max(std::abs(change), std::abs(swept));
        if (measured <= resolution || uniformTranslation(start, end, point, seconds)) {
            return reversal;
        }
        return infinity;
    }
    const double discrepancy = std::abs(work + pressure * swept);
    const bool unresolved = std::abs(change) <= resolution || std::abs(work) <= pressure * resolution;
    const bool inaccurate = unresolved && discrepancy > maximumRelativeError * std::abs(geometricWork);
    if (change == 0 || (change < 0) != (work > 0) || inaccurate) {
        if (std::abs(change) <= resolution && std::abs(work) <= pressure * resolution &&
            !resolvesTurn(start, end, point, planes, seconds, turnFraction)) {
            return std::unexpected(MotionError{
                .reason =
                    std::format("Pressure work {} J conflicts with volume change {} m^3 at {} Pa below coordinate "
                                "resolution {} m^3",
                                work, change, pressure, resolution),
                .point = point,
                .elapsedSeconds = seconds,
                .coordinateLimit = true});
        }
        return infinity;
    }
    if (geometricWork == 0) {
        return infinity;
    }
    const double mismatch = unresolved ? discrepancy : std::max(0., discrepancy - pressure * resolution);
    // Allocate the pressure quadrature budget over one inverse acoustic frequency (motion-work.md).
    const double acousticRate = std::sqrt(20.) * start.material.soundSpeedMetersPerSecond[point] * spatialRate;
    const double fraction = acousticRate > 0 ? std::min(1., seconds * acousticRate) : 1.;
    const double mean = std::midpoint(initialPressure, finalPressure);
    const double quadrature = std::abs(pressure - mean) / pressure;
    return std::max({reversal, error / std::abs(change), mismatch / std::abs(geometricWork), quadrature / fraction});
}
} // namespace derivean::simulation::motion
