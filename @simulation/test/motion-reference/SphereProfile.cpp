#include "motion-reference/SphereProfile.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "motion-reference/Compare.hpp"
#include "motion-reference/ExactMotion.hpp"
#include "motion-reference/ReferenceGas.hpp"
#include <algorithm>
#include <limits>
#include <string>

namespace derivean::simulation::test::motionReference {
namespace {
using world::Vector3Double;

void update(double& maximum, double value) {
    if (!std::isfinite(value)) {
        throw std::runtime_error("Nonfinite motion profile");
    }
    maximum = std::max(maximum, std::abs(value));
}

// Independent four-point volume quadrature for this exposed owner's initial pressure.
double initialOuterPressurePascals(const world::MaterialVolume& cell, double multiplier) {
    const auto& corners = cell.cornersMeters;
    const auto sum = addVectors(addVectors(corners[1], corners[2]), corners[3]);
    double squared = computeVectorLengthSquared(sum);
    for (unsigned corner = 1; corner < 4; ++corner) {
        squared += computeVectorLengthSquared(corners[corner]);
    }
    const double referenceSquared = squared / 12;
    const auto center = volumeCentroid(cell);
    double mean = 0;
    for (const auto& corner : corners) {
        const auto offset = scaleVector(subtractVectors(corner, center), 1 / std::sqrt(5.0));
        mean += (1 - computeVectorLengthSquared(addVectors(center, offset)) / referenceSquared) / 4;
    }
    return mean * multiplier * centralPressurePascals();
}

void inspectSurface(SphereProfile& profile, const SphereSample& sample, std::uint32_t point, double radiusMeters,
                    double expectedPascals) {
    const auto& fields = *sample.state.matter->fields;
    const auto& corners = fields.extents[point].cornersMeters;
    // The last tetrahedron in every sector has vertices 1, 2 and 3 on the initially exposed face.
    const auto center = scaleVector(addVectors(addVectors(corners[1], corners[2]), corners[3]), 1.0 / 3);
    update(profile.absoluteSurfaceErrorMeters,
           computeVectorLength(subtractVectors(center, sample.reading.centerMeters)) - radiusMeters);
    const auto trace = world::sampleMaterialField(fields, point, center);
    if (!trace) {
        throw std::runtime_error("Sphere surface gas trace: " + trace.error());
    }
    const double pascals = (heatCapacityRatio - 1) * trace->internalEnergyJoulesPerCubicMeter;
    if (!(pascals > 0 && expectedPascals > 0)) {
        throw std::runtime_error("Nonpositive gas pressure on exposed sphere point " + std::to_string(point));
    }
    const double relativeError = pascals / expectedPascals - 1;
    if (!std::isfinite(relativeError)) {
        throw std::runtime_error("Nonfinite surface pressure error on sphere point " + std::to_string(point));
    }
    profile.boundaryPressurePascals = std::max(profile.boundaryPressurePascals, pascals);
    if (std::abs(relativeError) > std::abs(profile.signedBoundaryPressureError)) {
        profile.signedBoundaryPressureError = relativeError;
    }
}

Vector3Double velocityInBody(const SphereSample& sample, std::size_t point, std::size_t corner) {
    return subtractVectors(sample.reading.cornerVelocitiesMetersPerSecond.at(point)[corner],
                           scaleVector(sample.reading.momentumKilogramMetersPerSecond, 1 / massKilograms));
}

Vector3Double positionInBody(const SphereSample& sample, std::size_t point, std::size_t corner) {
    return subtractVectors(sample.state.matter->fields->extents.at(point).cornersMeters[corner],
                           sample.reading.centerMeters);
}

void reportProbe(const SphereSample& sample, std::size_t point, bool exposed) {
    // At an interior element follow the centroid. At the moving boundary follow the face centroid.
    Vector3Double position{}, velocity{};
    for (std::size_t corner = exposed ? 1 : 0; corner < 4; ++corner) {
        position = addVectors(position, positionInBody(sample, point, corner));
        velocity = addVectors(velocity, velocityInBody(sample, point, corner));
    }
    const double count = exposed ? 3 : 4;
    std::printf("probe %zu %s t=%g s r=%.9g m radial=%.9g m/s p=%.9g Pa\n", point,
                exposed ? "surface inside" : "interior", sample.reading.seconds, computeVectorLength(position) / count,
                computeDotProduct(velocity, normalizeVector(position)) / count,
                sample.state.material.at(point).pressurePascals);
}

// The S01 lattice is anchored at world zero. Coverage bounds only clip its extent.
// Check the actual owner entry for an interior sample, avoiding ambiguous corners on shared boundaries.
auto indexedCell(const SphereSample& sample, std::uint32_t point) {
    const auto& snapshot = *sample.state.matter;
    if (!(snapshot.layout.cellWidthMeters > 0) || !std::isfinite(snapshot.layout.cellWidthMeters)) {
        throw std::runtime_error("Invalid motion reference cell width");
    }
    const auto center = volumeCentroid(snapshot.fields->extents.at(point));
    const auto coordinate = [&](double meters) {
        const double cell = std::floor(meters / snapshot.layout.cellWidthMeters);
        if (!std::isfinite(cell) || cell < std::numeric_limits<std::int32_t>::min() ||
            cell > std::numeric_limits<std::int32_t>::max()) {
            throw std::runtime_error("Invalid motion reference cell coordinate");
        }
        return static_cast<std::int32_t>(cell);
    };
    const world::SpatialEntry entry{
        {coordinate(center.coordinateX), coordinate(center.coordinateY), coordinate(center.coordinateZ)}, point};
    if (!std::ranges::binary_search(snapshot.entries, entry)) {
        throw std::runtime_error("Missing active sphere index entry at point " + std::to_string(point));
    }
    return entry.cell;
}

void countCrossings(const SphereTrajectory& original, const SphereTrajectory& translated, std::size_t index,
                    std::uint32_t point, std::array<std::size_t, 3>& crossings) {
    const auto control = indexedCell(original[index], point);
    const auto moving = indexedCell(translated[index], point);
    if (index == 0) {
        return;
    }
    const auto previousControl = indexedCell(original[index - 1], point);
    const auto previousMoving = indexedCell(translated[index - 1], point);
    for (std::size_t axis = 0; axis < crossings.size(); ++axis) {
        // The zero plane remains a cell boundary even when the working width changes.
        const bool negative = control[axis] < 0;
        if ((previousControl[axis] < 0) == negative && (previousMoving[axis] < 0) == negative &&
            (moving[axis] < 0) != negative) {
            ++crossings[axis];
        }
    }
}
} // namespace

SphereProfile measureProfile(const SphereSample& initial, const SphereSample& sample,
                             const SphereInventory& inventory) {
    SphereProfile profile;
    const auto exact = exactMotion(inventory.pressureMultiplier, sample.reading.seconds);
    const auto& reference = initial.state.matter->fields->extents;
    const auto outerPointStride = 3 * inventory.radialLayers - 2;
    for (std::uint32_t point = 0; point < reference.size(); ++point) {
        const double expectedPressure = exact.pressureFactor * initial.state.material.at(point).pressurePascals;
        update(profile.relativePressureError, sample.state.material.at(point).pressurePascals / expectedPressure - 1);
        const bool exposed = (point + 1) % outerPointStride == 0;
        if (exposed) {
            const double initialPascals = initialOuterPressurePascals(reference[point], inventory.pressureMultiplier);
            inspectSurface(profile, sample, point, initialRadiusMeters() * exact.lengthFactor,
                           initialPascals * exact.pressureFactor);
        }
        for (std::size_t corner = 0; corner < 4; ++corner) {
            const auto start = reference[point].cornersMeters[corner];
            const auto position = positionInBody(sample, point, corner);
            const auto velocity = velocityInBody(sample, point, corner);
            update(profile.displacementErrorMeters,
                   computeVectorLength(subtractVectors(position, scaleVector(start, exact.lengthFactor))));
            update(profile.velocityErrorMetersPerSecond,
                   computeVectorLength(subtractVectors(velocity, scaleVector(start, exact.ratePerSecond))));
            const auto uniform = scaleVector(start, sample.reading.radiusMeters / initialRadiusMeters());
            update(profile.deformationMeters, computeVectorLength(subtractVectors(position, uniform)));
            if (start == Vector3Double{}) {
                // A central material point has no radial direction. Retain its full vector error above.
                update(profile.centralSpeedMetersPerSecond, computeVectorLength(velocity));
            } else {
                update(profile.transverseSpeedMetersPerSecond,
                       computeVectorLength(projectOntoTangentPlane(velocity, normalizeVector(start))));
            }
            if (exposed && corner > 0) {
                update(profile.absoluteSurfaceErrorMeters,
                       computeVectorLength(position) - initialRadiusMeters() * exact.lengthFactor);
            }
        }
    }
    // Retain two explicit nonparallel traces alongside the error envelope over all sectors.
    for (const std::size_t sector : {0, 2}) {
        reportProbe(sample, sector * outerPointStride, false);
        reportProbe(sample, (sector + 1) * outerPointStride - 1, true);
    }
    return profile;
}

void compareTrajectories(const SphereTrajectory& original, const SphereTrajectory& other, bool translated) {
    if (original.size() != other.size() || original.size() < 2) {
        throw std::runtime_error("Unequal or insufficient sphere observations");
    }
    std::array<std::size_t, 3> crossings{};
    double distanceMeters = 0, speedMetersPerSecond = 0, pressurePascals = 0;
    for (std::size_t index = 0; index < original.size(); ++index) {
        const auto& first = original[index];
        const auto& second = other[index];
        compare("observation time", second.reading.seconds, first.reading.seconds, 0, "s");
        if (!translated && index > 0) {
            const auto quantity =
                "longest refined substep in interval ending at " + std::to_string(second.reading.seconds) + " s";
            compare(quantity.c_str(), second.state.report.longestSubstepSeconds, 0,
                    0.5 * first.state.report.shortestSubstepSeconds, "s");
        }
        for (std::uint32_t point = 0; point < first.state.material.size(); ++point) {
            if (translated) {
                countCrossings(original, other, index, point, crossings);
            }
            update(pressurePascals,
                   first.state.material[point].pressurePascals - second.state.material.at(point).pressurePascals);
            for (std::size_t corner = 0; corner < 4; ++corner) {
                const auto position = positionInBody(first, point, corner);
                const auto moved = positionInBody(second, point, corner);
                update(distanceMeters, computeVectorLength(subtractVectors(position, moved)));
                update(speedMetersPerSecond,
                       computeVectorLength(subtractVectors(velocityInBody(first, point, corner),
                                                           velocityInBody(second, point, corner))));
            }
        }
    }
    std::printf("%s differences %.9g m %.9g m/s %.9g Pa\n", translated ? "boost" : "subdivision", distanceMeters,
                speedMetersPerSecond, pressurePascals);
    if (translated) {
        std::printf("active index crossings X %zu Y %zu Z %zu\n", crossings[0], crossings[1], crossings[2]);
        if (std::ranges::find(crossings, 0) != crossings.end()) {
            throw std::runtime_error("Translation missed an active working partition plane");
        }
    }
    const double allowance = translated ? 1e-9 : 0.005;
    compare("body displacement difference", distanceMeters, 0, allowance * initialRadiusMeters(), "m");
    compare("body velocity difference", speedMetersPerSecond, 0, allowance * velocityScaleMetersPerSecond(), "m/s");
    compare("body pressure difference", pressurePascals, 0, 5 * allowance * centralPressurePascals(), "Pa");
}
} // namespace derivean::simulation::test::motionReference
