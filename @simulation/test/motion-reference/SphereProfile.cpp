#include "motion-reference/SphereProfile.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "motion-reference/Compare.hpp"
#include "motion-reference/ExactMotion.hpp"
#include "motion-reference/ReferenceGas.hpp"
#include <algorithm>

namespace derivean::simulation::test::motionReference {
namespace {
using world::Vector3Double;

void update(double& maximum, double value) {
    if (!std::isfinite(value)) {
        throw std::runtime_error("Nonfinite motion profile");
    }
    maximum = std::max(maximum, std::abs(value));
}

void inspectSurface(SphereProfile& profile, const SphereSample& sample, std::uint32_t point, double radiusMeters) {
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
    update(profile.boundaryPressurePascals, (heatCapacityRatio - 1) * trace->internalEnergyJoulesPerCubicMeter);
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

bool crossedInitialCell(const world::SpatialLayout& layout, Vector3Double position, Vector3Double translated) {
    const auto delta = subtractVectors(position, layout.coverage.lowerMeters);
    const auto moved = subtractVectors(translated, layout.coverage.lowerMeters);
    const auto cell = [&](double coordinate) {
        return std::floor(coordinate / layout.cellWidthMeters);
    };
    return cell(delta.coordinateX) != cell(moved.coordinateX) || cell(delta.coordinateY) != cell(moved.coordinateY) ||
           cell(delta.coordinateZ) != cell(moved.coordinateZ);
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
            inspectSurface(profile, sample, point, initialRadiusMeters() * exact.lengthFactor);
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
    if (original.size() != other.size() ||
        (!translated && longestSubstepSeconds(other) > 0.5 * longestSubstepSeconds(original))) {
        throw std::runtime_error("Unequal sample count or ineffective substep refinement");
    }
    const auto& layout = original.front().state.matter->layout;
    std::size_t crossings = 0;
    double distanceMeters = 0, speedMetersPerSecond = 0, pressurePascals = 0;
    for (std::size_t index = 0; index < original.size(); ++index) {
        const auto& first = original[index];
        const auto& second = other[index];
        compare("observation time", second.reading.seconds, first.reading.seconds, 0, "s");
        for (std::size_t point = 0; point < first.state.material.size(); ++point) {
            update(pressurePascals,
                   first.state.material[point].pressurePascals - second.state.material.at(point).pressurePascals);
            for (std::size_t corner = 0; corner < 4; ++corner) {
                const auto position = positionInBody(first, point, corner);
                const auto moved = positionInBody(second, point, corner);
                update(distanceMeters, computeVectorLength(subtractVectors(position, moved)));
                update(speedMetersPerSecond,
                       computeVectorLength(subtractVectors(velocityInBody(first, point, corner),
                                                           velocityInBody(second, point, corner))));
                if (translated &&
                    crossedInitialCell(layout, position, addVectors(moved, second.reading.centerMeters))) {
                    ++crossings;
                }
            }
        }
    }
    std::printf("%s differences %.9g m %.9g m/s %.9g Pa initial cell changes %zu\n",
                translated ? "boost" : "subdivision", distanceMeters, speedMetersPerSecond, pressurePascals, crossings);
    if (translated && crossings == 0) {
        throw std::runtime_error("Translation never crossed the initial spatial partition");
    }
    const double allowance = translated ? 1e-9 : 0.005;
    compare("body displacement difference", distanceMeters, 0, allowance * initialRadiusMeters(), "m");
    compare("body velocity difference", speedMetersPerSecond, 0, allowance * velocityScaleMetersPerSecond(), "m/s");
    compare("body pressure difference", pressurePascals, 0, 5 * allowance * centralPressurePascals(), "Pa");
}
} // namespace derivean::simulation::test::motionReference
