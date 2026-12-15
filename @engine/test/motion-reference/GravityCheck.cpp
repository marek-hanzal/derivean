#include "GravityCheck.hpp"
#include "DensitySurface.hpp"
#include "VolumeRule.hpp"

namespace derivean::engine::test::motionReference {
namespace {
struct Contributions {
    Vector3Double occupied{};
    Vector3Double uniformLayers{};
    Vector3Double sphericalShells{};
    Vector3Double radial{};
    Vector3Double continuous{};
    Vector3Double direct{};
    Vector3Double opposite{};
};

template <unsigned order>
Contributions project(const Observation& observation, const Observation& opposite, const world::MaterialFields& fields,
                      std::span<const DensitySurface> faces, const Profile& shells, const Profile& radial,
                      const Profile& reference) {
    Contributions result;
    double normalization = 0;
    for (std::size_t point = 0; point < fields.extents.size(); ++point) {
        const auto& volume = fields.extents[point];
        const auto& weights = observation.weights[point];
        const double mass = massKilograms(fields, point) / observation.kilograms;
        integrateVolume<order>([&](const auto& fractions, double fraction) {
            Vector3Double position{};
            double value = 0;
            double other = 0;
            for (std::size_t corner = 0; corner < 4; ++corner) {
                position = addVectors(position, scaleVector(volume.cornersMeters[corner], fractions[corner]));
                value += weights[corner] * fractions[corner];
                other += opposite.weights[point][corner] * fractions[corner];
            }
            const double scale = value * fraction * mass;
            normalization += scale;
            Vector3Double uniform{};
            const auto occupied = fieldFromSurfaces(faces, position, &uniform);
            const auto oppositeWeight = other * fraction * massKilograms(fields, point) / opposite.kilograms;
            result.opposite = addVectors(result.opposite, scaleVector(occupied, oppositeWeight));
            result.uniformLayers = addVectors(result.uniformLayers, scaleVector(uniform, scale));
            result.occupied = addVectors(result.occupied, scaleVector(occupied, scale));
            result.sphericalShells =
                addVectors(result.sphericalShells, scaleVector(radialAcceleration(shells, position), scale));
            result.radial = addVectors(result.radial, scaleVector(radialAcceleration(radial, position), scale));
            result.continuous =
                addVectors(result.continuous, scaleVector(radialAcceleration(reference, position), scale));
            if (point == observation.point) {
                result.direct = addVectors(result.direct, scaleVector(occupied, fraction));
            }
        });
    }
    compare(normalization, 1, "dual integration on a constant acceleration", 1.e-10);
    std::println("quadrature order={} direct-g-m/s^2={} projected-g-m/s^2={} shell-g={} continuous-g={}", order,
                 coordinates(result.direct), coordinates(result.occupied), coordinates(result.sphericalShells),
                 coordinates(result.continuous));
    return result;
}
} // namespace

GravityCheck checkGravity(const Observation& observation, const Observation& opposite,
                          const world::MaterialFields& fields, const RadialSolution& solution,
                          const RadialSolution& spherical, const Profile& reference) {
    const auto shells = equalVolumeProfile(solution);
    const auto radial = equalVolumeProfile(spherical);
    const auto faces = densitySurfaces(fields, solution);
    Vector3Double uniform{};
    const auto probe = fieldFromSurfaces(faces, positionMeters, &uniform);
    reportVector("site-density-m/s^2", subtractVectors(probe, uniform));
    const auto equivalent = radialAcceleration(shells, positionMeters);
    reportVector("site-shape-m/s^2", subtractVectors(uniform, equivalent));
    const auto radialField = radialAcceleration(radial, positionMeters);
    reportVector("site-relaxation-m/s^2", subtractVectors(equivalent, radialField));
    reportVector("site-profile-m/s^2", subtractVectors(radialField, radialAcceleration(reference, positionMeters)));
    const auto coarse = project<3>(observation, opposite, fields, faces, shells, radial, reference);
    const auto medium = project<5>(observation, opposite, fields, faces, shells, radial, reference);
    const auto fine = project<7>(observation, opposite, fields, faces, shells, radial, reference);
    const auto drift = [](Vector3Double first, Vector3Double second) {
        return computeVectorLength(subtractVectors(first, second));
    };
    const double previous = drift(coarse.occupied, medium.occupied);
    const double uncertainty = drift(medium.occupied, fine.occupied);
    std::println("gravity-drift-m/s^2 previous={:.12g} last={:.12g} direct={:.12g} shell={:.12g} continuous={:.12g}",
                 previous, uncertainty, drift(medium.direct, fine.direct),
                 drift(medium.sphericalShells, fine.sphericalShells), drift(medium.continuous, fine.continuous));
    reportVector("projected-density-m/s^2", subtractVectors(fine.occupied, fine.uniformLayers));
    reportVector("projected-shape-m/s^2", subtractVectors(fine.uniformLayers, fine.sphericalShells));
    reportVector("projected-relaxation-m/s^2", subtractVectors(fine.sphericalShells, fine.radial));
    reportVector("projected-profile-m/s^2", subtractVectors(fine.radial, fine.continuous));
    reportVector("direct-volume-gravity-N", scaleVector(fine.direct, observation.kilograms));
    compare(uncertainty, 0, "projected gravity quadrature m/s²", std::min(previous / 2, 1.e-4));
    const double oppositeDrift = drift(medium.opposite, fine.opposite);
    compare(oppositeDrift, 0, "opposite gravity quadrature m/s²",
            std::min(drift(coarse.opposite, medium.opposite) / 2, 1.e-4));
    return {scaleVector(fine.occupied, observation.kilograms),
            observation.kilograms * uncertainty,
            fine.continuous,
            fine.direct,
            fine.opposite,
            oppositeDrift};
}
} // namespace derivean::engine::test::motionReference
