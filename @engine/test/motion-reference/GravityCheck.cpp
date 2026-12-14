#include "GravityCheck.hpp"
#include "DensitySurface.hpp"
#include <boost/math/quadrature/gauss.hpp>

namespace derivean::engine::test::motionReference {
namespace {
struct Contributions {
    Vector3Double occupied{};
    Vector3Double sphericalShells{};
    Vector3Double continuous{};
    Vector3Double direct{};
};

// Three nested unit intervals with a triangular change of variables, not S05 pair quadrature.
// The remaining factors integrate polynomials of degree <= 3 before multiplying by the field.
template <unsigned order> void integrate(const auto& accumulateAt) {
    using Rule = boost::math::quadrature::gauss<double, order>;
    const auto visit = [](const auto& function) {
        for (std::size_t index = 0; index < Rule::abscissa().size(); ++index) {
            const double coordinate = Rule::abscissa()[index];
            const double weight = Rule::weights()[index] / 2;
            function((1 + coordinate) / 2, weight);
            if (coordinate != 0) {
                function((1 - coordinate) / 2, weight);
            }
        }
    };
    visit([&](double first, double firstWeight) {
        visit([&](double second, double secondWeight) {
            visit([&](double third, double thirdWeight) {
                const double factor = (1 - first) * (1 - second);
                const std::array fractions{first, (1 - first) * second, factor * third, factor * (1 - third)};
                accumulateAt(fractions, 6 * (1 - first) * factor * firstWeight * secondWeight * thirdWeight);
            });
        });
    });
}

template <unsigned order>
Contributions project(const Observation& observation, const world::MaterialFields& fields,
                      std::span<const DensitySurface> faces, const Profile& shells, const Profile& reference) {
    Contributions result;
    double normalization = 0;
    for (std::size_t point = 0; point < fields.extents.size(); ++point) {
        const auto& volume = fields.extents[point];
        const auto& weights = observation.weights[point];
        const double mass = massKilograms(fields, point) / observation.kilograms;
        integrate<order>([&](const auto& fractions, double fraction) {
            Vector3Double position{};
            double value = 0;
            for (std::size_t corner = 0; corner < 4; ++corner) {
                position = addVectors(position, scaleVector(volume.cornersMeters[corner], fractions[corner]));
                value += weights[corner] * fractions[corner];
            }
            const double scale = value * fraction * mass;
            normalization += scale;
            const auto occupied = fieldFromSurfaces(faces, position);
            result.occupied = addVectors(result.occupied, scaleVector(occupied, scale));
            result.sphericalShells =
                addVectors(result.sphericalShells, scaleVector(radialAcceleration(shells, position), scale));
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

GravityCheck checkGravity(const Observation& observation, const world::MaterialFields& fields,
                          const RadialSolution& solution, const Profile& reference) {
    const auto shells = equalVolumeProfile(solution);
    const auto faces = densitySurfaces(fields, solution);
    const auto probe = fieldFromSurfaces(faces, positionMeters);
    const auto equivalent = radialAcceleration(shells, positionMeters);
    reportVector("site-shape-m/s^2", subtractVectors(probe, equivalent));
    reportVector("site-profile-m/s^2", subtractVectors(equivalent, radialAcceleration(reference, positionMeters)));
    const auto coarse = project<3>(observation, fields, faces, shells, reference);
    const auto medium = project<5>(observation, fields, faces, shells, reference);
    const auto fine = project<7>(observation, fields, faces, shells, reference);
    const auto drift = [](Vector3Double first, Vector3Double second) {
        return computeVectorLength(subtractVectors(first, second));
    };
    const double previous = drift(coarse.occupied, medium.occupied);
    const double uncertainty = drift(medium.occupied, fine.occupied);
    std::println("gravity-drift-m/s^2 previous={:.12g} last={:.12g} direct={:.12g} shell={:.12g} continuous={:.12g}",
                 previous, uncertainty, drift(medium.direct, fine.direct),
                 drift(medium.sphericalShells, fine.sphericalShells), drift(medium.continuous, fine.continuous));
    reportVector("projected-shape-m/s^2", subtractVectors(fine.occupied, fine.sphericalShells));
    reportVector("projected-profile-m/s^2", subtractVectors(fine.sphericalShells, fine.continuous));
    reportVector("direct-volume-gravity-N", scaleVector(fine.direct, observation.kilograms));
    compare(uncertainty, 0, "projected gravity quadrature m/s²", std::min(previous / 2, 1.e-4));
    return {scaleVector(fine.occupied, observation.kilograms), observation.kilograms * uncertainty};
}
} // namespace derivean::engine::test::motionReference
