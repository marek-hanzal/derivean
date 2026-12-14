#include "gravity-spatial/GravityPartitionReference.hpp"
#include <boost/math/quadrature/gauss.hpp>
#include <utility>

namespace derivean::simulation::test::gravitySpatial {
namespace {
using Quadrature = boost::math::quadrature::gauss<double, 7>;

template <typename Evaluate> void visitUnitInterval(unsigned panels, Evaluate evaluate) {
    for (unsigned panel = 0; panel < panels; ++panel) {
        const double midpoint = (panel + 0.5) / panels;
        const double halfWidth = 0.5 / panels;
        evaluate(midpoint, halfWidth * Quadrature::weights()[0]);
        for (std::size_t node = 1; node < Quadrature::abscissa().size(); ++node) {
            const double offset = halfWidth * Quadrature::abscissa()[node];
            const double weight = halfWidth * Quadrature::weights()[node];
            evaluate(midpoint - offset, weight);
            evaluate(midpoint + offset, weight);
        }
    }
}

world::Vector3Double areaVector(const gravitySpheres::Triangle& face) {
    return computeCrossProduct(subtractVectors(face[1], face[0]), subtractVectors(face[2], face[0]));
}
} // namespace

TetrahedronSurface tetrahedronSurface(const world::MaterialVolume& volume) {
    TetrahedronSurface surface{};
    const auto& corners = volume.cornersMeters;
    for (std::size_t opposite = 0; opposite < corners.size(); ++opposite) {
        auto& face = surface[opposite];
        face = {corners[(opposite + 1) % 4], corners[(opposite + 2) % 4], corners[(opposite + 3) % 4]};
        if (computeDotProduct(areaVector(face), subtractVectors(corners[opposite], face[0])) > 0) {
            std::swap(face[1], face[2]);
        }
    }
    return surface;
}

// Both densities are 1 kg/m^3. Multiply the result by their numerical product in SI.
// Integrate the independently evaluated potential over each target surface, including its common face with the source.
BoundaryWrench boundaryWrench(gravitySpheres::Surface target, gravitySpheres::Surface source,
                              world::Vector3Double torqueOriginMeters, unsigned panels) {
    BoundaryWrench result{};
    for (const auto& face : target) {
        const auto first = subtractVectors(face[1], face[0]);
        const auto second = subtractVectors(face[2], face[0]);
        const auto normal = areaVector(face);
        visitUnitInterval(panels, [&](double alongFirst, double firstWeight) {
            visitUnitInterval(panels, [&](double alongSecond, double secondWeight) {
                const double width = 1 - alongFirst;
                const auto point = addVectors(
                    face[0], addVectors(scaleVector(first, alongFirst), scaleVector(second, width * alongSecond)));
                const double potential =
                    gravitySpheres::shapeSample(source, 1, point, panels).potentialJoulesPerKilogram;
                const auto force = scaleVector(normal, -potential * width * firstWeight * secondWeight);
                result.forceNewtons = addVectors(result.forceNewtons, force);
                result.torqueNewtonMeters = addVectors(
                    result.torqueNewtonMeters, computeCrossProduct(subtractVectors(point, torqueOriginMeters), force));
                result.dilationJoules -= computeDotProduct(face[0], force);
            });
        });
    }
    return result;
}
} // namespace derivean::simulation::test::gravitySpatial
