#include "gravity-spheres/ShapeReference.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include <boost/math/quadrature/gauss.hpp>
#include <stdexcept>

namespace derivean::simulation::test::gravitySpheres {
namespace {
using Quadrature = boost::math::quadrature::gauss<double, 7>;

template <typename Function> double integrate(Function function, unsigned panels, double lower, double upper) {
    const double width = (upper - lower) / panels;
    double sum = 0;
    for (unsigned panel = 0; panel < panels; ++panel) {
        sum += Quadrature::integrate(function, lower + panel * width, lower + (panel + 1) * width);
    }
    return sum;
}

world::Vector3Double areaVector(const Triangle& face) {
    return computeCrossProduct(subtractVectors(face[1], face[0]), subtractVectors(face[2], face[0]));
}

// Integrate inverse distance over a triangle in three signed fans about the probe projection.
// The radial integral is elementary. A hyperbolic substitution resolves close approaches to an edge.
// See docs/gravity-spheres.md for the change of variables, signs and independent refinement.
double inverseDistanceIntegral(const Triangle& face, world::Vector3Double normal, world::Vector3Double positionMeters,
                               double heightMeters, unsigned panels) {
    double sum = 0;
    for (std::size_t edge = 0; edge < 3; ++edge) {
        const auto start = subtractVectors(face[edge], positionMeters);
        const auto end = subtractVectors(face[(edge + 1) % 3], positionMeters);
        const auto tangent = normalizeVector(subtractVectors(end, start));
        const auto perpendicular = computeCrossProduct(start, tangent);
        const double distanceMeters = computeVectorLength(perpendicular);
        if (distanceMeters == 0) {
            continue;
        }
        const double ratio = std::abs(heightMeters) / distanceMeters;
        const double lower = std::asinh(computeDotProduct(start, tangent) / distanceMeters);
        const double upper = std::asinh(computeDotProduct(end, tangent) / distanceMeters);
        const double integral = integrate(
            [ratio](double argument) {
                return 1 / (1 + ratio / std::cosh(argument));
            },
            panels, lower, upper);
        sum += computeDotProduct(normal, perpendicular) * integral;
    }
    return sum;
}
} // namespace

// Internal walls cancel at constant density. Use the actual S01 surface on each side of the material.
std::vector<Triangle> boundary(std::span<const world::MaterialVolume> volumes, Shape shape) {
    if (shape == Shape::shell && volumes.size() % 3 != 0) {
        throw std::invalid_argument("Incomplete three-tetrahedron shell segment");
    }
    std::vector<Triangle> surface;
    const auto append = [&](Triangle face, world::Vector3Double interior) {
        if (computeDotProduct(areaVector(face), subtractVectors(interior, face[0])) > 0) {
            std::swap(face[1], face[2]);
        }
        surface.push_back(face);
    };
    for (std::size_t index = 0; index < volumes.size(); ++index) {
        if (shape == Shape::shell) {
            const auto& inner = volumes[index].cornersMeters;
            append({inner[0], inner[1], inner[2]}, inner[3]);
            index += 2;
        }
        const auto& outer = volumes[index].cornersMeters;
        append({outer[1], outer[2], outer[3]}, outer[0]);
    }
    return surface;
}

gravity::GravitySample shapeSample(Surface surface, double densityKilogramsPerCubicMeter,
                                   world::Vector3Double positionMeters, unsigned panels) {
    if (panels == 0) {
        throw std::invalid_argument("Missing gravity reference quadrature panels");
    }
    const double factor =
        -gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared * densityKilogramsPerCubicMeter;
    gravity::GravitySample result{};
    for (const auto& face : surface) {
        const auto normal = normalizeVector(areaVector(face));
        const double heightMeters = computeDotProduct(normal, subtractVectors(face[0], positionMeters));
        const double acceleration =
            factor * inverseDistanceIntegral(face, normal, positionMeters, heightMeters, panels);
        result.potentialJoulesPerKilogram += 0.5 * heightMeters * acceleration;
        result.accelerationMetersPerSecondSquared =
            addVectors(result.accelerationMetersPerSecondSquared, scaleVector(normal, acceleration));
    }
    return result;
}

// Integrate the source potential on the target boundary. Translation gives the force and a
// common dilation of all surfaces gives five times the gravitational energy (docs/gravity-spheres.md).
BoundaryIntegral integrateBoundary(Surface target, Surface source, double densityKilogramsPerCubicMeter,
                                   unsigned panels) {
    BoundaryIntegral result{};
    for (const auto& face : target) {
        const auto first = subtractVectors(face[1], face[0]);
        const auto second = subtractVectors(face[2], face[0]);
        const double integral = integrate(
            [&](double alongFirst) {
                return integrate(
                    [&](double alongSecond) {
                        const auto position = addVectors(
                            face[0], addVectors(scaleVector(first, alongFirst), scaleVector(second, alongSecond)));
                        return shapeSample(source, densityKilogramsPerCubicMeter, position, panels)
                            .potentialJoulesPerKilogram;
                    },
                    panels, 0.0, 1.0 - alongFirst);
            },
            panels, 0.0, 1.0);
        const auto forceNewtons = scaleVector(areaVector(face), -densityKilogramsPerCubicMeter * integral);
        result.forceNewtons = addVectors(result.forceNewtons, forceNewtons);
        result.dilationJoules -= computeDotProduct(face[0], forceNewtons);
    }
    return result;
}
} // namespace derivean::simulation::test::gravitySpheres
