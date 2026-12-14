#include "motion-gravity-kernel/fn/SourceMoment.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::simulation::gravity::affine {
namespace {
using world::Vector3Double;
constexpr std::array<std::array<std::size_t, 2>, 6> edges{{{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}}};
// Opposite corner in row order. Outward orientation for either handedness is chosen from the volume.
constexpr std::array<std::array<std::size_t, 3>, 4> faces{{{1, 2, 3}, {0, 3, 2}, {0, 1, 3}, {0, 2, 1}}};
constexpr std::array<std::array<int, 3>, 4> orientedEdges{{{4, 6, -5}, {3, -6, -2}, {1, 5, -3}, {2, -4, -1}}};
} // namespace

SourceGeometry sourceGeometry(const Corners& cornersMeters) {
    SourceGeometry source{};
    source.cornersMeters = cornersMeters;
    source.volumeCubicMeters = materialVolumeCubicMeters(world::MaterialVolume{cornersMeters});
    for (std::size_t index = 0; index < edges.size(); ++index) {
        const auto [first, second] = edges[index];
        const auto edge = subtractVectors(cornersMeters[second], cornersMeters[first]);
        source.edgeLengthsMeters[index] = computeVectorLength(edge);
        source.edgeTangents[index] = scaleVector(edge, 1 / source.edgeLengthsMeters[index]);
    }
    for (std::size_t index = 0; index < faces.size(); ++index) {
        source.meanSquaredRadiusSquareMeters += 0.25 * computeVectorLengthSquared(cornersMeters[index]);
        const auto [first, second, third] = faces[index];
        const auto area = computeCrossProduct(subtractVectors(cornersMeters[second], cornersMeters[first]),
                                              subtractVectors(cornersMeters[third], cornersMeters[first]));
        const double twiceArea = computeVectorLength(area);
        source.twiceFaceAreasSquareMeters[index] = twiceArea;
        const double determinant = computeDotProduct(area, subtractVectors(cornersMeters[index], cornersMeters[first]));
        source.basisGradientsPerMeter[index] = scaleVector(area, 1 / determinant);
        source.outwardNormals[index] = scaleVector(area, -std::copysign(1 / twiceArea, determinant));
    }
    source.orientation = computeDotProduct(source.outwardNormals[0],
                                           computeCrossProduct(source.edgeTangents[3], source.edgeTangents[4])) > 0
                             ? 1
                             : -1;
    source.inverseVolumePerCubicMeter = 1 / source.volumeCubicMeters;
    return source;
}

// Integrate 1/r and its derivatives with respect to the four *moving source corners*.
// The determinant derivative is essential at fixed mass. See docs/motion-gravity.md.
SourceMoment sourceMoment(const SourceGeometry& source, Vector3Double probeMeters) {
    Corners rays;
    std::array<double, 4> distances;
    for (std::size_t index = 0; index < rays.size(); ++index) {
        rays[index] = subtractVectors(source.cornersMeters[index], probeMeters);
        distances[index] = computeVectorLength(rays[index]);
    }
    // Fixed edge and face indices let the compiler share each ray product between two faces.
    std::array<std::array<double, 4>, 4> rayProducts{};
    std::array<Vector3Double, 6> transverseIntegrals;
    std::array<Vector3Double, 6> distanceIntegrals;
#if defined(__clang__) && defined(__OPTIMIZE__)
#pragma clang loop unroll(full)
#endif
    for (std::size_t index = 0; index < edges.size(); ++index) {
        const auto [first, second] = edges[index];
        rayProducts[first][second] = rayProducts[second][first] = computeDotProduct(rays[first], rays[second]);
        const auto tangent = source.edgeTangents[index];
        const double length = source.edgeLengthsMeters[index];
        const double lower = computeDotProduct(rays[first], tangent);
        const double upper = computeDotProduct(rays[second], tangent);
        const auto transverse =
            computeCrossProduct(distances[first] < distances[second] ? rays[first] : rays[second], tangent);
        const double squared = computeVectorLengthSquared(transverse);
        const double excess = distances[first] + distances[second] - length;
        double logarithm = 0;
        if (excess > length * 0.01) {
            logarithm = std::log1p(2 * length / excess);
        } else if (squared > 0) {
            const double distance = std::sqrt(squared);
            logarithm = std::asinh(upper / distance) - std::asinh(lower / distance);
        }
        transverseIntegrals[index] = scaleVector(transverse, logarithm);
        distanceIntegrals[index] =
            scaleVector(tangent, 0.5 * (upper * distances[second] - lower * distances[first] + squared * logarithm));
    }
    double potential = 0;
    Corners boundary{};
#if defined(__clang__) && defined(__OPTIMIZE__)
#pragma clang loop unroll(full)
#endif
    for (std::size_t opposite = 0; opposite < faces.size(); ++opposite) {
        const auto normal = source.outwardNormals[opposite];
        const auto [first, second, third] = faces[opposite];
        Vector3Double transverse{};
        Vector3Double distance{};
        for (const int edge : orientedEdges[opposite]) {
            const auto index = static_cast<std::size_t>(std::abs(edge) - 1);
            const double sign = edge > 0 ? source.orientation : -source.orientation;
            transverse = addVectors(transverse, scaleVector(transverseIntegrals[index], sign));
            distance = addVectors(distance, scaleVector(distanceIntegrals[index], sign));
        }
        const auto nearest = distances[first] < distances[second] ? first : second;
        const double height = computeDotProduct(normal, rays[distances[nearest] < distances[third] ? nearest : third]);
        double surface = computeDotProduct(normal, transverse);
        if (height != 0) {
            const double denominator = distances[first] * distances[second] * distances[third] +
                                       distances[first] * rayProducts[second][third] +
                                       distances[second] * rayProducts[third][first] +
                                       distances[third] * rayProducts[first][second];
            surface -= 2 * height * std::atan2(height * source.twiceFaceAreasSquareMeters[opposite], denominator);
        }
        potential += 0.5 * height * surface;
        // Face first moment about a face vertex. The opposite basis function is identically zero here.
        const auto linearMoment =
            addVectors(computeCrossProduct(distance, normal),
                       scaleVector(subtractVectors(scaleVector(normal, height), rays[first]), surface));
        const double secondWeight = computeDotProduct(source.basisGradientsPerMeter[second], linearMoment);
        const double thirdWeight = computeDotProduct(source.basisGradientsPerMeter[third], linearMoment);
        boundary[first] = addVectors(boundary[first], scaleVector(normal, surface - secondWeight - thirdWeight));
        boundary[second] = addVectors(boundary[second], scaleVector(normal, secondWeight));
        boundary[third] = addVectors(boundary[third], scaleVector(normal, thirdWeight));
    }
    const double inverseVolume = source.inverseVolumePerCubicMeter;
    SourceMoment moment{potential * inverseVolume};
    for (std::size_t index = 0; index < boundary.size(); ++index) {
        moment.derivativesPerSquareMeter[index] =
            scaleVector(subtractVectors(boundary[index], scaleVector(source.basisGradientsPerMeter[index], potential)),
                        inverseVolume);
    }
    return moment;
}
} // namespace derivean::simulation::gravity::affine
