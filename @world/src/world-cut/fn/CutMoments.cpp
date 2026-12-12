#include "world-contact/fn/SurfaceIntegral.hpp"
#include "world-cut/fn/CarriedCut.hpp"
#include "world-cut/fn/SphericalWindow.hpp"

namespace derivean::world {
namespace {

using namespace intersection;

// With y = center + x, integrate the radial primitive
// y ∫[1-level,1] t² p(x − (1−t)y) dt. Its divergence is p and it
// vanishes on the sphere. The shifted variable avoids large offsets in
// the first and second moments of a sub-metre piece. Normalize all
// components by powers of the edge before comparing quadrature errors.
SurfaceMeasure momentFlux(const RadialCut& radial, double edge, Vector3Double position, double distance, int row) {
    const double level = levelValue(radial, position);
    const auto offset = scaleVector(position, 1. / edge);
    const auto shift = scaleVector(addVectors(radial.center, position), level / edge);
    const double factor = distance * level / edge;
    const double constant = factor * (1. - level + level * level / 3.);
    const double linear = factor * (0.5 - 2. * level / 3. + level * level / 4.);
    const auto first = subtractVectors(scaleVector(offset, constant), scaleVector(shift, linear));
    if (!row) {
        return {constant, first};
    }
    const double quadratic = factor * (1. / 3. - level / 2. + level * level / 5.);
    const auto second = subtractVectors(scaleVector(shift, quadratic), scaleVector(offset, linear));
    return {0., addVectors(scaleVector(first, projectAxis(offset, row)), scaleVector(second, projectAxis(shift, row)))};
}

} // namespace

std::optional<CutMoments> cutMoments(CarriedCut local, double edgeMeters) {
    const auto radial = projection(local, edgeMeters);
    if (!radial) {
        return {};
    }
    const MetricCube cube{
        {}, {Vector3Double{1., 0., 0.}, Vector3Double{0., 1., 0.}, Vector3Double{0., 0., 1.}}, edgeMeters};
    if (const auto uniform = uniformSide(local, cube)) {
        if (*uniform != local.inside) {
            return {};
        }
        CutMoments result{edgeMeters * edgeMeters * edgeMeters, {}};
        for (std::size_t index = 0; index < cube.axes.size(); ++index) {
            result.inertiaPerKilogram[index] = scaleVector(cube.axes[index], edgeMeters * edgeMeters / 6.);
        }
        return result;
    }
    std::array<SurfaceMeasure, 4> moments{};
    for (unsigned axis = 0; axis < 3; ++axis) {
        for (double sign : {-1., 1.}) {
            const auto face = cubeFace(cube, axis, sign);
            const double distance = sign * computeDotProduct(local.center, cube.axes[axis]) + edgeMeters * 0.5;
            for (int row = 0; row < 4; ++row) {
                moments[row] = moments[row] + integrateCapSide(
                                                  face, *radial, edgeMeters,
                                                  [&](Vector3Double point) {
                                                      return momentFlux(*radial, edgeMeters, point, distance, row);
                                                  },
                                                  local.inside ? -1. : 1.);
            }
        }
    }
    const double weight = moments[0].area;
    if (!(weight > 0. && weight <= edgeMeters * edgeMeters * (1. + 1.e-9))) {
        return {};
    }
    const auto center = scaleVector(moments[0].vector, 1. / weight);
    CutMoments result{weight * edgeMeters, scaleVector(center, edgeMeters)};
    const auto second = [&](int row, int column) {
        const double average =
            std::midpoint(projectAxis(moments[row].vector, column), projectAxis(moments[column].vector, row));
        return edgeMeters * edgeMeters * (average / weight - projectAxis(center, row) * projectAxis(center, column));
    };
    for (int row = 1; row <= 3; ++row) {
        std::array<double, 3> values{};
        for (int column = 1; column <= 3; ++column) {
            values[column - 1] = row == column
                                     ? second(row % 3 + 1, row % 3 + 1) + second((row + 1) % 3 + 1, (row + 1) % 3 + 1)
                                     : -second(row, column);
            if (!std::isfinite(values[column - 1])) {
                return {};
            }
        }
        if (!(values[row - 1] > 0.)) {
            return {};
        }
        result.inertiaPerKilogram[row - 1] = {values[0], values[1], values[2]};
    }
    return result;
}

} // namespace derivean::world
