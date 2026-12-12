#pragma once

#include "world-face/schema/FacePart.hpp"
#include "world-volume/fn/Coordinates.hpp"
#include "world-volume/fn/Quadrature.hpp"

namespace derivean::world {

// The vector integrates the varying normal. Its length can be smaller than the curved area.
inline void measureFace(FacePart& part, const WorldGrid& grid, std::uint32_t block, unsigned side,
                        const VolumeBounds& overlap, bool reverse) {
    const auto bounds = metricBounds(grid, block, overlap);
    const unsigned axis = side / 2;
    const double fixed = bounds.lower[axis];
    std::array<double, 3> normal{};
    double area = 0.;
    if (block == centerBlock) {
        area = 1.;
        for (unsigned tangent = 0; tangent < 3; ++tangent) {
            if (tangent != axis) {
                area *= bounds.upper[tangent] - bounds.lower[tangent];
            }
        }
        normal[axis] = area;
    } else if (axis == 2) {
        const auto [plane, sphere] = radialCoefficients(grid, fixed);
        // Cross the two derivatives of (plane + sphere/length) * (across,up,1).
        integratePanel(bounds, [&](double across, double up, double weight) {
            const double length = std::sqrt(1. + across * across + up * up);
            const double weightedScale = weight * (plane + sphere / length);
            const double radial = sphere / (length * length * length);
            const Vector3Double contribution{weightedScale * radial * across, weightedScale * radial * up,
                                             weightedScale * (plane + radial)};
            area += computeVectorLength(contribution);
            normal[0] += contribution.coordinateX;
            normal[1] += contribution.coordinateY;
            normal[2] += contribution.coordinateZ;
        });
    } else {
        const unsigned tangent = 1 - axis;
        const auto [innerPlane, innerSphere] = radialCoefficients(grid, bounds.lower[2]);
        const auto [outerPlane, outerSphere] = radialCoefficients(grid, bounds.upper[2]);
        // A side lies in a single plane through the origin. Integrate scale analytically.
        integrateCoordinate(bounds.lower[tangent], bounds.upper[tangent], [&](double along, double weight) {
            const double length = std::sqrt(1. + along * along + fixed * fixed);
            const double inner = innerPlane + innerSphere / length;
            const double outer = outerPlane + outerSphere / length;
            normal[axis] += weight * scaleThickness(grid, bounds, length) * (outer + inner) * 0.5;
        });
        normal[2] = -fixed * normal[axis];
        area = std::sqrt(1. + fixed * fixed) * normal[axis];
    }
    part.areaSquareMeters = area;
    const auto oriented = orientVector(block, normal[0], normal[1], normal[2]);
    part.outwardAreaVectorSquareMeters = scaleVector(oriented, ((side % 2 == 1) != reverse) ? 1. : -1.);
}

} // namespace derivean::world
