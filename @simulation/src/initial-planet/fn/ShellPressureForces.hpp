#pragma once
#include "hydrostatic-balance/schema/OccupiedShell.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <array>
#include <cmath>
#include <expected>
#include <format>
#include <map>
#include <numeric>
#include <span>
#include <string>
#include <tuple>
#include <vector>

namespace derivean::simulation::initialPlanet {
// Reconstruct quadratic face tractions p(u) = (1-u) p_inner + u p_outer + c u(1-u) directly
// from each shell prism's three recovered S04 tetrahedron pressures (simplex means at u = 1/4, 1/2, 3/4).
[[nodiscard]] inline std::expected<std::vector<world::Vector3Double>, std::string> shellPressureForces(
    const world::MaterialFields& fields, std::span<const hydrostatic::balance::OccupiedShell> shells,
    std::span<const thermodynamics::ThermodynamicState> materialStates) {
    const auto vertexCoordinates = [](world::Vector3Double point) {
        return std::tuple{point.coordinateX, point.coordinateY, point.coordinateZ};
    };
    const auto boundaryFaceKey = [&](const world::BoundaryPlane& plane) {
        const auto& corners = plane.cornersMeters;
        return std::array{vertexCoordinates(corners[0]), vertexCoordinates(corners[1]), vertexCoordinates(corners[2])};
    };
    const auto& extents = fields.extents;
    const auto faceCount = shells.size() > 1 ? shells[1].firstPoint : extents.size();
    std::vector<world::Vector3Double> forces(extents.size());
    using PendingFaces = std::map<decltype(boundaryFaceKey(world::BoundaryPlane{})), std::pair<std::size_t, double>>;
    PendingFaces pending;
    const auto addTraction = [&](std::size_t point, const world::BoundaryPlane& plane, double pressurePascals) {
        const auto [entry, first] = pending.try_emplace(boundaryFaceKey(plane), point, pressurePascals);
        if (!first) {
            const auto [neighbor, otherPressure] = entry->second;
            const double sharedPressure = std::midpoint(pressurePascals, otherPressure);
            const auto force = world::scaleVector(plane.inward, 0.5 * sharedPressure);
            forces[point] = world::addVectors(forces[point], force);
            forces[neighbor] = world::subtractVectors(forces[neighbor], force);
            pending.erase(entry);
        }
        return pressurePascals > 0 && std::isfinite(pressurePascals);
    };

    for (std::size_t face = 0; face < faceCount; ++face) {
        for (std::size_t layer = 0; layer < shells.size(); ++layer) {
            const auto& shell = shells[layer];
            const bool surface = layer + 1 == shells.size();
            const auto start = shell.firstPoint + face * shell.pointsPerFace;
            double innerPressure = 0;
            double outerPressure = 0;
            double curvature = 0;
            if (layer == 0) {
                const double centerMean = materialStates[start].pressurePascals;
                if (surface) {
                    outerPressure = 0;
                } else {
                    const auto nextStart = shells[1].firstPoint + face * shells[1].pointsPerFace;
                    const double nextInner = materialStates[nextStart].pressurePascals;
                    const double nextMiddle = materialStates[nextStart + 1].pressurePascals;
                    const double nextOuter = materialStates[nextStart + 2].pressurePascals;
                    const double nextCurvature = 20 * (nextMiddle - 0.5 * (nextInner + nextOuter));
                    outerPressure = 0.5 * (nextInner + nextOuter) - 0.15 * nextCurvature + (nextInner - nextOuter);
                }
                // Regular central pressure p(u) = p_c - (p_c - p_out) u^2 has simplex mean (2 p_c + 3 p_out) / 5.
                innerPressure = outerPressure + 2.5 * (centerMean - outerPressure);
                curvature = innerPressure - outerPressure;
            } else {
                const double innerTetrahedron = materialStates[start].pressurePascals;
                const double middleTetrahedron = materialStates[start + 1].pressurePascals;
                const double outerTetrahedron = materialStates[start + 2].pressurePascals;
                curvature = 20 * (middleTetrahedron - 0.5 * (innerTetrahedron + outerTetrahedron));
                const double midpointPressure = 0.5 * (innerTetrahedron + outerTetrahedron) - 0.15 * curvature;
                innerPressure = midpointPressure + (innerTetrahedron - outerTetrahedron);
                outerPressure = surface ? 0 : midpointPressure - (innerTetrahedron - outerTetrahedron);
            }
            if (!(innerPressure > outerPressure && outerPressure >= 0 && std::isfinite(innerPressure) &&
                  std::isfinite(outerPressure) && std::isfinite(curvature))) {
                return std::unexpected(std::format("S07 point {}. invalid reconstructed shell pressures", start));
            }
            for (std::size_t offset = 0; offset < shell.pointsPerFace; ++offset) {
                const auto point = start + offset;
                const std::size_t outerCorners = layer == 0 ? 3 : offset + 1;
                const auto planes = world::volumePlanes(extents[point]);
                for (std::size_t opposite = 0; opposite < planes.size(); ++opposite) {
                    const auto onOuter = outerCorners - (opposite >= 4 - outerCorners ? 1 : 0);
                    if (onOuter == 3 && surface) {
                        continue;
                    }
                    const double mean = std::lerp(innerPressure, outerPressure, onOuter / 3.0) +
                                        (onOuter == 1 || onOuter == 2 ? curvature / 6 : 0);
                    if (!addTraction(point, planes[opposite], mean)) {
                        return std::unexpected(std::format("S07 point {}. invalid reconstructed face pressure", point));
                    }
                }
            }
        }
    }
    if (!pending.empty()) {
        return std::unexpected(
            std::format("S07 point {}. unpaired interior hydrostatic face", pending.begin()->second.first));
    }
    return forces;
}
} // namespace derivean::simulation::initialPlanet
