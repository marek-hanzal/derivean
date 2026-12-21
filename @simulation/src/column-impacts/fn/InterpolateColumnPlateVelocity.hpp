#pragma once

#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::simulation::columnImpacts {

// Evaluates chord-length-normalized tangent plate velocity at unitDirection using barycentric Delaunay interpolation.
[[nodiscard]] inline core::Vector3Double interpolateTangentPlateVelocity(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::span<const core::Vector3Double> cellPlateVelocityVectors,
    const core::Vector3Double& unitDirection, std::uint32_t& triangleHintInOut) noexcept {
    const auto location =
        world::voronoiSphere::locateDelaunayBarycentricWithHint(grid, unitDirection, triangleHintInOut, false);
    core::Vector3Double blendedVelocity{};
    core::Vector3Double blendedPosition{};
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const std::uint32_t vertex = location.vertexCellIndices[corner];
        const auto& vertexVelocity = cellPlateVelocityVectors[vertex];
        const auto& vertexDirection = grid.cellDirections[vertex];
        const double weight = location.barycentricWeights[corner];
        blendedVelocity.coordinateX += weight * vertexVelocity.coordinateX;
        blendedVelocity.coordinateY += weight * vertexVelocity.coordinateY;
        blendedVelocity.coordinateZ += weight * vertexVelocity.coordinateZ;
        blendedPosition.coordinateX += weight * vertexDirection.coordinateX;
        blendedPosition.coordinateY += weight * vertexDirection.coordinateY;
        blendedPosition.coordinateZ += weight * vertexDirection.coordinateZ;
    }
    const double chordLength = core::computeVectorLength(blendedPosition);
    if (chordLength > 1.0e-12) {
        blendedVelocity = core::scaleVector(blendedVelocity, 1.0 / chordLength);
    }
    const double radialComponent = core::computeDotProduct(blendedVelocity, unitDirection);
    return core::subtractVectors(blendedVelocity, core::scaleVector(unitDirection, radialComponent));
}

} // namespace derivean::simulation::columnImpacts
