#pragma once

#include "spherical-multigrid/schema/TangentBlockMultigridOperator.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::crustalSurface {

struct FlatChordTriangleFrame {
    double unitSphereArea = 0.0;
    std::array<double, 3> gradientAlongAxisU{};
    std::array<double, 3> gradientAlongAxisW{};
    // For each local vertex, maps local tangent (east, north) -> in-plane (axisU, axisW) in row-major 2x2 layout.
    std::array<std::array<double, 4>, 3> tangentProjectionMatrices{};
    bool valid = false;
};

struct TriangleSymmetricStrainRate {
    double epsilonAxisUUPerSecond = 0.0;
    double epsilonAxisWWPerSecond = 0.0;
    double epsilonAxisUWPerSecond = 0.0;
};

// Evaluates the flat-chord P1 symmetric in-plane strain-rate tensor (epsilonUU, epsilonWW, epsilonUW) [1/s] from the
// three triangle vertex tangent velocities in (east, north) coordinates. Exact zero (< 1e-16) for all 3D rigid-body
// spherical rotations.
[[nodiscard]] inline TriangleSymmetricStrainRate evaluateTriangleSymmetricStrainRate(
    const FlatChordTriangleFrame& frame, double inversePlanetRadiusPerMeter,
    const std::array<double, 3>& vertexVelocityEastMetersPerSecond,
    const std::array<double, 3>& vertexVelocityNorthMetersPerSecond) noexcept {
    double strainAxisUU = 0.0;
    double strainAxisWW = 0.0;
    double engineeringShearUW = 0.0;
    for (std::size_t localVertex = 0U; localVertex < 3U; ++localVertex) {
        const double velocityEast = vertexVelocityEastMetersPerSecond[localVertex];
        const double velocityNorth = vertexVelocityNorthMetersPerSecond[localVertex];
        const auto& projection = frame.tangentProjectionMatrices[localVertex];
        const double velocityU = projection[0] * velocityEast + projection[1] * velocityNorth;
        const double velocityW = projection[2] * velocityEast + projection[3] * velocityNorth;
        strainAxisUU += frame.gradientAlongAxisU[localVertex] * velocityU;
        strainAxisWW += frame.gradientAlongAxisW[localVertex] * velocityW;
        engineeringShearUW +=
            frame.gradientAlongAxisW[localVertex] * velocityU + frame.gradientAlongAxisU[localVertex] * velocityW;
    }
    return TriangleSymmetricStrainRate{
        .epsilonAxisUUPerSecond = strainAxisUU * inversePlanetRadiusPerMeter,
        .epsilonAxisWWPerSecond = strainAxisWW * inversePlanetRadiusPerMeter,
        .epsilonAxisUWPerSecond = 0.5 * engineeringShearUW * inversePlanetRadiusPerMeter,
    };
}

// Computes flat-chord Delaunay P1 linear finite-element geometry on the unit sphere. Every 3D rigid-body
// spherical rotation restricts to a pure in-plane rigid motion on each flat chord triangle, guaranteeing
// zero symmetric strain (< 1e-16) for all rigid rotations.
[[nodiscard]] FlatChordTriangleFrame computeFlatChordTriangleFrame(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, std::uint32_t triangleIndex) noexcept;

// Builds the 3x2 unit-sphere strain-rate matrix mapping vertex tangent (east, north) -> (epsilonUU, epsilonWW,
// shearGammaUW).
[[nodiscard]] std::array<double, 6> buildVertexStrainMatrix(const FlatChordTriangleFrame& frame,
                                                            std::size_t localVertex) noexcept;

// Computes the bitwise-symmetric plane-stress thin viscous sheet 2x2 block plus optional Kaus et al. (2010)
// implicit free-surface divergence stabilization (identically zero for rigid rotations and incompressible shear):
// stiffnessScale * strainMatrixP^T * [[2, 1, 0], [1, 2, 0], [0, 0, 0.5]] * strainMatrixQ +
// stabilizationScale * (divP^T * divQ).
[[nodiscard]] sphericalMultigrid::Block2x2 computeSymmetricThinSheetBlock(const std::array<double, 6>& strainMatrixP,
                                                                          const std::array<double, 6>& strainMatrixQ,
                                                                          double stiffnessScale,
                                                                          double stabilizationScale = 0.0) noexcept;

} // namespace derivean::simulation::crustalSurface
