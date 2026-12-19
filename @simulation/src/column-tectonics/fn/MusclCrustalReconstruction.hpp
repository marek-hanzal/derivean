#pragma once

#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnTectonics {

// Second-order unstructured finite-volume TVD MUSCL reconstruction on VoronoiSphereGrid using exact Green-Gauss
// surface gradients and the edge-wise unstructured TVD ratio of Darwish & Moukalled (2003, Eq. 20) with van Leer's
// (1977) Monotonized Central (MC) flux limiter:
//   Delta_+ = q_D - q_U,   Delta_- = 2 * (grad q_U . d_UD) - Delta_+,   r = Delta_- / Delta_+
//   psi_MC(r) = max(0, min(2r, (1 + r)/2, 2)),   q_face = q_U + 0.5 * psi_MC(r) * Delta_+
// Because 0 <= 0.5 * psi_MC(r) <= 1, q_face stays strictly bounded inside [min(q_U, q_D), max(q_U, q_D)] (strict
// positivity & TVD stability for CFL <= 0.5) while sharpening steep continent-ocean coastlines instead of collapsing to
// first-order upwind (unlike vertex-isotropic Barth-Jespersen, which clips to 0 on flat plateau edges).
struct CrustalScalarGradients {
    std::vector<core::Vector3Double> basaltGradientPerMeter;
    std::vector<core::Vector3Double> felsicGradientPerMeter;
    std::vector<core::Vector3Double> keelGradientPerMeter;

    // Fused single-pass Green-Gauss gradient evaluation for basalt, felsic, and cratonic keel thickness fields.
    void computeFused(const world::voronoiSphere::VoronoiSphereGrid& grid, std::span<const double> basaltMeters,
                      std::span<const double> felsicMeters, std::span<const double> keelMeters) {
        const std::uint32_t cellCount = grid.totalCellCount;
        basaltGradientPerMeter.assign(cellCount, core::Vector3Double{});
        felsicGradientPerMeter.assign(cellCount, core::Vector3Double{});
        keelGradientPerMeter.assign(cellCount, core::Vector3Double{});
        if (cellCount == 0U) {
            return;
        }

        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double selfBasalt = basaltMeters[cellIndex];
            const double selfFelsic = felsicMeters[cellIndex];
            const double selfKeel = keelMeters[cellIndex];
            const double inverseArea = 1.0 / std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
            const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];

            core::Vector3Double basaltGradient{};
            core::Vector3Double felsicGradient{};
            core::Vector3Double keelGradient{};
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                const auto& edge = grid.edges[edgeIndex];
                const bool isFirst = (edge.firstCellIndex == cellIndex);
                const std::uint32_t neighborIndex = isFirst ? edge.secondCellIndex : edge.firstCellIndex;
                const auto& tangent = isFirst ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;
                const double halfLength = 0.5 * edge.edgeLengthMeters;

                const double basaltWeight = (basaltMeters[neighborIndex] - selfBasalt) * halfLength;
                const double felsicWeight = (felsicMeters[neighborIndex] - selfFelsic) * halfLength;
                const double keelWeight = (keelMeters[neighborIndex] - selfKeel) * halfLength;
                basaltGradient.coordinateX += tangent.coordinateX * basaltWeight;
                basaltGradient.coordinateY += tangent.coordinateY * basaltWeight;
                basaltGradient.coordinateZ += tangent.coordinateZ * basaltWeight;
                felsicGradient.coordinateX += tangent.coordinateX * felsicWeight;
                felsicGradient.coordinateY += tangent.coordinateY * felsicWeight;
                felsicGradient.coordinateZ += tangent.coordinateZ * felsicWeight;
                keelGradient.coordinateX += tangent.coordinateX * keelWeight;
                keelGradient.coordinateY += tangent.coordinateY * keelWeight;
                keelGradient.coordinateZ += tangent.coordinateZ * keelWeight;
            }

            const auto& normal = grid.cellDirections[cellIndex];
            const auto projectTangent = [&](const core::Vector3Double& rawGradient) noexcept {
                const core::Vector3Double scaled = core::scaleVector(rawGradient, inverseArea);
                return core::subtractVectors(scaled,
                                             core::scaleVector(normal, core::computeDotProduct(scaled, normal)));
            };
            basaltGradientPerMeter[cellIndex] = projectTangent(basaltGradient);
            felsicGradientPerMeter[cellIndex] = projectTangent(felsicGradient);
            keelGradientPerMeter[cellIndex] = projectTangent(keelGradient);
        }
    }

    [[nodiscard]] static double evaluateUnstructuredTvdFaceValue(const world::voronoiSphere::VoronoiSphereEdge& edge,
                                                                 std::uint32_t upwindCellIndex, double upwindValue,
                                                                 double downwindValue,
                                                                 const core::Vector3Double& upwindGradient,
                                                                 bool useCompressiveSuperbee) noexcept {
        const double downwindDifference = downwindValue - upwindValue;
        if (!(std::abs(downwindDifference) > 1.0e-30)) {
            return std::max(0.0, upwindValue);
        }
        const auto& tangent =
            (edge.firstCellIndex == upwindCellIndex) ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;
        const double projectedGradientDifference =
            edge.centerDistanceMeters * core::computeDotProduct(upwindGradient, tangent);
        const double farUpwindDifference = 2.0 * projectedGradientDifference - downwindDifference;
        const double smoothnessRatio = farUpwindDifference / downwindDifference;
        if (!(smoothnessRatio > 0.0)) {
            return std::max(0.0, upwindValue);
        }
        // Roe's Superbee (Sweby 1984) sharpens binary continent-ocean coastlines against 2D hex diffusion while
        // van Leer's (1977) MC preserves smooth basalt profiles; both satisfy 0 <= 0.5*psi <= 1 (strictly bounded TVD).
        const double limiter = useCompressiveSuperbee
                                   ? std::max(std::min(2.0 * smoothnessRatio, 1.0), std::min(smoothnessRatio, 2.0))
                                   : std::min({2.0 * smoothnessRatio, 0.5 * (1.0 + smoothnessRatio), 2.0});
        return std::max(0.0, upwindValue + 0.5 * limiter * downwindDifference);
    }
};

} // namespace derivean::simulation::columnTectonics
