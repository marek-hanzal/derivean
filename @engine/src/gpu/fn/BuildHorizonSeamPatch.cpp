#include "gpu/fn/BuildHorizonSeamPatch.hpp"
#include "gpu/fn/ComputeDelaunayDualBasis.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <queue>
#include <unordered_set>
#include <utility>

namespace derivean::engine::gpu {

std::uint32_t buildHorizonSeamPatchTriangles(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const voxel::SurfaceAnchor& surfaceAnchor,
    std::array<GpuHorizonSeamTriangle, kMaxHorizonSeamTriangles>& outTriangles
) noexcept {
    if (planetGrid.totalCellCount == 0U || planetGrid.cellDirections.empty() || planetGrid.triangles.empty()) {
        return 0U;
    }

    const auto anchorLoc =
        simulation::sphere::locateDelaunayBarycentric(planetGrid, surfaceAnchor.anchorDirection);
    if (anchorLoc.triangleIndex >= static_cast<std::uint32_t>(planetGrid.triangles.size())) {
        return 0U;
    }

    std::uint32_t seamCount = 0U;
    using Candidate = std::pair<double, std::uint32_t>;
    std::priority_queue<Candidate> frontier;
    std::unordered_set<std::uint32_t> visited;
    visited.reserve(kMaxHorizonSeamTriangles * 3U);

    const auto pushCand = [&](std::uint32_t triIdx) {
        if (triIdx >= static_cast<std::uint32_t>(planetGrid.triangles.size()) || !visited.insert(triIdx).second) {
            return;
        }
        const auto& t = planetGrid.triangles[triIdx];
        const double bestDot = std::max(
            simulation::math::computeDotProduct(
                planetGrid.cellDirections[t.vertexIndices[0]], surfaceAnchor.anchorDirection
            ),
            std::max(
                simulation::math::computeDotProduct(
                    planetGrid.cellDirections[t.vertexIndices[1]], surfaceAnchor.anchorDirection
                ),
                simulation::math::computeDotProduct(
                    planetGrid.cellDirections[t.vertexIndices[2]], surfaceAnchor.anchorDirection
                )
            )
        );
        frontier.emplace(bestDot, triIdx);
    };

    pushCand(anchorLoc.triangleIndex);
    while (!frontier.empty() && seamCount < kMaxHorizonSeamTriangles) {
        const std::uint32_t triIdx = frontier.top().second;
        frontier.pop();
        const auto& tri = planetGrid.triangles[triIdx];
        for (const std::uint32_t nb : tri.neighborTriangleIndices) {
            pushCand(nb);
        }
        const std::uint32_t i0 = tri.vertexIndices[0];
        const std::uint32_t i1 = tri.vertexIndices[1];
        const std::uint32_t i2 = tri.vertexIndices[2];
        const auto& v0 = planetGrid.cellDirections[i0];
        const auto& v1 = planetGrid.cellDirections[i1];
        const auto& v2 = planetGrid.cellDirections[i2];
        const auto dualBasis = computeDelaunayDualBasis(v0, v1, v2, surfaceAnchor);
        if (!dualBasis) {
            continue;
        }
        outTriangles[seamCount++] = GpuHorizonSeamTriangle{
            (*dualBasis)[0], i0,
            (*dualBasis)[1], i1,
            (*dualBasis)[2], i2,
        };
    }
    return seamCount;
}

} // namespace derivean::engine::gpu
