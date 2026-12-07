// Cohesive zero-allocation Delaunay spatial patch builder and epoch-keyed planetary vertex snapshot resolver for surface initialization and replay (#107, #111) (288 lines).
#include "gpu/fn/BuildGpuInitialBuffers.hpp"

#include "interior/fn/InteriorProperties.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <utility>

namespace derivean::engine::gpu {

namespace {

CompactPlanetCellSnapshot readLivePlanetCellSnapshot(
    const simulation::planet::PlanetState& livePlanetState,
    std::uint32_t totalCellCount,
    std::uint32_t cellIndex
) noexcept {
    const double fluidDepth = std::max(0.0, livePlanetState.fluidDepthMeters[cellIndex]);
    const bool hasWetColumnMomentum = fluidDepth > 0.0 &&
        cellIndex < livePlanetState.momentumComponentX.size() &&
        cellIndex < livePlanetState.momentumComponentY.size() &&
        cellIndex < livePlanetState.momentumComponentZ.size();
    const double depthEnthalpy = livePlanetState.depthTemperatureProduct[cellIndex];
    const float htHi = static_cast<float>(depthEnthalpy);
    const float htLo = static_cast<float>(depthEnthalpy - static_cast<double>(htHi));
    const bool hasChemCrust = livePlanetState.chemicalCrustThicknessMeters.size() >= totalCellCount;
    const bool hasFelsic = livePlanetState.crustFelsicFraction.size() >= totalCellCount;
    return CompactPlanetCellSnapshot{
        static_cast<float>(livePlanetState.bedrockElevationMeters[cellIndex]),
        static_cast<float>(fluidDepth),
        htHi,
        htLo,
        hasChemCrust ? static_cast<float>(livePlanetState.chemicalCrustThicknessMeters[cellIndex]) : 0.0f,
        hasFelsic ? static_cast<float>(livePlanetState.crustFelsicFraction[cellIndex]) : 0.0f,
        hasWetColumnMomentum ? static_cast<float>(livePlanetState.momentumComponentX[cellIndex]) : 0.0f,
        hasWetColumnMomentum ? static_cast<float>(livePlanetState.momentumComponentY[cellIndex]) : 0.0f,
        hasWetColumnMomentum ? static_cast<float>(livePlanetState.momentumComponentZ[cellIndex]) : 0.0f,
    };
}

template <typename ResolveVertexFn>
SurfacePlanetSpatialPatch buildSurfacePlanetSpatialPatchWithResolver(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    simulation::material::MaterialIdentifier primaryFluidMaterial,
    const voxel::SurfaceAnchor& surfaceAnchor,
    ResolveVertexFn&& resolveVertex
) {
    SurfacePlanetSpatialPatch patch{};
    patch.planetRadiusMeters = std::max(planetConfiguration.planetRadiusMeters, 1.0);
    patch.referenceFluidDepthMeters = std::max(planetConfiguration.referenceFluidDepthMeters, 1.0e-3);
    if (planetGrid.totalCellCount == 0U || planetGrid.triangles.empty()) {
        return patch;
    }

    const auto anchorLocation = simulation::sphere::locateDelaunayBarycentric(planetGrid, surfaceAnchor.anchorDirection);
    const std::uint32_t startTriangleIndex = anchorLocation.triangleIndex;
    if (startTriangleIndex >= static_cast<std::uint32_t>(planetGrid.triangles.size())) {
        return patch;
    }

    const bool differentiationActive =
        planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat &&
        planetConfiguration.interiorConfiguration.enableDifferentiationAndIsostasy;
    const float basaltSlot = differentiationActive
        ? static_cast<float>(simulation::material::computeGpuMaterialTableIndex(
              simulation::interior::resolveDifferentiatedCrustLithology(primaryFluidMaterial, 500.0, 0.50)
          ))
        : -1.0f;
    const float graniteSlot = differentiationActive
        ? static_cast<float>(simulation::material::computeGpuMaterialTableIndex(
              simulation::interior::resolveDifferentiatedCrustLithology(primaryFluidMaterial, 2500.0, 0.80)
          ))
        : -1.0f;

    // Zero-allocation best-first BFS outward from the anchor's Delaunay triangle collects the closest <=48
    // triangles (>150 km coverage radius around Domain 3's 23.2 km half-diagonal on a 110 km SCVT grid, #107, #111).
    // Maximum distinct visited candidates across 48 popped triangles (3 neighbors each) is 1 + 48 * 3 = 145 <= 192.
    struct FrontierCandidate {
        double alignment;
        std::uint32_t triangleIndex;
    };
    constexpr std::size_t kMaximumFrontierCapacity = kMaxSurfacePlanetPatchTriangles * 4U;
    std::array<FrontierCandidate, kMaximumFrontierCapacity> frontierHeap{};
    std::size_t frontierHeapCount = 0U;
    std::array<std::uint32_t, kMaximumFrontierCapacity> visitedTriangleIndices{};
    std::size_t visitedTriangleCount = 0U;

    const auto compareFrontierCandidate = [](const FrontierCandidate& left, const FrontierCandidate& right) noexcept {
        if (left.alignment != right.alignment) {
            return left.alignment < right.alignment;
        }
        return left.triangleIndex < right.triangleIndex;
    };
    auto pushCandidate = [&](std::uint32_t triangleIndex) noexcept {
        if (triangleIndex >= static_cast<std::uint32_t>(planetGrid.triangles.size()) ||
            visitedTriangleCount >= kMaximumFrontierCapacity ||
            frontierHeapCount >= kMaximumFrontierCapacity) {
            return;
        }
        for (std::size_t visitedIndex = 0U; visitedIndex < visitedTriangleCount; ++visitedIndex) {
            if (visitedTriangleIndices[visitedIndex] == triangleIndex) {
                return;
            }
        }
        visitedTriangleIndices[visitedTriangleCount++] = triangleIndex;
        const double alignment = simulation::math::computeDotProduct(
            planetGrid.triangles[triangleIndex].centroidDirection,
            surfaceAnchor.anchorDirection
        );
        frontierHeap[frontierHeapCount++] = FrontierCandidate{alignment, triangleIndex};
        std::push_heap(frontierHeap.begin(), frontierHeap.begin() + static_cast<std::ptrdiff_t>(frontierHeapCount), compareFrontierCandidate);
    };
    pushCandidate(startTriangleIndex);

    const auto projectColumnMomentum = [&surfaceAnchor](const CompactPlanetCellSnapshot& vertex) noexcept {
        const simulation::math::Vector3Double planetMomentum{
            vertex.momentumComponentX, vertex.momentumComponentY, vertex.momentumComponentZ
        };
        return std::array<float, 4>{
            static_cast<float>(simulation::math::computeDotProduct(planetMomentum, surfaceAnchor.eastAxis)),
            static_cast<float>(simulation::math::computeDotProduct(planetMomentum, surfaceAnchor.northAxis)),
            static_cast<float>(simulation::math::computeDotProduct(planetMomentum, surfaceAnchor.upAxis)),
            0.0f,
        };
    };

    while (frontierHeapCount > 0U && patch.triangleCount < kMaxSurfacePlanetPatchTriangles) {
        std::pop_heap(frontierHeap.begin(), frontierHeap.begin() + static_cast<std::ptrdiff_t>(frontierHeapCount), compareFrontierCandidate);
        const std::uint32_t triIndex = frontierHeap[--frontierHeapCount].triangleIndex;
        const auto& tri = planetGrid.triangles[triIndex];
        for (const std::uint32_t neighborTri : tri.neighborTriangleIndices) {
            pushCandidate(neighborTri);
        }

        const std::uint32_t i0 = tri.vertexIndices[0];
        const std::uint32_t i1 = tri.vertexIndices[1];
        const std::uint32_t i2 = tri.vertexIndices[2];
        const auto& v0 = planetGrid.cellDirections[i0];
        const auto& v1 = planetGrid.cellDirections[i1];
        const auto& v2 = planetGrid.cellDirections[i2];

        const auto c0 = simulation::math::computeCrossProduct(v1, v2);
        const auto c1 = simulation::math::computeCrossProduct(v2, v0);
        const auto c2 = simulation::math::computeCrossProduct(v0, v1);
        const double det = simulation::math::computeDotProduct(v0, c0);
        if (std::abs(det) < 1.0e-18) {
            continue;
        }
        const double invDet = 1.0 / det;
        const auto projectToAnchorEnu = [&](const simulation::math::Vector3Double& vec, float wVal) {
            const auto scaled = simulation::math::scaleVector(vec, invDet);
            return std::array<float, 4>{
                static_cast<float>(simulation::math::computeDotProduct(scaled, surfaceAnchor.eastAxis)),
                static_cast<float>(simulation::math::computeDotProduct(scaled, surfaceAnchor.northAxis)),
                static_cast<float>(simulation::math::computeDotProduct(scaled, surfaceAnchor.upAxis)),
                wVal,
            };
        };

        const CompactPlanetCellSnapshot s0 = resolveVertex(i0);
        const CompactPlanetCellSnapshot s1 = resolveVertex(i1);
        const CompactPlanetCellSnapshot s2 = resolveVertex(i2);
        patch.triangles[patch.triangleCount++] = GpuSurfacePlanetDelaunayTriangle{
            projectToAnchorEnu(c0, s0.bedrockElevationMeters),
            projectToAnchorEnu(c1, s1.bedrockElevationMeters),
            projectToAnchorEnu(c2, s2.bedrockElevationMeters),
            std::array<float, 4>{s0.fluidDepthMeters, s1.fluidDepthMeters, s2.fluidDepthMeters, 0.0f},
            std::array<float, 4>{s0.depthEnthalpyHigh, s1.depthEnthalpyHigh, s2.depthEnthalpyHigh, 0.0f},
            std::array<float, 4>{s0.depthEnthalpyLow, s1.depthEnthalpyLow, s2.depthEnthalpyLow, 0.0f},
            std::array<float, 4>{
                s0.chemicalCrustThicknessMeters,
                s1.chemicalCrustThicknessMeters,
                s2.chemicalCrustThicknessMeters,
                basaltSlot,
            },
            std::array<float, 4>{
                s0.crustFelsicFraction,
                s1.crustFelsicFraction,
                s2.crustFelsicFraction,
                graniteSlot,
            },
            projectColumnMomentum(s0),
            projectColumnMomentum(s1),
            projectColumnMomentum(s2),
        };
    }

    patch.hasSpatialSamples = (patch.triangleCount > 0U);
    return patch;
}

} // namespace

SurfacePlanetSpatialPatch sampleSurfacePlanetSpatialPatch(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    const simulation::planet::PlanetState& livePlanetState,
    const voxel::SurfaceAnchor& surfaceAnchor
) noexcept {
    if (planetGrid.totalCellCount == 0U || planetGrid.triangles.empty() ||
        livePlanetState.fluidDepthMeters.size() < planetGrid.totalCellCount ||
        livePlanetState.bedrockElevationMeters.size() < planetGrid.totalCellCount ||
        livePlanetState.depthTemperatureProduct.size() < planetGrid.totalCellCount) {
        SurfacePlanetSpatialPatch patch{};
        patch.planetRadiusMeters = std::max(planetConfiguration.planetRadiusMeters, 1.0);
        patch.referenceFluidDepthMeters = std::max(planetConfiguration.referenceFluidDepthMeters, 1.0e-3);
        return patch;
    }
    return buildSurfacePlanetSpatialPatchWithResolver(
        planetGrid,
        planetConfiguration,
        livePlanetState.primaryFluidMaterial,
        surfaceAnchor,
        [&](std::uint32_t cellIndex) noexcept {
            return readLivePlanetCellSnapshot(livePlanetState, planetGrid.totalCellCount, cellIndex);
        }
    );
}

SurfacePlanetSpatialPatch sampleSurfacePlanetSpatialPatchAndCaptureVertices(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    const simulation::planet::PlanetState& livePlanetState,
    const voxel::SurfaceAnchor& surfaceAnchor,
    std::uint64_t planetSnapshotEpoch,
    std::unordered_map<std::uint64_t, CompactPlanetCellSnapshot>& outVertexSnapshots
) {
    if (planetGrid.totalCellCount == 0U || planetGrid.triangles.empty() ||
        livePlanetState.fluidDepthMeters.size() < planetGrid.totalCellCount ||
        livePlanetState.bedrockElevationMeters.size() < planetGrid.totalCellCount ||
        livePlanetState.depthTemperatureProduct.size() < planetGrid.totalCellCount) {
        SurfacePlanetSpatialPatch patch{};
        patch.planetRadiusMeters = std::max(planetConfiguration.planetRadiusMeters, 1.0);
        patch.referenceFluidDepthMeters = std::max(planetConfiguration.referenceFluidDepthMeters, 1.0e-3);
        return patch;
    }
    return buildSurfacePlanetSpatialPatchWithResolver(
        planetGrid,
        planetConfiguration,
        livePlanetState.primaryFluidMaterial,
        surfaceAnchor,
        [&](std::uint32_t cellIndex) {
            const CompactPlanetCellSnapshot snapshot =
                readLivePlanetCellSnapshot(livePlanetState, planetGrid.totalCellCount, cellIndex);
            outVertexSnapshots.try_emplace(makePlanetCellSnapshotKey(planetSnapshotEpoch, cellIndex), snapshot);
            return snapshot;
        }
    );
}

SurfacePlanetSpatialPatch reconstructSurfacePlanetSpatialPatchFromSnapshots(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    simulation::material::MaterialIdentifier primaryFluidMaterial,
    const voxel::SurfaceAnchor& surfaceAnchor,
    std::uint64_t planetSnapshotEpoch,
    const std::unordered_map<std::uint64_t, CompactPlanetCellSnapshot>& vertexSnapshots
) noexcept {
    bool allVerticesFound = true;
    SurfacePlanetSpatialPatch patch = buildSurfacePlanetSpatialPatchWithResolver(
        planetGrid,
        planetConfiguration,
        primaryFluidMaterial,
        surfaceAnchor,
        [&](std::uint32_t cellIndex) noexcept {
            const auto found = vertexSnapshots.find(makePlanetCellSnapshotKey(planetSnapshotEpoch, cellIndex));
            if (found != vertexSnapshots.end()) {
                return found->second;
            }
            allVerticesFound = false;
            return CompactPlanetCellSnapshot{};
        }
    );
    if (!allVerticesFound) {
        patch.hasSpatialSamples = false;
        patch.triangleCount = 0U;
    }
    return patch;
}

} // namespace derivean::engine::gpu
