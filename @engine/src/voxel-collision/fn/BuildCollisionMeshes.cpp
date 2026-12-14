#include "voxel-collision/fn/BuildCollisionMeshes.hpp"
#include "voxel-collision/fn/CollisionCoordinates.hpp"

#include <Jolt/Physics/Collision/Shape/MeshShape.h>

#include <algorithm>
#include <array>
#include <climits>

namespace derivean::engine::voxelCollision {
namespace {

using voxelGrid::VoxelFace;
using voxelGrid::VoxelIndex;

// Outward, counterclockwise in Jolt's triangle convention. Each corner lies on the native cube.
constexpr std::array AllFaces{VoxelFace::negativeX, VoxelFace::positiveX, VoxelFace::negativeY,
                              VoxelFace::positiveY, VoxelFace::negativeZ, VoxelFace::positiveZ};
constexpr VoxelIndex FaceCorners[AllFaces.size()][4]{
    {{0, 0, 0}, {0, 0, 1}, {0, 1, 1}, {0, 1, 0}}, {{1, 0, 0}, {1, 1, 0}, {1, 1, 1}, {1, 0, 1}},
    {{0, 0, 0}, {1, 0, 0}, {1, 0, 1}, {0, 0, 1}}, {{0, 1, 0}, {0, 1, 1}, {1, 1, 1}, {1, 1, 0}},
    {{0, 0, 0}, {0, 1, 0}, {1, 1, 0}, {1, 0, 0}}, {{0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}},
};

[[nodiscard]] std::array<JPH::Float3, 4> quadCorners(world::Vector3Double base, std::size_t faceIndex) {
    std::array<JPH::Float3, 4> corners;
    for (std::size_t cornerIndex = 0; cornerIndex < corners.size(); ++cornerIndex) {
        const auto corner = FaceCorners[faceIndex][cornerIndex];
        corners[cornerIndex] = {static_cast<float>(base.coordinateX + corner.coordinateX * voxelGrid::VoxelEdgeMeters),
                                static_cast<float>(base.coordinateY + corner.coordinateY * voxelGrid::VoxelEdgeMeters),
                                static_cast<float>(base.coordinateZ + corner.coordinateZ * voxelGrid::VoxelEdgeMeters)};
    }
    return corners;
}

[[nodiscard]] std::expected<JPH::ShapeRefC, std::string> createMesh(const JPH::TriangleList& triangles) {
    if (triangles.empty()) {
        return JPH::ShapeRefC{};
    }
    JPH::MeshShapeSettings settings(triangles);
    if (settings.mIndexedTriangles.size() != triangles.size()) {
        return std::unexpected("Jolt removed a triangle from the native voxel surface");
    }
    settings.mPerTriangleUserData = true;
    const auto result = settings.Create();
    if (result.HasError()) {
        return std::unexpected(std::string("Jolt could not build the native voxel surface: ") +
                               result.GetError().c_str());
    }
    return JPH::ShapeRefC(result.Get().GetPtr());
}

} // namespace

std::expected<CollisionMeshes, std::string> buildCollisionMeshes(
    std::span<const voxelGrid::GeometryView> orderedRegions, VoxelIndex origin,
    std::span<const VoxelIndex> verifiedSupport) {
    std::vector<VoxelIndex> supportIndices(verifiedSupport.begin(), verifiedSupport.end());
    std::ranges::sort(supportIndices);
    supportIndices.erase(std::ranges::unique(supportIndices).begin(), supportIndices.end());
    std::size_t matchedSupport = 0;
    CollisionMeshes meshes;
    JPH::TriangleList matterTriangles;
    JPH::TriangleList supportTriangles;
    for (const auto& region : orderedRegions) {
        for (const auto& voxel : region->voxels) {
            const bool supported = std::ranges::binary_search(supportIndices, voxel.index);
            matchedSupport += supported;
            if (voxel.exposedFaces == 0) {
                continue;
            }
            if (!voxelGrid::containsVoxel(region->box, voxel.index)) {
                return std::unexpected("An exposed voxel lies outside its collision region");
            }
            const auto base = localCornerMeters(voxel.index, origin);
            for (std::size_t faceIndex = 0; faceIndex < AllFaces.size(); ++faceIndex) {
                const auto face = AllFaces[faceIndex];
                if (!voxelGrid::hasFace(voxel, face)) {
                    continue;
                }
                if (matterTriangles.size() > INT_MAX - 2) {
                    return std::unexpected("The native voxel surface exceeds Jolt's triangle limit");
                }
                const auto faceNumber = static_cast<std::uint32_t>(meshes.faces.size());
                const auto corners = quadCorners(base, faceIndex);
                meshes.faces.push_back({voxel.index, face, supported});
                matterTriangles.emplace_back(corners[0], corners[1], corners[2], 0, faceNumber);
                matterTriangles.emplace_back(corners[0], corners[2], corners[3], 0, faceNumber);
                if (supported) {
                    supportTriangles.push_back(matterTriangles[matterTriangles.size() - 2]);
                    supportTriangles.push_back(matterTriangles.back());
                }
            }
        }
    }
    if (matchedSupport != supportIndices.size()) {
        return std::unexpected("Verified support must refer to occupied native voxels in the collision regions");
    }
    auto matter = createMesh(matterTriangles);
    if (!matter) {
        return std::unexpected(std::move(matter.error()));
    }
    auto support = createMesh(supportTriangles);
    if (!support) {
        return std::unexpected(std::move(support.error()));
    }
    meshes.matter = std::move(*matter);
    meshes.support = std::move(*support);
    return meshes;
}

} // namespace derivean::engine::voxelCollision
