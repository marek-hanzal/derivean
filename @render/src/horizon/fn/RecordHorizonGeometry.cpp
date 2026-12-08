#include "world/service/WorldRenderer.hpp"
#include "horizon/fn/RecordHorizonSeamPatch.hpp"
#include "gpu/type/GpuPlanetGlobeVertex.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <cstring>
#include <glm/geometric.hpp>
#include <utility>
#include <vector>

namespace derivean::render::world {

void WorldRenderer::resolveHorizonSubmission(SDL_GPUCommandBuffer* commandBuffer, bool submitted) const noexcept {
    if (commandBuffer == nullptr || horizonUploadCommandBuffer_ != commandBuffer) {
        return;
    }
    horizonUploadCommandBuffer_ = nullptr;
    horizon::resolveHorizonSeamPatchSubmission(horizonSeamPatchCache_, commandBuffer, submitted);
    if (!submitted) {
        // A cancelled upload can leave the destination with bytes from the previous cap or anchor.
        horizonGlobeVertexCount_ = 0U;
        nearHorizonGlobeVertexCount_ = 0U;
        horizonSeamPatchCache_ = {};
    }
}

void WorldRenderer::recordHorizonGeometry(
    SDL_GPUCommandBuffer* commandBuffer,
    const simulation::GpuSimulationEngine& gpuSimulationEngine,
    const engine::world::SimulationWorldState& worldState,
    SDL_GPUCopyPass* resetPass,
    std::uint32_t targetHorizonTier,
    bool drawLocalSurfaceDomains,
    bool hasPendingSurfaceShift
) const {
    const auto& planetGrid = worldState.planetGrid;
    if (planetGrid.totalCellCount > 0U && !planetGrid.cellDirections.empty() && !planetGrid.triangles.empty()) {
        const glm::vec3 anchorUp{
            static_cast<float>(worldState.surfaceAnchor.upAxis.coordinateX),
            static_cast<float>(worldState.surfaceAnchor.upAxis.coordinateY),
            static_cast<float>(worldState.surfaceAnchor.upAxis.coordinateZ),
        };
        const glm::vec3 firstCellDir{
            static_cast<float>(planetGrid.cellDirections[0].coordinateX),
            static_cast<float>(planetGrid.cellDirections[0].coordinateY),
            static_cast<float>(planetGrid.cellDirections[0].coordinateZ),
        };
        const bool planetGridChanged =
            (cachedHorizonPlanetCellCount_ != planetGrid.totalCellCount) ||
            (glm::length(firstCellDir - cachedHorizonFirstCellDirection_) > 1.0e-5f);
        const bool anchorDriftedForTier =
            (targetHorizonTier == 0U && glm::dot(anchorUp, cachedHorizonCapAnchor_) < 0.985f) ||
            (targetHorizonTier == 1U && glm::dot(anchorUp, cachedHorizonCapAnchor_) < 0.940f);
        const bool needsHorizonCapRebuild =
            (horizonGlobeVertexCount_ == 0U) ||
            (cachedHorizonCapTier_ != targetHorizonTier) ||
            planetGridChanged ||
            anchorDriftedForTier;
        const bool needsNearCollarRebuild =
            (targetHorizonTier == 0U) &&
            ((nearHorizonGlobeVertexCount_ == 0U) ||
             planetGridChanged ||
             (cachedHorizonCapTier_ != targetHorizonTier) ||
             (glm::dot(anchorUp, cachedNearHorizonCapAnchor_) < 0.99990f));

        const auto uploadVertexList = [&](
            const std::vector<engine::gpu::GpuPlanetGlobeVertex>& verts,
            SDL_GPUBuffer*& dstBuf,
            SDL_GPUTransferBuffer*& xferBuf,
            std::uint32_t& capacity,
            std::uint32_t& count
        ) {
            const std::uint32_t needed = static_cast<std::uint32_t>(verts.size());
            if (needed > capacity) {
                if (dstBuf != nullptr) {
                    SDL_ReleaseGPUBuffer(gpuDevice_, dstBuf);
                    dstBuf = nullptr;
                }
                if (xferBuf != nullptr) {
                    SDL_ReleaseGPUTransferBuffer(gpuDevice_, xferBuf);
                    xferBuf = nullptr;
                }
                const std::uint32_t newCap = std::max(needed, 4096U);
                const std::uint32_t bytes =
                    newCap * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetGlobeVertex));
                SDL_GPUBufferCreateInfo bufInfo{SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ, bytes, 0U};
                SDL_GPUTransferBufferCreateInfo xferInfo{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, bytes, 0U};
                dstBuf = SDL_CreateGPUBuffer(gpuDevice_, &bufInfo);
                xferBuf = SDL_CreateGPUTransferBuffer(gpuDevice_, &xferInfo);
                capacity = (dstBuf != nullptr && xferBuf != nullptr) ? newCap : 0U;
            }
            count = 0U;
            if (needed > 0U && needed <= capacity) {
                const std::uint32_t bytes =
                    needed * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetGlobeVertex));
                if (void* mapped = SDL_MapGPUTransferBuffer(gpuDevice_, xferBuf, true)) {
                    std::memcpy(mapped, verts.data(), bytes);
                    SDL_UnmapGPUTransferBuffer(gpuDevice_, xferBuf);
                    SDL_GPUTransferBufferLocation src{xferBuf, 0U};
                    SDL_GPUBufferRegion dst{dstBuf, 0U, bytes};
                    SDL_UploadToGPUBuffer(resetPass, &src, &dst, false);
                    horizonUploadCommandBuffer_ = commandBuffer;
                    count = needed;
                }
            }
        };

        if (needsHorizonCapRebuild || needsNearCollarRebuild) {
            const double capCosineThreshold =
                (planetGrid.totalCellCount <= 2048U || targetHorizonTier == 2U)
                    ? -1.1
                    : ((targetHorizonTier == 1U) ? 0.573 : 0.906);
            const double nearCollarCosine = (planetGrid.totalCellCount <= 2048U) ? 0.90 : 0.9985;
            std::vector<engine::gpu::GpuPlanetGlobeVertex> capVertices;
            std::vector<engine::gpu::GpuPlanetGlobeVertex> nearCollarVertices;
            if (needsHorizonCapRebuild) {
                capVertices.reserve((targetHorizonTier == 2U) ? (planetGrid.triangles.size() * 3U) : 16384U);
            }
            if (needsNearCollarRebuild) {
                nearCollarVertices.reserve(512U);
            }
            for (const auto& triangle : planetGrid.triangles) {
                std::uint32_t i0 = triangle.vertexIndices[0];
                std::uint32_t i1 = triangle.vertexIndices[1];
                std::uint32_t i2 = triangle.vertexIndices[2];
                const auto& d0 = planetGrid.cellDirections[i0];
                const auto& d1 = planetGrid.cellDirections[i1];
                const auto& d2 = planetGrid.cellDirections[i2];
                const double dot0 = derivean::simulation::math::computeDotProduct(d0, worldState.surfaceAnchor.upAxis);
                const double dot1 = derivean::simulation::math::computeDotProduct(d1, worldState.surfaceAnchor.upAxis);
                const double dot2 = derivean::simulation::math::computeDotProduct(d2, worldState.surfaceAnchor.upAxis);
                const double maxDot = std::max(dot0, std::max(dot1, dot2));
                const bool inOuterCap = needsHorizonCapRebuild && (capCosineThreshold <= -1.0 || maxDot >= capCosineThreshold);
                const bool inNearCollar = needsNearCollarRebuild && (maxDot >= nearCollarCosine);
                if (!inOuterCap && !inNearCollar) {
                    continue;
                }
                const auto edge1 = derivean::simulation::math::subtractVectors(d1, d0);
                const auto edge2 = derivean::simulation::math::subtractVectors(d2, d0);
                if (derivean::simulation::math::computeDotProduct(
                        derivean::simulation::math::computeCrossProduct(edge1, edge2), d0) < 0.0) {
                    std::swap(i1, i2);
                }
                const std::array<std::uint32_t, 3> orderedIndices{i0, i1, i2};
                for (const std::uint32_t cellIndex : orderedIndices) {
                    const auto& dir = planetGrid.cellDirections[cellIndex];
                    const engine::gpu::GpuPlanetGlobeVertex v{
                        .directionX = static_cast<float>(dir.coordinateX),
                        .directionY = static_cast<float>(dir.coordinateY),
                        .directionZ = static_cast<float>(dir.coordinateZ),
                        .cellIndex = cellIndex,
                    };
                    if (inOuterCap) {
                        capVertices.push_back(v);
                    }
                    if (inNearCollar) {
                        nearCollarVertices.push_back(v);
                    }
                }
            }
            if (needsHorizonCapRebuild) {
                uploadVertexList(
                    capVertices, horizonGlobeVertexBuffer_, horizonGlobeUploadBuffer_,
                    horizonGlobeVertexCapacity_, horizonGlobeVertexCount_
                );
                if (horizonGlobeVertexCount_ > 0U) {
                    cachedHorizonCapAnchor_ = anchorUp;
                    cachedHorizonPlanetCellCount_ = planetGrid.totalCellCount;
                    cachedHorizonCapTier_ = targetHorizonTier;
                    cachedHorizonFirstCellDirection_ = firstCellDir;
                }
            }
            if (needsNearCollarRebuild) {
                uploadVertexList(
                    nearCollarVertices, nearHorizonGlobeVertexBuffer_, nearHorizonGlobeUploadBuffer_,
                    nearHorizonGlobeVertexCapacity_, nearHorizonGlobeVertexCount_
                );
                if (nearHorizonGlobeVertexCount_ > 0U) {
                    cachedNearHorizonCapAnchor_ = anchorUp;
                }
            }
        }

        // The local mesh and shadow casters sample the seam in the coordinate frame of the GPU cells.
        // A queued shift has already advanced the camera's anchor, but the resident cells still use the old basis.
        const auto& seamPatchAnchor = hasPendingSurfaceShift
            ? gpuSimulationEngine.residentSurfaceAnchor()
            : worldState.surfaceAnchor;
        if (drawLocalSurfaceDomains && horizonSeamPatchBuffer_ != nullptr && horizonSeamPatchUploadBuffer_ != nullptr) {
            const auto triangleCount = horizon::recordHorizonSeamPatch(
                horizonSeamPatchCache_, gpuDevice_, commandBuffer, resetPass, horizonSeamPatchBuffer_,
                horizonSeamPatchUploadBuffer_, planetGrid, seamPatchAnchor
            );
            if (triangleCount.value_or(0U) == 0U) {
                horizonSeamPatchCache_ = {};
            } else if (horizonSeamPatchCache_.recordingCommandBuffer == commandBuffer) {
                horizonUploadCommandBuffer_ = commandBuffer;
            }
        }
    }
}

} // namespace derivean::render::world
