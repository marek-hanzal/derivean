#pragma once

#include "camera/type/Camera.hpp"
#include "cubes/type/CubeBatch.hpp"
#include "game/type/Frame.hpp"
#include "gpu/type/GpuContext.hpp"
#include "sky/type/GpuUniforms.hpp"

#include <array>
#include <cstdint>
#include <unordered_map>
#include <vector>

namespace derivean::render {

struct TerrainStats {
    uint64_t terrainFaces{};
    uint64_t waterFaces{};
    uint32_t drawCalls{};
    float batchFillRatio{1.0f}; // activeFaceLimit / liveFaceCount across static terrain & far-water batches (1.0 = ideal)
};

// Manages packed 4-word GPU storage batches for voxels (level 0), 14 far-cube LOD rings, water sheets, and 4-cascade sun shadows.
class TerrainRenderer {
public:
    bool init(GpuContext& gpu);
    void resetWorld(SDL_GPUDevice* device);
    void destroy(SDL_GPUDevice* device);

    // Consumes incremental chunk/far-cube deltas from `@engine::Frame` and uploads dirty GPU spans.
    void ingestFrame(const derivean::Frame& frame, const CameraMatrices& cam,
                     SDL_GPUDevice* device, SDL_GPUCopyPass* copyPass,
                     std::vector<SDL_GPUTransferBuffer*>& frameStaging);

    // Renders 4 orthographic sun shadow cascades into `gpu.shadowMap(0..3)`.
    void drawShadows(SDL_GPUCommandBuffer* cmd, const GpuContext& gpu,
                     const derivean::Frame& frame, const CameraMatrices& cam,
                     const SkyUniforms& sky, ShadowFragUniforms& outShadowUniforms);

    // Draws opaque voxel & far-cube terrain into the active HDR+Depth render pass.
    void drawTerrain(SDL_GPUCommandBuffer* cmd, SDL_GPURenderPass* pass, const GpuContext& gpu,
                     SDL_GPUTexture* snowTex, SDL_GPUTexture* waterFlowTex, SDL_GPUTexture* meltTex,
                     const derivean::Frame& frame, const CameraMatrices& cam,
                     const SkyUniforms& sky, const ShadowFragUniforms& shadowUniforms,
                     float elapsedSec);

    // Draws standing ocean/lake water & voxel water with depth-write & bed refraction into the active HDR+Depth pass.
    void drawWater(SDL_GPUCommandBuffer* cmd, SDL_GPURenderPass* pass, const GpuContext& gpu,
                   SDL_GPUTexture* waterFlowTex,
                   const derivean::Frame& frame, const CameraMatrices& cam,
                   const SkyUniforms& sky, const WaveUniforms& waveUniforms,
                   const ShadowFragUniforms& shadowUniforms, float elapsedSec);

    [[nodiscard]] TerrainStats stats() const noexcept { return stats_; }
    [[nodiscard]] bool hasVoxelWaveMesh() const noexcept { return hasVoxelWaveMesh_; }

private:
    void buildLevelRows(const derivean::Frame& frame, const CameraMatrices& cam,
                        std::array<LevelRowGpu, MaxCubeLevels>& outRows, bool isWater = false) const;

    SDL_GPUGraphicsPipeline* cubePipeline_{};
    SDL_GPUGraphicsPipeline* shadowPipeline_{};
    SDL_GPUGraphicsPipeline* waterPipeline_{};

    struct VoxelWaterChunk {
        std::array<double, 3> origin{};
        SDL_GPUBuffer* buf{};
        uint32_t capacityFaces{};
        uint32_t faceCount{};
    };

    std::array<CubeLevelBatch, MaxCubeLevels> terrainBatches_{};
    std::array<CubeLevelBatch, MaxCubeLevels> waterBatches_{};
    std::unordered_map<uint64_t, VoxelWaterChunk> voxelWater_;
    std::unordered_map<uint32_t, int> farChunkLevel_;

    PaletteUniforms palette_{};
    std::array<LevelRowGpu, MaxCubeLevels> cachedTerrainRows_{};
    bool hasCachedTerrainRows_{false};

    // Dedicated persistent dynamic GPU buffer & 160x160 optics texture for 30 Hz 1/16 voxel waves.
    SDL_GPUBuffer* voxelWaveBuf_{};
    SDL_GPUTransferBuffer* voxelWaveTransfer_{};
    uint32_t voxelWaveCapacityFaces_{0};
    uint32_t voxelWaveTransferBytes_{0};
    uint32_t voxelWaveFaceCount_{0};
    uint64_t voxelWaveRevision_{0};
    std::array<int32_t, 3> voxelWaveHome_{};
    std::vector<PackedFace> voxelWaveScratch_;
    SDL_GPUTexture* voxelWaveOpticsTex_{};
    SDL_GPUTransferBuffer* voxelWaveOpticsStaging_{};
    uint32_t voxelWaveOpticsStagingCap_{0};
    bool hasVoxelWaveMesh_{false};
    std::array<double, 4> voxelWaveBounds_{}; // minX, maxX, minZ, maxZ of active 1/16 voxel wave grid
    float magmaId_{-1.0f};
    TerrainStats stats_{};
};

} // namespace derivean::render
