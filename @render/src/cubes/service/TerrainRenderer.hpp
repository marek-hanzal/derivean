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
    [[nodiscard]] bool hasVoxelWaveMesh() const noexcept { return innerWave_.active; }
    [[nodiscard]] bool hasOuterWaveMesh() const noexcept { return outerWave_.active; }

private:
    struct DynamicWaveRing {
        SDL_GPUBuffer* buf{};
        SDL_GPUTransferBuffer* transfer{};
        uint32_t capacityFaces{0};
        uint32_t transferBytes{0};
        uint32_t faceCount{0};
        uint64_t revision{0};
        double cellEdge{derivean::VoxelWaveCellEdge};
        std::array<int32_t, 3> home{};
        std::vector<PackedFace> scratch;
        SDL_GPUTexture* opticsTex{};
        SDL_GPUTransferBuffer* opticsStaging{};
        uint32_t opticsStagingCap{0};
        bool active{false};
        std::array<double, 4> bounds{}; // minX, maxX, minZ, maxZ
    };

    static bool initWaveRing(DynamicWaveRing& ring, SDL_GPUDevice* device, double defaultCellEdge);
    static void resetWaveRing(DynamicWaveRing& ring);
    static void destroyWaveRing(DynamicWaveRing& ring, SDL_GPUDevice* device);
    static void ingestWaveRing(DynamicWaveRing& ring, bool active, uint64_t revision,
                               const std::optional<derivean::VoxelWaveMesh>& mesh,
                               SDL_GPUDevice* device, SDL_GPUCopyPass* copyPass);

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

    // Dedicated persistent cycling GPU buffers & 160x160 optics textures for nested physical SWE rings.
    DynamicWaveRing innerWave_{}; // 40x40 m @ 25 cm (30 Hz)
    DynamicWaveRing outerWave_{}; // 200x200 m @ 1.25 m (15 Hz)
    float magmaId_{-1.0f};
    TerrainStats stats_{};
};

} // namespace derivean::render
