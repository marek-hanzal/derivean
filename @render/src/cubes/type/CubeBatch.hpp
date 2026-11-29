#pragma once

#include "voxel/type/Mesh.hpp"

#include <SDL3/SDL.h>

#include <array>
#include <cstdint>
#include <optional>
#include <unordered_map>
#include <vector>

namespace derivean::render {

struct PackedFace {
    uint32_t w0{};
    uint32_t w1{};
    uint32_t w2{};
    uint32_t w3{};
};
static_assert(sizeof(PackedFace) == 16);

struct FaceSpan {
    uint32_t offset{};
    uint32_t count{};
    std::array<int32_t, 3> worldHome{}; // world cube origin of chunk (for fast capFaces / skirtFaces culling)
    bool isSeam{};
};

struct CubeCut {
    int32_t x0{}, x1{}, z0{}, z1{}; // cube coordinates relative to batch anchor
    bool operator==(const CubeCut&) const = default;
};

// Packs one `@engine` FaceMesh (9 int16_t words per quad) into 4-word GPU faces relative to `homeCubes`.
void packEngineFaces(const derivean::FaceMesh& src, int level, std::array<int32_t, 3> homeCubes,
                     uint8_t rise, std::vector<PackedFace>& out, bool openOcean = false, bool saline = false);

// Shifts all live packed faces in a batch when the batch's integer cube anchor recenters.
void shiftPackedFaces(std::vector<PackedFace>& faces, std::array<int32_t, 3> deltaCubes);

// Free-list dynamic GPU storage buffer holding packed 4-word faces for one LOD level (terrain or water).
class CubeLevelBatch {
public:
    CubeLevelBatch() = default;
    ~CubeLevelBatch() = default;

    void init(int level, double edge, double yEdge);
    void clear();
    void destroy(SDL_GPUDevice* device);

    // Replaces or inserts a keyed chunk's faces.
    void setChunk(uint64_t key, const derivean::FaceMesh& faces, std::array<int32_t, 3> worldHomeCubes, uint8_t rise = 0);
    // Replaces or inserts a keyed chunk from multiple water sheets or combined faces.
    void setPackedChunk(uint64_t key, const std::vector<PackedFace>& packed,
                        std::array<int32_t, 3> worldHomeCubes = {0, 0, 0}, bool isSeam = false);
    void removeChunk(uint64_t key);

    // Rebuilds watertight LOD inner capFaces (where finer level cuts this level) & outer skirtFaces (DREV-044).
    void updateLodSeams(const std::optional<CubeCut>& worldInnerCut, const std::optional<CubeCut>& worldOwnSquare,
                        int chunkSide);

    // Recenters integer cube anchor if eye is > 8192 cubes away (prevents int16 overflow).
    void ensureAnchorNear(std::array<double, 3> worldEye);

    // Uploads any CPU edits into the GPU storage buffer inside an active copy pass.
    void syncToGpu(SDL_GPUDevice* device, SDL_GPUCopyPass* copyPass, std::vector<SDL_GPUTransferBuffer*>& frameStaging);

    [[nodiscard]] SDL_GPUBuffer* buffer() const noexcept { return gpuBuf_; }
    [[nodiscard]] uint32_t activeFaceLimit() const noexcept { return activeLimit_; }
    [[nodiscard]] uint32_t liveFaceCount() const noexcept { return liveFaces_; }
    [[nodiscard]] int level() const noexcept { return level_; }
    [[nodiscard]] double edge() const noexcept { return edge_; }
    [[nodiscard]] double yEdge() const noexcept { return yEdge_; }
    [[nodiscard]] std::array<int32_t, 3> anchorCubes() const noexcept { return anchor_; }

private:
    FaceSpan allocateSpan(uint32_t count);
    void freeSpan(FaceSpan span);
    void compactIfFragmented();

    int level_{};
    double edge_{0.125};
    double yEdge_{0.125};
    std::array<int32_t, 3> anchor_{0, 0, 0};

    std::vector<PackedFace> cpu_;
    std::vector<FaceSpan> freeList_;
    std::unordered_map<uint64_t, FaceSpan> spans_;

    SDL_GPUBuffer* gpuBuf_{};
    uint32_t gpuCapacityFaces_{};
    uint32_t activeLimit_{};
    uint32_t liveFaces_{};
    bool dirty_{};
    bool fullUpload_{};
    bool seamsDirty_{true};
    uint32_t dirtyMin_{UINT32_MAX};
    uint32_t dirtyMax_{0};
    std::optional<CubeCut> lastInnerCut_{};
    std::optional<CubeCut> lastOwnSquare_{};
};

} // namespace derivean::render
