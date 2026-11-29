#include "cubes/type/CubeBatch.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>

namespace derivean::render {
namespace {

inline uint32_t maskBits(int32_t v, uint32_t bits) {
    return uint32_t(v) & ((1u << bits) - 1u);
}

inline int32_t signExt16(uint32_t v) {
    return (v & 0x8000u) ? int32_t(v | 0xFFFF0000u) : int32_t(v & 0xFFFFu);
}

inline PackedFace makeFace(int axis, bool neg, int32_t plane, int32_t lowU, int32_t lowV,
                           uint32_t sizeU, uint32_t sizeV, uint32_t material, uint32_t occ,
                           int level, uint8_t rise, bool cap = false) {
    PackedFace f{};
    f.w0 = maskBits(plane, 16) | (maskBits(lowU, 16) << 16);
    f.w1 = maskBits(lowV, 16) | (maskBits(int32_t(sizeU), 16) << 16);
    f.w2 = maskBits(int32_t(sizeV), 16) | ((material & 255u) << 16) | ((occ & 255u) << 24);
    f.w3 = (uint32_t(axis) & 3u) | (uint32_t(neg ? 1u : 0u) << 2) | ((uint32_t(level) & 15u) << 3)
         | (uint32_t(rise) << 7) | (uint32_t(cap ? 1u : 0u) << 15);
    return f;
}

} // namespace

void packEngineFaces(const derivean::FaceMesh& src, int level, std::array<int32_t, 3> homeCubes,
                     uint8_t rise, std::vector<PackedFace>& out) {
    const size_t n = src.size() / derivean::FaceWords;
    out.reserve(out.size() + n);
    for (size_t i = 0; i < n; ++i) {
        const size_t at = i * derivean::FaceWords;
        const int axis = src[at + 0];
        const bool neg = src[at + 1] < 0;
        const int32_t plane = int32_t(src[at + 2]) + homeCubes[axis];
        const int32_t lowU = int32_t(src[at + 3]) + homeCubes[(axis + 1) % 3];
        const int32_t lowV = int32_t(src[at + 4]) + homeCubes[(axis + 2) % 3];
        const uint32_t sizeU = uint32_t(std::max<int16_t>(0, src[at + 5]));
        const uint32_t sizeV = uint32_t(std::max<int16_t>(0, src[at + 6]));
        const uint32_t mat = uint32_t(src[at + 7]) & 255u;
        const uint32_t occ = uint32_t(src[at + 8]) & 255u;
        out.push_back(makeFace(axis, neg, plane, lowU, lowV, sizeU, sizeV, mat, occ, level, rise));
    }
}

void shiftPackedFaces(std::vector<PackedFace>& faces, std::array<int32_t, 3> deltaCubes) {
    for (auto& f : faces) {
        const uint32_t sizeU = (f.w1 >> 16) & 0xFFFFu;
        if (sizeU == 0) continue;
        const int axis = int(f.w3 & 3u);
        const int32_t plane = signExt16(f.w0 & 0xFFFFu) + deltaCubes[axis];
        const int32_t lowU = signExt16((f.w0 >> 16) & 0xFFFFu) + deltaCubes[(axis + 1) % 3];
        const int32_t lowV = signExt16(f.w1 & 0xFFFFu) + deltaCubes[(axis + 2) % 3];
        f.w0 = maskBits(plane, 16) | (maskBits(lowU, 16) << 16);
        f.w1 = maskBits(lowV, 16) | (sizeU << 16);
    }
}

void CubeLevelBatch::init(int level, double edge, double yEdge) {
    level_ = level;
    edge_ = edge;
    yEdge_ = yEdge;
}

void CubeLevelBatch::clear() {
    cpu_.clear();
    freeList_.clear();
    spans_.clear();
    activeLimit_ = 0;
    liveFaces_ = 0;
    dirty_ = false;
    fullUpload_ = true;
    dirtyMin_ = UINT32_MAX;
    dirtyMax_ = 0;
}

void CubeLevelBatch::destroy(SDL_GPUDevice* device) {
    if (device && gpuBuf_) {
        SDL_ReleaseGPUBuffer(device, gpuBuf_);
        gpuBuf_ = nullptr;
    }
    gpuCapacityFaces_ = 0;
    clear();
}

FaceSpan CubeLevelBatch::allocateSpan(uint32_t count) {
    for (size_t i = 0; i < freeList_.size(); ++i) {
        if (freeList_[i].count >= count) {
            FaceSpan span{freeList_[i].offset, count};
            if (freeList_[i].count == count) {
                freeList_[i] = freeList_.back();
                freeList_.pop_back();
            } else {
                freeList_[i].offset += count;
                freeList_[i].count -= count;
            }
            return span;
        }
    }
    const uint32_t off = uint32_t(cpu_.size());
    cpu_.resize(size_t(off) + count);
    return {off, count};
}

void CubeLevelBatch::freeSpan(FaceSpan span) {
    if (span.count == 0) return;
    std::memset(cpu_.data() + span.offset, 0, size_t(span.count) * sizeof(PackedFace));
    freeList_.push_back(span);
    dirtyMin_ = std::min(dirtyMin_, span.offset);
    dirtyMax_ = std::max(dirtyMax_, span.offset + span.count);
    dirty_ = true;
}

void CubeLevelBatch::setChunk(uint64_t key, const derivean::FaceMesh& faces,
                              std::array<int32_t, 3> worldHomeCubes, uint8_t rise) {
    const std::array<int32_t, 3> relHome = {
        worldHomeCubes[0] - anchor_[0],
        worldHomeCubes[1] - anchor_[1],
        worldHomeCubes[2] - anchor_[2],
    };
    std::vector<PackedFace> packed;
    packEngineFaces(faces, level_, relHome, rise, packed);
    setPackedChunk(key, packed);
}

void CubeLevelBatch::setPackedChunk(uint64_t key, const std::vector<PackedFace>& packed) {
    if (auto it = spans_.find(key); it != spans_.end()) {
        liveFaces_ -= it->second.count;
        freeSpan(it->second);
        spans_.erase(it);
    }
    if (packed.empty()) {
        compactIfFragmented();
        return;
    }
    const FaceSpan span = allocateSpan(uint32_t(packed.size()));
    std::memcpy(cpu_.data() + span.offset, packed.data(), packed.size() * sizeof(PackedFace));
    spans_[key] = span;
    liveFaces_ += span.count;
    activeLimit_ = std::max(activeLimit_, span.offset + span.count);
    dirtyMin_ = std::min(dirtyMin_, span.offset);
    dirtyMax_ = std::max(dirtyMax_, span.offset + span.count);
    dirty_ = true;
}

void CubeLevelBatch::removeChunk(uint64_t key) {
    auto it = spans_.find(key);
    if (it == spans_.end()) return;
    liveFaces_ -= it->second.count;
    freeSpan(it->second);
    spans_.erase(it);
    compactIfFragmented();
}

void CubeLevelBatch::compactIfFragmented() {
    if (cpu_.size() < 4096 || liveFaces_ * 2 >= cpu_.size()) return;
    std::vector<PackedFace> compact;
    compact.reserve(liveFaces_);
    for (auto& [key, span] : spans_) {
        const uint32_t newOff = uint32_t(compact.size());
        compact.insert(compact.end(), cpu_.begin() + span.offset, cpu_.begin() + span.offset + span.count);
        span.offset = newOff;
    }
    cpu_.swap(compact);
    freeList_.clear();
    activeLimit_ = uint32_t(cpu_.size());
    dirty_ = true;
    fullUpload_ = true;
}

void CubeLevelBatch::ensureAnchorNear(std::array<double, 3> worldEye) {
    const int32_t ex = int32_t(std::floor(worldEye[0] / edge_));
    const int32_t ey = int32_t(std::floor(worldEye[1] / yEdge_));
    const int32_t ez = int32_t(std::floor(worldEye[2] / edge_));
    if (std::abs(ex - anchor_[0]) < 8192 && std::abs(ey - anchor_[1]) < 8192 && std::abs(ez - anchor_[2]) < 8192) {
        return;
    }
    const std::array<int32_t, 3> nextAnchor = {ex, ey, ez};
    const std::array<int32_t, 3> shift = {anchor_[0] - nextAnchor[0], anchor_[1] - nextAnchor[1], anchor_[2] - nextAnchor[2]};
    anchor_ = nextAnchor;
    if (!cpu_.empty()) {
        shiftPackedFaces(cpu_, shift);
        dirty_ = true;
        fullUpload_ = true;
    }
}

void CubeLevelBatch::syncToGpu(SDL_GPUDevice* device, SDL_GPUCopyPass* copyPass,
                               std::vector<SDL_GPUTransferBuffer*>& frameStaging) {
    if (!dirty_ || cpu_.empty()) {
        dirty_ = false;
        return;
    }
    const uint32_t neededFaces = uint32_t(cpu_.size());
    if (!gpuBuf_ || neededFaces > gpuCapacityFaces_) {
        if (gpuBuf_) SDL_ReleaseGPUBuffer(device, gpuBuf_);
        gpuCapacityFaces_ = std::max(neededFaces + (neededFaces >> 1), 1024u);
        SDL_GPUBufferCreateInfo binfo{};
        binfo.usage = SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ;
        binfo.size = gpuCapacityFaces_ * uint32_t(sizeof(PackedFace));
        gpuBuf_ = SDL_CreateGPUBuffer(device, &binfo);
        fullUpload_ = true;
    }
    const uint32_t startFace = fullUpload_ ? 0u : std::min(dirtyMin_, neededFaces);
    const uint32_t endFace = fullUpload_ ? neededFaces : std::min(dirtyMax_, neededFaces);
    if (endFace > startFace && gpuBuf_) {
        const uint32_t byteOff = startFace * uint32_t(sizeof(PackedFace));
        const uint32_t byteLen = (endFace - startFace) * uint32_t(sizeof(PackedFace));
        SDL_GPUTransferBufferCreateInfo tinfo{};
        tinfo.usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD;
        tinfo.size = byteLen;
        SDL_GPUTransferBuffer* tb = SDL_CreateGPUTransferBuffer(device, &tinfo);
        if (tb) {
            void* dst = SDL_MapGPUTransferBuffer(device, tb, false);
            if (dst) {
                std::memcpy(dst, cpu_.data() + startFace, byteLen);
                SDL_UnmapGPUTransferBuffer(device, tb);
                SDL_GPUTransferBufferLocation src{tb, 0};
                SDL_GPUBufferRegion region{gpuBuf_, byteOff, byteLen};
                SDL_UploadToGPUBuffer(copyPass, &src, &region, false);
                frameStaging.push_back(tb);
            } else {
                SDL_ReleaseGPUTransferBuffer(device, tb);
            }
        }
    }
    dirty_ = false;
    fullUpload_ = false;
    dirtyMin_ = UINT32_MAX;
    dirtyMax_ = 0;
}

} // namespace derivean::render
