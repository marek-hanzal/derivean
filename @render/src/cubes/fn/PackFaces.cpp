// Cohesive face packer, anchor-shift int16 overflow guard, and watertight LOD inner-cap / outer-skirt builder (360 lines).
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
                     uint8_t rise, std::vector<PackedFace>& out, bool openOcean, bool saline) {
    const size_t n = src.size() / derivean::FaceWords;
    out.reserve(out.size() + n);
    for (size_t i = 0; i < n; ++i) {
        const size_t at = i * derivean::FaceWords;
        const int axis = src[at + 0];
        const bool neg = src[at + 1] < 0;
        const int32_t plane = int32_t(src[at + 2]) + homeCubes[axis];
        const int32_t lowU = int32_t(src[at + 3]) + homeCubes[(axis + 1) % 3];
        const int32_t lowV = int32_t(src[at + 4]) + homeCubes[(axis + 2) % 3];
        if (plane < -32000 || plane > 32000 || lowU < -32000 || lowU > 32000 || lowV < -32000 || lowV > 32000) {
            continue; // Cull out-of-range faces so int16 packing never wraps modulo 65536 when flying high.
        }
        const uint32_t sizeU = uint32_t(std::max<int16_t>(0, src[at + 5]));
        const uint32_t sizeV = uint32_t(std::max<int16_t>(0, src[at + 6]));
        const uint32_t matAndThermal = uint16_t(src[at + 7]);
        const uint32_t mat = matAndThermal & 255u;
        const uint32_t aux6 = (matAndThermal >> 8) & 63u;
        const uint32_t surfStateFlag = (matAndThermal >> 14) & 1u;
        const uint32_t shadeAndCover = uint16_t(src[at + 8]);
        const uint32_t occ = shadeAndCover & 255u;
        PackedFace face = makeFace(axis, neg, plane, lowU, lowV, sizeU, sizeV, mat, occ, level, rise);
        // Bit 16: openOcean on water sheets, or cold moisture+mixture surfaceState flag on terrain faces.
        face.w3 |= (uint32_t(openOcean || surfStateFlag != 0u) << 16) | (uint32_t(saline || openOcean) << 17);
        face.w3 |= (shadeAndCover >> 8) << 18;
        face.w3 |= aux6 << 26;
        out.push_back(face);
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
        // Prevent silent int16 modulo-65536 wraparound teleporting distant faces into mid-air.
        if (plane < -32000 || plane > 32000 || lowU < -32000 || lowU > 32000 || lowV < -32000 || lowV > 32000) {
            f.w1 &= 0x0000FFFFu; // sizeU = 0 culls face cleanly in vertex shader
            continue;
        }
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
    seamsDirty_ = true;
    lastInnerCut_.reset();
    lastOwnSquare_.reset();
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
    setPackedChunk(key, packed, worldHomeCubes, false);
}

void CubeLevelBatch::setPackedChunk(uint64_t key, const std::vector<PackedFace>& packed,
                                    std::array<int32_t, 3> worldHomeCubes, bool isSeam) {
    if (auto it = spans_.find(key); it != spans_.end()) {
        liveFaces_ -= it->second.count;
        freeSpan(it->second);
        spans_.erase(it);
    }
    if (!isSeam) seamsDirty_ = true;
    if (packed.empty()) {
        compactIfFragmented();
        return;
    }
    FaceSpan span = allocateSpan(uint32_t(packed.size()));
    span.worldHome = worldHomeCubes;
    span.isSeam = isSeam;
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
    if (!it->second.isSeam) seamsDirty_ = true;
    liveFaces_ -= it->second.count;
    freeSpan(it->second);
    spans_.erase(it);
    compactIfFragmented();
}

void CubeLevelBatch::updateLodSeams(const std::optional<CubeCut>& worldInnerCut,
                                    const std::optional<CubeCut>& worldOwnSquare, int chunkSide) {
    if (!seamsDirty_ && worldInnerCut == lastInnerCut_ && worldOwnSquare == lastOwnSquare_) return;
    seamsDirty_ = false;
    lastInnerCut_ = worldInnerCut;
    lastOwnSquare_ = worldOwnSquare;

    constexpr uint64_t kCapKey = UINT64_MAX - 1ULL;
    constexpr uint64_t kSkirtKey = UINT64_MAX - 2ULL;

    const int32_t depth = std::max<int32_t>(8, int32_t(std::ceil(8.0 * edge_ / std::max(yEdge_, 0.01))));

    auto buildSeams = [&](const std::optional<CubeCut>& worldRect, bool outwardSkirt) -> std::vector<PackedFace> {
        std::vector<PackedFace> out;
        if (!worldRect) return out;
        const CubeCut cut{
            worldRect->x0 - anchor_[0],
            worldRect->x1 - anchor_[0],
            worldRect->z0 - anchor_[2],
            worldRect->z1 - anchor_[2],
        };
        if (cut.x0 >= cut.x1 || cut.z0 >= cut.z1) return out;

        for (const auto& [key, span] : spans_) {
            if (span.isSeam || span.count == 0) continue;
            const int32_t cx = span.worldHome[0] - anchor_[0];
            const int32_t cz = span.worldHome[2] - anchor_[2];
            if (outwardSkirt) {
                const bool insideX = cx < cut.x1 && cx + chunkSide > cut.x0;
                const bool insideZ = cz < cut.z1 && cz + chunkSide > cut.z0;
                if (!insideX || !insideZ) continue;
                const bool touchX = (cx <= cut.x0 && cx + chunkSide > cut.x0) || (cx < cut.x1 && cx + chunkSide >= cut.x1);
                const bool touchZ = (cz <= cut.z0 && cz + chunkSide > cut.z0) || (cz < cut.z1 && cz + chunkSide >= cut.z1);
                if (!touchX && !touchZ) continue;
            } else {
                const bool besideX = (cx < cut.x0 && cx + chunkSide >= cut.x0) || (cx <= cut.x1 && cx + chunkSide > cut.x1);
                const bool besideZ = (cz < cut.z0 && cz + chunkSide >= cut.z0) || (cz <= cut.z1 && cz + chunkSide > cut.z1);
                if (!(besideX && cz < cut.z1 && cz + chunkSide > cut.z0) &&
                    !(besideZ && cx < cut.x1 && cx + chunkSide > cut.x0)) continue;
            }

            for (uint32_t i = 0; i < span.count; ++i) {
                const auto& f = cpu_[span.offset + i];
                const uint32_t axis = f.w3 & 3u;
                const bool neg = ((f.w3 >> 2) & 1u) != 0;
                if (axis != 1u || neg) continue;
                const int32_t top = signExt16(f.w0 & 0xFFFFu);
                const int32_t z0 = signExt16((f.w0 >> 16) & 0xFFFFu);
                const int32_t x0 = signExt16(f.w1 & 0xFFFFu);
                const int32_t sizeU = int32_t((f.w1 >> 16) & 0xFFFFu);
                const int32_t sizeV = int32_t(f.w2 & 0xFFFFu);
                const uint32_t mat = (f.w2 >> 16) & 255u;
                const uint32_t thermalBits = f.w3 & (63u << 26);
                if (sizeU <= 0 || sizeV <= 0) continue;
                const auto pushSeam = [&](int axisS, bool negS, int32_t pS, int32_t uS, int32_t vS, uint32_t suS, uint32_t svS) {
                    PackedFace seam = makeFace(axisS, negS, pS, uS, vS, suS, svS, mat, 0, level_, 0, true);
                    seam.w3 |= thermalBits;
                    out.push_back(seam);
                };
                const int32_t z1 = z0 + sizeU;
                const int32_t x1 = x0 + sizeV;

                const int32_t zLo = std::max(z0, cut.z0);
                const int32_t zHi = std::min(z1, cut.z1);
                if (zHi > zLo) {
                    if (outwardSkirt) {
                        if (x0 <= cut.x0 && x1 > cut.x0) pushSeam(0, true, cut.x0, top - depth, zLo, uint32_t(depth), uint32_t(zHi - zLo));
                        if (x0 < cut.x1 && x1 >= cut.x1) pushSeam(0, false, cut.x1, top - depth, zLo, uint32_t(depth), uint32_t(zHi - zLo));
                    } else {
                        if (x0 < cut.x0 && x1 >= cut.x0) pushSeam(0, false, cut.x0, top - depth, zLo, uint32_t(depth), uint32_t(zHi - zLo));
                        if (x0 <= cut.x1 && x1 > cut.x1) pushSeam(0, true, cut.x1, top - depth, zLo, uint32_t(depth), uint32_t(zHi - zLo));
                    }
                }
                const int32_t xLo = std::max(x0, cut.x0);
                const int32_t xHi = std::min(x1, cut.x1);
                if (xHi > xLo) {
                    if (outwardSkirt) {
                        if (z0 <= cut.z0 && z1 > cut.z0) pushSeam(2, true, cut.z0, xLo, top - depth, uint32_t(xHi - xLo), uint32_t(depth));
                        if (z0 < cut.z1 && z1 >= cut.z1) pushSeam(2, false, cut.z1, xLo, top - depth, uint32_t(xHi - xLo), uint32_t(depth));
                    } else {
                        if (z0 < cut.z0 && z1 >= cut.z0) pushSeam(2, false, cut.z0, xLo, top - depth, uint32_t(xHi - xLo), uint32_t(depth));
                        if (z0 <= cut.z1 && z1 > cut.z1) pushSeam(2, true, cut.z1, xLo, top - depth, uint32_t(xHi - xLo), uint32_t(depth));
                    }
                }
            }
        }
        return out;
    };

    const auto caps = buildSeams(worldInnerCut, false);
    const auto skirts = buildSeams(worldOwnSquare, true);
    setPackedChunk(kCapKey, caps, {0, 0, 0}, true);
    setPackedChunk(kSkirtKey, skirts, {0, 0, 0}, true);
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
        seamsDirty_ = true;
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
