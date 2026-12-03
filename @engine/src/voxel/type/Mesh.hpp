#pragma once

#include "voxel/type/Cover.hpp"
#include "voxel/type/Volume.hpp"

#include <algorithm>

namespace derivean {

// Nine shorts per quad: axis, sign, plane, u, v, width, height, material, occlusion. Coordinates are
// in cells relative to the minimum corner of the meshed bounds; u and v run along the two axes
// after `axis`, in cyclic order. Occlusion holds two bits per corner, (u, v) low-low, high-low,
// low-high, high-high from the lowest bits up: how many of the three cells that touch the corner
// in the layer the face looks into are solid, 3 where both of its edge neighbours are.
// A quad covers cells of one material only, and of one occlusion wherever stretching it would
// change how the corners shade the cells between them.
inline constexpr int FaceWords = 9;
using FaceMesh = std::vector<int16_t>;

// `voxels` must hold every cell of `inner` padded by one, edges and corners included.
FaceMesh meshFaces(const Voxels& voxels, Bounds inner);
// Cover and optional per-voxel thermal codes are keyed by cell offset relative to `inner.min`.
FaceMesh meshCoveredFaces(const Voxels& voxels, Bounds inner, const ChunkCover& cover,
                          const ChunkThermal* thermal = nullptr);
FaceMesh meshThermalFaces(const Voxels& voxels, Bounds inner, const ChunkThermal& thermal);

// Packs a material byte and 6-bit thermal code [0..63] into the mesh's material word (src[at + 7]).
constexpr int16_t packMaterialThermal(Material material, uint8_t thermal = 0) {
    return int16_t(uint16_t(uint8_t(material)) | (uint16_t(thermal & 63u) << 8));
}

// Packs cold terrain surface state into the mesh's material word (bit 14 = surfaceState flag,
// bits 8..10 = 3-bit pore moisture [0..7], bits 11..13 = 3-bit secondary mix class [0..7]).
constexpr int16_t packMaterialSurface(Material material, uint8_t moisture3, uint8_t mixClass3) {
    const uint16_t aux6 = uint16_t((moisture3 & 7u) | ((mixClass3 & 7u) << 3));
    return int16_t(uint16_t(uint8_t(material)) | (aux6 << 8) | (1u << 14));
}

// Selects thermal vs cold moisture+mixture packing for a 1/16 SurfaceCover layer.
constexpr int16_t packCoverMaterialWord(SurfaceCover deposit) {
    if (deposit.thermal > 0 || material::voxelIsMolten(deposit.material)) {
        return packMaterialThermal(deposit.material, deposit.thermal);
    }
    const uint8_t m3 = uint8_t(deposit.moisture >> 5);
    const uint8_t mix3 = (deposit.secondarySteps > 0) ? coverMixClass(deposit.secondary) : 0u;
    if (m3 > 0 || mix3 > 0) return packMaterialSurface(deposit.material, m3, mix3);
    return packMaterialThermal(deposit.material, 0);
}

constexpr Material unpackFaceMaterial(int16_t packed) {
    return Material(uint8_t(uint16_t(packed) & 0xffu));
}

// The upper byte of the occlusion word holds the fractional geometry. A covered top rises
// by top / 16 voxel. An exposed cover side occupies [bottom, top] / 16 (with top == 16 encoded as 0
// when bottom > 0, decoded by CubeFace.slang on side faces).
constexpr uint16_t coverFace(int bottom, int top) {
    return uint16_t(((top & 15) << 8) | ((bottom & 15) << 12));
}

// Cuts a mask of `width` × `height` entries into rectangles of equal non-zero entries, clearing it, row by row
// as greedy meshing does (Lysenko 2012, docs/credits/rendering.md), and hands each to
// `emit(u, v, width, height, entry)`. `alongU` and `alongV` say whether a rectangle of that entry may grow along
// the axis.
template<typename AlongU, typename AlongV, typename Emit>
void mergeMask(std::vector<int32_t>& mask, int width, int height, AlongU alongU, AlongV alongV, Emit emit) {
    for (int j = 0; j < height; ++j)
        for (int i = 0; i < width; ++i) {
            const auto start = mask.begin() + size_t(j) * width + i;
            const int32_t value = *start;
            if (value == 0) continue;
            int w = 1, h = 1;
            if (alongU(value))
                while (i + w < width && start[w] == value) ++w;
            if (alongV(value))
                while (j + h < height && std::all_of(start + h * width, start + h * width + w, [value](int32_t cell) { return cell == value; })) ++h;
            for (int k = 0; k < h; ++k) std::fill_n(start + k * width, w, 0);
            emit(i, j, w, h, value);
            i += w - 1;
        }
}

// Solid cells of `voxels` as boxes, for colliders: each grows from the lowest cell not yet taken along x, then z,
// then y, as far as every cell it would take is solid and not taken.
std::vector<Bounds> mergeSolids(const Voxels& voxels);

} // namespace derivean
