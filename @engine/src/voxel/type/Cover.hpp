#pragma once

#include "material/constant/Materials.hpp"
#include "voxel/constant/Materials.hpp"
#include "voxel/type/Grid.hpp"

#include <unordered_map>

namespace derivean {

inline constexpr int CoverSteps = 16;
inline constexpr double CoverStepHeight = double(VoxelSize) / CoverSteps;

// Quantized per-voxel temperature carried in 6 free GPU face bits (PackFaces.cpp / CubeFace.slang):
// 0 = ambient / unencoded; 1..63 maps linearly across [500 K, 1802 K] (~21 K per step).
inline constexpr double ThermalMinKelvin = 500.0;
inline constexpr double ThermalMaxKelvin = 1802.0;
inline constexpr uint8_t ThermalMaxCode = 63;

constexpr uint8_t encodeThermal(double kelvin) {
    if (!(kelvin >= ThermalMinKelvin)) return 0;
    const double t = std::clamp((kelvin - ThermalMinKelvin) / (ThermalMaxKelvin - ThermalMinKelvin), 0.0, 1.0);
    return uint8_t(1 + int(t * double(ThermalMaxCode - 1) + 0.5));
}

constexpr double decodeThermal(uint8_t code) {
    if (code == 0) return 0.0;
    return ThermalMinKelvin + double(code - 1) * ((ThermalMaxKelvin - ThermalMinKelvin) / double(ThermalMaxCode - 1));
}

struct SurfaceCover {
    Material material{Material::Air};
    uint8_t steps{};
    uint8_t thermal{}; // 0 = ambient, 1..63 = quantized surface temperature [500..1802 K]
};

// Only partly filled voxels are stored here, by the solid/molten cell supporting each cover.
using ChunkCover = std::unordered_map<uint16_t, SurfaceCover>;
using TerrainCover = std::unordered_map<Cell, ChunkCover, CellHash>;

// Sparse per-voxel thermal state (0 bytes on cold chunks), keyed identically to ChunkCover.
using ChunkThermal = std::unordered_map<uint16_t, uint8_t>;
using TerrainThermal = std::unordered_map<Cell, ChunkThermal, CellHash>;

static_assert(ChunkSide * ChunkSide * ChunkSide <= 65536);

constexpr uint16_t coverIndex(Cell local) {
    return uint16_t((local.y * ChunkSide + local.z) * ChunkSide + local.x);
}

constexpr Cell coverOffset(uint16_t index) {
    return {index % ChunkSide, index / (ChunkSide * ChunkSide), (index / ChunkSide) % ChunkSide};
}

inline SurfaceCover coverAt(const ChunkCover& cover, Cell local) {
    const auto found = cover.find(coverIndex(local));
    return found == cover.end() ? SurfaceCover{} : found->second;
}

inline uint8_t thermalAt(const ChunkThermal& thermal, Cell local) {
    const auto found = thermal.find(coverIndex(local));
    return found == thermal.end() ? 0 : found->second;
}

// Shared invariant for whether a voxel of `support` can visually and physically hold a `deposit`
// SurfaceCover: solid/granular ground supports any cover; molten rock supports molten lobes and its
// own quenched solid crust lithology; water and air support no cover.
inline bool coverSupportedBy(Material support, Material deposit) {
    if (support == Material::Air || support == Material::Water) return false;
    if (materialInfo(support).matter != Matter::Liquid) return true;
    return sim::voxelIsMolten(support)
        && (sim::voxelIsMolten(deposit) || deposit == (support == Material::Magma ? Material::Basalt : sim::voxelLithology(support)));
}

// Solidus temperature (K) for a molten or solid volcanic material (defaults to basaltic 1220 K).
inline double moltenSolidusKelvin(Material m) {
    const Material lith = m == Material::Magma ? Material::Basalt : sim::voxelLithology(m);
    const double s = double(sim::definitionOf(lith).solidus);
    return s > 600.0 ? s : 1220.0;
}

SurfaceCover coverAt(const TerrainCover& cover, Cell surface);
void setCover(TerrainCover& cover, Cell surface, SurfaceCover deposit);
uint8_t thermalAt(const TerrainThermal& thermal, Cell cell);
void setThermal(TerrainThermal& thermal, Cell cell, uint8_t code);

// World-anchored deterministic convective surface skin temperature (K) shared identically by near
// 12.5 cm voxels (`ViscousLava`) and far horizon cubes (`CubeChunk`) so per-voxel thermal shading
// stays seamless across LOD rings without stretched world-noise shaders.
// `exposure` in [0, 1] tapers open magma temperatures gracefully toward floating crust plate shores.
double convectiveLavaKelvin(double wx, double wy, double wz, double bulkK, double solidusK,
                            double cellEdgeM, int exposedAirFaces = 1, double exposure = 1.0);

// Conducted skin temperature (K) on a thin solid primordial crust plate directly overlying molten
// magma, shared identically by near voxels and far cubes so crust slabs blend with zero LOD seam.
double thinCrustOverLavaKelvin(double wx, double wy, double wz, double bulkK, double solidusK,
                               double cellEdgeM, int exposedAirFaces = 1, double exposure = 0.45);

} // namespace derivean
