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
    Material material{Material::Air};   // primary (dominant) granular/molten constituent
    uint8_t steps{};                    // total 1/16 thickness (1..15, each step = 7.8125 mm)
    uint8_t thermal{};                  // 0 = ambient, 1..63 = quantized surface temperature [500..1802 K]
    Material secondary{Material::Air};  // secondary constituent preserved during mixing (e.g. Snow + Soil)
    uint8_t secondarySteps{};           // sixteenths belonging to `secondary` (always <= steps / 2)
    uint8_t moisture{};                 // pore water saturation [0..255]: 0=dry, ~64=cohesive damp, ~160=mud, 255=saturated
};

constexpr int coverPrimarySteps(SurfaceCover c) {
    return std::max(0, int(c.steps) - int(c.secondarySteps));
}

constexpr float coverMoistureFrac(SurfaceCover c) {
    return float(c.moisture) / 255.0f;
}

constexpr float coverMixFrac(SurfaceCover c) {
    return c.steps > 0 ? (float(c.secondarySteps) / float(c.steps)) : 0.0f;
}

constexpr int coverSnowSteps(SurfaceCover c) {
    int total = 0;
    if (c.material == Material::Snow) total += coverPrimarySteps(c);
    if (c.secondary == Material::Snow) total += int(c.secondarySteps);
    return total;
}

// 3-bit visual mixture class packed into GPU terrain faces for cold mixed 1/16 cover (0 = pure).
constexpr uint8_t coverMixClass(Material m) {
    switch (m) {
        case Material::Snow:        return 1u;
        case Material::Soil:
        case Material::Till:
        case Material::Regolith:    return 2u;
        case Material::Sand:        return 3u;
        case Material::VolcanicAsh: return 4u;
        case Material::Clay:
        case Material::Silt:        return 5u;
        case Material::Moss:        return 6u;
        case Material::Gravel:      return 7u;
        default:                    return 0u;
    }
}

// Normalizes a SurfaceCover invariant: dominant component stays in `material`, hot cover (>= 500 K)
// boils off pore water, and zero-step cover clears all fields.
constexpr SurfaceCover normalizeCover(SurfaceCover c) {
    if (c.steps == 0 || c.material == Material::Air) return SurfaceCover{};
    if (c.secondary == Material::Air || c.secondary == c.material || c.secondarySteps == 0) {
        c.secondary = Material::Air;
        c.secondarySteps = 0;
    } else if (c.secondarySteps >= c.steps) {
        c.material = c.secondary;
        c.secondary = Material::Air;
        c.secondarySteps = 0;
    } else if (int(c.secondarySteps) * 2 > int(c.steps)) {
        const Material oldPrimary = c.material;
        const uint8_t oldPrimarySteps = uint8_t(int(c.steps) - int(c.secondarySteps));
        c.material = c.secondary;
        c.secondary = oldPrimary;
        c.secondarySteps = oldPrimarySteps;
    }
    if (c.thermal > 0 || material::voxelIsMolten(c.material)) c.moisture = 0;
    return c;
}

// Conserves mass, both constituents, temperature, and volume-weighted pore moisture when adding
// a 1/16 parcel onto existing cover. Returns the merged cover (steps may exceed CoverSteps-1 so the
// caller can promote a full voxel and retain the remainder with intact mixture & moisture).
SurfaceCover mergeSurfaceCover(SurfaceCover prev, Material addMat, int addSteps, uint8_t addThermal = 0,
                               uint8_t addMoisture = 0, Material addSecondary = Material::Air, int addSecondarySteps = 0);

// Strips `takeSteps` sixteenths proportionally from `cur`, preserving constituent ratio & moisture
// in both the removed parcel (`outTaken`) and the remaining cover (returned).
SurfaceCover stripSurfaceCover(SurfaceCover cur, int takeSteps, SurfaceCover& outTaken);

// Effective bulk density (kg/m³) combining both solid constituents plus pore water mass.
double coverEffectiveDensity(SurfaceCover c);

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
    return material::voxelIsMolten(support)
        && (material::voxelIsMolten(deposit) || deposit == (support == Material::Magma ? Material::Basalt : material::voxelLithology(support)));
}

// Solidus temperature (K) for a molten or solid volcanic material (defaults to basaltic 1220 K).
inline double moltenSolidusKelvin(Material m) {
    const Material lith = m == Material::Magma ? Material::Basalt : material::voxelLithology(m);
    const double s = double(material::definitionOf(lith).solidus);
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
