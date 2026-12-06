// Cohesive worker-thread terrain column generator: samples spherical strata, applies persisted
// edits & volcanic contact alteration, compresses chunks, and pre-meshes with per-voxel thermal
// encoding for molten columns (288 lines).
#include "terrain/type/Column.hpp"
#include "geomorphology/fn/CascadeSample.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "planet/fn/WorldSnapshot.hpp"
#include "terrain/fn/Terrain.hpp"
#include "volcanism/fn/VolcanicDeposit.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <map>

namespace derivean {
namespace {

using Slab = std::vector<Material>;

constexpr double FormRise = 2.0;
constexpr int MaxBandGrowth = 64;

int levelOf(double y) { return int(std::floor(y / ChunkMeters)); }
size_t slabIndex(Cell p) { return size_t((p.y * ChunkSide + p.z) * ChunkSide + p.x); }

Slab sample(const planet::Planet& planet, const geometry::TangentAnchor& anchor, Bounds box,
            const geomorphology::CascadeSampleProvider* cascade) {
    const Cell size = box.size();
    Slab voxels(size_t(size.x) * size.y * size.z);
    planet::sampleBlock(planet, anchor,
                           box.min.x * double(VoxelSize), box.min.y * double(VoxelSize), box.min.z * double(VoxelSize),
                           VoxelSize, size.x, size.y, size.z, voxels.data(), cascade);
    return voxels;
}

bool layerIs(const Slab& voxels, int y, bool air) {
    if (voxels.empty()) return air;
    const auto begin = voxels.begin() + size_t(y) * ChunkSide * ChunkSide;
    return std::all_of(begin, begin + ChunkSide * ChunkSide, [air](Material m) { return (m == Material::Air) == air; });
}

bool borderOpen(const Slab& voxels, Cell normal) {
    const int axis = normal.x ? 0 : normal.y ? 1 : 2;
    for (int v = 0; v < ChunkSide; ++v)
        for (int u = 0; u < ChunkSide; ++u) {
            Cell p{};
            p[axis] = normal[axis] > 0 ? ChunkSide - 1 : 0;
            p[(axis + 1) % 3] = u;
            p[(axis + 2) % 3] = v;
            if (voxels[slabIndex(p)] == Material::Air) return true;
        }
    return false;
}

ChunkVoxels compress(Cell key, const Slab& voxels) {
    ChunkVoxels chunk{key, {}, 0, 0x3f};
    if (voxels.empty()) return chunk;
    constexpr int side = ChunkSide / VoxelsPerMeter;
    for (int ty = 0; ty < side; ++ty)
        for (int tz = 0; tz < side; ++tz)
            for (int tx = 0; tx < side; ++tx) {
                TerrainTile::Detail detail;
                for (int y = 0; y < VoxelsPerMeter; ++y)
                    for (int z = 0; z < VoxelsPerMeter; ++z)
                        std::copy_n(voxels.begin() + slabIndex({tx * VoxelsPerMeter, ty * VoxelsPerMeter + y, tz * VoxelsPerMeter + z}),
                                    VoxelsPerMeter, detail.begin() + (y * VoxelsPerMeter + z) * VoxelsPerMeter);
                int occupied = 0;
                bool uniform = true;
                for (Material m : detail) {
                    occupied += m != Material::Air;
                    uniform &= m == detail.front();
                }
                if (!occupied) continue;
                TerrainTile tile;
                tile.occupied = occupied;
                if (uniform) tile.uniform = detail.front();
                else tile.detail = std::make_unique<TerrainTile::Detail>(detail);
                chunk.tiles.emplace_back(key * side + Cell{tx, ty, tz}, std::move(tile));
                chunk.occupied += size_t(occupied);
            }
    chunk.openFaces = 0;
    for (size_t face = 0; face < Neighbors.size(); ++face)
        if (borderOpen(voxels, Neighbors[face])) chunk.openFaces |= uint8_t(1u << face);
    return chunk;
}

Bounds faceBox(Bounds area, Cell normal) {
    Bounds face = area;
    const int axis = normal.x ? 0 : normal.y ? 1 : 2;
    face.min[axis] = normal[axis] > 0 ? area.max[axis] : area.min[axis] - 1;
    face.max[axis] = face.min[axis] + 1;
    if (!normal.y) {
        --face.min.y;
        ++face.max.y;
        if (normal.x) --face.min.z, ++face.max.z;
    }
    return face;
}

FaceMesh mesh(const planet::Planet& planet, const geometry::TangentAnchor& anchor,
              const std::map<int, Slab>& slabs, Cell key, const Slab& voxels,
              const geomorphology::CascadeSampleProvider* cascade) {
    const Bounds area = chunkBounds(key);
    Voxels padded(area.padded(1));
    for (int y = 0; y < ChunkSide; ++y)
        for (int z = 0; z < ChunkSide; ++z)
            std::copy_n(voxels.begin() + slabIndex({0, y, z}), ChunkSide,
                        padded.cells.begin() + padded.index(area.min + Cell{0, y, z}));
    for (size_t index = 0; index < Neighbors.size(); ++index) {
        const Cell normal = Neighbors[index];
        const Bounds face = faceBox(area, normal);
        const auto beside = normal.y ? slabs.find(key.y + normal.y) : slabs.end();
        if (beside != slabs.end()) {
            if (beside->second.empty()) continue;
            const int layer = normal.y > 0 ? 0 : ChunkSide - 1;
            for (int z = 0; z < ChunkSide; ++z)
                std::copy_n(beside->second.begin() + slabIndex({0, layer, z}), ChunkSide,
                            padded.cells.begin() + padded.index({area.min.x, face.min.y, area.min.z + z}));
            continue;
        }
        const Slab outside = sample(planet, anchor, face, cascade);
        const Cell size = face.size();
        for (int y = 0; y < size.y; ++y)
            for (int z = 0; z < size.z; ++z)
                std::copy_n(outside.begin() + size_t(y * size.z + z) * size.x, size.x,
                            padded.cells.begin() + padded.index(face.min + Cell{0, y, z}));
    }
    bool hasMolten = false;
    for (Material m : padded.cells) {
        if (material::voxelIsMolten(m)) {
            hasMolten = true;
            break;
        }
    }
    const planet::PlanetSummary pSum = planet::planetMeta(planet);
    const bool primordialWorld = pSum.surfaceKelvin > 500.0;
    if (!hasMolten && !primordialWorld) return meshFaces(padded, area);

    const double bulkK = std::clamp(pSum.surfaceKelvin, 1320.0, 1780.0);
    // Precompute continuous primordial exposure & melt once per (x, z) column for seamless crust/magma shorelines.
    std::array<double, ChunkSide * ChunkSide> colExposure{};
    std::array<uint8_t, ChunkSide * ChunkSide> colPrimordial{};
    bool anyPrimordialCol = false;
    {
        planet::QueryHint hint{};
        for (int lz = 0; lz < ChunkSide; ++lz) {
            const double cz = (double(area.min.z + lz) + 0.5) * double(VoxelSize);
            for (int lx = 0; lx < ChunkSide; ++lx) {
                const double cx = (double(area.min.x + lx) + 0.5) * double(VoxelSize);
                const geometry::Vec3 u = geometry::normalized(anchor.up * anchor.radius + anchor.east * cx + anchor.south * cz);
                const terrain::TerrainColumn c = planet::samplePlanetTerrain(planet, u, &hint, 0.0, cascade);
                colExposure[size_t(lz * ChunkSide + lx)] = c.primordialExposure;
                const bool p = c.primordialMeltFraction > 0.35;
                colPrimordial[size_t(lz * ChunkSide + lx)] = p ? 1 : 0;
                if (p) anyPrimordialCol = true;
            }
        }
    }
    if (!hasMolten && !anyPrimordialCol) return meshFaces(padded, area);
    ChunkThermal thermal;
    for (int y = area.min.y; y < area.max.y; ++y) {
        for (int z = area.min.z; z < area.max.z; ++z) {
            for (int x = area.min.x; x < area.max.x; ++x) {
                const Cell p{x, y, z};
                const Material m = padded[p];
                if (m == Material::Air || m == Material::Water) continue;
                int exposed = 0;
                bool touchesMolten = false;
                for (Cell dir : Neighbors) {
                    const Material nb = padded[p + dir];
                    if (nb == Material::Air) ++exposed;
                    else if (material::voxelIsMolten(nb)) touchesMolten = true;
                }
                if (exposed == 0) continue;
                const bool molten = material::voxelIsMolten(m);
                const size_t colIdx = size_t((z - area.min.z) * ChunkSide + (x - area.min.x));
                if (!molten && !touchesMolten && !colPrimordial[colIdx]) continue;
                const double cx = (double(p.x) + 0.5) * double(VoxelSize);
                const double cy = (double(p.y) + 0.5) * double(VoxelSize);
                const double cz = (double(p.z) + 0.5) * double(VoxelSize);
                const geometry::Vec3 dir = geometry::normalized(anchor.up * anchor.radius + anchor.east * cx + anchor.south * cz);
                const geometry::Vec3 ecef = dir * (anchor.radius + cy);
                const double solidusK = moltenSolidusKelvin(m);
                const double exp01 = colExposure[colIdx];
                const double k = molten
                    ? convectiveLavaKelvin(ecef.x, ecef.y, ecef.z, bulkK, solidusK, double(VoxelSize), exposed, exp01)
                    : thinCrustOverLavaKelvin(ecef.x, ecef.y, ecef.z, bulkK, solidusK, double(VoxelSize), exposed, exp01);
                if (const uint8_t code = encodeThermal(k)) {
                    thermal.emplace(coverIndex(p - area.min), code);
                }
            }
        }
    }
    return thermal.empty() ? meshFaces(padded, area) : meshThermalFaces(padded, area, thermal);
}

} // namespace

ColumnResult generateColumn(const planet::Planet& planet, const ColumnRequest& request) {
    const auto start = std::chrono::steady_clock::now();
    const double x0 = request.x * ChunkMeters, z0 = request.z * ChunkMeters;

    ColumnResult result;
    result.x = request.x;
    result.z = request.z;
    result.ticket = request.ticket;
    result.epoch = request.epoch;
    const geomorphology::CascadeSampleProvider* cascade = request.cascade.get();
    result.cascadeRevision = cascade ? cascade->cascadeRevision() : request.cascadeRevision;
    result.surface = request.surface;

    std::map<int, Slab> slabs;
    const int floor = request.floorLevel;
    const auto untouched = [&](int level) {
        return sample(planet, request.anchor, chunkBounds({request.x, level, request.z}), cascade);
    };

    if (request.surface) {
        planet::QueryHint hint{};
        double lowest = 1e30, highest = -1e30;
        double iceLowest = 1e30, iceHighest = -1e30;
        bool anySeaIce = false, anyNonIce = false;
        for (int j = 0; j < ChunkSide; j += 4)
            for (int i = 0; i < ChunkSide; i += 4) {
                const double lx = x0 + (i + 0.5) * VoxelSize, lz = z0 + (j + 0.5) * VoxelSize;
                const geometry::Vec3 u = geometry::normalized(request.anchor.up * request.anchor.radius + request.anchor.east * lx + request.anchor.south * lz);
                const terrain::TerrainColumn col = planet::samplePlanetTerrain(planet, u, &hint, 0.0, cascade);
                lowest = std::min(lowest, col.ground);
                highest = std::max(highest, col.ground);
                if (col.seaIceThicknessM > 0.0) {
                    anySeaIce = true;
                    iceLowest = std::min(iceLowest, col.seaIceBottomM);
                    iceHighest = std::max(iceHighest, col.seaIceTopM);
                } else {
                    anyNonIce = true;
                }
            }
        // Over deep frozen ocean, materialize the floating sea-ice slab band rather than
        // spanning kilometres of open liquid ocean down to the abyssal floor.
        const bool floatingSeaIceOnly = anySeaIce && !anyNonIce && (iceLowest - highest > ChunkMeters * 2.0);
        const double bandLow = floatingSeaIceOnly ? iceLowest : (anySeaIce ? std::min(lowest, iceLowest) : lowest);
        const double bandHigh = anySeaIce ? std::max(highest, iceHighest) : highest;
        result.low = std::max(floor, levelOf(bandLow) - 1);
        result.high = std::max(result.low, levelOf(bandHigh + FormRise));
        for (int level = result.low; level <= result.high; ++level) slabs[level] = untouched(level);
        for (int grown = 0; grown < MaxBandGrowth && !layerIs(slabs[result.high], ChunkSide - 1, true); ++grown) {
            ++result.high;
            slabs[result.high] = untouched(result.high);
        }
        if (!floatingSeaIceOnly) {
            for (int grown = 0; grown < MaxBandGrowth && result.low > floor && !layerIs(slabs[result.low], 0, false); ++grown) {
                --result.low;
                slabs[result.low] = untouched(result.low);
            }
        }
        result.sky = result.high + 1;
    }

    const auto ensure = [&](int level) -> Slab& {
        const auto found = slabs.find(level);
        if (found != slabs.end()) return found->second;
        const bool open = level < floor || (request.surface && level >= result.sky);
        return slabs[level] = open ? Slab{} : untouched(level);
    };
    for (int level = request.low; level <= request.high; ++level) ensure(level);
    for (int level : request.refreshLevels) ensure(level);
    using Contacts = std::array<std::optional<terrain::TerrainColumn>, ChunkSide * ChunkSide>;
    const bool hasDeposits = planet::planetMeta(planet).hasVolcanicDeposits;
    const auto contacts = hasDeposits && !request.edits.empty() ? std::make_unique<Contacts>() : nullptr;
    for (const auto& [level, edits] : request.edits) {
        if (!request.surface && (level < request.low || level > request.high)) continue;
        Slab& voxels = ensure(level);
        if (voxels.empty()) voxels.assign(ChunkVolume, Material::Air);
        for (size_t i = 0; i < edits.materials.size(); ++i) {
            if (edits.materials[i] == Untouched) continue;
            Material material = Material(edits.materials[i]);
            const auto placed = edits.priorContact.empty() ? edits.priorContact.end() : edits.priorContact.find(uint16_t(i));
            const float prior = placed == edits.priorContact.end() ? 0.0f : placed->second;
            if (contacts && material != Material::Air && prior != UnresolvedContact) {
                const size_t column = i % (ChunkSide * ChunkSide);
                auto& terrain = (*contacts)[column];
                if (!terrain) {
                    const double x = x0 + (double(column % ChunkSide) + 0.5) * VoxelSize;
                    const double z = z0 + (double(column / ChunkSide) + 0.5) * VoxelSize;
                    const auto& a = request.anchor;
                    terrain = planet::samplePlanetTerrain(
                        planet, geometry::normalized(a.up * a.radius + a.east * x + a.south * z), nullptr, 0.0, cascade);
                }
                const auto& deposit = terrain->volcanicDeposit;
                const double floor = terrain->ground - deposit.lavaM - deposit.pyroclastM;
                const double contactPlane = floor + deposit.contactBaseM;
                const double altitude = (double(level * ChunkSide) + double(i / (ChunkSide * ChunkSide)) + 0.5) * VoxelSize;
                // A placed block engulfed by the cooled sheet was directly exposed to the lava,
                // even where the natural floor lies below it. Excavated air keeps its edit mask.
                const double contactAltitude = altitude < floor + deposit.lavaM ? std::min(altitude, contactPlane) : altitude;
                const double exposure = std::max(0.0, deposit.contactSeconds - prior);
                material = volcanism::volcanicContactAt(material, contactPlane - contactAltitude, exposure, deposit.contactTemperatureK);
            }
            voxels[i] = material;
        }
    }

    for (const auto& [level, voxels] : slabs) {
        result.chunks.push_back({compress({request.x, level, request.z}, voxels), request.mesh, {}});
        if (request.mesh && result.chunks.back().voxels.occupied)
            result.chunks.back().faces = mesh(planet, request.anchor, slabs, result.chunks.back().voxels.key, voxels, cascade);
    }
    result.milliseconds = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
    return result;
}

} // namespace derivean
