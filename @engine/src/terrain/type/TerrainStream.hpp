#pragma once

#include "geometry/type/CubedSphere.hpp"
#include "nature/type/Mailbox.hpp"
#include "terrain/type/Column.hpp"
#include "terrain/type/TerrainRegion.hpp"

#include <deque>
#include <span>

namespace derivean {

class Nature;

inline constexpr int LoadRadius = 9;         // chunk columns materialised around the player (36 m full voxels; hands off cleanly to 0.25 m LOD1 at 48 m)
inline constexpr int KeepRadius = 11;        // columns farther than this are dropped
inline constexpr double LoadHeight = 64.0;   // m above a column's ground within which its voxels matter
inline constexpr double KeepHeight = 96.0;
inline constexpr int ReachRadius = 2;        // chunks around the player kept materialised at any depth

struct StreamColumn {
    uint64_t ticket{};
    uint64_t surfaceTicket{};
    bool resolved{};
    int low{}, high{-1};
    float ground{};
    std::vector<int> levels;
    bool dirty{};
    bool refreshing{};
    uint64_t editRevision{};
    uint64_t requestedEditRevision{};
    uint64_t cascadeRevision{};
    uint64_t requestedCascadeRevision{};
};

struct LoadedChunk {
    Cell key;
    uint8_t openFaces{};
    bool occupied{};
    bool meshed{};
    FaceMesh faces;
    bool refreshed{};
};

struct BacklogColumn {
    Cell column;
    float ground{};
    bool refresh{};
};

// Keeps the voxel world materialised around the player from the 3D sphere in the active ENU frame.
struct TerrainStream {
    std::unordered_map<Cell, StreamColumn, CellHash> columns;
    std::shared_ptr<Mailbox<ColumnResult>> finished;
    std::deque<ColumnResult> arrived;
    std::vector<BacklogColumn> backlog;
    std::vector<LoadedChunk> loaded;
    std::vector<Cell> dropped;
    Cell center{};
    bool planned{};
    int calls{};
    size_t flying{};
    size_t missing{};
    uint64_t tickets{};
    uint64_t epoch{};
    double generationMs{};
    size_t builtColumns{}, builtChunks{};
    double builtMs{};
};

void advanceStream(TerrainStream& stream, Nature& nature, const geometry::TangentAnchor& anchor, uint64_t epoch,
                   VoxelWorld& world, const EditStore& edits, Position feet, double speed);
void resetStream(TerrainStream& stream, VoxelWorld& world, uint64_t newEpoch);
void invalidateTerrain(TerrainStream& stream, std::span<const TerrainRegion> regions);
void invalidateTerrainForCascadeTiles(TerrainStream& stream, const geometry::TangentAnchor& anchor,
                                      std::span<const geometry::TileKey> tileKeys,
                                      uint64_t newCascadeRevision, bool fullReset);
bool refreshedTerrain(const TerrainStream& stream);
void noteEdited(TerrainStream& stream, Cell chunk);

} // namespace derivean
