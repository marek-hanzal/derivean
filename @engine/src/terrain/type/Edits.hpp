#pragma once

#include "world/type/VoxelWorld.hpp"

#include <span>

namespace derivean {

inline constexpr int ChunkVolume = ChunkSide * ChunkSide * ChunkSide;
inline constexpr uint8_t Untouched = 0xff;
inline constexpr float UnresolvedContact = -1.0f;

// Player changes to one chunk: per voxel Untouched or the material now there, indexed (y, z, x)
// like generated voxels. Applied on top of the untouched world every time the chunk is loaded.
struct ChunkEdits {
    std::array<uint8_t, ChunkVolume> materials;
    // Effective volcanic contact already accumulated when an edited voxel was placed.
    std::unordered_map<uint16_t, float> priorContact;
};

// Material that changed hands in one action, summed per pair of materials. This is the record
// the simulation will take over to learn what players did to its world.
struct Edit {
    Position position;      // m, centroid of the changed voxels
    double time{};          // s of play
    double volume{};        // m³
    Material before, after;
};

struct EditStore {
    std::unordered_map<Cell, std::unique_ptr<ChunkEdits>, CellHash> chunks;
    std::unordered_map<Cell, std::vector<int>, CellHash> levels;   // column {x, 0, z}: chunk levels with edits
    std::vector<Edit> log;
};

void setTerrainEdit(EditStore& store, Cell point, Material material, float priorContact = 0.0f);
void logEdits(EditStore& store, std::span<const VoxelChange> changes, double time);
std::vector<Edit> takeEdits(EditStore& store);

} // namespace derivean
