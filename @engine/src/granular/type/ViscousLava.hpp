#pragma once

#include "voxel/type/Grid.hpp"

#include <cstdint>
#include <unordered_set>
#include <vector>

namespace derivean {

struct Game;

// Smart bounded round-robin awake-cell state for local per-voxel thermal coupling & 1/16 viscous lava.
struct ViscousLavaState {
    std::unordered_set<Cell, CellHash> awake;
    std::vector<Cell> awakeList;
    size_t cursor{};
    double accumulator{};
    uint64_t stepIndex{};
};

// Enqueues a single cell into the bounded round-robin awake list (no-op if already awake or at cap).
void wakeLavaCell(ViscousLavaState& state, Cell cell);

// Initializes sparse per-voxel thermal state for molten surface cells in a newly loaded chunk and
// wakes cells near the player so each voxel renders its own physical blackbody temperature.
void seedChunkLavaThermal(Game& game, Cell chunkKey, bool alreadyMeshed = false);

// Wakes molten/hot cells in a local neighborhood (e.g. after player excavation or volcanic emplacement).
void wakeLavaAround(Game& game, Cell center, int radius = 2);

// Advances per-voxel Fourier conduction, Stefan-Boltzmann radiative cooling, crust solidification,
// and 1/16-step Bingham viscous slumping on awake cells near the player.
void stepViscousLava(Game& game, double dt, double airKelvin);

} // namespace derivean
