#pragma once

#include "game/type/Frame.hpp"

namespace derivean {

// World-space XZ inner cutout box (in active TangentAnchor coordinates, m) owned by settled local voxels
// and near-field FarCubes. HorizonTerrain discards fragments strictly inside [minX, maxX] x [minZ, maxZ],
// while owning the entire distant band from the handoff boundary out to 114.7 km.
struct HorizonInnerClipBox {
    double minX{1.0};
    double minZ{1.0};
    double maxX{-1.0};
    double maxZ{-1.0};

    [[nodiscard]] bool active() const noexcept { return minX < maxX && minZ < maxZ; }
    [[nodiscard]] bool containsXZ(double x, double z) const noexcept {
        return active() && x > minX && x < maxX && z > minZ && z < maxZ;
    }
};

// Computes the authoritative inner clip box from settled local voxelBox and near-field FarCubes levels
// (FinestCubes..CoarsestCubes), strictly capped to HorizonHandoffHalfExtentM around frame.eye so the
// distant terrain band [HorizonHandoffHalfExtentM .. 114.7 km] is always reserved for HorizonTerrainRenderer.
HorizonInnerClipBox computeHorizonInnerClipBox(const Frame& frame) noexcept;

} // namespace derivean
