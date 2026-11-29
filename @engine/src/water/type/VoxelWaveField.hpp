#pragma once

#include "voxel/type/Grid.hpp"
#include "voxel/type/Mesh.hpp"

#include <cstdint>
#include <optional>
#include <vector>

namespace derivean {

struct Game;

inline constexpr int VoxelWaveGridSide = 160;      // 160 x 160 active columns = 40 m x 40 m around player
inline constexpr double VoxelWaveCellEdge = 0.25;  // 2 x VoxelSize horizontal resolution (0.25 m)
inline constexpr double VoxelWaveYEdge = VoxelSize; // 0.125 m vertical voxel unit (with 1/16 = 7.8125 mm steps)

// Per-column state for the active near-player 2.5D shallow-water voxel wave solver.
struct VoxelWaveCell {
    float bedY{-1e6f};        // m solid terrain bed elevation from VoxelWorld + 1/16 cover (or virtual Airy floor)
    float h{};                // m conserved liquid column depth (>= 0)
    float hu{};               // m²/s east horizontal discharge (h * u)
    float hv{};               // m²/s south horizontal discharge (h * v)
    float foam{};             // [0..1] advected aerated whitewater foam thickness
    float sediment{};         // [0..4] suspended sediment load (in 0.25 m cell-area 1/16 step equivalents; 1 terrain voxel = 0.25)
    Material sedimentMat{Material::Air}; // conserved constituent material of suspended sediment (no alchemy)
    uint8_t flags{};          // bit 0: valid, bit 1: openOcean, bit 2: saline, bit 3: deep virtual floor
};

// Continuous-trajectory 3D overhanging breaking "surfer" wave crest barrel (McCowan 1894).
struct VoxelWaveBarrel {
    float x{}, y{}, z{};      // local ENU world position of plunging barrel center
    float vx{}, vy{}, vz{};   // m/s ballistic plunging velocity
    float height{};           // m conserved thickness peeled from wave crest
    bool openOcean{};
    bool saline{};
};

struct VoxelWaveState {
    bool initialized{};
    bool hasWater{};
    int originX{};            // world X cell index (in VoxelWaveCellEdge units) of grid (0, 0)
    int originZ{};            // world Z cell index (in VoxelWaveCellEdge units) of grid (0, 0)
    int baseY{};              // base vertical voxel index for compact int16 meshing
    double accumulator{};
    uint64_t stepCount{};
    uint64_t meshRevision{};  // monotonic revision bumped only when solver state changes (gates 30 Hz meshing & GPU upload)
    double lastStepMs{};      // wall-clock ms of most recent 30 Hz hydrodynamic step
    double lastMeshMs{};      // wall-clock ms of most recent greedy 1/16 mesh build
    std::vector<VoxelWaveCell> cells;
    std::vector<VoxelWaveCell> scratch;
    std::vector<VoxelWaveBarrel> barrels;
};

struct VoxelWaveBucket {
    FaceMesh faces;
    bool openOcean{};
    bool saline{};
};

struct VoxelWaveMesh {
    uint64_t revision{};      // matches VoxelWaveState::meshRevision when this mesh was built
    Cell homeCells{};         // world origin in (VoxelWaveCellEdge, VoxelWaveYEdge, VoxelWaveCellEdge) units
    double minX{}, maxX{};    // world XZ bounds covered by this voxel-wave grid (clips level 1+ WaterSheets)
    double minZ{}, maxZ{};
    std::vector<VoxelWaveBucket> buckets; // separate marine / freshwater / saline-pool buckets for exact optics
    std::vector<uint8_t> opticsRgba;      // 160x160 RGBA8 surface optics (R = foam, G = suspended sediment turbidity)

    bool empty() const {
        for (const auto& b : buckets) {
            if (!b.faces.empty()) return false;
        }
        return true;
    }
};

struct VoxelWaveSample {
    double surfaceY{};
    double depth{};
    double velX{};
    double velZ{};
    float foam{};
    bool openOcean{};
    bool saline{};
};

// Advances near-player 1/16 voxel waves (Saint-Venant 2.5D SWE, Audusse 2004 hydrostatic reconstruction,
// McCowan 1894 3D plunging crests, 80 kg player/debris wakes, river-to-sea currents, foam, and Shields 1936 erosion).
void stepVoxelWaveField(Game& game, double dt, double calendarSeconds);

// Greedy-meshes the active 1/16 voxel-wave surface, step risers, and 3D overhanging wave barrels.
std::optional<VoxelWaveMesh> meshVoxelWaveField(const VoxelWaveState& state);

// Samples the active 1/16 voxel-wave surface at local ENU `(x, z)` for player wading, buoyancy,
// current push, and underwater optics continuity.
std::optional<VoxelWaveSample> sampleVoxelWaveSurface(const VoxelWaveState& state, double x, double z);

// Injects a radial momentum & displaced-volume wake from an 80 kg player or falling Jolt boulder.
void injectVoxelWaveWake(VoxelWaveState& state, Position pos, Position vel, double radiusM, double impulseScale);

} // namespace derivean
