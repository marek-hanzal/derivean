#pragma once

#include "voxel/type/Grid.hpp"
#include "voxel/type/Mesh.hpp"

#include <cstdint>
#include <optional>
#include <vector>

namespace derivean {

struct Game;

inline constexpr int VoxelWaveGridSide = 160;      // 160 x 160 active columns per SWE ring
inline constexpr double VoxelWaveCellEdge = 0.25;  // inner ring: 40 m x 40 m @ 25 cm (2 x VoxelSize)
inline constexpr double OuterVoxelWaveCellEdge = 1.25; // outer ring: 200 m x 200 m @ 1.25 m physical SWE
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
    double cellEdge{VoxelWaveCellEdge}; // horizontal grid spacing (m): 0.25 m inner, 1.25 m outer
    int stepHz{30};                     // solver cadence (Hz): 30 Hz inner, 15 Hz outer
    int substeps{5};                    // CFL substeps per tick: 5 inner (150 Hz), 2 outer (30 Hz)
    int quantSteps{1};                  // vertical step quantization in 1/16 units: 1 (7.8 mm) inner, 4 (31 mm) outer
    bool enableBarrelsAndErosion{true}; // 3D breaking barrels, wakes & Shields erosion on inner 1/16 ring only
    bool initialized{};
    bool hasWater{};
    int originX{};            // world X cell index (in cellEdge units) of grid (0, 0)
    int originZ{};            // world Z cell index (in cellEdge units) of grid (0, 0)
    int baseY{};              // base vertical voxel index for compact int16 meshing
    double accumulator{};
    uint64_t stepCount{};
    uint64_t meshRevision{};  // monotonic revision bumped only when solver state changes (gates meshing & GPU upload)
    double lastStepMs{};      // wall-clock ms of most recent hydrodynamic step
    double lastMeshMs{};      // wall-clock ms of most recent greedy mesh build
    std::vector<VoxelWaveCell> cells;
    std::vector<VoxelWaveCell> scratch;
    std::vector<int32_t> quantCache;   // Schmitt-trigger hysteresis quantized height per cell (stops calm step flicker)
    std::vector<int32_t> quantScratch;
    std::vector<VoxelWaveBarrel> barrels;
};

inline VoxelWaveState makeOuterVoxelWaveState() {
    VoxelWaveState st{};
    st.cellEdge = OuterVoxelWaveCellEdge;
    st.stepHz = 15;
    st.substeps = 2;
    st.quantSteps = 2;
    st.enableBarrelsAndErosion = false;
    // Half-tick phase offset vs the 30 Hz inner ring so outer and inner SWE steps/meshes stagger cleanly.
    st.accumulator = 0.5 / 30.0;
    return st;
}

struct VoxelWaveBucket {
    FaceMesh faces;
    bool openOcean{};
    bool saline{};
};

struct VoxelWaveMesh {
    uint64_t revision{};      // matches VoxelWaveState::meshRevision when this mesh was built
    double cellEdge{VoxelWaveCellEdge};
    Cell homeCells{};         // world origin in (cellEdge, VoxelWaveYEdge, cellEdge) units
    double minX{}, maxX{};    // world XZ bounds covered by this voxel-wave grid (clips coarser sheets)
    double minZ{}, maxZ{};
    std::vector<VoxelWaveBucket> buckets; // separate marine / freshwater / saline-pool buckets for exact optics
    std::vector<uint8_t> opticsRgba;      // 160x160 RGBA8 surface optics (R=foam, G=turbidity, B=dEta/dx, A=dEta/dz)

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

// Advances one physical SWE voxel-wave ring (inner 40x40 m or outer 200x200 m), optionally coupling
// its perimeter sponge boundary to a surrounding coarser SWE ring (`parentOuter`).
void stepVoxelWaveRing(Game& game, VoxelWaveState& state, double dt, double calendarSeconds,
                       const VoxelWaveState* parentOuter = nullptr);

// Advances both concentric physical voxel-wave rings (outer 200x200 m @ 15 Hz -> inner 40x40 m @ 30 Hz).
void stepVoxelWaveField(Game& game, double dt, double calendarSeconds);

// Greedy-meshes one active voxel-wave ring (optionally cutting out an inner ring's `holeBounds`)
// and packs 160x160 RGBA8 surface optics (foam, turbidity, physical SWE surface slope).
std::optional<VoxelWaveMesh> meshVoxelWaveField(const VoxelWaveState& state,
                                                const std::array<double, 4>* holeBounds = nullptr);

// Samples the active 1/16 voxel-wave surface at local ENU `(x, z)` for player wading, buoyancy,
// current push, and underwater optics continuity.
std::optional<VoxelWaveSample> sampleVoxelWaveSurface(const VoxelWaveState& state, double x, double z);

// Injects a radial momentum & displaced-volume wake from an 80 kg player or falling Jolt boulder.
void injectVoxelWaveWake(VoxelWaveState& state, Position pos, Position vel, double radiusM, double impulseScale);

} // namespace derivean
