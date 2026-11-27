#pragma once

#include "chronology/type/Calendar.hpp"
#include "geometry/constant/Sphere.hpp"
#include "horizon/type/FarCubes.hpp"
#include "particles/type/Particles.hpp"
#include "physics/service/JoltRuntime.hpp"
#include "voxel/type/Mesh.hpp"
#include "water/type/Water.hpp"

#include <array>
#include <optional>
#include <vector>

namespace derivean {

struct ChunkMesh {
    Cell key;
    Position origin;
    FaceMesh faces;
};

struct DebrisMesh {
    uint32_t id;
    FaceMesh faces;
};

struct DebrisPose {
    uint32_t id;
    Pose pose;
};

struct Target {
    Cell voxel;
    Material material;
};

struct VoxelBox {
    Position min, max;
};

struct LocalWeather {
    double temperature{};    // °C at the player's ground
    double rain{}, snow{};   // mm/h water equivalent
    double windX{}, windZ{}; // m/s east and south
    double cloudCover{};     // 0..1
    double humidity{};       // 0..1
    double pressure{};       // Pa
    double snowpack{};       // kg/m²
    double lag{};            // calendar seconds behind clock (0 for direct spectral step)
};

// Spherical pose & physical telemetry of the active local ENU tangent frame.
struct SphereFrame {
    double radius{sim::PlanetRadius};
    double seaLevel{};
    Position ecefEye{};       // m from planet centre in ECEF
    double latitude{};        // rad
    double longitude{};       // rad
    double altitude{};        // m above PlanetRadius
    Position up{0, 0, 1};     // anchor radial up in ECEF
    Position east{1, 0, 0};   // anchor east in ECEF
    Position south{0, -1, 0}; // anchor south in ECEF
    double digFloor{};        // m below ground (brittle-ductile floor)
    double dust{};            // kg/m³
    double solarIrradiance{}; // W/m²
    bool recentered{};        // true on frames where floating-origin anchor recentered
};

struct CubeLevelView {
    int level{};
    size_t wanted{}, shown{}, settled{};
    std::optional<LevelBox> box;
};

struct Frame {
    Position eye;
    std::optional<Target> target;
    std::vector<ChunkMesh> chunks;
    std::vector<ChunkMesh> waterMeshes;
    std::vector<Cell> unloaded;
    std::vector<DebrisMesh> spawned;
    std::vector<DebrisPose> debris;
    std::vector<uint32_t> retired;
    ParticleProjection particles;
    Position particleOrigin{};
    WaterBudget water;
    std::optional<float> waterDepth;
    size_t editedTiles{}, visibleChunks{}, bodies{};
    uint64_t sandAirborne{}, sandDeposited{}, sandEscaped{};
    double debrisEscapedKg{}, excavatedKg{}, nativeMs{};
    uint16_t buildStock{};
    bool streamingReady{};

    bool flying{};
    std::array<size_t, FarDataLevels> farData{};
    CubeDelta cubes;
    std::vector<CubeLevelView> cubeLevels;
    std::optional<VoxelBox> voxelBox;
    std::optional<double> ground;
    std::optional<double> waterLevel;
    bool siteReady{true}, localReady{true}, regionReady{true};
    bool farReady{true};
    std::array<uint32_t, FarDataLevels> tilesWanted{}, tilesFinished{};
    size_t pendingChunks{}, pendingCubes{};
    double generationMs{};
    double streamingMs{};

    sim::Calendar calendar;
    double dayOfYear{}, hour{};
    Position sun{};    // unit vector towards S2 Sun in local ENU frame
    Position moon{};   // unit vector towards S2 Moon in local ENU frame
    LocalWeather weather;
    SphereFrame sphere;
};

} // namespace derivean
