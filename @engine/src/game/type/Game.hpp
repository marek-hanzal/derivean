#pragma once

#include "game/type/Command.hpp"
#include "game/type/Frame.hpp"
#include "granular/type/Sand.hpp"
#include "horizon/type/FarCubes.hpp"
#include "nature/service/Nature.hpp"
#include "terrain/type/TerrainStream.hpp"

#include <string>
#include <variant>

namespace derivean {

inline constexpr int Visibility = 6;

struct DebrisBody {
    JPH::BodyID id;
    float mass;
    bool suspended{};
};

struct ShapeResult {
    Cell key;
    uint64_t ticket;
    TerrainShape shape;
};

struct ColliderQueue {
    std::unordered_map<Cell, uint64_t, CellHash> pending;
    std::shared_ptr<Mailbox<ShapeResult>> finished;
    uint64_t tickets{};
    bool stale{};
    std::vector<Cell> debris, centers;
};

struct StreamView {
    std::vector<Cell> queue;
    std::unordered_set<Cell, CellHash> provisional;
    std::unordered_set<Cell, CellHash> water;
    std::optional<VoxelBox> box;
    Cell boxCenter{};
    bool boxStale{true};
};

struct Game {
    // Evolves the icosahedral sphere planet and spectral atmosphere (~0.3 s) and places the player on dry land.
    explicit Game(const PlanetOptions& options = {});

    VoxelWorld world;
    WaterState water;
    SandState sand;
    JoltRuntime physics;
    std::unordered_map<Cell, JPH::BodyID, CellHash> terrain;
    std::vector<Cell> colliderCenters;
    std::unordered_set<Cell, CellHash> visible;
    std::unordered_set<Cell, CellHash> dirtyTerrain;
    std::unordered_set<Cell, CellHash> dirtyColliders;
    std::unordered_set<Cell, CellHash> editedTiles;
    std::vector<DebrisBody> bodies;
    std::vector<Cell> landed;
    double debrisEscapedKg{}, excavatedKg{}, accumulator{};
    uint64_t lastWaterProjection{};
    uint16_t buildStock{128};
    bool jumpQueued{};

    // Declared after physics: collider shapes and terrain chunks are built on nature's worker pool.
    Nature nature;
    sim::TangentAnchor anchor;   // local orthonormal right-handed ENU tangent frame on S²
    uint64_t anchorEpoch{1};
    Position spawn{};
    sim::Calendar calendar;
    double clock{};
    bool flying{};
    bool held{};

    TerrainStream stream;
    EditStore edits;
    FarCubes cubes;
    ColliderQueue colliders;
    StreamView view;
};

Frame advance(Game& game, const Command& command);

std::vector<Edit> takeEdits(Game& game);

using Inspection = std::vector<std::pair<std::string, std::variant<double, std::string>>>;
Inspection inspect(Game& game, double x, double z);

} // namespace derivean
