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
    double prevBottom{1e30};
    bool hasPrevBottom{};
};

struct ShapeResult {
    Cell key;
    uint64_t ticket;
    TerrainShape shape;
};

struct CloudJobResult {
    uint64_t ticket{};
    uint64_t epoch{};
    double calendar{};
    Position feet{};
    CloudProjection projection;
};

struct CloudQueue {
    std::shared_ptr<Mailbox<CloudJobResult>> finished;
    uint64_t tickets{};
    bool inFlight{};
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
    CloudQueue cloudJobs;
    StreamView view;
    int32_t terrainCellHint{-1};

    // Authoritative ocean/lake wave field, extensible impulse sources (splashes, landslides, earthquakes, volcanoes),
    // and coastal weather environment for porous infiltration and evaporation.
    sim::WaveField waves;
    std::vector<sim::WaveImpulse> waveImpulses;
    WaterEnvironment waterEnv;
    uint64_t coastalCursor{};
    uint64_t lastCoastalTick{};
    std::unordered_set<uint32_t> splashedBodies;
    double cloudsClock{-1e9};
    double cloudsCalendar{-1e9};
    double weatherMapAirTime{-1e18};
    uint64_t cloudsEpoch{0};
    double mesoRain{};
    double mesoSnow{};
    double mesoCloudCover{};
    bool mesoValid{};
    double windX{};
    double windZ{};
    StormFrame lastStorm{};
    struct ActiveTornado {
        bool active{};
        uint64_t stormSeed{};
        uint32_t cycle{};
        sim::Vec3 unitPos{};
        sim::Vec3 velDir{};
        double driftSpeed{7.0};
        double birthSec{};
        double durationSec{240.0};
        double lastSec{};
        double pauseUntilSec{-1e18};
        double peakRadius{24.0};
        double envelope{};
        double touchdown{};
        double ropeOut{};
        double spinSign{1.0};
    } tornado{};
};

Frame advance(Game& game, const Command& command);

// Injects a radial wave impulse (splash, landslide, earthquake, volcanic eruption) into the active
// wave field so oceans and lakes respond physically with propagating wave packets and coastal run-up.
void emitWaveImpulse(Game& game, Position origin, double energyJoules, sim::WaveImpulseKind kind);

std::vector<Edit> takeEdits(Game& game);

using Inspection = std::vector<std::pair<std::string, std::variant<double, std::string>>>;
Inspection inspect(Game& game, double x, double z);

} // namespace derivean
