// Cohesive runtime Game state aggregate owning Nature pools, voxel World, physics, and async job mailboxes (340 lines).
#pragma once

#include "game/type/AshFall.hpp"
#include "game/type/Command.hpp"
#include "game/type/Frame.hpp"
#include "game/type/GroundFlows.hpp"
#include "game/type/GameVolcano.hpp"
#include "game/type/TerrainCover.hpp"
#include "granular/type/LooseCover.hpp"
#include "granular/type/Sand.hpp"
#include "granular/type/ViscousLava.hpp"
#include "horizon/type/FarCubes.hpp"
#include "nature/service/Nature.hpp"
#include "structure/type/Collapse.hpp"
#include "terrain/service/CascadeCacheService.hpp"
#include "terrain/type/HorizonMesh.hpp"
#include "terrain/type/TerrainStream.hpp"
#include "water/fn/WaterFlow.hpp"
#include "water/type/VoxelWaveField.hpp"

#include <deque>
#include <map>
#include <string>
#include <variant>

namespace derivean {

inline constexpr int Visibility = 6;

struct DebrisBody {
    JPH::BodyID id;
    float mass;
    bool suspended{};
    VoxelPiece piece;   // local-origin copy retained so floating-origin recenter stashes/restores debris (DREV-012)
    Pose prevPose{};    // prior substep pose & AABB for continuous swept splash SAT (DREV-051)
    Position prevLo{};
    Position prevHi{};
    Position localCenterOfMass{};
};

// World-space ECEF persistent state surviving floating-origin ENU recenters and global teleports (DREV-012).
struct EcefVoxelKey {
    int64_t x{}, y{}, z{};
    bool operator==(const EcefVoxelKey&) const = default;
};

struct EcefVoxelKeyHash {
    size_t operator()(const EcefVoxelKey& k) const noexcept {
        uint64_t h = uint64_t(k.x) * 0x9e3779b97f4a7c15ULL;
        h ^= uint64_t(k.y) * 0xbf58476d1ce4e5b9ULL + (h << 6) + (h >> 2);
        h ^= uint64_t(k.z) * 0x94d049bb133111ebULL + (h << 6) + (h >> 2);
        return size_t(h);
    }
};

struct WorldVoxelEdit {
    geometry::Vec3 ecef;
    Material material;
    uint64_t seq{};
    float priorContact{};
};

struct ThermalPlacement {
    EcefVoxelKey key;
    uint64_t seq{};
    double calendar{};
};

struct StashedWaterCell {
    geometry::Vec3 ecef;
    int amount{};
};

struct StashedWaterParcel {
    geometry::Vec3 ecefPos;
    geometry::Vec3 ecefVel;
    int amount{};
};

struct StashedSandGrain {
    geometry::Vec3 ecefPos;
    geometry::Vec3 ecefVel;
    Material material{Material::Sand};
    uint8_t sixteenths{CoverSteps};
};

struct StashedDebris {
    geometry::Vec3 ecefPos;
    geometry::Vec3 ecefAxisX{1.0, 0.0, 0.0};
    geometry::Vec3 ecefAxisY{0.0, 1.0, 0.0};
    geometry::Vec3 ecefLinVel{};
    geometry::Vec3 ecefAngVel{};
    VoxelPiece piece;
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
    double airTime{};
    CloudProjection projection;
};

struct CloudQueue {
    std::shared_ptr<Mailbox<CloudJobResult>> finished;
    uint64_t tickets{};
    bool inFlight{};
};

struct WaterFlowJobResult {
    uint64_t ticket{};
    uint64_t epoch{};
    Position origin{};
    double calendar{};
    double tide{};
    double tempC{15.0};
    water::WaterFlowGrid grid;
    water::WaterFlowTerrain terrain;
    water::WaveForcing forcing;
    double seaIce{};
    bool hasForcing{};
};

struct WaterFlowQueue {
    std::shared_ptr<Mailbox<WaterFlowJobResult>> finished;
    uint64_t tickets{};
    bool inFlight{};
};

struct AirJobResult {
    uint64_t ticket{};
    uint64_t baseGeologyRevision{}; // geologyRevision fence: adopt only if world geology revision still matches
    weather::SpectralAir air;
    GlobalWeatherMap globalWeather;
    std::map<int32_t, std::vector<volcanism::VolcanicFlowWeather>> volcanicWeatherHistory;
};

struct AirQueue {
    std::shared_ptr<Mailbox<AirJobResult>> finished;
    uint64_t tickets{};
    bool inFlight{};
};

struct HorizonMeshJobResult {
    uint64_t ticket{};
    uint64_t anchorEpoch{};
    uint64_t geologyRevision{};
    uint64_t cascadeRevision{};
    std::shared_ptr<const HorizonMeshData> mesh;
};

struct HorizonMeshQueue {
    std::shared_ptr<Mailbox<HorizonMeshJobResult>> finished;
    uint64_t tickets{};
    uint64_t publishedRevision{};
    uint64_t publishedEpoch{};
    uint64_t publishedGeologyRevision{};
    uint64_t publishedCascadeRevision{};
    uint64_t publishedTicket{};
    bool inFlight{};
    bool dirty{true};
    double lastCenterX{1e30};
    double lastCenterZ{1e30};
    double lastCascadeBuildClock{-1e9};
    uint64_t lastEpoch{};
    uint64_t lastGeologyRevision{};
    uint64_t lastCascadeRevision{};
    std::shared_ptr<const HorizonMeshData> latest;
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
    // Evolves the icosahedral sphere planet and spectral atmosphere and places the player on dry land.
    explicit Game(const PlanetOptions& options = {}, const planet::Planet* checkpoint = nullptr,
                  const NatureProgressCallback& onProgress = {},
                  const std::atomic<bool>* cancel = nullptr);
    ~Game();
    Game(const Game&) = delete;
    Game& operator=(const Game&) = delete;

    VoxelWorld world;
    WaterState water;
    SandState sand;
    ViscousLavaState viscousLava;
    LooseCoverState looseCover;
    VoxelWaveState voxelWaves;
    VoxelWaveState outerVoxelWaves{makeOuterVoxelWaveState()};
    uint64_t lastMeshedWaveRevision{};
    uint64_t lastMeshedOuterWaveRevision{};
    int lastOuterHoleX{0x7fffffff}, lastOuterHoleZ{0x7fffffff};
    bool lastOuterHoleActive{};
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

    // Declared before nature so nature's worker pools join before cascade storage releases.
    std::shared_ptr<CascadeCacheService> cascade;
    std::shared_ptr<const geomorphology::CascadeParentSource> cascadeSource;
    uint64_t cascadeRevision{};
    const geomorphology::CascadeTile* lastPlayerSiteTile{nullptr};

    // Declared after physics: collider shapes and terrain chunks are built on nature's worker pool.
    Nature nature;
    geometry::TangentAnchor anchor;   // local orthonormal right-handed ENU tangent frame on S²
    uint64_t anchorEpoch{1};
    Position spawn{};
    chronology::Calendar calendar;
    double clock{};
    bool flying{};
    bool held{};

    TerrainStream stream;
    GroundFlows groundFlows;
    PrimordialLight primordialLight;
    EditStore edits;
    TerrainCoverProjection coverProjection;
    CollapseQueue supportQueue;
    std::vector<geometry::Vec3> stashedSupportSeeds;
    std::unordered_map<EcefVoxelKey, WorldVoxelEdit, EcefVoxelKeyHash> worldEdits;
    std::deque<ThermalPlacement> thermalPlacements;
    // Active anchor-local cell -> ECEF edit keys projected onto that cell so re-editing a shifted voxel
    // supersedes its prior ECEF key instead of leaving a ghost neighbor entry (DREV-012).
    std::unordered_map<Cell, std::vector<EcefVoxelKey>, CellHash> localEditKeys;
    uint64_t worldEditSeq{};
    std::vector<StashedWaterCell> stashedWater;
    std::vector<StashedWaterCell> stashedPoreWater; // still accounted in budget.infiltrated
    std::vector<StashedWaterParcel> stashedParcels;
    std::vector<StashedSandGrain> stashedSand;
    std::vector<StashedDebris> stashedDebris;
    FarCubes cubes;
    ColliderQueue colliders;
    CloudQueue cloudJobs;
    WaterFlowQueue waterFlowJobs;
    AirQueue airJobs;
    HorizonMeshQueue horizonJobs;
    AshFallState ashFall;
    std::optional<GlobalWeatherMap> pendingGlobalWeather;
    double pendingGlobalWeatherAirTime{-1e18};
    StreamView view;
    planet::QueryHint terrainHint{};

    // Authoritative ocean/lake wave field, extensible impulse sources (splashes, landslides, earthquakes, volcanoes),
    // and coastal weather environment for porous infiltration and evaporation.
    water::WaveField waves;
    std::optional<geometry::TangentAnchor> waveAnchor;
    std::vector<water::WaveImpulse> waveImpulses;
    water::WaterFlowGrid waterFlow;
    water::WaterFlowTerrain waterFlowTerrain;
    Position waterFlowOrigin{1e12, 0.0, 1e12};
    uint64_t waterFlowEpoch{};
    uint64_t waterFlowVersion{};
    double lastFlowTimeSec{-1e9};
    double waterFlowCalendar{};
    double waterFlowTide{};
    double waterFlowTempC{15.0};
    double lastFreshwaterIce{};
    double lastFreshwaterIceThicknessM{};
    water::WaveForcing waveForcing;
    double waveForcingSeaIce{};
    double waveForcingTime{-1e9};
    double waveForcingTide{};
    WaterEnvironment waterEnv;
    uint64_t coastalCursor{};
    double lastTsunamiCoastCalendar{};
    uint64_t lastCoastalTick{};
    std::unordered_set<uint32_t> splashedBodies;
    double cloudsClock{-1e9};
    double cloudsCalendar{-1e9};
    double cloudsAirTime{-1e18};
    double weatherMapAirTime{-1e18};
    double weatherMapClock{-1e9};
    uint64_t cloudsEpoch{0};
    std::optional<CloudProjection> latestClouds;
    double mesoCloudCover{};
    bool mesoValid{};
    double windX{};
    double windZ{};
    StormFrame lastStorm{};
    Position acousticsProbePos{1e30, 1e30, 1e30};
    uint64_t acousticsProbeEpoch{0};
    double acousticsProbeClock{-1e9};
    AcousticEnvironment cachedAcoustics{};
    double lightningClock{-1.0};
    VolcanicListener volcanicListener;
    double lightningCooldown{2.0};
    uint32_t lightningRng{0x570A4123u};
    double seismicRockfallClock{-1e9};
    std::unordered_set<uint64_t> emittedImpactBooms;
    std::unordered_set<uint64_t> emittedOceanImpacts;
    std::unordered_set<uint64_t> excavatedImpactStrikes;
    bool lastOnGround{true};
    double lastVelY{0.0};
    double lastAirTempC{15.0};
};

Frame advance(Game& game, const Command& command);

// Injects a radial wave impulse (splash, landslide, earthquake, volcanic eruption) into the active
// wave field so oceans and lakes respond physically with propagating wave packets and coastal run-up.
void emitWaveImpulse(Game& game, Position origin, double energyJoules, water::WaveImpulseKind kind);

std::vector<Edit> takeEdits(Game& game);

using Inspection = std::vector<std::pair<std::string, std::variant<double, std::string>>>;
Inspection inspect(Game& game, double x, double z);

} // namespace derivean
