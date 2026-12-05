// Cohesive authoritative per-frame snapshot projected from @engine to @render, @audio, and @app (382 lines).
#pragma once

#include "astronomy/constant/Sky.hpp"
#include "chronology/type/Calendar.hpp"
#include "game/type/LavaLight.hpp"
#include "geometry/constant/Sphere.hpp"
#include "horizon/type/FarCubes.hpp"
#include "particles/type/Particles.hpp"
#include "physics/service/JoltRuntime.hpp"
#include "planet/fn/EventLedger.hpp"
#include "terrain/type/HorizonMesh.hpp"
#include "voxel/type/Mesh.hpp"
#include "water/type/VoxelWaveField.hpp"
#include "water/type/Water.hpp"
#include "water/type/WaveState.hpp"
#include "weather/type/CloudField.hpp"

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
    Material coverMaterial{Material::Air};
    uint8_t coverSteps{};
    uint8_t thermal{};
};

struct VoxelBox {
    Position min, max;
};

struct LocalWeather {
    double temperature{};    // °C at the player, sampled at eye level in flight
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
    double radius{geometry::PlanetRadius};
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

struct CelestialPlanet {
    uint8_t id{};
    Position dir{};           // unit vector in local ENU
    Position ecefDir{};       // unit vector in ECEF (for 3D globe map)
    double magnitude{};       // visual magnitude V
    double bv{};              // B-V colour index
};

struct CelestialComet {
    uint8_t id{};
    Position dir{};           // coma direction in local ENU
    Position ionTail{};       // straight anti-solar ion tail direction in local ENU
    Position dustTail{};      // curved orbital-lag dust tail direction in local ENU
    double magnitude{};
    double tailRad{};
};

struct CelestialShower {
    uint8_t id{};
    Position radiant{};       // radiant unit vector in local ENU
    double zhr{};
    double speedKmS{};
    double popIndex{};
};

struct CelestialAurora {
    Position dipoleNorthEcef{0, 0, 1};
    double kp{};
    double ovalLatRad{};
    double ovalWidthRad{};
    double intensity{};
    double electronEnergyKeV{};
    double oxygenShare{1.0};
    double nitrogenShare{0.5};
    double localIntensity{};
};

// Authoritative S2 night-sky & celestial geometry projected into the active local ENU and ECEF frames.
struct CelestialFrame {
    // J2000 equatorial axes (+X, +Y, +Z) expressed in local ENU (columns of J2000 -> ENU rotation).
    Position j2000X{1, 0, 0}, j2000Y{0, 1, 0}, j2000Z{0, 0, 1};
    // J2000 equatorial axes expressed in ECEF (for 3D orbital globe backdrop).
    Position j2000EcefX{1, 0, 0}, j2000EcefY{0, 1, 0}, j2000EcefZ{0, 0, 1};
    Position earthApex{0, 1, 0};   // Earth orbital apex direction in local ENU (sporadic meteor peak)
    Position moonSunward{1, 0, 0}; // unit vector from Moon toward Sun in local ENU
    double moonIllumination{};
    double moonAngularRadius{0.0045};
    double lunarEclipsePenumbra{};
    double lunarEclipseUmbra{};
    double solarEclipseCoverage{};
    std::array<CelestialPlanet, 7> planets{};
    std::vector<CelestialComet> comets;
    std::vector<CelestialShower> showers;
    CelestialAurora aurora;
};

struct TsunamiProjection {
    double age{}, period{}, amplitude{}, depth{};
    double slownessX{}, slownessZ{}; // s/m from the frame eye in the current tangent chart
};

struct WaveFrame {
    double tideHeight{};
    double barometricSurge{};
    double rainIntensity{};
    double springNeap{0.5};
    double windSpeed{};
    double waveEnergy{};
    double significantHeight{};
    double fetchMeters{180000.0};
    double dominantPeriod{8.0};
    double time{};
    double seaLevel{};
    std::array<double, 3> absorption{0.36, 0.055, 0.018};
    std::array<double, 3> scatter{0.0016, 0.014, 0.032};
    std::array<water::WaveComponent, water::WaveComponentCount> components{};
    std::vector<water::WaveImpulse> impulses;
    std::vector<water::WaterVortex> vortices;
    std::array<double, 3> freshAbsorption{0.37, 0.09, 0.09};
    std::array<double, 3> freshScatter{0.006, 0.017, 0.027};
    std::vector<TsunamiProjection> tsunamis;
    double freshwaterIce{};           // 0..1 local freshwater ice cover fallback (Stefan 1891; Ashton 1986)
    double freshwaterIceThicknessM{}; // m local freshwater ice thickness
};

struct WaterFlowProjection {
    uint64_t version{};
    water::WaterFlowGrid grid;
};

// Local terrain-derived acoustic geometry around the player (cached per 1.5 m movement).
struct AcousticEnvironment {
    double oceanDistance{1e9};  // horizontal m to nearest ocean shoreline (0 in ocean, 1e9 inland)
    double oceanDirX{};         // unit ENU east component pointing toward nearest ocean shoreline
    double oceanDirZ{};         // unit ENU south component pointing toward nearest ocean shoreline
    double oceanBarrierDelta{}; // Maekawa (1968) excess diffraction path delta (m) over intervening cliffs/dunes
    double canyonEnclosure{};   // 0 = flat open plain/sea, 1 = steep canyon/gorge walls around listener
    double wallDistance{220.0}; // mean physical distance (m) to nearest reflective rock/voxel walls (2.5..220 m)
    double overheadShelter{};   // 0 = open sky above, 1 = under solid rock overhang / inside cave
    double groundAbsorption{0.15}; // Delany-Bazley (1970) surface acoustic absorption (0.03 rock .. 0.82 deep snow)
};

// Authoritative 3D electrical discharge emitted by @engine (consumed by @audio; available to @render).
struct LightningBolt {
    Position base{};       // lower terminus (ground strike or cloud base) in local ENU metres
    Position top{};        // upper terminus in storm cloud (slanted with wind shear) in local ENU metres
    float intensity{1.0f};
    bool sheetOnly{false};
    uint32_t seed{};       // deterministic seed for fractal channel branching & acoustic segmentation
};

enum class ImpactKind : uint8_t { Dig = 0, Place = 1, Collapse = 2, Land = 3 };

// Discrete physical material impact emitted by @engine for physically-modulated foley playback.
struct MaterialImpact {
    Position pos{};
    Material material{Material::Basalt};
    float energy01{0.5f};
    ImpactKind kind{ImpactKind::Dig};
};

struct CloudProjection {
    static constexpr int AshGroundResolution = 4;
    weather::CloudField field;
    std::array<double, 2> origin{};
    double time{};
    std::vector<float> snowpack;
    std::vector<float> ashGround; // kg/m², centred on the cloud grid at a quarter of its cell size
};

struct GlobalStormMarker {
    int kind{};              // 1 = Hurricane, 2 = Extratropical cyclone, 3 = Supercell / Tornado
    Position center{};       // unit ECEF direction on sphere
    double intensity{};      // 0..1
    double radiusMaxKm{};    // eyewall / core radius (km)
    double radiusOuterKm{};  // outer influence radius (km)
    double maxWind{};        // m/s peak storm wind
};

struct GlobalWeatherMap {
    int width{};
    int height{};
    std::vector<uint8_t> data;
    std::vector<GlobalStormMarker> storms;
    float pressureScale{1.0f};    // atlas reference pressure divided by standard pressure
    float temperatureScale{1.0f}; // atlas temperature range divided by the standard ±45 °C range
    uint64_t revision{};          // monotonic revision stamped per packed atlas so GPU skips redundant uploads
};

struct CubeLevelView {
    int level{};
    size_t wanted{}, shown{}, settled{};
    std::optional<LevelBox> box;
};

struct StormFrame {
    uint8_t kind{};            // 0 = none, 1 = hurricane, 2 = extratropical, 3 = supercell
    double intensity{};        // 0..1 active local storm strength
    double distance{1e9};      // m to nearest storm core
    double radiusMax{};        // m eyewall / mesocyclone core radius
    double vorticity{};        // signed 1/s cyclonic spin
    double dustStorm{};        // 0..1 physical desert dust/sandstorm intensity
    double lightningRate{};    // 0..1 convective electrical flash rate
    double hurricaneWind{};    // 0..1 hurricane eyewall fury (drops to 0 in calm eye)
    double tornadoStrength{};   // 0..1 visible 3D tornado funnel & wall-cloud intensity
    Position tornadoPos{};      // world ENU metres of funnel ground contact
    double tornadoRadius{20.0}; // m funnel base radius
    double tornadoTouchdown{};  // 0..1 condensation descent from wall cloud (0) to ground touchdown (1)
    double tornadoRopeOut{};    // 0..1 late-stage sinuous thinning & upward dissipation (rope-out death)
};

// Local seismic ground motion, volcanic vent and transported ash, all in the terrain's uncurved datum.
struct GeodynamicFrame {
    double seismicPgaG{};      // peak ground acceleration in units of g
    double shakeIntensity{};   // 0..1 normalized perceptual camera/body shake
    double nearestQuakeMw{};
    double nearestQuakeKm{1e9};
    bool eruptionVisible{};
    Position eruptionPos{};
    Position eruptionUmbrellaPos{};
    Position eruptionCloudPos{};
    double eruptionVei{};
    double eruptionHeightM{};           // top of the rising column above the vent
    double eruptionRadiusM{};           // horizontal umbrella radius
    double eruptionAgeSec{};
    double eruptionVentRadiusM{};
    double eruptionVentTemperatureK{};
    double eruptionHeatPowerW{};
    double eruptionBlastStrength{};
    double eruptionBlastRadiusM{};
    double eruptionFeedFraction{};
    double eruptionRiseBaseM{};
    double eruptionUmbrellaHeightM{};   // neutral buoyancy height above the vent
    double eruptionUmbrellaThicknessM{};
    double eruptionUmbrellaTau{};      // vertical optical depth at the umbrella centre
    double eruptionWindX{}, eruptionWindZ{};
    double eruptionCloudRadiusM{};
    double eruptionCloudThicknessM{};
    double eruptionCloudTau{};          // vertical optical depth of transported ash
    bool eruptionCloudSharesSource{};
    double impactFlash{};      // 0..1 blinding bolide / airburst sky flash (Brown et al. 2002; Chyba et al. 1993)
    Position impactDir{0, 1, 0}; // local ENU unit direction toward active bolide/airburst flash
    double impactBlastPa{};    // Collins et al. (2005) delayed sonic-boom blast overpressure (Pa)
    double impactThermalWm2{}; // Collins et al. (2005) fireball thermal irradiance at observer (W/m^2)
    double impactTempRiseK{};  // Local air/ground temperature rise from fireball & cooling crater floor (K)
    double impactDustKgM3{};   // Downwind advected impact ejecta dust plume concentration (kg/m^3)
};

struct VolcanicBlastArrival {
    Position source{};
    double overpressurePa{};
    double speedOfSoundMs{};
    uint64_t eventId{};
};

enum class VolcanicFlowKind : uint8_t { Lava, Pyroclastic };

struct VolcanicFlowCell {
    Position floor{};
    float depthM{}, radiusM{}, temperatureK{}, velocityX{}, velocityZ{}, opticalDepth{};
    VolcanicFlowKind kind{};
    float coreTemperatureK{}, baseTemperatureK{}; // lava's middle and contact; temperatureK is the exposed surface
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
    std::optional<float> eyeWaterDepth;  // depth in voxel water at the camera, independently of the feet
    size_t editedTiles{}, visibleChunks{}, bodies{};
    uint64_t sandAirborne{}, sandDeposited{}, sandEscaped{};
    double debrisEscapedKg{}, excavatedKg{}, nativeMs{};
    uint16_t buildStock{};
    bool streamingReady{};
    bool volcanicFlowsReady{true};
    std::vector<VolcanicFlowCell> volcanicFlows;
    float primordialTemperatureK{};
    std::vector<LavaLightPatch> primordialLavaLights;

    bool flying{};
    std::array<size_t, FarDataLevels> farData{};
    CubeDelta cubes;
    std::vector<CubeLevelView> cubeLevels;
    std::shared_ptr<const HorizonMeshData> horizonMesh;
    uint64_t horizonMeshRevision{};
    std::optional<VoxelBox> voxelBox;
    std::optional<double> ground;
    std::optional<double> waterLevel;
    bool overOcean{};
    bool overMarinePool{};
    bool siteReady{true}, localReady{true}, regionReady{true};
    bool farReady{true};
    std::array<uint32_t, FarDataLevels> tilesWanted{}, tilesFinished{};
    size_t pendingChunks{}, pendingCubes{};
    double generationMs{};
    double streamingMs{};

    chronology::Calendar calendar;
    double dayOfYear{}, hour{};
    bool timeJumped{};                  // true only on explicit discrete calendar jumps (> 60 s), never continuous timelapse (DREV-021)
    double calendarEpoch{astronomy::J2000};   // Julian Date (TT) of instant.epoch (2451545.0 = 2000-01-01 12:00 TT)
    double utcHour{};                   // [0, 24) true mean solar UTC at 0° Prime Meridian
    double equationOfTime{};            // s, apparent − mean solar time (−14.2 min Feb .. +16.4 min Nov)
    double solarDay{astronomy::JulianDay};    // s, length of one mean solar day at this planet age (86400 s today)
    Position sun{};    // unit vector towards S2 Sun in local ENU frame
    Position moon{};   // unit vector towards S2 Moon in local ENU frame
    LocalWeather weather;
    std::optional<CloudProjection> clouds;
    std::optional<GlobalWeatherMap> globalWeather;
    SphereFrame sphere;
    CelestialFrame celestial;
    WaveFrame waves;
    std::optional<VoxelWaveMesh> voxelWaveMesh; // inner 40x40 m @ 25 cm (populated on revision change)
    uint64_t voxelWaveRevision{};
    bool voxelWaveActive{};
    std::array<double, 4> voxelWaveBounds{};    // minX, maxX, minZ, maxZ of active inner 1/16 voxel wave grid
    std::optional<VoxelWaveMesh> outerWaveMesh; // outer 200x200 m @ 1.25 m (populated on revision/hole change)
    uint64_t outerWaveRevision{};
    bool outerWaveActive{};
    std::array<double, 4> outerWaveBounds{};    // minX, maxX, minZ, maxZ of active outer physical SWE ring
    double waveStepMs{};
    double waveMeshMs{};
    std::optional<WaterFlowProjection> waterFlow;
    StormFrame storm;
    GeodynamicFrame geodynamics;
    std::vector<planet::ActiveGlobalEvent> activeGlobalEvents;
    AcousticEnvironment acoustics;
    std::vector<LightningBolt> lightningBolts;
    std::optional<VolcanicBlastArrival> volcanicBlast;
    std::vector<MaterialImpact> impacts;
    Position playerVelocity{};
    Material groundMaterial{Material::Air};
    Material groundSubstrate{Material::Air};
    Material groundSecondary{Material::Air};
    uint8_t groundCoverSteps{};
    uint8_t groundSecondarySteps{};
    float groundMoisture{};             // [0..1] authoritative pore moisture directly beneath feet
    bool onGround{false};
};

} // namespace derivean
