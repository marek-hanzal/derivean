#pragma once

#include "game/type/Frame.hpp"
#include "planet/type/GlobeMesh.hpp"
#include "gpu/type/GpuContext.hpp"
#include "planet/type/World.hpp"

#include <glm/glm.hpp>

#include <cstdint>
#include <optional>
#include <span>
#include <vector>

namespace derivean::render {

struct GlobeView {
    float yaw{0.0f};      // longitude orbit angle (rad)
    float pitch{0.35f};   // latitude orbit angle (rad)
    float distance{2.85f};// distance from planet center in planet radii (1.18..5.5)
    int lens{0};          // 0=Natural, 1=Sub-Sea/Elev, 2=Slope/Mtns, 3=Holes/Ridges, 4=Climate, 5=Crust/Plates, 6=Weather/Radar, 7=Ocean/Ice
    bool showPlates{false};
    bool showWeatherPins{true};
    bool showScale{true};
    bool showGrid{true};
    bool unlit{false};
    bool flatMap{false};      // false = 3D orbital globe, true = 2:1 equirectangular flat strip map
    float flatCenterLon{0.0f};// central meridian (rad, [-pi, pi]) in flat map mode
    float flatCenterLat{0.0f};// vertical center latitude (rad) in flat map mode
    float flatZoom{1.0f};     // zoom factor (1.0..8.0) in flat map mode
};

struct GlobeScreenPin {
    float normX{};
    float normY{};
    bool visible{};
};

struct GlobeShockMarker {
    derivean::geometry::Vec3 unitDir{}; // ECEF unit direction on S^2
    uint8_t kind{};                     // 0=IMP, 1=SUP, 2=LIP, 3=EQ, 4=STRM, 5=FLOOD
    float angularRadiusRad{0.025f};     // physical footprint angular radius on unit sphere (rad)
    float phaseOffset{};                // [0..1) deterministic animation phase offset
    float strength{1.0f};               // [0..1] pulse strength
    float recency{1.0f};                // [0..1] 1.0 = newest shock, lower = older
};

// 1:1 3D Orbital Globe renderer: 8K NASA Gaia Milky Way backdrop + relief-displaced icosahedral planet mesh
// with all 8 analytical lenses, live 2-half stacked weather/radar/LIC wind atlas, ocean/ice LIC, plates & OVATION aurora.
class GlobeRenderer {
public:
    static constexpr float kTanHalfFov = 0.46630766f; // ~50 deg orbital FOV (shared by drag & geodesic scale bar)
    static constexpr size_t kMaxShockMarkers = 12;

    // Publishes recent Deep-Time shock markers to render as expanding pulse rings on the 3D globe & flat map.
    static void setDeepTimeShocks(std::span<const GlobeShockMarker> shocks);

    bool init(GpuContext& gpu);
    void reset(SDL_GPUDevice* device);
    void destroy(SDL_GPUDevice* device);

    // Builds and stages the 2x-subdivided ~55 km relief-displaced icosahedral mesh directly from `World`.
    void bakePlanet(SDL_GPUDevice* device, const derivean::planet::World& world);

    // Packs a pre-built `GlobeMeshData` into CPU staging (reusing cached topology/lonLat and deferring flat-map split
    // & GPU copy into the frame's copy pass with zero standalone Metal command buffers).
    void uploadPlanetMesh(SDL_GPUDevice* device, const derivean::planet::GlobeMeshData& mesh);
    [[nodiscard]] bool hasMesh() const noexcept { return stagedIndexCount_ > 0 || indexCount_ > 0; }
    [[nodiscard]] bool needsMeshSync(bool flatMap) const noexcept;
    void syncMesh(SDL_GPUDevice* device, SDL_GPUCopyPass* copy, bool flatMap);

    // Uploads live 2-half stacked GlobalWeatherMap atlas in-place into `copy` (reusing GPU texture & staging buffer).
    [[nodiscard]] bool needsWeatherSync(const derivean::GlobalWeatherMap& weather) const noexcept;
    void syncWeather(SDL_GPUDevice* device, SDL_GPUCopyPass* copy, const derivean::GlobalWeatherMap& weather);

    // Computes NDC half-extents (scaleX, scaleY) of the 2:1 equirectangular flat map for the current aspect & zoom.
    [[nodiscard]] static glm::vec2 flatMapScale(float aspect, const GlobeView& view);

    // Raycasts normalized screen coordinates [0..1] onto the unit ECEF planet sphere (works in both 3D globe & flat map modes).
    [[nodiscard]] static std::optional<derivean::geometry::Vec3> raycast(float normX, float normY, float aspect, const GlobeView& view);

    // Projects a unit ECEF point on the planet onto normalized screen coordinates [0..1] (culls far hemisphere on 3D globe).
    [[nodiscard]] static GlobeScreenPin project(const derivean::geometry::Vec3& unitEcef, float aspect, const GlobeView& view);

    void draw(SDL_GPUCommandBuffer* cmd, SDL_GPUTexture* swapchain, const GpuContext& gpu,
              SDL_GPUTexture* sharedMilkyWay, const derivean::Frame* frame,
              const GlobeView& view, float aspect, float elapsedSec);

private:
    struct alignas(16) VertexGpu {
        glm::vec4 posElev{};     // xyz = unitPos, w = elev (m)
        glm::vec4 normWater{};   // xyz = smoothN, w = standing water head or DryWaterLevel
        glm::vec4 colCrust{};    // rgb = linear biome albedo, w = crust (m)
        glm::vec4 diag{};        // x = slope, y = tpi, z = tempC (SST on ocean), w = precip
        glm::vec4 deformation{}; // compression, extension, dominant shear, surface melt share
        glm::vec4 oceanFlow{};   // x = curEast m/s, y = curNorth m/s, z = seaIce 0..1, w = upwelling m/day
        glm::vec4 mapMeta{};     // x = lon (rad), y = lat (rad), z = 0, w = 0
    };
    static_assert(sizeof(VertexGpu) == 112);

    struct FlatDup {
        uint32_t srcIdx{};
        float lon{};
        float lat{};
    };

    void buildFlatTopology();

    SDL_GPUGraphicsPipeline* backdropPipeline_{};
    SDL_GPUGraphicsPipeline* meshPipeline_{};
    SDL_GPUGraphicsPipeline* flatMeshPipeline_{};

    SDL_GPUBuffer* vertexBuf_{};
    uint32_t vertexBufCap_{};
    SDL_GPUBuffer* indexBuf_{};
    uint32_t indexBufCap_{};
    uint32_t indexCount_{};
    SDL_GPUBuffer* flatVertexBuf_{};
    uint32_t flatVertexBufCap_{};
    SDL_GPUBuffer* flatIndexBuf_{};
    uint32_t flatIndexBufCap_{};
    uint32_t flatIndexCount_{};
    SDL_GPUTransferBuffer* meshStaging_{};
    uint32_t meshStagingCap_{};

    std::vector<VertexGpu> cpuVerts_;
    std::vector<uint32_t> cpuIndices_;
    std::vector<glm::vec2> cachedLonLat_;
    std::vector<FlatDup> flatDups_;
    std::vector<uint32_t> flatIndicesCache_;
    std::vector<VertexGpu> cpuFlatVerts_;
    uint32_t stagedVertCount_{};
    uint32_t stagedIndexCount_{};
    uint32_t cachedTopoVerts_{};
    uint32_t cachedTopoIndices_{};
    bool vertsDirty_{false};
    bool indicesDirty_{false};
    bool flatTopoBuilt_{false};
    bool flatVertsDirty_{false};
    bool flatIndicesDirty_{false};

    SDL_GPUTexture* weatherAtlas_{};
    SDL_GPUTransferBuffer* weatherStaging_{};
    uint32_t weatherStagingCap_{};
    uint32_t weatherAtlasW_{};
    uint32_t weatherAtlasH_{};
    const void* lastWeatherPtr_{nullptr};
    uint64_t lastWeatherRevision_{0};
    bool hasWeather_{};
    float weatherTemperatureScale_{1.0f};
    float thermalGlow_{};
    float planetRadius_{6371000.0f};
    float seaLevel_{0.0f};
};

} // namespace derivean::render
