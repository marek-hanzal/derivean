#pragma once
#include "camera/schema/FlightState.hpp"
#include "planet/schema/LocalTerrainAppearance.hpp"
#include "planet/schema/LocalTerrainFrame.hpp"
#include "terrain-stream/service/TerrainStream.hpp"
#include "voxel-collision/schema/CollisionStatus.hpp"
#include "voxel-render/fn/PrepareFlightTerrain.hpp"
#include "voxel-stream/service/RegionStream.hpp"
#include "voxel-view/schema/Ray.hpp"
#include "voxel-view/schema/View.hpp"
#include <SDL3/SDL_rect.h>
#include <functional>
#include <future>
#include <optional>

namespace derivean::application {
// Owns the local camera and the lifetime of the read-only region stream.
class LocalTerrainControl final {
  public:
    using Snapshot = std::shared_ptr<const engine::planetRun::Snapshot>;
    using Frame = std::shared_ptr<const LocalTerrainFrame>;
    using Result = std::expected<void, std::string>;
    using FlightBuilder = std::function<decltype(render::prepareFlightTerrain)>;

    using CoverageBuilder = engine::terrainStream::TerrainStream::CoverageBuilder;

    explicit LocalTerrainControl(FlightBuilder build = render::prepareFlightTerrain, CoverageBuilder coverage = {});

    [[nodiscard]] const std::optional<engine::voxelView::View>& camera() const;
    [[nodiscard]] Frame frame() const;
    [[nodiscard]] Result enter(const engine::voxelView::View& camera, SDL_Rect viewport, bool daylight);
    [[nodiscard]] Result changeCamera(const engine::voxelView::View& camera, SDL_Rect viewport);
    void setDaylight(bool daylight);
    [[nodiscard]] Result pick(const Frame& frame, const engine::voxelView::Ray& ray,
                              const LocalTerrainFrame* presented = nullptr);

    [[nodiscard]] const Frame& pendingFlightPick() const {
        return pendingFlightPick_;
    }

    void discardFlightPick() {
        pendingFlightPick_.reset();
    }

    // Returns eye clearance in the requested physical revision, even if an older image remains visible.
    std::optional<engine::voxelCollision::CollisionStatus> update(
        const Snapshot& snapshot, SDL_Rect viewport,
        const std::optional<engine::camera::FlightState>& flight = std::nullopt, bool verifyEye = false);
    void finishAppearance();
    void leave();
    void reset();

  private:
    using FlightFrame = std::shared_ptr<const engine::terrainStream::TerrainFrame>;
    using FlightTerrain = std::shared_ptr<const render::FlightTerrain>;
    using FlightResult = std::expected<FlightTerrain, std::string>;
    void prepareFlightAppearance(const FlightFrame& frame);
    void finishFlightAppearance();
    using Regions = std::vector<engine::voxelStream::RegionCoordinate>;
    [[nodiscard]] Result changeFlight(const Snapshot& snapshot, SDL_Rect viewport,
                                      const engine::camera::FlightState& flight);
    void observeRequest();
    void startAppearance();
    void clearRequest();
    void clearSelection();
    void request(const Snapshot& snapshot);
    [[nodiscard]] engine::voxelCollision::CollisionStatus checkEye(const Snapshot& snapshot,
                                                                   const engine::camera::FlightState& flight) const;
    void publish(const Snapshot& snapshot, std::string projectionError,
                 std::optional<engine::voxelCollision::CollisionStatus> clearance = {});

    std::optional<engine::voxelStream::RegionStream> stream_;
    std::optional<engine::voxelView::View> camera_;
    bool daylight_ = false;
    std::uint64_t selectionIdentity_ = 0;
    std::shared_ptr<const engine::voxelView::Projection> projection_;
    std::optional<engine::camera::FlightView> flight_;
    std::optional<engine::terrainStream::TerrainStream> flightStream_;
    FlightBuilder buildFlight_;
    FlightFrame completeFlightSource_;
    FlightFrame preparingFlightSource_;
    bool retryingFlight_ = false;
    FlightTerrain completeFlightTerrain_;
    std::future<FlightResult> preparingFlight_;
    std::chrono::steady_clock::time_point flightStarted_;
    Regions visibleRegions_;
    bool flightPending_ = false;
    Snapshot requestedSnapshot_;
    std::optional<engine::voxelStream::Source> requestedSource_;
    Regions requestedRegions_;
    std::string requestError_;
    engine::voxelStream::RegionStream::FrameHandle observed_;
    Snapshot completeSnapshot_;
    Regions completeRegions_;
    engine::voxelStream::RegionStream::FrameHandle complete_;
    LocalTerrainAppearance completeAppearance_{};
    Frame frame_;
    Frame pendingFlightPick_;
    engine::voxelStream::RegionStream::FrameHandle appearanceSource_;
    std::future<std::expected<LocalTerrainAppearance, std::string>> preparingAppearance_;
    std::optional<engine::voxelCollision::CollisionContact> selection_;
    std::optional<engine::planetView::Reading> reading_;
    bool selectionChanged_ = false;
};
} // namespace derivean::application
