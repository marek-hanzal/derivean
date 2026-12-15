#pragma once
#include "camera/schema/FlightMotion.hpp"
#include "camera/schema/FlightState.hpp"
#include "planet-storage/service/PlanetStorage.hpp"
#include "planet/fn/PlanetSlot.hpp"
#include "planet/fn/PlanetSource.hpp"
#include "planet/map/schema/MapState.hpp"
#include "planet/schema/PlanetFrame.hpp"
#include "planet/schema/SurfaceFlight.hpp"
#include "planet/service/LocalTerrainControl.hpp"
#include <memory>
#include <string_view>

namespace derivean::application {
enum class FlightAim { selection, horizon };

// Window input and local control share the same owner on the desktop thread, even without a graphics device.
class PlanetControl final {
  public:
    using Result = engine::planetRun::CommandResult;
    using Frame = std::shared_ptr<const PlanetFrame>;
    using StorageStatus = engine::planetStorage::StorageStatus<engine::planetRun::Snapshot>;

    PlanetControl();
    explicit PlanetControl(LocalTerrainControl::FlightBuilder build,
                           LocalTerrainControl::CoverageBuilder coverage = {});
    void prepareStorage(std::expected<PlanetSlotDirectories, std::string> directories = preparePlanetSlotDirectories());

    [[nodiscard]] Result start(engine::planetRun::Configuration configuration);
    [[nodiscard]] Result play();
    [[nodiscard]] Result enterPlayerFlight();

    [[nodiscard]] bool playPending() const noexcept {
        return playPending_;
    }

    // Window actions require a visible idle sample. A remote caller supplies its observed boundary.
    [[nodiscard]] Result advance(const engine::planetRun::StepInput& steps);
    [[nodiscard]] Result advance(const engine::planetRun::StepInput& steps, std::uint64_t runIdentity,
                                 std::uint64_t revision);
    [[nodiscard]] Result runTo(const engine::planetRun::StepInput& targetStep);
    [[nodiscard]] Result pause();
    [[nodiscard]] Result resume();
    [[nodiscard]] Result enterDayTime();
    [[nodiscard]] Result advanceDayTime(simulation::time::ExactSeconds durationSeconds);
    [[nodiscard]] Result advanceDayTime(simulation::time::ExactSeconds durationSeconds, std::uint64_t runIdentity,
                                        std::uint64_t revision);
    Result advanceDayTime(std::floating_point auto) = delete;
    Result advanceDayTime(std::floating_point auto, std::uint64_t, std::uint64_t) = delete;

    // The result acknowledges acceptance. Read the operation for the outcome and exact boundary.
    [[nodiscard]] Result savePlanet(std::optional<std::string_view> slot = std::nullopt);
    [[nodiscard]] Result loadPlanet(std::optional<std::string_view> slot = std::nullopt);
    // Window input and MCP share this admission gate, so neither can replace an unseen quit result.
    void holdStorageForQuit(bool held) noexcept;
    // Publish a completed load between desktop commands and return the active run identity.
    [[nodiscard]] std::uint64_t pumpStorage();
    [[nodiscard]] StorageStatus readWithStorage() const;
    [[nodiscard]] engine::planetRun::Status read() const;
    [[nodiscard]] engine::planetView::View view() const;
    // A caller staging an edit over a retained sample supplies that sample even if a newer one can commit.
    [[nodiscard]] Result setView(engine::planetView::View view,
                                 const std::shared_ptr<const engine::planetRun::Snapshot>& selectedFrom = {});
    [[nodiscard]] Result setSection(double angleRadians);
    [[nodiscard]] Result setDepth(double depthMeters);
    [[nodiscard]] Result pick(double horizontal, double vertical);
    [[nodiscard]] Result pickPixel(double horizontal, double vertical);
    [[nodiscard]] Result enterLocalTerrain(std::optional<world::Vector3Double> positionMeters = std::nullopt);
    [[nodiscard]] Result enterFlight(FlightAim aim = FlightAim::selection);
    [[nodiscard]] Result moveFlight(const engine::camera::FlightMotion& motion);
    [[nodiscard]] bool flightActive() const;
    [[nodiscard]] Result requestSurfaceFlight();

    [[nodiscard]] const std::string& flightError() const {
        return flightError_;
    }

    [[nodiscard]] const std::optional<SurfaceFlight>& surfaceFlight() const {
        return surfaceFlight_;
    }

    [[nodiscard]] Result toggleMap();
    [[nodiscard]] bool mapActive() const;
    void leaveLocalTerrain();
    [[nodiscard]] bool localTerrainActive() const;
    [[nodiscard]] Result orbitLocalTerrain(double horizontalRadians, double verticalRadians);
    [[nodiscard]] Result zoomLocalTerrain(double factor);
    [[nodiscard]] Result panLocalTerrain(double horizontalMeters, double verticalMeters);
    [[nodiscard]] Result setLocalTerrainDaylight(bool daylight);
    // Headless callers pick against the same CPU publication that feeds the renderer.
    [[nodiscard]] Result pickLocalTerrain(double horizontal, double vertical);
    void pumpLocalTerrain();
    [[nodiscard]] std::shared_ptr<const LocalTerrainFrame> localTerrain() const;

    void showInspector(bool visible);
    [[nodiscard]] bool inspectorVisible() const;

    void resizeViewport(std::uint32_t widthPixels, std::uint32_t heightPixels, float pixelDensity,
                        bool helpVisible = false);
    [[nodiscard]] double aspectRatio() const;

    // prepare has no publication side effects. Submit exactly this handle after successful rendering.
    [[nodiscard]] bool needsRedraw() const;
    [[nodiscard]] std::expected<Frame, std::string> prepare();

    // An acquired swapchain image must be submitted. Authorize the image once, immediately before acquisition.
    // The render thread still submits its offscreen commands when presentation is denied.
    std::optional<std::uint64_t> publish(Frame frame, bool visible, auto submit) {
        const bool accepted = authorizePresentation(frame, visible);
        if (!submit(accepted) || !accepted) {
            return std::nullopt;
        }
        return recordSubmission(std::move(frame), visible);
    }

    std::optional<std::uint64_t> publish(Frame frame, bool visible = true) {
        return publish(std::move(frame), visible, [](bool accepted) {
            return accepted;
        });
    }

    // A submitted resize blit replaced the old image without a matching drawable projection.
    void invalidatePresentation() noexcept {
        submitted_.reset();
    }

    [[nodiscard]] const PlanetFrame* presented() const;
    [[nodiscard]] std::optional<std::uint64_t> presentedFrameNumber() const;

  private:
    [[nodiscard]] bool authorizePresentation(const Frame& frame, bool visible);
    std::uint64_t recordSubmission(Frame frame, bool visible);
    [[nodiscard]] SDL_Rect viewport() const;
    [[nodiscard]] SDL_Rect arrivalViewport() const;
    [[nodiscard]] bool matchesLayout(const PlanetFrame& frame) const;
    [[nodiscard]] bool prepareSurfaceFlight(const LocalTerrainControl::Snapshot& snapshot);
    void rejectSurfaceFlight(std::string error);
    void finishSurfaceFlight();
    [[nodiscard]] Result requestStorage(engine::planetStorage::OperationKind kind,
                                        std::optional<std::string_view> slot);
    void resetView(std::uint64_t runIdentity);
    [[nodiscard]] Result editLocalTerrainCamera(const std::expected<engine::voxelView::View, std::string>& camera);
    void updateLocalTerrain(const std::shared_ptr<const engine::planetRun::Snapshot>& snapshot);
    [[nodiscard]] Result pickLocalTerrainFrame(const std::shared_ptr<const LocalTerrainFrame>& frame, double horizontal,
                                               double vertical);
    [[nodiscard]] Result pickLocalTerrainRay(const std::shared_ptr<const LocalTerrainFrame>& frame,
                                             const std::expected<engine::voxelView::Ray, std::string>& ray);
    engine::planetRun::PlanetRun run_;
    engine::planetStorage::PlanetStorage storage_;
    LocalTerrainControl localTerrain_;
    std::optional<engine::camera::FlightState> flight_;
    std::uint64_t clearedFlightRevision_ = 0;
    std::string flightError_;
    std::optional<SurfaceFlight> surfaceFlight_;
    std::uint64_t nextSurfaceFlight_ = 0;
    MapState map_;
    std::expected<PlanetSlotDirectories, std::string> directories_ = std::unexpected("Planet storage is unavailable");
    std::uint64_t viewRunIdentity_ = 0;
    engine::planetView::View view_;
    bool inspectorVisible_ = false;
    bool flightInspectorVisible_ = false;
    bool playPending_ = false;
    std::uint32_t widthPixels_ = 1440;
    std::uint32_t heightPixels_ = 900;
    float pixelDensity_ = 1;
    Frame prepared_;
    Frame submitted_;
    std::uint64_t submittedFrameNumber_ = 0;
    bool planetVisible_ = false;
    bool storageHeldForQuit_ = false;
    bool helpVisible_ = false;
};
} // namespace derivean::application
