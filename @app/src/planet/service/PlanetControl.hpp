#pragma once
#include "planet/fn/PlanetSource.hpp"
#include "planet/schema/PlanetFrame.hpp"

namespace derivean::application {
// Window input and local control share the same owner on the desktop thread, even without a graphics device.
class PlanetControl final {
  public:
    using Result = engine::planetRun::CommandResult;
    using Frame = std::shared_ptr<const PlanetFrame>;

    [[nodiscard]] Result start(engine::planetRun::Configuration configuration);
    [[nodiscard]] Result advance(std::uint64_t steps);
    [[nodiscard]] Result runTo(std::uint64_t targetStep);
    [[nodiscard]] Result pause();
    [[nodiscard]] Result resume();
    [[nodiscard]] Result enterDayTime();
    [[nodiscard]] Result advanceDayTime(simulation::time::ExactSeconds durationSeconds);
    Result advanceDayTime(std::floating_point auto) = delete;

    [[nodiscard]] engine::planetRun::Status read() const;
    [[nodiscard]] engine::planetView::View view() const;
    [[nodiscard]] Result setView(engine::planetView::View view);
    [[nodiscard]] Result setSection(double angleRadians);
    [[nodiscard]] Result setDepth(double depthMeters);
    [[nodiscard]] Result pick(double horizontal, double vertical);
    void showInspector(bool visible);
    [[nodiscard]] bool inspectorVisible() const;

    // prepare has no publication side effects. Submit exactly this handle after successful rendering.
    [[nodiscard]] bool needsRedraw() const;
    [[nodiscard]] std::expected<Frame, std::string> prepare(double aspectRatio);
    void publish(Frame frame);
    [[nodiscard]] const PlanetFrame* presented() const;

  private:
    engine::planetRun::PlanetRun run_;
    engine::planetView::View view_;
    bool inspectorVisible_ = false;
    bool changed_ = true;
    Frame presented_;
};
} // namespace derivean::application
