#pragma once

#include "camera/schema/CameraState.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "planet-view/schema/Reading.hpp"
#include "planet-view/schema/View.hpp"

#include <expected>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::surfaceExplorer {
struct SurfaceRelief;
} // namespace derivean::engine::surfaceExplorer

namespace derivean::engine::planetView {

[[nodiscard]] camera::CameraState toCameraState(const View& view) noexcept;

[[nodiscard]] View setViewSphericalAngles(View view, double longitudeRadians, double latitudeRadians) noexcept;
[[nodiscard]] View resetViewCamera(View view) noexcept;
[[nodiscard]] View clampFlatMapView(View view, double aspectRatio) noexcept;
[[nodiscard]] View panFlatMapView(View view, double aspectRatio, double horizontalClipDelta,
                                  double verticalClipDelta) noexcept;
[[nodiscard]] View rotateView(View view, double deltaHorizontalRadians, double deltaVerticalRadians,
                              double aspectRatio = 1.6) noexcept;
[[nodiscard]] View zoomView(View view, double factor, double aspectRatio = 1.6) noexcept;

[[nodiscard]] Reading inspectPosition(const planetRun::Snapshot& snapshot, const core::Vector3Double& positionMeters,
                                      bool includeFullSurfaceAttribution = true, core::WorkQueue* workQueue = nullptr,
                                      const surfaceExplorer::SurfaceRelief* liveSurfaceRelief = nullptr);

[[nodiscard]] std::expected<Selection, std::string> selectAtPosition(
    const planetRun::Snapshot& snapshot, const core::Vector3Double& positionMeters,
    bool includeFullProcessRelief = true, const surfaceExplorer::SurfaceRelief* liveSurfaceRelief = nullptr);

[[nodiscard]] std::expected<Selection, std::string> selectAtDepth(
    const planetRun::Snapshot& snapshot, const Selection& selection, double depthMeters,
    bool includeFullProcessRelief = true, const surfaceExplorer::SurfaceRelief* liveSurfaceRelief = nullptr);

[[nodiscard]] std::expected<Selection, std::string> selectAtCenter(const planetRun::Snapshot& snapshot,
                                                                   const Selection& selection,
                                                                   bool includeFullProcessRelief = true);

[[nodiscard]] std::expected<Selection, std::string> pickScreen(const planetRun::Snapshot& snapshot, const View& view,
                                                               double aspectRatio, double normalizedHorizontal,
                                                               double normalizedVertical,
                                                               bool includeFullProcessRelief = true);

} // namespace derivean::engine::planetView
