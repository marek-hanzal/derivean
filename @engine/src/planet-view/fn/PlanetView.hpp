#pragma once

#include "camera/schema/CameraState.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "planet-view/schema/Reading.hpp"
#include "planet-view/schema/View.hpp"

#include <expected>
#include <string>

namespace derivean::engine::planetView {

[[nodiscard]] camera::CameraState toCameraState(const View& view) noexcept;

[[nodiscard]] View rotateView(View view, double deltaLongitudeRadians, double deltaLatitudeRadians) noexcept;
[[nodiscard]] View zoomView(View view, double factor) noexcept;

[[nodiscard]] Reading inspectPosition(const planetRun::Snapshot& snapshot, const world::Vector3Double& positionMeters);

[[nodiscard]] std::expected<Selection, std::string> selectAtPosition(const planetRun::Snapshot& snapshot,
                                                                     const world::Vector3Double& positionMeters);

[[nodiscard]] std::expected<Selection, std::string> selectAtDepth(const planetRun::Snapshot& snapshot,
                                                                  const Selection& selection, double depthMeters);

[[nodiscard]] std::expected<Selection, std::string> pickScreen(const planetRun::Snapshot& snapshot, const View& view,
                                                               double aspectRatio, double normalizedHorizontal,
                                                               double normalizedVertical);

} // namespace derivean::engine::planetView
