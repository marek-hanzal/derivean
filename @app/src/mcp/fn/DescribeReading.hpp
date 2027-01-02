#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "planet-view/schema/Reading.hpp"

#include <nlohmann/json_fwd.hpp>

namespace derivean::engine::surfaceExplorer {
struct SurfaceRelief;
} // namespace derivean::engine::surfaceExplorer

namespace derivean::application {

[[nodiscard]] nlohmann::json coordinates(core::Vector3Double position);
[[nodiscard]] nlohmann::json describeReading(const engine::planetView::Reading& reading,
                                             const engine::planetRun::Snapshot* snapshot = nullptr,
                                             const engine::surfaceExplorer::SurfaceRelief* liveSurfaceRelief = nullptr);

} // namespace derivean::application
