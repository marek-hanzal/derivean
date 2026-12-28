#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::engine::surfaceExplorer {
struct SurfaceRelief;
} // namespace derivean::engine::surfaceExplorer

namespace derivean::engine::planetView::detail {

[[nodiscard]] double authoritativeSurfaceRadiusMeters(
    const planetRun::Snapshot& snapshot, const core::Vector3Double& unitDirection, std::uint32_t fallbackColumnIndex,
    bool includeFullProcessRelief = true, const surfaceExplorer::SurfaceRelief* liveSurfaceRelief = nullptr) noexcept;

} // namespace derivean::engine::planetView::detail
