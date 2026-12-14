#pragma once
#include "spatial-index/fn/SpatialIndex.hpp"
#include "surface-height/schema/SurfaceRayReading.hpp"
#include "surface-height/schema/SurfaceReference.hpp"
#include <optional>

namespace derivean::world {
// Measure once per committed inventory. Heights use the same reference for every view.
[[nodiscard]] std::expected<SurfaceReference, std::string> measureSurfaceReference(const MatterView& view);
[[nodiscard]] double signedHeightMeters(const SurfaceReference& reference, Vector3Double positionMeters);

// All transitions between vacuum and matter along a nonzero direction, nearest first, including distance zero.
[[nodiscard]] std::expected<SurfaceRayReading, std::string> readSurfaceRay(const MatterView& view,
                                                                           Vector3Double originMeters,
                                                                           Vector3Double direction);

// Fixed position, using S01 ownership. Vacuum has no depth. At the mass center supply an outward direction.
// An S01-owned boundary has zero depth for both an entry and an exit at the ray origin.
// A picked SurfaceCrossing always has zero depth and its own material owner.
[[nodiscard]] std::expected<std::optional<double>, std::string> readRadialDepth(const MatterView& view,
                                                                                const SurfaceReference& reference,
                                                                                Vector3Double positionMeters,
                                                                                Vector3Double centerDirection = {});
} // namespace derivean::world
