#pragma once

#include "surface-bolides/schema/ActiveSurfaceBolideState.hpp"
#include "surface-bolides/schema/DynamicSurfaceVoxelInstance.hpp"

#include <glm/gtc/quaternion.hpp>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::surfaceBolides::detail {

[[nodiscard]] double quantizeBolideClusterVoxelEdgeMeters(double rawEdgeMeters) noexcept;

void appendIncomingBolideWakeVoxelInstances(const ActiveIncomingBolide& bolide,
                                            const glm::dvec3& observerWorldPositionMeters, double leadTimeSeconds,
                                            double preProjectionVisualScale, double maximumProjectedDistanceMeters,
                                            const glm::quat& bodyOrientation,
                                            std::vector<DynamicSurfaceVoxelInstance>& instancesOut);

void appendCompositeBoulderVoxelInstances(const ActiveBallisticEjectaVoxel& ejecta,
                                          std::vector<DynamicSurfaceVoxelInstance>& instancesOut);

} // namespace derivean::engine::surfaceBolides::detail
