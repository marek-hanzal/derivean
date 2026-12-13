#pragma once
#include "world-layout/schema/FacePulse.hpp"
#include "world-voxel/schema/MetricCube.hpp"
#include <optional>

namespace derivean::world {

[[nodiscard]] bool containsPulsePoint(const FacePulse& pulse, Vector3Double position);
[[nodiscard]] double pulseVolumeCubicMeters(const FacePulse& pulse);
// Partition a slab into the intersection and disjoint complement. Every
// component, including the integer residual, has exactly one destination.
[[nodiscard]] bool splitPulse(FacePulse pulse, const MetricCube& cube, std::vector<FacePulse>& outside,
                              std::optional<FacePulse>& inside);
[[nodiscard]] bool splitPulse(const FacePulse& pulse, CarriedCut cut, std::vector<FacePulse>& outside,
                              std::optional<FacePulse>& inside);

[[nodiscard]] bool splitPulse(const FacePulse& pulse, CutPlane cut, std::vector<FacePulse>& outside,
                              std::optional<FacePulse>& inside);
[[nodiscard]] FacePulse pulseShare(const FacePulse& pulse, double fraction);
void translatePulse(FacePulse& pulse, double distanceMeters);

} // namespace derivean::world
