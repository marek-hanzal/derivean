#pragma once
#include "motion-gravity-kernel/schema/SourceMoment.hpp"

namespace derivean::simulation::gravity::affine {
[[nodiscard]] SourceGeometry sourceGeometry(const Corners& cornersMeters);
[[nodiscard]] SourceMoment sourceMoment(const SourceGeometry& source, world::Vector3Double probeMeters);
} // namespace derivean::simulation::gravity::affine
