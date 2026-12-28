#pragma once

#include "horizon-envelope-pyramid/schema/HorizonEnvelopePyramid.hpp"
#include "horizon-envelope-pyramid/schema/HorizonEnvelopePyramidSpecification.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <span>

namespace derivean::engine::horizonEnvelopePyramid {

// Build a resident Band C ridge-and-breakline-preserving spherical terrain envelope pyramid and precomputed directional
// horizon elevation-angle cones on core::WorkQueue with exact 1T == 4T bitwise determinism.
[[nodiscard]] HorizonEnvelopePyramid buildHorizonEnvelopePyramid(
    const HorizonEnvelopePyramidSpecification& specification, std::span<const double> baseElevationsMeters,
    core::WorkQueue* workQueue = nullptr);

} // namespace derivean::engine::horizonEnvelopePyramid
