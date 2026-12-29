#pragma once

#include "horizon-envelope-pyramid/schema/HorizonElevationConeSample.hpp"
#include "horizon-envelope-pyramid/schema/HorizonEnvelopeLevel.hpp"
#include "horizon-envelope-pyramid/schema/HorizonEnvelopePyramidSpecification.hpp"

#include <cstdint>
#include <vector>

namespace derivean::engine::horizonEnvelopePyramid {

// Resident wide-region Band C (65,536..262,144 m) ridge-and-breakline-preserving spherical terrain envelope pyramid and
// precomputed directional horizon elevation-angle cones.
struct HorizonEnvelopePyramid {
    HorizonEnvelopePyramidSpecification specification{};
    std::vector<HorizonEnvelopeLevel> levels;
    std::uint32_t shadowConeLevelIndex = 0U;
    std::vector<HorizonElevationConeSample> directionalShadowCones;
};

} // namespace derivean::engine::horizonEnvelopePyramid
