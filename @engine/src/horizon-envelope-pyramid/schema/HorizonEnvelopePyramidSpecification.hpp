#pragma once

#include "horizon-envelope-pyramid/constant/HorizonEnvelopeConstants.hpp"

#include <cstdint>

namespace derivean::engine::horizonEnvelopePyramid {

// Spatial domain, planetary radius, and directional shadow-cone configuration for a resident Band C horizon pyramid.
struct HorizonEnvelopePyramidSpecification {
    double centerOriginEastMeters = 0.0;
    double centerOriginSouthMeters = 0.0;
    double baseCellSpacingMeters = 1000.0;
    std::uint32_t baseGridSideCells = 256U;
    double planetRadiusMeters = defaultPlanetaryReferenceRadiusMeters;
    std::uint32_t azimuthSectorCount = defaultHorizonAzimuthSectorCount;
    double maximumShadowConeRangeMeters = defaultHorizonOuterRadiusMeters;
};

} // namespace derivean::engine::horizonEnvelopePyramid
