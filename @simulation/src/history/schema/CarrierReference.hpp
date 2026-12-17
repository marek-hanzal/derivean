#pragma once

#include <cstdint>

namespace derivean::simulation::history {

enum class CarrierKind : std::uint8_t {
    GlobalPlanet = 0U,
    PlanetaryCell = 1U,
    PlanetaryEdge = 2U,
    SurfaceTile = 3U,
    SurfaceFlowSeam = 4U,
    BolideBody = 5U,
    FaultSegment = 6U,
};

struct CarrierReference {
    CarrierKind carrierKind = CarrierKind::GlobalPlanet;
    std::uint32_t gridLevel = 0U;
    std::uint32_t gridGeneration = 0U;
    std::uint32_t localIndex = 0U;
    std::uint32_t radialLayerIndex = 0U;
    std::uint32_t speciesIndex = 0U;

    bool operator==(const CarrierReference&) const = default;
};

} // namespace derivean::simulation::history
