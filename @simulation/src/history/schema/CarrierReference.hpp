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

inline constexpr std::uint8_t invalidSurfaceTileFaceIndex = 0xFFU;

struct CarrierReference {
    CarrierKind carrierKind = CarrierKind::GlobalPlanet;
    std::uint8_t surfaceTileFaceIndex = invalidSurfaceTileFaceIndex;
    std::uint32_t gridLevel = 0U;
    std::uint32_t gridGeneration = 0U;
    std::uint32_t localIndex = 0U;
    std::uint32_t radialLayerIndex = 0U;
    std::uint32_t speciesIndex = 0U;
    std::int32_t surfaceTileHorizontalIndex = 0;
    std::int32_t surfaceTileVerticalIndex = 0;

    [[nodiscard]] constexpr bool hasSurfaceTileKey() const noexcept {
        return surfaceTileFaceIndex != invalidSurfaceTileFaceIndex;
    }

    bool operator==(const CarrierReference&) const = default;
};

} // namespace derivean::simulation::history
