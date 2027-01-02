#pragma once

#include "string-identifier/schema/StringIdentifier.hpp"
#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::engine::terrainArchetypes {

// Representative planetary pin locating an active archetype (including Fallback patches) on the globe and flat map.
struct PlanetArchetypePin {
    stringIdentifier::StringIdentifier stableIdentifier{};
    ArchetypeIdentifier identifier = ArchetypeIdentifier::Fallback;
    std::uint32_t columnIndex = 0U;
    core::Vector3Double unitDirection{0.0, 1.0, 0.0};
    double latitudeDegrees = 0.0;
    double longitudeDegrees = 0.0;
    // Elevation relative to the planet's authoritative global sea-level datum [m a.s.l.] (or reference sphere on dry
    // worlds without a liquid ocean).
    double elevationMeters = 0.0;
    double surfaceTemperatureKelvin = 0.0;
    double waterDepthMeters = 0.0;
    double surfaceLiquidFraction = 0.0;
    bool isFallback = false;

    bool operator==(const PlanetArchetypePin&) const = default;
};

} // namespace derivean::engine::terrainArchetypes
