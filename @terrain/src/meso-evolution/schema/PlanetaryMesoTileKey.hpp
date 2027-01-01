#pragma once

#include "meso-evolution/constant/PlanetaryMesoTileConstants.hpp"

#include <cmath>
#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::terrain::meso_evolution {

// World-locked identifier for one 10 km x 10 km inner tile (12,048 m baked with 1,024 m halo) in the live planetary
// chart frame. Any revision, seed, or chart origin shift invalidates cached tiles deterministically.
struct PlanetaryMesoTileKey {
    std::int32_t tileEastIndex = 0;
    std::int32_t tileSouthIndex = 0;
    std::uint64_t planetSeed = 0U;
    std::uint64_t sourceMatterRevision = 0U;
    std::uint64_t chartFrameHash = 0U;

    [[nodiscard]] bool operator==(const PlanetaryMesoTileKey&) const = default;
};

[[nodiscard]] inline glm::dvec2 computePlanetaryMesoTileCenterChartMeters(std::int32_t tileEastIndex,
                                                                          std::int32_t tileSouthIndex) noexcept {
    const double innerSpanMeters = static_cast<double>(liveMesoTileInnerSpanMeters);
    return {
        (static_cast<double>(tileEastIndex) + 0.5) * innerSpanMeters,
        (static_cast<double>(tileSouthIndex) + 0.5) * innerSpanMeters,
    };
}

[[nodiscard]] inline glm::dvec2 computePlanetaryMesoSeedGridOriginChartMeters(std::int32_t tileEastIndex,
                                                                              std::int32_t tileSouthIndex) noexcept {
    const glm::dvec2 tileCenterMeters = computePlanetaryMesoTileCenterChartMeters(tileEastIndex, tileSouthIndex);
    const double halfSeedSpanMeters = 0.5 * static_cast<double>(liveMesoSeedGridSpanMeters);
    return {
        tileCenterMeters.x - halfSeedSpanMeters,
        tileCenterMeters.y - halfSeedSpanMeters,
    };
}

[[nodiscard]] inline std::uint64_t hashPlanetaryChartFrame(const glm::dvec3& originDirection,
                                                           const glm::dvec3& eastDirection,
                                                           const glm::dvec3& southDirection,
                                                           double planetRadiusMeters) noexcept {
    auto hashDouble = [](std::uint64_t accumulator, double value) noexcept -> std::uint64_t {
        const double quantized = std::round(value * 1.0e9);
        const auto integerBits = static_cast<std::int64_t>(quantized);
        accumulator ^=
            static_cast<std::uint64_t>(integerBits) + 0x9E3779B97F4A7C15ULL + (accumulator << 6U) + (accumulator >> 2U);
        return accumulator;
    };
    std::uint64_t hashValue = 0x517CC1B727220A95ULL;
    hashValue = hashDouble(hashValue, originDirection.x);
    hashValue = hashDouble(hashValue, originDirection.y);
    hashValue = hashDouble(hashValue, originDirection.z);
    hashValue = hashDouble(hashValue, eastDirection.x);
    hashValue = hashDouble(hashValue, eastDirection.y);
    hashValue = hashDouble(hashValue, eastDirection.z);
    hashValue = hashDouble(hashValue, southDirection.x);
    hashValue = hashDouble(hashValue, southDirection.y);
    hashValue = hashDouble(hashValue, southDirection.z);
    hashValue = hashDouble(hashValue, planetRadiusMeters);
    return hashValue;
}

} // namespace derivean::terrain::meso_evolution
