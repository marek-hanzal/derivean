#include "planet-surface-mcp/fn/ReadPlanetSurfaceMcp.hpp"

#include "post-impact-planet/schema/PostImpactPlanetCooling.hpp"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <string>

namespace derivean::application {

nlohmann::json readPlanetSurfaceMcp(const simulation::postImpact::PostImpactPlanetCooling& planet, std::uint64_t seed,
    std::size_t regionIndex, double groundElevationMeters, double altitudeMeters) {
    const auto limits = std::ranges::minmax(planet.surfaceTemperaturesKelvin);
    return {
        {"impactSeed", std::to_string(seed)},
        {"regionCount", planet.surfaceTemperaturesKelvin.size()},
        {"minimumSurfaceTemperatureKelvin", limits.min},
        {"maximumSurfaceTemperatureKelvin", limits.max},
        {"planetRadiatedJoules", planet.radiatedEnergyJoules},
        {"planetAbsorbedJoules", planet.absorbedEnergyJoules},
        {"playerRegion", {
            {"index", regionIndex},
            {"surfaceTemperatureKelvin", planet.surfaceTemperaturesKelvin[regionIndex]},
            {"solidLayerMeters", planet.surfaceContraction[regionIndex].solidDepthMeters},
            {"groundElevationMeters", groundElevationMeters},
            {"altitudeMeters", altitudeMeters},
        }},
    };
}

} // namespace derivean::application
