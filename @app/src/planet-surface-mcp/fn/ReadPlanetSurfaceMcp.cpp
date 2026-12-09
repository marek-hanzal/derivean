#include "planet-surface-mcp/fn/ReadPlanetSurfaceMcp.hpp"

#include "post-impact-planet/schema/PostImpactPlanetCooling.hpp"
#include "regional-lid-deformation/fn/ReadRegionalLidVoxelStep.hpp"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <string>

namespace derivean::application {

namespace {

[[nodiscard]] nlohmann::json readShearBand(const simulation::shearFracture::ShearBandReading& band) {
    return {
        {"failedAtSeconds", band.fractureAgeSeconds ? nlohmann::json(*band.fractureAgeSeconds) : nlohmann::json(nullptr)},
        {"shearStressPascals", band.stressPascals},
        {"slipMeters", band.slipMeters},
    };
}

[[nodiscard]] nlohmann::json readLidContact(const simulation::postImpact::PostImpactLidDeformation& lid,
    const engine::surfaceExplorer::RegionalSurfaceRelief& relief, double radiusMeters) {
    const auto& contact = lid.contact;
    return {
        {"edgeIndex", lid.edgeIndex},
        {"sharedSolidDepthMeters", lid.sharedSolidDepthMeters},
        {"freeVerticalOffsetMeters", lid.freeVerticalOffsetMeters},
        {"voxelStepMeters", engine::surfaceExplorer::readRegionalLidVoxelStepMeters(relief, radiusMeters)},
        {"shallow", readShearBand(contact.bands.front())},
        {"deep", readShearBand(contact.bands.back())},
        {"deeperStressChangeAtShallowFracturePascals", contact.deeperStressChangeAtShallowFracturePascals},
        {"drivingWorkJoulesPerSquareMeter", contact.drivingWorkJoulesPerSquareMeter},
        {"elasticEnergyJoulesPerSquareMeter", contact.elasticEnergyJoulesPerSquareMeter},
        {"fractureWorkJoulesPerSquareMeter", contact.fractureWorkJoulesPerSquareMeter},
        {"frictionHeatJoulesPerSquareMeter", contact.frictionHeatJoulesPerSquareMeter},
        {"releasedMechanicalEnergyJoulesPerSquareMeter", contact.releasedMechanicalEnergyJoulesPerSquareMeter},
    };
}

} // namespace

nlohmann::json readPlanetSurfaceMcp(const simulation::postImpact::PostImpactPlanetCooling& planet, std::uint64_t seed,
    std::size_t regionIndex, double groundElevationMeters, double altitudeMeters,
    const engine::surfaceExplorer::RegionalSurfaceRelief& relief, double radiusMeters) {
    const auto limits = std::ranges::minmax(planet.surfaceTemperaturesKelvin);
    return {
        {"impactSeed", std::to_string(seed)},
        {"regionCount", planet.surfaceTemperaturesKelvin.size()},
        {"minimumSurfaceTemperatureKelvin", limits.min},
        {"maximumSurfaceTemperatureKelvin", limits.max},
        {"planetRadiatedJoules", planet.radiatedEnergyJoules},
        {"planetAbsorbedJoules", planet.absorbedEnergyJoules},
        {"lidContact", planet.lidDeformation && relief.lidDeformation ?
            readLidContact(*planet.lidDeformation, relief, radiusMeters) : nlohmann::json(nullptr)},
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
