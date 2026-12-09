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
        {"shearStressBeforeFracturePascals", band.stressBeforeFracturePascals},
        {"availableFractureWorkJoulesPerMeter", band.availableFractureWorkJoulesPerMeter},
        {"requiredFractureWorkJoulesPerMeter", band.requiredFractureWorkJoulesPerMeter},
    };
}

[[nodiscard]] nlohmann::json readLidContact(const simulation::postImpact::PostImpactLidDeformation& lid,
    const engine::surfaceExplorer::RegionalSurfaceRelief& relief, std::size_t contactIndex, double radiusMeters) {
    const auto& contact = lid.shear.contacts[contactIndex];
    const auto& site = (*relief.lidDeformations)[contactIndex];
    return {
        {"edgeIndex", lid.edgeIndices[contactIndex]},
        {"firstRegionIndex", site.firstRegion},
        {"secondRegionIndex", site.secondRegion},
        {"sharedSolidDepthMeters", contact.loading.sharedSolidDepthMeters},
        {"freeVerticalOffsetMeters", contact.loading.imposedOffsetMeters},
        {"voxelStepMeters", engine::surfaceExplorer::readRegionalLidVoxelStepMeters(relief, site, radiusMeters)},
        {"shallow", readShearBand(contact.bands.front())},
        {"deep", readShearBand(contact.bands.back())},
        {"deeperStressChangeAtShallowFracturePascals", contact.deeperStressChangeAtShallowFracturePascals},
    };
}

[[nodiscard]] nlohmann::json readLidSupport(const simulation::postImpact::PostImpactLidDeformation& lid) {
    const auto& work = lid.shear.work;
    return {
        {"sharedRegionIndex", lid.sharedRegionIndex},
        {"supportOffsetMeters", lid.shear.supportOffsetMeters},
        {"neighborShallowStressChangeAtPrimaryFracturePascals", lid.shear.neighborShallowStressChangeAtPrimaryFracturePascals},
        {"drivingWorkJoulesPerMeter", work.drivingWorkJoulesPerMeter},
        {"confinementWorkJoulesPerMeter", work.confinementWorkJoulesPerMeter},
        {"elasticEnergyJoulesPerMeter", work.elasticEnergyJoulesPerMeter},
        {"fractureWorkJoulesPerMeter", work.fractureWorkJoulesPerMeter},
        {"frictionHeatJoulesPerMeter", work.frictionHeatJoulesPerMeter},
        {"releasedMechanicalEnergyJoulesPerMeter", work.releasedMechanicalEnergyJoulesPerMeter},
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
        {"lidContact", planet.lidDeformation && relief.lidDeformations ?
            readLidContact(*planet.lidDeformation, relief, 0, radiusMeters) : nlohmann::json(nullptr)},
        {"neighborLidContact", planet.lidDeformation && relief.lidDeformations ?
            readLidContact(*planet.lidDeformation, relief, 1, radiusMeters) : nlohmann::json(nullptr)},
        {"lidSupport", planet.lidDeformation ? readLidSupport(*planet.lidDeformation) : nlohmann::json(nullptr)},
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
