#include "planet-surface-mcp/fn/ReadPlanetSurfaceMcp.hpp"

#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"
#include "post-impact-planet/schema/PostImpactPlanetCooling.hpp"
#include "regional-lid-deformation/fn/ReadRegionalLidVoxelStep.hpp"
#include "shear-rim/fn/ReadShearRim.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <string>
#include <utility>

namespace derivean::application {

namespace {

[[nodiscard]] nlohmann::json readShearBand(const simulation::shearFracture::ShearBandReading& band) {
    return {
        {"failedAtSeconds",
         band.fractureAgeSeconds ? nlohmann::json(*band.fractureAgeSeconds) : nlohmann::json(nullptr)},
        {"shearStressPascals", band.stressPascals},
        {"slipMeters", band.slipMeters},
        {"shearStressBeforeFracturePascals", band.stressBeforeFracturePascals},
        {"availableFractureWorkJoules", band.availableFractureWorkJoules},
        {"requiredFractureWorkJoules", band.requiredFractureWorkJoules},
    };
}

[[nodiscard]] nlohmann::json readLidContact(const simulation::postImpact::PostImpactLidDeformation& lid,
                                            const engine::surfaceExplorer::RegionalSurfaceRelief& relief,
                                            std::size_t contactIndex, double radiusMeters) {
    const auto& contact = lid.shear.contacts[contactIndex];
    const auto& site = relief.lidDeformations[contactIndex];
    return {
        {"edgeIndex", lid.edgeIndices[contactIndex]},
        {"firstRegionIndex", site.firstRegion},
        {"secondRegionIndex", site.secondRegion},
        {"sharedSolidDepthMeters", contact.loading.sharedSolidDepthMeters},
        {"strikeLengthMeters", contact.loading.strikeLengthMeters},
        {"freeVerticalOffsetMeters", contact.loading.imposedOffsetMeters},
        {"voxelStepMeters", engine::surfaceExplorer::readRegionalLidVoxelStepMeters(relief, site, radiusMeters)},
        {"shallow", readShearBand(contact.bands.front())},
        {"deep", readShearBand(contact.bands.back())},
        {"deeperStressChangeAtShallowFracturePascals", contact.deeperStressChangeAtShallowFracturePascals},
    };
}

[[nodiscard]] nlohmann::json readLidSupport(const simulation::postImpact::PostImpactLidDeformation& lid) {
    const auto& work = lid.shear.work;
    const auto rim = simulation::shearFracture::readShearRim(lid.shear);
    return {
        {"sharedRegionIndex", lid.sharedRegionIndex},
        {"supportOffsetMeters", lid.shear.supportOffsetMeters},
        {"contactCount", rim.contactCount},
        {"throughCutContactCount", rim.throughCutContactCount},
        {"throughCutAgeSeconds",
         rim.throughCutAgeSeconds ? nlohmann::json(*rim.throughCutAgeSeconds) : nlohmann::json(nullptr)},
        {"neighborShallowStressChangeAtPrimaryFracturePascals",
         lid.shear.neighborShallowStressChangeAtPrimaryFracturePascals},
        {"drivingWorkJoules", work.drivingWorkJoules},
        {"confinementWorkJoules", work.confinementWorkJoules},
        {"elasticEnergyJoules", work.elasticEnergyJoules},
        {"gravitationalEnergyJoules", work.gravitationalEnergyJoules},
        {"fractureWorkJoules", work.fractureWorkJoules},
        {"frictionHeatJoules", work.frictionHeatJoules},
        {"releasedMechanicalEnergyJoules", work.releasedMechanicalEnergyJoules},
    };
}

[[nodiscard]] nlohmann::json readLidTransport(const simulation::postImpact::PostImpactLidTransport& transport,
                                              const engine::surfaceExplorer::RegionalSurfaceRelief& relief) {
    using namespace simulation::postImpact;
    constexpr double layerHeight = engine::surfaceExplorer::surfaceVoxelHeightMeters;
    const auto& grid = postImpactPlanetGrid();
    auto columns = nlohmann::json::array();
    const auto& changes = transport.substrateVolumeChangeCubicMetersPerSquareMeter;
    for (std::size_t region = 0; region < changes.size(); ++region) {
        if (changes[region] == 0.0) {
            continue;
        }
        const double volume = grid.cellAreasSquareMeters[region] * changes[region];
        const auto& column = relief.columns[region];
        columns.push_back({
            {"regionIndex", region},
            {"substrateVolumeChangeCubicMeters", volume},
            {"substrateMassChangeKilograms", volume * mantleDensityKilogramsPerCubicMeter},
            {"surfaceElevationMeters", column.topLayer * layerHeight},
            {"solidBaseElevationMeters",
             column.solidBaseLayer ? nlohmann::json(*column.solidBaseLayer * layerHeight) : nlohmann::json(nullptr)},
        });
    }
    return columns;
}

[[nodiscard]] nlohmann::json readMeltPassage(
    const std::optional<simulation::postImpact::PostImpactMeltPassage>& passage) {
    if (!passage) {
        return nullptr;
    }
    return {
        {"shallowDepthMeters", passage->shallowDepthMeters},
        {"deepDepthMeters", passage->deepDepthMeters},
        {"crossSectionSquareMeters", passage->crossSectionSquareMeters},
        {"centerDistanceAtMidDepthMeters", passage->centerDistanceAtMidDepthMeters},
    };
}

[[nodiscard]] nlohmann::json readMeltPressure(
    const std::optional<simulation::postImpact::PostImpactMeltPressure>& pressure) {
    if (!pressure) {
        return nullptr;
    }
    auto layers = nlohmann::json::array();
    for (const auto& layer : pressure->layers) {
        layers.push_back({
            {"shallowDepthMeters", layer.shallowDepthMeters},
            {"deepDepthMeters", layer.deepDepthMeters},
            {"crossSectionSquareMeters", layer.crossSectionSquareMeters},
            {"overburdenPressuresPascals", layer.overburdenPressuresPascals},
            {"firstMinusSecondPascals", layer.firstMinusSecondPascals},
        });
    }
    return {
        {"areaWeightedPressureDifferencePascals", pressure->areaWeightedPressureDifferencePascals},
        {"pressureForceTowardSecondNewtons", pressure->pressureForceTowardSecondNewtons},
        {"layers", std::move(layers)},
    };
}

[[nodiscard]] nlohmann::json readMeltConnection(const simulation::postImpact::PostImpactMeltConnection& connection) {
    auto liquidDepths = nlohmann::json::array();
    for (auto depth : connection.firstFullyLiquidDepthsMeters) {
        liquidDepths.push_back(depth ? nlohmann::json(*depth) : nlohmann::json(nullptr));
    }
    return {
        {"edgeIndex", connection.edgeIndex},
        {"regions", connection.regions},
        {"solidSurfaceDepthsMeters", connection.solidSurfaceDepthsMeters},
        {"firstFullyLiquidDepthsMeters", std::move(liquidDepths)},
        {"phaseLaw", connection.pressureDependentPhaseLaw ? "pressure_dependent" : "shallow_reference"},
        {"passage", readMeltPassage(connection.passage)},
        {"hydrostaticPressure", readMeltPressure(connection.pressure)},
        {"phaseComparison",
         {
             {"phaseLaw", connection.pressureDependentPhaseLaw ? "shallow_reference" : "pressure_dependent"},
             {"available", connection.comparisonAvailable},
             {"passage", readMeltPassage(connection.comparisonPassage)},
         }},
    };
}

[[nodiscard]] nlohmann::json readMeltCooling(
    const std::optional<simulation::postImpact::PostImpactMeltCoolingReading>& cooling,
    const engine::surfaceExplorer::RegionalSurfaceRelief& relief) {
    if (!cooling) {
        return nullptr;
    }
    const auto& first = relief.columns[cooling->regions[0]];
    const auto& second = relief.columns[cooling->regions[1]];
    return {
        {"edgeIndex", cooling->edgeIndex},
        {"regions", cooling->regions},
        {"pressureAnomaliesPascals", cooling->pressureAnomaliesPascals},
        {"coverDisplacementsMeters", cooling->coverDisplacementsMeters},
        {"coverGravitationalEnergyJoules", cooling->coverGravitationalEnergyJoules},
        {"occupiedTopLayers", {first.topLayer, second.topLayer}},
        {"massesKilograms", cooling->massesKilograms},
        {"enthalpiesJoules", cooling->enthalpiesJoules},
        {"startAgeSeconds", cooling->startAgeSeconds},
        {"finishAgeSeconds", cooling->finishAgeSeconds},
        {"durationSeconds", cooling->durationSeconds},
        {"netMassTowardSecondKilograms", cooling->netMassTowardSecondKilograms},
        {"netEnthalpyTowardSecondJoules", cooling->netEnthalpyTowardSecondJoules},
        {"preparationWorkJoules", cooling->preparationWorkJoules},
        {"compressionEnergyJoules", cooling->compressionEnergyJoules},
        {"kineticEnergyJoules", cooling->kineticEnergyJoules},
        {"unresolvedMechanicalEnergyJoules", cooling->unresolvedMechanicalEnergyJoules},
        {"unresolvedMomentumTowardSecondKilogramMetersPerSecond",
         cooling->unresolvedMomentumTowardSecondKilogramMetersPerSecond},
        {"complete", cooling->complete},
    };
}

} // namespace

nlohmann::json readPlanetSurfaceMcp(const simulation::postImpact::PostImpactPlanetCooling& planet, std::uint64_t seed,
                                    std::size_t regionIndex, double groundElevationMeters, double altitudeMeters,
                                    const engine::surfaceExplorer::RegionalSurfaceRelief& relief, double radiusMeters) {
    const auto limits = std::ranges::minmax(planet.surfaceTemperaturesKelvin);
    auto contacts = nlohmann::json::array();
    if (planet.lidDeformation) {
        for (std::size_t index = 0; index < relief.lidDeformations.size(); ++index) {
            contacts.push_back(readLidContact(*planet.lidDeformation, relief, index, radiusMeters));
        }
    }
    return {
        {"impactSeed", std::to_string(seed)},
        {"regionCount", planet.surfaceTemperaturesKelvin.size()},
        {"minimumSurfaceTemperatureKelvin", limits.min},
        {"maximumSurfaceTemperatureKelvin", limits.max},
        {"planetRadiatedJoules", planet.radiatedEnergyJoules},
        {"planetAbsorbedJoules", planet.absorbedEnergyJoules},
        {"planetStoredEnergyLossJoules", planet.storedEnergyLossJoules},
        {"lidContact", contacts.empty() ? nlohmann::json(nullptr) : contacts.front()},
        {"neighborLidContact", contacts.size() < 2 ? nlohmann::json(nullptr) : contacts[1]},
        {"lidContacts", std::move(contacts)},
        {"lidSupport", planet.lidDeformation ? readLidSupport(*planet.lidDeformation) : nlohmann::json(nullptr)},
        {"lidTransport",
         planet.lidTransport ? readLidTransport(*planet.lidTransport, relief) : nlohmann::json(nullptr)},
        {"meltConnection",
         planet.meltConnection ? readMeltConnection(*planet.meltConnection) : nlohmann::json(nullptr)},
        {"meltCooling", readMeltCooling(planet.meltCooling, relief)},
        {"playerRegion",
         {
             {"index", regionIndex},
             {"surfaceTemperatureKelvin", planet.surfaceTemperaturesKelvin[regionIndex]},
             {"solidLayerMeters", planet.surfaceContraction[regionIndex].solidDepthMeters},
             {"groundElevationMeters", groundElevationMeters},
             {"altitudeMeters", altitudeMeters},
         }},
    };
}

} // namespace derivean::application
