#include "mcp/fn/DescribePlanetDiagnosticsInventory.hpp"

#include "mcp/fn/DescribePlanetDiagnostics.hpp"
#include "mcp/fn/DescribeReading.hpp"
#include "planet-diagnostics/fn/ReadPlanetInventory.hpp"

#include <nlohmann/json.hpp>
#include <string>
#include <string_view>

namespace derivean::application {
namespace {

using nlohmann::json;

json describeRange(const engine::planetDiagnostics::MassWeightedRange& range) {
    return {{"minimum", range.minimum}, {"maximum", range.maximum}, {"massWeightedMean", range.massWeightedMean}};
}

json describeMaterial(const engine::planetDiagnostics::PlanetMaterialTotals& material) {
    return {{"availability", "available"},
            {"scope", "wholePlanetMaterialOwners"},
            {"materialOwnerCount", std::to_string(material.materialOwnerCount)},
            {"componentMasses", describeDiagnosticComponentMasses(material.componentMasses)},
            {"massKilograms", material.massKilograms},
            {"internalEnergyJoules", material.internalEnergyJoules},
            {"linearMomentumKilogramMetersPerSecond", coordinates(material.momentumKilogramMetersPerSecond)},
            {"externalLinearMomentumKilogramMetersPerSecond",
             coordinates(material.externalLinearMomentumKilogramMetersPerSecond)},
            {"externalAngularMomentumKilogramMetersSquaredPerSecond",
             coordinates(material.externalAngularMomentumKilogramMetersSquaredPerSecond)}};
}

json describeMotion(const engine::planetDiagnostics::ResolvedMotion& motion, std::string_view scope) {
    return {{"availability", "available"},
            {"scope", scope},
            {"kineticEnergyJoules", motion.kineticEnergyJoules},
            {"angularMomentumOriginMeters", {0, 0, 0}},
            {"angularMomentumKilogramMetersSquaredPerSecond",
             coordinates(motion.angularMomentumKilogramMetersSquaredPerSecond)}};
}

json describeThermodynamics(const engine::planetDiagnostics::PlanetThermodynamics& thermodynamics) {
    return {{"availability", "available"},
            {"scope", "committedOccupiedVolumeEstimates"},
            {"valueKind", "modelEstimate"},
            {"temperatureKelvin", describeRange(thermodynamics.temperatureKelvin)},
            {"pressurePascals", describeRange(thermodynamics.pressurePascals)},
            {"measurementOrExtrapolation", unavailableDiagnostic("provenanceNotRetained")},
            {"liquidMassKilograms", thermodynamics.liquidMassKilograms},
            {"coveredMassKilograms", thermodynamics.coveredMassKilograms},
            {"liquidMassFraction", thermodynamics.liquidMassFraction}};
}

} // namespace

nlohmann::json describeDiagnosticComponentMasses(std::span<const world::ComponentMass> masses) {
    auto components = json::array();
    for (const auto& mass : masses) {
        components.push_back({{"component", mass.component}, {"massKilograms", mass.kilograms}});
    }
    return components;
}

nlohmann::json describePlanetDiagnosticAtmosphere(const engine::planetRun::Snapshot& snapshot) {
    const auto* columns = snapshot.columns();
    if (columns == nullptr) {
        return unavailableDiagnostic("noPlanetColumns");
    }
    const auto& atmosphere = columns->atmosphere;
    return {{"availability", "available"},
            {"enabled", columns->parameters.enableAtmosphere},
            {"biosphereEnabled", columns->parameters.enableBiosphere},
            {"surfacePressurePascals", atmosphere.surfacePressurePascals},
            {"scaleHeightMeters", atmosphere.scaleHeightMeters},
            {"meanMolarMassKilogramsPerMole", atmosphere.meanMolarMassKilogramsPerMole},
            {"infraredOpticalDepth", atmosphere.infraredOpticalDepth},
            {"greenhouseBlanketingFactor", atmosphere.greenhouseBlanketingFactor},
            {"effectiveBondAlbedo", atmosphere.effectiveBondAlbedo},
            {"ozoneColumnDobsonUnits", atmosphere.ozoneColumnDobsonUnits},
            {"seaIceAreaFraction", snapshot.balance.seaIceAreaFraction},
            {"partialPressuresPascals",
             {{"carbonDioxide", atmosphere.carbonDioxidePartialPressurePascals},
              {"waterVapor", atmosphere.waterVaporPartialPressurePascals},
              {"nitrogen", atmosphere.nitrogenPartialPressurePascals},
              {"oxygen", atmosphere.oxygenPartialPressurePascals},
              {"silicateVapor", atmosphere.silicateVaporPartialPressurePascals}}},
            {"reservoirsKilograms",
             {{"atmosphericGasTotal", atmosphere.totalAtmosphericGasMassKilograms()},
              {"atmosphericOxygen", atmosphere.atmosphericOxygenMassKilograms},
              {"buriedOrganicCarbon", atmosphere.buriedOrganicCarbonMassKilograms},
              {"spatialVegetationCarbon", snapshot.balance.spatialVegetationCarbonMassKilograms},
              {"crustalOxidizedOxygen", atmosphere.crustalOxidizedOxygenMassKilograms},
              {"spatialSurfaceWater", snapshot.balance.waterMassKilograms},
              {"surfaceSeaIce", snapshot.balance.surfaceIceMassKilograms},
              {"condensedSurfaceWater",
               snapshot.balance.waterMassKilograms + atmosphere.condensedSurfaceWaterMassKilograms},
              {"unroutedCondensateBufferWater", atmosphere.condensedSurfaceWaterMassKilograms},
              {"crustCarbonateCarbonDioxide", atmosphere.crustCarbonateCarbonDioxideMassKilograms},
              {"mantleWater", atmosphere.mantleWaterMassKilograms},
              {"mantleCarbonDioxide", atmosphere.mantleCarbonDioxideMassKilograms},
              {"mantleNitrogen", atmosphere.mantleNitrogenMassKilograms},
              {"cumulativeEscapedOxygen", atmosphere.cumulativeEscapedOxygenMassKilograms},
              {"cumulativeEscapedTotal",
               atmosphere.cumulativeEscapedWaterMassKilograms + atmosphere.cumulativeEscapedCarbonDioxideMassKilograms +
                   atmosphere.cumulativeEscapedNitrogenMassKilograms + atmosphere.cumulativeEscapedOxygenMassKilograms +
                   atmosphere.cumulativeEscapedSilicateVaporMassKilograms}}}};
}

nlohmann::json describePlanetDiagnosticInventory(const engine::planetRun::Snapshot& snapshot) {
    const auto inventory = engine::planetDiagnostics::readPlanetInventory(snapshot);
    const auto& potential = inventory.gravitationalPotentialEnergyJoules;
    return {{"material", inventory.material ? describeMaterial(*inventory.material)
                                            : unavailableDiagnostic(inventory.material.error())},
            {"resolvedMotion", inventory.resolvedMotion
                                   ? describeMotion(*inventory.resolvedMotion, "wholePlanetMaterial")
                                   : unavailableDiagnostic(inventory.resolvedMotion.error())},
            {"homogeneousMotion", inventory.homogeneousMotion
                                      ? describeMotion(*inventory.homogeneousMotion, "wholePlanetHomogeneousMaterial")
                                      : unavailableDiagnostic(inventory.homogeneousMotion.error())},
            {"thermodynamics", inventory.thermodynamics ? describeThermodynamics(*inventory.thermodynamics)
                                                        : unavailableDiagnostic(inventory.thermodynamics.error())},
            {"gravitationalPotentialEnergy", potential ? json{{"availability", "available"},
                                                              {"scope", "wholePlanetS05Sources"},
                                                              {"valueKind", "numericalEstimate"},
                                                              {"joules", *potential}}
                                                       : unavailableDiagnostic(potential.error())}};
}

} // namespace derivean::application
