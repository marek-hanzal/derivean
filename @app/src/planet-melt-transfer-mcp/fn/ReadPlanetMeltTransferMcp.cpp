#include "planet-melt-transfer-mcp/fn/ReadPlanetMeltTransferMcp.hpp"

#include <nlohmann/json.hpp>

namespace derivean::application {

nlohmann::json readPlanetMeltTransferMcp(const simulation::postImpact::PostImpactMeltTransferTrial& trial) {
    const auto& geometry = trial.geometry;
    const auto& readings = trial.accepted;
    return {
        {"profile", trial.raised ? "raised" : "equal"},
        {"elapsedSeconds", readings.elapsedSeconds},
        {"periodSeconds", readings.periodSeconds},
        {"edgeIndex", geometry.edgeIndex},
        {"regions", geometry.regions},
        {"regionAreasSquareMeters", geometry.regionAreasSquareMeters},
        {"edgeLengthMeters", geometry.edgeLengthMeters},
        {"centerDistanceMeters", geometry.centerDistanceMeters},
        {"referenceDepthMeters", geometry.referenceDepthMeters},
        {"densityKilogramsPerCubicMeter", geometry.densityKilogramsPerCubicMeter},
        {"gravityMetersPerSecondSquared", geometry.gravityMetersPerSecondSquared},
        {"temperatureKelvin", geometry.temperatureKelvin},
        {"specificEnthalpyJoulesPerKilogram", geometry.specificEnthalpyJoulesPerKilogram},
        {"surfaceOffsetsMeters", readings.surfaceOffsetsMeters},
        {"liquidMassesKilograms", readings.liquidMassesKilograms},
        {"liquidEnthalpiesJoules", readings.liquidEnthalpiesJoules},
        {"transferredMassKilograms", readings.transferredMassKilograms},
        {"pressureDropPascals", readings.pressureDropPascals},
        {"faceForceNewtons", readings.faceForceNewtons},
        {"faceVelocityMetersPerSecond", readings.faceVelocityMetersPerSecond},
        {"faceMomentumKilogramMetersPerSecond", readings.faceMomentumKilogramMetersPerSecond},
        {"pressureImpulseNewtonSeconds", readings.pressureImpulseNewtonSeconds},
        {"gravitationalEnergyJoules", readings.gravitationalEnergyJoules},
        {"kineticEnergyJoules", readings.kineticEnergyJoules},
        {"initialGravitationalEnergyJoules", readings.initialGravitationalEnergyJoules},
    };
}

nlohmann::json readPlanetCoveredMeltMcp(const simulation::postImpact::PostImpactCoveredMeltFlow& flow) {
    const auto& layer = flow.layer;
    const auto& reading = flow.accepted;
    return {
        {"edgeIndex", layer.edgeIndex},
        {"regions", layer.regions},
        {"shallowDepthMeters", layer.shallowDepthMeters},
        {"deepDepthMeters", layer.deepDepthMeters},
        {"crossSectionSquareMeters", layer.crossSectionSquareMeters},
        {"centerDistanceMeters", layer.centerDistanceMeters},
        {"referenceDensityKilogramsPerCubicMeter", layer.referenceDensityKilogramsPerCubicMeter},
        {"referencePressurePascals", layer.referencePressurePascals},
        {"elapsedSeconds", reading.elapsedSeconds},
        {"durationSeconds", flow.durationSeconds},
        {"massesKilograms", reading.massesKilograms},
        {"enthalpiesJoules", reading.enthalpiesJoules},
        {"pressureDifferencePascals", reading.pressureDifferencePascals},
        {"faceVelocityMetersPerSecond", reading.faceVelocityMetersPerSecond},
        {"transferredMassKilograms", reading.transferredMassKilograms},
        {"transferredEnthalpyJoules", reading.transferredEnthalpyJoules},
        {"compressionEnergyJoules", reading.compressionEnergyJoules},
        {"kineticEnergyJoules", reading.kineticEnergyJoules},
    };
}

} // namespace derivean::application
