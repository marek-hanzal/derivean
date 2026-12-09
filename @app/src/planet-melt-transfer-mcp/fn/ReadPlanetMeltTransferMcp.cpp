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

} // namespace derivean::application
