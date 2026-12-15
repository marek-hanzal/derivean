#include "mcp/fn/DescribeReading.hpp"

namespace derivean::application {

nlohmann::json coordinates(world::Vector3Double position) {
    return {position.coordinateX, position.coordinateY, position.coordinateZ};
}

nlohmann::json describeReading(const engine::planetView::Reading& reading) {
    nlohmann::json data{
        {"occupied", reading.occupied},
        {"isCentralCore", reading.isCentralCore},
        {"positionMeters", coordinates(reading.positionMeters)},
        {"unitDirection", coordinates(reading.unitDirection)},
        {"latitudeDegrees", reading.latitudeDegrees},
        {"longitudeDegrees", reading.longitudeDegrees},
        {"radiusMeters", reading.radiusMeters},
        {"surfaceRadiusMeters", reading.surfaceRadiusMeters},
        {"signedHeightMeters", reading.signedHeightMeters},
        {"heightZero", "equalVolumeSphere"},
        {"gravityMetersPerSecondSquared", reading.gravityMetersPerSecondSquared},
        {"gravityAccelerationMetersPerSecondSquared", coordinates(reading.gravityAccelerationMetersPerSecondSquared)},
    };
    if (!reading.occupied) {
        data["depthMeters"] = nullptr;
        return data;
    }
    data["depthMeters"] = reading.depthBelowSurfaceMeters;
    data["cellIndex"] = reading.cellIndex;
    if (!reading.isCentralCore) {
        data["columnIndex"] = reading.columnIndex;
        data["layerIndex"] = reading.layerIndex;
    }
    data["temperatureKelvin"] = reading.temperatureKelvin;
    data["pressurePascals"] = reading.pressurePascals;
    data["densityKilogramsPerCubicMeter"] = reading.densityKilogramsPerCubicMeter;
    data["massKilograms"] = reading.massKilograms;
    data["volumeCubicMeters"] = reading.volumeCubicMeters;
    data["ironMassFraction"] = reading.ironMassFraction;
    data["silicateMassFraction"] = reading.silicateMassFraction;
    data["liquidMassFraction"] = reading.liquidMassFraction;

    nlohmann::json components = nlohmann::json::array();
    for (const auto& phase : reading.components) {
        const double speciesMass = phase.solidMassKilograms + phase.liquidMassKilograms;
        components.push_back({
            {"component", phase.component},
            {"massKilograms", speciesMass},
            {"massFraction", reading.massKilograms > 0.0 ? (speciesMass / reading.massKilograms) : 0.0},
            {"solidMassKilograms", phase.solidMassKilograms},
            {"liquidMassKilograms", phase.liquidMassKilograms},
        });
    }
    data["components"] = std::move(components);
    return data;
}

} // namespace derivean::application
