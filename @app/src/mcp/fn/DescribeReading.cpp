#include "mcp/fn/DescribeReading.hpp"

#include "mcp/fn/DescribeSurfaceCausalAttribution.hpp"
#include "surface-relief/fn/SampleAuthoritativeSurfaceElevation.hpp"

#include <cmath>
#include <nlohmann/json.hpp>

namespace derivean::application {

nlohmann::json coordinates(core::Vector3Double position) {
    return {position.coordinateX, position.coordinateY, position.coordinateZ};
}

nlohmann::json describeReading(const engine::planetView::Reading& reading, const engine::planetRun::Snapshot* snapshot,
                               const engine::surfaceExplorer::SurfaceRelief* liveSurfaceRelief) {
    double unifiedSurfaceRadiusMeters = reading.surfaceRadiusMeters;
    double unifiedSignedHeightMeters = reading.signedHeightMeters;
    double authoritativeMeanRadiusMeters = 0.0;
    double authoritativeSurfaceElevationMeters = 0.0;
    double authoritativeSkinTemperatureKelvin = 0.0;
    bool hasAuthoritativeDatum = false;
    if (snapshot != nullptr && !reading.isCentralCore) {
        const auto datum = engine::surfaceExplorer::sampleAuthoritativeSurfaceDatum(*snapshot, reading.unitDirection,
                                                                                    true, liveSurfaceRelief);
        if (datum.meanSurfaceRadiusMeters > 0.0) {
            hasAuthoritativeDatum = true;
            authoritativeMeanRadiusMeters = datum.meanSurfaceRadiusMeters;
            authoritativeSurfaceElevationMeters = datum.elevationMeters;
            authoritativeSkinTemperatureKelvin = datum.skinTemperatureKelvin;
            if (datum.usesCrustalSurface) {
                unifiedSurfaceRadiusMeters = datum.surfaceRadiusMeters;
                unifiedSignedHeightMeters = (reading.occupied && std::abs(reading.depthBelowSurfaceMeters) <= 1.0e-3)
                                                ? datum.elevationMeters
                                                : (reading.radiusMeters - datum.meanSurfaceRadiusMeters);
            }
        }
    }

    nlohmann::json data{
        {"occupied", reading.occupied},
        {"isCentralCore", reading.isCentralCore},
        {"positionMeters", coordinates(reading.positionMeters)},
        {"unitDirection", coordinates(reading.unitDirection)},
        {"latitudeDegrees", reading.latitudeDegrees},
        {"longitudeDegrees", reading.longitudeDegrees},
        {"radiusMeters", reading.radiusMeters},
        {"surfaceRadiusMeters", unifiedSurfaceRadiusMeters},
        {"signedHeightMeters", unifiedSignedHeightMeters},
        {"heightZero", "equalVolumeSphere"},
        {"gravityMetersPerSecondSquared", reading.gravityMetersPerSecondSquared},
        {"gravityAccelerationMetersPerSecondSquared", coordinates(reading.gravityAccelerationMetersPerSecondSquared)},
    };
    if (hasAuthoritativeDatum) {
        data["meanSurfaceRadiusMeters"] = authoritativeMeanRadiusMeters;
        data["authoritativeSurfaceElevationMeters"] = authoritativeSurfaceElevationMeters;
        data["authoritativeSurfaceRadiusMeters"] = authoritativeMeanRadiusMeters + authoritativeSurfaceElevationMeters;
        if (reading.occupied && authoritativeSkinTemperatureKelvin > 0.0) {
            data["surfaceSkinTemperatureKelvin"] = authoritativeSkinTemperatureKelvin;
        }
    }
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
    if (reading.surfaceAttribution) {
        data["surfaceAttribution"] = describeSurfaceCausalAttribution(*reading.surfaceAttribution);
    }
    return data;
}

} // namespace derivean::application
