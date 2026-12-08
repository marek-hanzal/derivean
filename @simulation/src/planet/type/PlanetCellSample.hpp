#pragma once

#include "material/type/MaterialIdentifier.hpp"
#include "math/type/Vector3Double.hpp"

#include <cstdint>

namespace derivean::simulation::planet {

struct PlanetCellSample {
    std::uint32_t cellIndex = 0U;
    std::uint8_t polygonVertexCount = 6U;
    material::MaterialIdentifier materialIdentifier =
        material::makeMoltenMaterial(material::MaterialIdentifier::Peridotite);
    double latitudeDegrees = 0.0;
    double longitudeDegrees = 0.0;
    math::Vector3Double unitDirection;
    double cellAreaSquareMeters = 0.0;

    double fluidDepthMeters = 0.0;
    double bedrockElevationMeters = 0.0;
    double surfaceElevationOffsetMeters = 0.0;
    double temperatureKelvin = 0.0;
    double solidFraction = 0.0;
    double densityKilogramsPerCubicMeter = 0.0;
    double viscosityPascalSeconds = 0.0;
    double flowSpeedMetersPerSecond = 0.0;
    double flowEastMetersPerSecond = 0.0;
    double flowNorthMetersPerSecond = 0.0;
    double depthRateMetersPerSecond = 0.0;
    double temperatureRateKelvinPerSecond = 0.0;
    double outgoingLongwaveFluxWattsPerSquareMeter = 0.0;
    double mantleTemperatureKelvin = 0.0;
    double crustThicknessMeters = 0.0;
    double basalGeothermalFluxWattsPerSquareMeter = 0.0;
    // Slice 4.3 (#95): 3-layer crustal/lithospheric/asthenospheric diagnostics.
    double chemicalCrustThicknessMeters = 0.0;
    double crustFelsicFraction = 0.0;
    double crustAgeSeconds = 0.0;
    double lithosphereThicknessMeters = 0.0;
    double crustBulkDensityKilogramsPerCubicMeter = 3300.0;
    double asthenosphereLog10ViscosityPascalSeconds = 22.29;
    // Epic #380 / #383: 2-layer dry planetary atmosphere inspection telemetry.
    double atmosphereSurfacePressurePascals = 0.0;
    double atmosphereLowerLayerTemperatureKelvin = 0.0;
    double atmosphereUpperLayerTemperatureKelvin = 0.0;
};

} // namespace derivean::simulation::planet
