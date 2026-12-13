#pragma once

#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>
#include <optional>

namespace derivean::application {

struct ProbedPlanetCell {
    glm::dvec3 unitDirection{1.0, 0.0, 0.0};
    std::size_t gridCellIndex = 0U;
    std::size_t gridTotalCellCount = 0U;
    double volumeDepthMeters = 0.0;
    double surfaceDisplacementMeters{};
    double gridCellVolumeCubicMeters = 0.0;
    double gridCellAreaSquareKilometers = 0.0;
    double incidentSolarIrradianceWattsPerSquareMeter = 0.0;
    std::optional<double> incidentSolarEnergyJoulesPerSquareMeter{};
    double contactTemperatureKelvin{};
    double surfacePressurePascals{};
    double silicateVaporKilogramsPerSquareMeter{};
    double massFromRockKilogramsPerSquareMeter{};
    double energyFromRockJoulesPerSquareMeter{};
    double silicateMassKilograms = 0.0;
    double internalEnergyJoules = 0.0;
    double potentialTemperatureKelvin = 0.0;
    double meltFraction = 0.0;
    double latitudeDegrees = 0.0;
    double longitudeDegrees = 0.0;
    double localSolarSecondOfDay = 0.0;
    bool hasLocalSolarTime = false;
};

} // namespace derivean::application
