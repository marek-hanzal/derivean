#pragma once

#include "hydrostatics/schema/HydrostaticSample.hpp"
#include "material-slice/schema/MaterialReading.hpp"

#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>
#include <optional>

namespace derivean::application {

struct ProbedPlanetCell {
    glm::dvec3 unitDirection{1.0, 0.0, 0.0};
    std::size_t gridCellIndex = 0U;
    std::size_t gridTotalCellCount = 0U;
    double surfaceHeightMeters = 0.0;
    double volumeDepthMeters = 0.0;
    double gridCellVolumeCubicMeters = 0.0;
    engine::MaterialReading material{};
    std::optional<simulation::planet::HydrostaticSample> hydrostatics{};
    double gridCellAreaSquareKilometers = 0.0;
    double incidentSolarIrradianceWattsPerSquareMeter = 0.0;
    std::optional<double> incidentSolarEnergyJoulesPerSquareMeter{};
    double latitudeDegrees = 0.0;
    double longitudeDegrees = 0.0;
    double localSolarSecondOfDay = 0.0;
    bool hasLocalSolarTime = false;
};

} // namespace derivean::application
