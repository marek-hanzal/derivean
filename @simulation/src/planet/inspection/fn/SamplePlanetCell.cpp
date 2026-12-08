#include "planet/inspection/fn/SamplePlanetCell.hpp"
#include "math/type/Vector3Double.hpp"
#include "planet/type/PlanetCellSample.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetState.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

#include "material/type/MaterialIdentifier.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "geography/type/GeographicCoordinatesDegrees.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::planet {

PlanetCellSample samplePlanetCellByIndex(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    const PlanetState& state,
    std::uint32_t cellIndex
) noexcept {
    const std::uint32_t clampedIndex = std::min(cellIndex, grid.totalCellCount - 1U);
    const math::Vector3Double& unitDirection = grid.cellDirections[clampedIndex];
    const sphere::GeographicCoordinatesDegrees geographic =
        sphere::computeGeographicCoordinatesDegrees(unitDirection);

    const double depth = state.fluidDepthMeters[clampedIndex];
    const double bedrock = state.bedrockElevationMeters[clampedIndex];
    const double temperature = state.temperatureKelvin[clampedIndex];
    const double inverseDepth = 1.0 / std::max(depth, 1.0e-6);

    const math::Vector3Double velocityVector{
        state.momentumComponentX[clampedIndex] * inverseDepth,
        state.momentumComponentY[clampedIndex] * inverseDepth,
        state.momentumComponentZ[clampedIndex] * inverseDepth,
    };

    const double cellSolidFraction =
        (clampedIndex < state.solidFraction.size()) ? state.solidFraction[clampedIndex] : 0.0;
    const material::MaterialIdentifier cellMaterial =
        (clampedIndex < state.cellMaterialIdentifiers.size())
            ? state.cellMaterialIdentifiers[clampedIndex]
            : state.primaryFluidMaterial;

    PlanetCellSample sample{};
    sample.cellIndex = clampedIndex;
    sample.polygonVertexCount = grid.cellPolygonVertexCounts[clampedIndex];
    sample.materialIdentifier = cellMaterial;
    sample.latitudeDegrees = geographic.latitudeDegrees;
    sample.longitudeDegrees = geographic.longitudeDegrees;
    sample.unitDirection = unitDirection;
    sample.cellAreaSquareMeters = grid.cellAreasSquareMeters[clampedIndex];
    sample.fluidDepthMeters = depth;
    sample.bedrockElevationMeters = bedrock;
    sample.surfaceElevationOffsetMeters = (bedrock + depth) - configuration.referenceFluidDepthMeters;
    sample.temperatureKelvin = temperature;
    sample.solidFraction = cellSolidFraction;
    sample.densityKilogramsPerCubicMeter = material::computeMaterialDensityKilogramsPerCubicMeter(
        cellMaterial,
        temperature
    );
    sample.viscosityPascalSeconds = material::computeSuspensionDynamicViscosityPascalSeconds(
        state.primaryFluidMaterial,
        temperature,
        cellSolidFraction
    );
    sample.flowSpeedMetersPerSecond = math::computeVectorLength(velocityVector);
    sample.flowEastMetersPerSecond = math::computeDotProduct(velocityVector, grid.cellEastTangents[clampedIndex]);
    sample.flowNorthMetersPerSecond = math::computeDotProduct(velocityVector, grid.cellNorthTangents[clampedIndex]);
    sample.depthRateMetersPerSecond = state.depthRateMetersPerSecond[clampedIndex];
    sample.temperatureRateKelvinPerSecond = state.temperatureRateKelvinPerSecond[clampedIndex];
    sample.outgoingLongwaveFluxWattsPerSquareMeter =
        (clampedIndex < state.outgoingLongwaveFluxWattsPerSquareMeter.size())
            ? state.outgoingLongwaveFluxWattsPerSquareMeter[clampedIndex]
            : 0.0;
    sample.mantleTemperatureKelvin =
        configuration.interiorConfiguration.initialMantlePotentialTemperatureKelvin +
        ((clampedIndex < state.mantleTemperatureDeltaKelvin.size())
             ? state.mantleTemperatureDeltaKelvin[clampedIndex]
             : 0.0);
    sample.crustThicknessMeters =
        (clampedIndex < state.crustThicknessMeters.size()) ? state.crustThicknessMeters[clampedIndex] : 0.0;
    sample.basalGeothermalFluxWattsPerSquareMeter =
        (clampedIndex < state.basalGeothermalFluxWattsPerSquareMeter.size())
            ? state.basalGeothermalFluxWattsPerSquareMeter[clampedIndex]
            : 0.0;
    sample.chemicalCrustThicknessMeters =
        (clampedIndex < state.chemicalCrustThicknessMeters.size())
            ? state.chemicalCrustThicknessMeters[clampedIndex]
            : 0.0;
    sample.crustFelsicFraction =
        (clampedIndex < state.crustFelsicFraction.size()) ? state.crustFelsicFraction[clampedIndex] : 0.0;
    sample.crustAgeSeconds =
        (clampedIndex < state.crustAgeSeconds.size()) ? state.crustAgeSeconds[clampedIndex] : 0.0;
    sample.lithosphereThicknessMeters =
        (clampedIndex < state.lithosphereThicknessMeters.size())
            ? state.lithosphereThicknessMeters[clampedIndex]
            : sample.crustThicknessMeters;
    sample.crustBulkDensityKilogramsPerCubicMeter =
        (clampedIndex < state.crustBulkDensityKilogramsPerCubicMeter.size())
            ? state.crustBulkDensityKilogramsPerCubicMeter[clampedIndex]
            : configuration.interiorConfiguration.mantleReferenceAsthenosphereDensityKilogramsPerCubicMeter;
    sample.asthenosphereLog10ViscosityPascalSeconds =
        (clampedIndex < state.asthenosphereLog10ViscosityPascalSeconds.size())
            ? state.asthenosphereLog10ViscosityPascalSeconds[clampedIndex]
            : 22.29;
    const double lowerAtmosphereMass =
        (clampedIndex < state.atmosphereLowerLayerMassKilogramsPerSquareMeter.size())
            ? std::max(state.atmosphereLowerLayerMassKilogramsPerSquareMeter[clampedIndex], 0.0)
            : 0.0;
    const double upperAtmosphereMass =
        (clampedIndex < state.atmosphereUpperLayerMassKilogramsPerSquareMeter.size())
            ? std::max(state.atmosphereUpperLayerMassKilogramsPerSquareMeter[clampedIndex], 0.0)
            : 0.0;
    sample.atmosphereSurfacePressurePascals =
        (lowerAtmosphereMass + upperAtmosphereMass) * configuration.surfaceGravityMetersPerSecondSquared;
    sample.atmosphereLowerLayerTemperatureKelvin =
        (clampedIndex < state.atmosphereLowerLayerTemperatureKelvin.size())
            ? state.atmosphereLowerLayerTemperatureKelvin[clampedIndex]
            : 0.0;
    sample.atmosphereUpperLayerTemperatureKelvin =
        (clampedIndex < state.atmosphereUpperLayerTemperatureKelvin.size())
            ? state.atmosphereUpperLayerTemperatureKelvin[clampedIndex]
            : 0.0;
    return sample;
}

PlanetCellSample samplePlanetAtDirection(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    const PlanetState& state,
    const math::Vector3Double& unitDirection
) noexcept {
    const std::uint32_t cellIndex = sphere::locateVoronoiCell(grid, math::normalizeVector(unitDirection));
    return samplePlanetCellByIndex(grid, configuration, state, cellIndex);
}

} // namespace derivean::simulation::planet
