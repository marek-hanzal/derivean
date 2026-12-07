// Cohesive GPU SCVT planet buffer builders: edge geometry, topology, 112-byte cell state, 96-byte Slice 4.2b/4.3 mantle/crust layer state, and globe vertices (328 lines).
#include "gpu/fn/BuildGpuInitialBuffers.hpp"

#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"

#include <algorithm>

namespace derivean::engine::gpu {

std::vector<GpuPlanetEdgeGeometry> buildGpuPlanetEdgeGeometry(
    const simulation::sphere::VoronoiSphereGrid& planetGrid
) {
    std::vector<GpuPlanetEdgeGeometry> gpuEdges;
    gpuEdges.resize(planetGrid.edges.size());
    for (std::size_t edgeIndex = 0; edgeIndex < planetGrid.edges.size(); ++edgeIndex) {
        const auto& edge = planetGrid.edges[edgeIndex];
        gpuEdges[edgeIndex] = GpuPlanetEdgeGeometry{
            edge.firstCellIndex,
            edge.secondCellIndex,
            static_cast<float>(edge.edgeLengthMeters),
            static_cast<float>(edge.centerDistanceMeters),
            static_cast<float>(edge.outwardTangentFromFirst.coordinateX),
            static_cast<float>(edge.outwardTangentFromFirst.coordinateY),
            static_cast<float>(edge.outwardTangentFromFirst.coordinateZ),
            0.0f,
            static_cast<float>(edge.outwardTangentFromSecond.coordinateX),
            static_cast<float>(edge.outwardTangentFromSecond.coordinateY),
            static_cast<float>(edge.outwardTangentFromSecond.coordinateZ),
            0.0f,
        };
    }
    return gpuEdges;
}

std::vector<GpuPlanetCellTopology> buildGpuPlanetCellTopology(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    const simulation::planet::PlanetState& initialPlanetState
) {
    std::vector<GpuPlanetCellTopology> topologies;
    topologies.resize(planetGrid.totalCellCount);
    for (std::uint32_t cellIndex = 0; cellIndex < planetGrid.totalCellCount; ++cellIndex) {
        const auto& direction = planetGrid.cellDirections[cellIndex];
        const auto& incidentEdges = planetGrid.cellIncidentEdgeIndices[cellIndex];
        const auto& incidentSigns = planetGrid.cellIncidentEdgeSigns[cellIndex];
        const std::uint8_t vertexCount = planetGrid.cellPolygonVertexCounts[cellIndex];
        (void)initialPlanetState;

        topologies[cellIndex] = GpuPlanetCellTopology{
            static_cast<float>(direction.coordinateX),
            static_cast<float>(direction.coordinateY),
            static_cast<float>(direction.coordinateZ),
            static_cast<float>(planetGrid.cellInverseAreasPerSquareMeter[cellIndex]),
            static_cast<float>(planetGrid.cellAreasSquareMeters[cellIndex]),
            static_cast<float>(planetConfiguration.referenceFluidDepthMeters),
            static_cast<float>(vertexCount),
            0.0f,
            incidentEdges[0],
            incidentEdges[1],
            incidentEdges[2],
            incidentEdges[3],
            incidentEdges[4],
            incidentEdges[5],
            static_cast<std::uint32_t>(vertexCount),
            0U,
            static_cast<float>(incidentSigns[0]),
            static_cast<float>(incidentSigns[1]),
            static_cast<float>(incidentSigns[2]),
            static_cast<float>(incidentSigns[3]),
            static_cast<float>(incidentSigns[4]),
            static_cast<float>(incidentSigns[5]),
            0.0f,
            0.0f,
        };
    }
    return topologies;
}

std::vector<GpuPlanetCellState> buildGpuPlanetInitialCellStates(
    const simulation::planet::PlanetState& planetState
) {
    const std::size_t cellCount = planetState.fluidDepthMeters.size();
    std::vector<GpuPlanetCellState> states(cellCount);
    for (std::size_t cellIndex = 0; cellIndex < cellCount; ++cellIndex) {
        const simulation::material::MaterialIdentifier cellMaterial =
            (cellIndex < planetState.cellMaterialIdentifiers.size())
                ? planetState.cellMaterialIdentifiers[cellIndex]
                : planetState.primaryFluidMaterial;
        const float gpuMaterialIndex =
            static_cast<float>(simulation::material::computeGpuMaterialTableIndex(cellMaterial));
        const float thermodynamicMaterialIndex = static_cast<float>(
            simulation::material::computeGpuMaterialTableIndex(
                simulation::material::resolveThermodynamicMaterialIdentifier(planetState.primaryFluidMaterial)
            )
        );
        const float cellSolidFraction =
            (cellIndex < planetState.solidFraction.size())
                ? static_cast<float>(planetState.solidFraction[cellIndex])
                : 0.0f;
        const double exactDepthEnthalpy = planetState.depthTemperatureProduct[cellIndex];
        const float depthEnthalpyHigh = static_cast<float>(exactDepthEnthalpy);
        const float depthEnthalpyLow = static_cast<float>(exactDepthEnthalpy - static_cast<double>(depthEnthalpyHigh));
        const double exactCumulativeRadiated =
            (cellIndex < planetState.cumulativeRadiatedDepthTemperature.size())
                ? planetState.cumulativeRadiatedDepthTemperature[cellIndex]
                : 0.0;
        const float cumulativeRadiatedHigh = static_cast<float>(exactCumulativeRadiated);
        const float cumulativeRadiatedLow =
            static_cast<float>(exactCumulativeRadiated - static_cast<double>(cumulativeRadiatedHigh));
        const float outgoingFlux =
            (cellIndex < planetState.outgoingLongwaveFluxWattsPerSquareMeter.size())
                ? static_cast<float>(planetState.outgoingLongwaveFluxWattsPerSquareMeter[cellIndex])
                : 0.0f;
        const float incomingFlux =
            (cellIndex < planetState.incomingShortwaveFluxWattsPerSquareMeter.size())
                ? static_cast<float>(planetState.incomingShortwaveFluxWattsPerSquareMeter[cellIndex])
                : 0.0f;
        const double cumulativeAbsorbedSolarDouble =
            (cellIndex < planetState.cumulativeAbsorbedSolarDepthTemperature.size())
                ? planetState.cumulativeAbsorbedSolarDepthTemperature[cellIndex]
                : 0.0;
        const float cumulativeAbsorbedSolarHigh = static_cast<float>(cumulativeAbsorbedSolarDouble);
        const float cumulativeAbsorbedSolarLow =
            static_cast<float>(cumulativeAbsorbedSolarDouble - static_cast<double>(cumulativeAbsorbedSolarHigh));
        const double mantleDeltaDouble =
            (cellIndex < planetState.mantleTemperatureDeltaKelvin.size())
                ? planetState.mantleTemperatureDeltaKelvin[cellIndex]
                : 0.0;
        const float mantleDeltaHigh = static_cast<float>(mantleDeltaDouble);
        const float mantleDeltaLow = static_cast<float>(mantleDeltaDouble - static_cast<double>(mantleDeltaHigh));
        const float crustThickness =
            (cellIndex < planetState.crustThicknessMeters.size())
                ? static_cast<float>(planetState.crustThicknessMeters[cellIndex])
                : 0.0f;
        const float basalGeothermalFlux =
            (cellIndex < planetState.basalGeothermalFluxWattsPerSquareMeter.size())
                ? static_cast<float>(planetState.basalGeothermalFluxWattsPerSquareMeter[cellIndex])
                : 0.0f;
        const double cumulativeRadiogenicDouble =
            (cellIndex < planetState.cumulativeRadiogenicMantleDeltaKelvin.size())
                ? planetState.cumulativeRadiogenicMantleDeltaKelvin[cellIndex]
                : 0.0;
        const float cumulativeRadiogenicHigh = static_cast<float>(cumulativeRadiogenicDouble);
        const float cumulativeRadiogenicLow =
            static_cast<float>(cumulativeRadiogenicDouble - static_cast<double>(cumulativeRadiogenicHigh));
        const double cumulativeGeothermalDouble =
            (cellIndex < planetState.cumulativeGeothermalDepthTemperature.size())
                ? planetState.cumulativeGeothermalDepthTemperature[cellIndex]
                : 0.0;
        const float cumulativeGeothermalHigh = static_cast<float>(cumulativeGeothermalDouble);
        const float cumulativeGeothermalLow =
            static_cast<float>(cumulativeGeothermalDouble - static_cast<double>(cumulativeGeothermalHigh));
        states[cellIndex] = GpuPlanetCellState{
            static_cast<float>(planetState.fluidDepthMeters[cellIndex]),
            static_cast<float>(planetState.momentumComponentX[cellIndex]),
            static_cast<float>(planetState.momentumComponentY[cellIndex]),
            static_cast<float>(planetState.momentumComponentZ[cellIndex]),
            depthEnthalpyHigh,
            static_cast<float>(planetState.temperatureKelvin[cellIndex]),
            static_cast<float>(planetState.depthRateMetersPerSecond[cellIndex]),
            static_cast<float>(planetState.temperatureRateKelvinPerSecond[cellIndex]),
            static_cast<float>(planetState.bedrockElevationMeters[cellIndex]),
            cellSolidFraction,
            gpuMaterialIndex,
            0.0f,
            cumulativeRadiatedHigh,
            outgoingFlux,
            incomingFlux,
            cumulativeAbsorbedSolarHigh,
            depthEnthalpyLow,
            cumulativeRadiatedLow,
            cumulativeAbsorbedSolarLow,
            thermodynamicMaterialIndex,
            mantleDeltaHigh,
            mantleDeltaLow,
            crustThickness,
            basalGeothermalFlux,
            cumulativeRadiogenicHigh,
            cumulativeRadiogenicLow,
            cumulativeGeothermalHigh,
            cumulativeGeothermalLow,
        };
    }
    return states;
}

std::vector<GpuPlanetMantleLayerState> buildGpuPlanetInitialMantleLayerStates(
    const simulation::planet::PlanetState& planetState
) {
    const std::size_t cellCount = planetState.fluidDepthMeters.size();
    std::vector<GpuPlanetMantleLayerState> layerStates(cellCount);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double lowerDeltaDouble =
            (cellIndex < planetState.lowerMantleTemperatureDeltaKelvin.size())
                ? planetState.lowerMantleTemperatureDeltaKelvin[cellIndex]
                : 0.0;
        const float lowerDeltaHigh = static_cast<float>(lowerDeltaDouble);
        const float lowerDeltaLow = static_cast<float>(lowerDeltaDouble - static_cast<double>(lowerDeltaHigh));
        const double broadDeltaDouble =
            (cellIndex < planetState.broadUpperMantleDeltaKelvin.size())
                ? planetState.broadUpperMantleDeltaKelvin[cellIndex]
                : 0.0;
        const float broadDeltaHigh = static_cast<float>(broadDeltaDouble);
        const float broadDeltaLow = static_cast<float>(broadDeltaDouble - static_cast<double>(broadDeltaHigh));
        const float chemCrust = (cellIndex < planetState.chemicalCrustThicknessMeters.size())
            ? static_cast<float>(planetState.chemicalCrustThicknessMeters[cellIndex])
            : 0.0f;
        const float felsicFrac = (cellIndex < planetState.crustFelsicFraction.size())
            ? static_cast<float>(planetState.crustFelsicFraction[cellIndex])
            : 0.0f;
        const float crustAge = (cellIndex < planetState.crustAgeSeconds.size())
            ? static_cast<float>(planetState.crustAgeSeconds[cellIndex])
            : 0.0f;
        const float lithThickness = (cellIndex < planetState.lithosphereThicknessMeters.size())
            ? static_cast<float>(planetState.lithosphereThicknessMeters[cellIndex])
            : 0.0f;
        const float crustDensity = (cellIndex < planetState.crustBulkDensityKilogramsPerCubicMeter.size())
            ? static_cast<float>(planetState.crustBulkDensityKilogramsPerCubicMeter[cellIndex])
            : 3300.0f;
        const float asthLog10Vis = (cellIndex < planetState.asthenosphereLog10ViscosityPascalSeconds.size())
            ? static_cast<float>(planetState.asthenosphereLog10ViscosityPascalSeconds[cellIndex])
            : 22.29f;
        const float dynTopo = (cellIndex < planetState.dynamicTopographyMeters.size())
            ? static_cast<float>(planetState.dynamicTopographyMeters[cellIndex])
            : 0.0f;
        const float isostaticOffsetM = (cellIndex < planetState.isostaticElevationMeters.size())
            ? static_cast<float>(planetState.isostaticElevationMeters[cellIndex])
            : 0.0f;
        const double crustMassDouble = (cellIndex < planetState.chemicalCrustMassKilogramsPerSquareMeter.size())
            ? std::max(0.0, planetState.chemicalCrustMassKilogramsPerSquareMeter[cellIndex])
            : std::max(0.0, static_cast<double>(chemCrust) * static_cast<double>(crustDensity));
        const float crustMassKgPerM2 = static_cast<float>(crustMassDouble);
        const float mantleSourceMassDelta = (cellIndex < planetState.mantleSourceMassDeltaKilogramsPerSquareMeter.size())
            ? static_cast<float>(planetState.mantleSourceMassDeltaKilogramsPerSquareMeter[cellIndex])
            : 0.0f;
        const float mantleFelsicMassDelta = (cellIndex < planetState.mantleFelsicMassDeltaKilogramsPerSquareMeter.size())
            ? static_cast<float>(planetState.mantleFelsicMassDeltaKilogramsPerSquareMeter[cellIndex])
            : 0.0f;
        const double depletedMeltMassDouble =
            (cellIndex < planetState.upperMantleDepletedMeltMassKilogramsPerSquareMeter.size() &&
             planetState.upperMantleDepletedMeltMassKilogramsPerSquareMeter[cellIndex] >= 0.0)
                ? planetState.upperMantleDepletedMeltMassKilogramsPerSquareMeter[cellIndex]
                : crustMassDouble;
        const float upperMantleDepletedMeltMassHigh = static_cast<float>(depletedMeltMassDouble);
        const float upperMantleDepletedMeltMassLow =
            static_cast<float>(depletedMeltMassDouble - static_cast<double>(upperMantleDepletedMeltMassHigh));
        const double replenishedFertileFractionDouble =
            (cellIndex < planetState.upperMantleReplenishedFertileFraction.size())
                ? std::clamp(planetState.upperMantleReplenishedFertileFraction[cellIndex], 0.0, 1.0)
                : 0.0;
        const float upperMantleReplenishedFertileFractionHigh = static_cast<float>(replenishedFertileFractionDouble);
        const float upperMantleReplenishedFertileFractionLow = static_cast<float>(
            replenishedFertileFractionDouble - static_cast<double>(upperMantleReplenishedFertileFractionHigh)
        );
        const double replenishedDepletedMeltMassDouble =
            (replenishedFertileFractionDouble > 0.0 &&
             cellIndex < planetState.upperMantleReplenishedDepletedMeltMassKilogramsPerSquareMeter.size())
                ? std::max(0.0, planetState.upperMantleReplenishedDepletedMeltMassKilogramsPerSquareMeter[cellIndex])
                : 0.0;
        const float upperMantleReplenishedDepletedMeltMassHigh = static_cast<float>(replenishedDepletedMeltMassDouble);
        const float upperMantleReplenishedDepletedMeltMassLow = static_cast<float>(
            replenishedDepletedMeltMassDouble - static_cast<double>(upperMantleReplenishedDepletedMeltMassHigh)
        );
        layerStates[cellIndex] = GpuPlanetMantleLayerState{
            lowerDeltaHigh,
            lowerDeltaLow,
            broadDeltaHigh,
            broadDeltaLow,
            chemCrust,
            felsicFrac,
            crustAge,
            lithThickness,
            crustDensity,
            asthLog10Vis,
            dynTopo,
            isostaticOffsetM,
            crustMassKgPerM2,
            mantleSourceMassDelta,
            0.0f,
            mantleFelsicMassDelta,
            upperMantleDepletedMeltMassHigh,
            upperMantleDepletedMeltMassLow,
            upperMantleReplenishedFertileFractionHigh,
            upperMantleReplenishedFertileFractionLow,
            upperMantleReplenishedDepletedMeltMassHigh,
            upperMantleReplenishedDepletedMeltMassLow,
            0.0f,
            0.0f,
        };
    }
    return layerStates;
}

std::vector<GpuPlanetGlobeVertex> buildGpuPlanetGlobeVertices(
    const simulation::sphere::VoronoiSphereGrid& planetGrid
) {
    // Emit the exact watertight shared-vertex dual Delaunay sphere (outward CCW winding) so orbital
    // 3D globe relief and 2:1 equirectangular flat map rendering have zero detached-hexagon cracks or limb gaps.
    std::vector<GpuPlanetGlobeVertex> vertices;
    vertices.reserve(planetGrid.triangles.size() * 3U);

    for (const auto& triangle : planetGrid.triangles) {
        std::uint32_t i0 = triangle.vertexIndices[0];
        std::uint32_t i1 = triangle.vertexIndices[1];
        std::uint32_t i2 = triangle.vertexIndices[2];
        const auto& d0 = planetGrid.cellDirections[i0];
        const auto& d1 = planetGrid.cellDirections[i1];
        const auto& d2 = planetGrid.cellDirections[i2];
        const auto edge1 = simulation::math::subtractVectors(d1, d0);
        const auto edge2 = simulation::math::subtractVectors(d2, d0);
        if (simulation::math::computeDotProduct(simulation::math::computeCrossProduct(edge1, edge2), d0) < 0.0) {
            std::swap(i1, i2);
        }
        const std::array<std::uint32_t, 3> orderedIndices{i0, i1, i2};
        for (const std::uint32_t cellIndex : orderedIndices) {
            const auto& dir = planetGrid.cellDirections[cellIndex];
            const float x = static_cast<float>(dir.coordinateX);
            const float y = static_cast<float>(dir.coordinateY);
            const float z = static_cast<float>(dir.coordinateZ);
            vertices.push_back(GpuPlanetGlobeVertex{x, y, z, 0.0f, x, y, z, cellIndex});
        }
    }
    return vertices;
}

} // namespace derivean::engine::gpu
