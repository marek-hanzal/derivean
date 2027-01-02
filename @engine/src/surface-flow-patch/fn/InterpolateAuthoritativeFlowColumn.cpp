#include "surface-flow-patch/fn/InterpolateAuthoritativeFlowColumn.hpp"

#include "fast-mathematics/fn/FastExponential.hpp"
#include "fast-mathematics/fn/FastLogarithm.hpp"
#include "surface-flow-patch/fn/BuildSeawaterFlowMixture.hpp"
#include "surface-flow-patch/fn/ReadAuthoritativeFlowColumn.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::engine::surfaceFlowPatch {

AuthoritativeFlowColumnData interpolateAuthoritativeFlowColumnData(
    const std::array<const AuthoritativeFlowColumnData*, 3>& vertices,
    const std::array<double, 3>& barycentricWeights) noexcept {
    AuthoritativeFlowColumnData result{};
    double density = 0.0;
    double specificHeatCapacity = 0.0;
    double latentHeatOfFusion = 0.0;
    double firstMeltSolidus = 0.0;
    double massWeightedSolidus = 0.0;
    double liquidus = 0.0;
    double meltPercolationThreshold = 0.0;
    double thermalConductivity = 0.0;
    double surfaceEmissivity = 0.0;
    double surfaceAlbedo = 0.0;
    double weightedLogLiquidViscosity = 0.0;
    double weightedLogSolidViscosity = 0.0;
    double greenhouseBlanketingFactor = 0.0;
    glm::vec3 interpolatedMatteAlbedoRgb{0.0f, 0.0f, 0.0f};

    bool hasWaterVertex = false;
    bool hasMobileMagmaVertex = false;
    double waterVertexWeightSum = 0.0;
    double waterBulkTemperatureSum = 0.0;
    double waterEmissivitySum = 0.0;
    double waterAlbedoSum = 0.0;
    for (std::size_t index = 0U; index < 3U; ++index) {
        const auto& vertex = *vertices[index];
        const double weight = barycentricWeights[index];
        if (weight > 0.0) {
            if (vertex.fluidKind == surfaceExplorer::SurfaceFlowFluidKind::Water) {
                hasWaterVertex = true;
                waterVertexWeightSum += weight;
                waterBulkTemperatureSum += weight * vertex.temperatureKelvin;
                waterEmissivitySum += weight * vertex.mixture.surfaceEmissivity;
                waterAlbedoSum += weight * vertex.mixture.surfaceAlbedo;
            } else if (vertex.availableLiquidDepthMeters > 0.0) {
                hasMobileMagmaVertex = true;
            }
        }
        result.elevationMeters += weight * vertex.elevationMeters;
        result.temperatureKelvin += weight * vertex.temperatureKelvin;
        result.surfaceSkinTemperatureKelvin += weight * vertex.surfaceSkinTemperatureKelvin;
        result.pressurePascals += weight * vertex.pressurePascals;
        greenhouseBlanketingFactor += weight * vertex.greenhouseBlanketingFactor;
        result.ironFraction += weight * vertex.ironFraction;
        result.liquidMassFraction += weight * vertex.liquidMassFraction;
        result.availableLiquidDepthMeters += weight * vertex.availableLiquidDepthMeters;
        result.shellThicknessMeters += weight * vertex.shellThicknessMeters;
        result.gravityMetersPerSecondSquared += weight * vertex.gravityMetersPerSecondSquared;
        result.substrateTemperatureKelvin += weight * vertex.substrateTemperatureKelvin;
        result.substrateConductanceWattsPerSquareMeterKelvin +=
            weight * vertex.substrateConductanceWattsPerSquareMeterKelvin;
        result.thermalExpansivityPerKelvin += weight * vertex.thermalExpansivityPerKelvin;
        result.globalTangentVelocityMetersPerSecond += weight * vertex.globalTangentVelocityMetersPerSecond;
        interpolatedMatteAlbedoRgb += static_cast<float>(weight) * vertex.matteAlbedoRgb;

        density += weight * vertex.mixture.densityKilogramsPerCubicMeter;
        specificHeatCapacity += weight * vertex.mixture.specificHeatCapacityJoulesPerKilogramKelvin;
        latentHeatOfFusion += weight * vertex.mixture.latentHeatOfFusionJoulesPerKilogram;
        firstMeltSolidus += weight * vertex.mixture.firstMeltSolidusTemperatureKelvin;
        massWeightedSolidus += weight * vertex.mixture.massWeightedSolidusTemperatureKelvin;
        liquidus += weight * vertex.mixture.liquidusTemperatureKelvin;
        meltPercolationThreshold += weight * vertex.mixture.meltPercolationThreshold;
        thermalConductivity += weight * vertex.mixture.thermalConductivityWattsPerMeterKelvin;
        surfaceEmissivity += weight * vertex.mixture.surfaceEmissivity;
        surfaceAlbedo += weight * vertex.mixture.surfaceAlbedo;
        weightedLogLiquidViscosity += weight * fastMathematics::evaluateFastNaturalLogarithm(
                                                   std::max(vertex.mixture.liquidViscosityPascalSeconds, 1.0e-12));
        weightedLogSolidViscosity += weight * fastMathematics::evaluateFastNaturalLogarithm(std::max(
                                                  vertex.mixture.solidReferenceViscosityPascalSeconds, 1.0e-12));
    }

    // Preserve exact constant reproduction when all three Delaunay vertices share identical values
    // (eliminating ~1e-16 barycentric weight sum roundoff on uniform-state controls).
    const auto preserveConstant = [&](double& target, double first, double second, double third) noexcept {
        if (first == second && second == third) {
            target = first;
        }
    };
    preserveConstant(result.elevationMeters, vertices[0]->elevationMeters, vertices[1]->elevationMeters,
                     vertices[2]->elevationMeters);
    preserveConstant(result.temperatureKelvin, vertices[0]->temperatureKelvin, vertices[1]->temperatureKelvin,
                     vertices[2]->temperatureKelvin);
    preserveConstant(result.surfaceSkinTemperatureKelvin, vertices[0]->surfaceSkinTemperatureKelvin,
                     vertices[1]->surfaceSkinTemperatureKelvin, vertices[2]->surfaceSkinTemperatureKelvin);
    preserveConstant(result.pressurePascals, vertices[0]->pressurePascals, vertices[1]->pressurePascals,
                     vertices[2]->pressurePascals);
    preserveConstant(greenhouseBlanketingFactor, vertices[0]->greenhouseBlanketingFactor,
                     vertices[1]->greenhouseBlanketingFactor, vertices[2]->greenhouseBlanketingFactor);
    result.greenhouseBlanketingFactor =
        std::isfinite(greenhouseBlanketingFactor) ? std::max(greenhouseBlanketingFactor, 1.0) : 1.0;
    preserveConstant(result.gravityMetersPerSecondSquared, vertices[0]->gravityMetersPerSecondSquared,
                     vertices[1]->gravityMetersPerSecondSquared, vertices[2]->gravityMetersPerSecondSquared);
    preserveConstant(result.thermalExpansivityPerKelvin, vertices[0]->thermalExpansivityPerKelvin,
                     vertices[1]->thermalExpansivityPerKelvin, vertices[2]->thermalExpansivityPerKelvin);
    preserveConstant(density, vertices[0]->mixture.densityKilogramsPerCubicMeter,
                     vertices[1]->mixture.densityKilogramsPerCubicMeter,
                     vertices[2]->mixture.densityKilogramsPerCubicMeter);
    preserveConstant(specificHeatCapacity, vertices[0]->mixture.specificHeatCapacityJoulesPerKilogramKelvin,
                     vertices[1]->mixture.specificHeatCapacityJoulesPerKilogramKelvin,
                     vertices[2]->mixture.specificHeatCapacityJoulesPerKilogramKelvin);
    preserveConstant(latentHeatOfFusion, vertices[0]->mixture.latentHeatOfFusionJoulesPerKilogram,
                     vertices[1]->mixture.latentHeatOfFusionJoulesPerKilogram,
                     vertices[2]->mixture.latentHeatOfFusionJoulesPerKilogram);
    preserveConstant(firstMeltSolidus, vertices[0]->mixture.firstMeltSolidusTemperatureKelvin,
                     vertices[1]->mixture.firstMeltSolidusTemperatureKelvin,
                     vertices[2]->mixture.firstMeltSolidusTemperatureKelvin);
    preserveConstant(massWeightedSolidus, vertices[0]->mixture.massWeightedSolidusTemperatureKelvin,
                     vertices[1]->mixture.massWeightedSolidusTemperatureKelvin,
                     vertices[2]->mixture.massWeightedSolidusTemperatureKelvin);
    preserveConstant(liquidus, vertices[0]->mixture.liquidusTemperatureKelvin,
                     vertices[1]->mixture.liquidusTemperatureKelvin, vertices[2]->mixture.liquidusTemperatureKelvin);
    preserveConstant(meltPercolationThreshold, vertices[0]->mixture.meltPercolationThreshold,
                     vertices[1]->mixture.meltPercolationThreshold, vertices[2]->mixture.meltPercolationThreshold);
    preserveConstant(thermalConductivity, vertices[0]->mixture.thermalConductivityWattsPerMeterKelvin,
                     vertices[1]->mixture.thermalConductivityWattsPerMeterKelvin,
                     vertices[2]->mixture.thermalConductivityWattsPerMeterKelvin);
    preserveConstant(surfaceEmissivity, vertices[0]->mixture.surfaceEmissivity, vertices[1]->mixture.surfaceEmissivity,
                     vertices[2]->mixture.surfaceEmissivity);
    preserveConstant(surfaceAlbedo, vertices[0]->mixture.surfaceAlbedo, vertices[1]->mixture.surfaceAlbedo,
                     vertices[2]->mixture.surfaceAlbedo);

    result.mixture.densityKilogramsPerCubicMeter = density;
    result.mixture.specificHeatCapacityJoulesPerKilogramKelvin = specificHeatCapacity;
    result.mixture.latentHeatOfFusionJoulesPerKilogram = latentHeatOfFusion;
    result.mixture.firstMeltSolidusTemperatureKelvin = firstMeltSolidus;
    result.mixture.massWeightedSolidusTemperatureKelvin = massWeightedSolidus;
    result.mixture.liquidusTemperatureKelvin = liquidus;
    result.mixture.meltPercolationThreshold = meltPercolationThreshold;
    result.mixture.thermalConductivityWattsPerMeterKelvin = thermalConductivity;
    result.mixture.surfaceEmissivity = surfaceEmissivity;
    result.mixture.surfaceAlbedo = surfaceAlbedo;
    result.mixture.liquidViscosityPascalSeconds = fastMathematics::evaluateFastExponential(weightedLogLiquidViscosity);
    result.mixture.solidReferenceViscosityPascalSeconds =
        fastMathematics::evaluateFastExponential(weightedLogSolidViscosity);
    preserveConstant(result.mixture.liquidViscosityPascalSeconds, vertices[0]->mixture.liquidViscosityPascalSeconds,
                     vertices[1]->mixture.liquidViscosityPascalSeconds,
                     vertices[2]->mixture.liquidViscosityPascalSeconds);
    preserveConstant(result.mixture.solidReferenceViscosityPascalSeconds,
                     vertices[0]->mixture.solidReferenceViscosityPascalSeconds,
                     vertices[1]->mixture.solidReferenceViscosityPascalSeconds,
                     vertices[2]->mixture.solidReferenceViscosityPascalSeconds);
    result.matteAlbedoRgb = (vertices[0]->matteAlbedoRgb == vertices[1]->matteAlbedoRgb &&
                             vertices[1]->matteAlbedoRgb == vertices[2]->matteAlbedoRgb)
                                ? vertices[0]->matteAlbedoRgb
                                : interpolatedMatteAlbedoRgb;
    if (hasWaterVertex && !hasMobileMagmaVertex && waterVertexWeightSum > 0.0) {
        const double inverseWaterWeight = 1.0 / waterVertexWeightSum;
        const double waterTemperatureKelvin =
            std::max(waterBulkTemperatureSum * inverseWaterWeight,
                     simulation::columnHydrosphere::seaIceFreezingOnsetTemperatureKelvin);
        result.fluidKind = surfaceExplorer::SurfaceFlowFluidKind::Water;
        result.temperatureKelvin = waterTemperatureKelvin;
        result.substrateTemperatureKelvin = waterTemperatureKelvin;
        result.substrateConductanceWattsPerSquareMeterKelvin = 0.0;
        result.thermalExpansivityPerKelvin =
            simulation::thermodynamics::waterEquationOfState.thermalExpansionCoefficientPerKelvin;
        result.mixture = buildSeawaterSurfaceFlowMixture(waterEmissivitySum * inverseWaterWeight,
                                                         waterAlbedoSum * inverseWaterWeight);
    }
    result.valid = true;
    return result;
}

AuthoritativeFlowColumnData sampleAuthoritativeFlowColumnAtDirection(const planetRun::Snapshot& planetSnapshot,
                                                                     glm::dvec3 unitDirection,
                                                                     std::uint32_t& triangleHintInOut,
                                                                     AuthoritativeFlowColumnCache& columnCache) {
    const auto* grid = planetSnapshot.surfaceGrid();
    if (grid == nullptr) {
        return {};
    }
    const core::Vector3Double sphereDirection{unitDirection.x, unitDirection.y, unitDirection.z};
    const auto location =
        world::voronoiSphere::locateDelaunayBarycentricWithHint(*grid, sphereDirection, triangleHintInOut);

    // Ensure all three triangle vertices are present before taking value addresses (std::flat_map inserts may shift).
    for (const std::uint32_t columnIndex : location.vertexCellIndices) {
        if (!columnCache.contains(columnIndex)) {
            const auto [iterator, inserted] =
                columnCache.emplace(columnIndex, readAuthoritativeFlowColumnData(planetSnapshot, columnIndex));
            static_cast<void>(inserted);
            if (!iterator->second.valid) {
                return {};
            }
        }
    }
    std::array<const AuthoritativeFlowColumnData*, 3> vertexColumns{};
    for (std::size_t vertexIndex = 0U; vertexIndex < 3U; ++vertexIndex) {
        const auto iterator = columnCache.find(location.vertexCellIndices[vertexIndex]);
        if (iterator == columnCache.end() || !iterator->second.valid) {
            return {};
        }
        vertexColumns[vertexIndex] = &iterator->second;
    }
    return interpolateAuthoritativeFlowColumnData(vertexColumns, location.barycentricWeights);
}

} // namespace derivean::engine::surfaceFlowPatch
