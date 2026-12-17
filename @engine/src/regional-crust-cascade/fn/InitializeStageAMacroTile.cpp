// Cohesive single-owner Stage A tile initializer (~275 lines): evaluates equal-angle cube-sphere cell geometry,
// barycentric L_surface stratigraphy/kinematics/damage/fluid extraction, flexural parameters, and EOS summary averages.
#include "regional-crust-cascade/fn/InitializeStageAMacroTile.hpp"

#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/ReadRegionalCrustSourceCell.hpp"
#include "regional-crust-cascade/fn/RegionalCubeSphereAddressing.hpp"
#include "regional-crust-cascade/fn/RegionalVoronoiNeighborhoodHelpers.hpp"
#include "surface-relief/fn/EvaluateCrustalStratigraphyOptical.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <utility>

namespace derivean::engine::regionalCrustCascade {
namespace {

constexpr std::uint32_t sideCells = regionalTileTotalSideCells;
constexpr std::size_t totalCells = regionalTileTotalCellCount;

} // namespace

StageAInitializationSummary initializeStageAMacroTile(const RegionalCrustSourceView& sourceView,
                                                      const RegionalCrustTileKey& tileKey,
                                                      std::uint32_t faceGridResolution, RegionalCrustTile& tileOut,
                                                      StageAKinematicFields& kinematicOut, core::WorkQueue* workQueue) {
    StageAInitializationSummary summary{};
    if (sourceView.surfaceGrid == nullptr || faceGridResolution == 0U) {
        return summary;
    }

    const auto& surfaceGrid = *sourceView.surfaceGrid;
    const double coordinateStep =
        2.0 / (static_cast<double>(faceGridResolution) * static_cast<double>(regionalTileCoreSideCells));

    tileOut.elevationMeters.assign(totalCells, 0.0f);
    tileOut.intactElevationMeters.assign(totalCells, 0.0f);
    tileOut.granularThicknessMeters.assign(totalCells, 0.0f);
    tileOut.rockDamage.assign(totalCells, 0.0f);
    tileOut.exhumationDepthMeters.assign(totalCells, 0.0f);
    tileOut.caprockCompetence.assign(totalCells, 0.75f);
    tileOut.ejectaOpacity.assign(totalCells, 0.0f);
    tileOut.ejectaExhumationDepthMeters.assign(totalCells, 0.0f);
    tileOut.emplacedFluidThicknessMeters.assign(totalCells, 0.0f);

    summary.unitDirections.resize(totalCells);
    kinematicOut.spacingU.resize(totalCells);
    kinematicOut.spacingV.resize(totalCells);
    kinematicOut.cellArea.resize(totalCells);
    kinematicOut.tangentUnitU.resize(totalCells);
    kinematicOut.tangentUnitV.resize(totalCells);
    kinematicOut.horizonElevationMeters.assign(totalCells, 0.0f);
    kinematicOut.velocityU.assign(totalCells, 0.0f);
    kinematicOut.velocityV.assign(totalCells, 0.0f);
    kinematicOut.initialDamage.assign(totalCells, 0.0f);
    kinematicOut.flexuralWavenumberSquared.assign(totalCells, 0.05f);
    kinematicOut.flexuralYieldScale.assign(totalCells, 220.0f);
    kinematicOut.fluidDensityKilogramsPerCubicMeter.assign(totalCells, 2'950.0f);
    kinematicOut.fluidViscosityPascalSeconds.assign(totalCells, 100.0f);
    kinematicOut.rockCohesionPascals.assign(totalCells, static_cast<float>(referenceIntactLaboratoryCohesionPascals));

    const simulation::crustalSurface::SpeciesPropertyLookup ownedSpeciesLookup =
        sourceView.speciesLookup != nullptr ? *sourceView.speciesLookup
                                            : simulation::crustalSurface::buildSpeciesPropertyLookup(
                                                  simulation::thermodynamics::defaultComponentLaws());

    const double planetGravityMetersPerSecondSquared =
        (sourceView.impactCatalog != nullptr && sourceView.impactCatalog->referenceGravityMetersPerSecondSquared > 0.1)
            ? std::clamp(sourceView.impactCatalog->referenceGravityMetersPerSecondSquared, 0.1, 100.0)
            : 9.81;

    const auto axisTangents = precomputeTileAxisTangents(tileKey.tileX, tileKey.tileY, faceGridResolution);

    constexpr std::uint32_t rowsPerBatch = 16U;
    const std::size_t batchCount = (static_cast<std::size_t>(sideCells) + rowsPerBatch - 1U) / rowsPerBatch;

    struct BatchReduction {
        std::vector<std::uint32_t> touchedCells;
        double minimumElevation = std::numeric_limits<double>::infinity();
        double maximumElevation = -std::numeric_limits<double>::infinity();
        float maximumDamage = 0.0f;
        float maximumStrainRate = 0.0f;
        float maximumFluid = 0.0f;
    };

    std::vector<BatchReduction> batchReductions(batchCount);

    const auto initializeBatch = [&](std::size_t batchIndex) {
        const std::uint32_t beginRow = static_cast<std::uint32_t>(batchIndex * rowsPerBatch);
        const std::uint32_t endRow = std::min(beginRow + rowsPerBatch, sideCells);
        std::vector<std::pair<std::uint32_t, ExtractedSourceCellFields>> cellCache;
        cellCache.reserve(16U);
        const auto readCachedCell = [&](std::uint32_t cellIndex) -> const ExtractedSourceCellFields& {
            for (const auto& entry : cellCache) {
                if (entry.first == cellIndex) {
                    return entry.second;
                }
            }
            cellCache.emplace_back(cellIndex, readRegionalCrustSourceCell(sourceView, ownedSpeciesLookup, cellIndex));
            return cellCache.back().second;
        };

        std::uint32_t triangleHint = std::numeric_limits<std::uint32_t>::max();
        auto& reduction = batchReductions[batchIndex];

        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
            for (std::uint32_t column = 0U; column < sideCells; ++column) {
                const auto geometry = computeCubeSphereCellGeometryFromTangents(
                    tileKey.faceIndex, axisTangents.tangentU[column], axisTangents.derivativeU[column],
                    axisTangents.tangentV[row], axisTangents.derivativeV[row], coordinateStep,
                    sourceView.planetRadiusMeters);
                const std::size_t cellIndex = rowOffset + column;
                summary.unitDirections[cellIndex] = geometry.unitDirection;
                kinematicOut.spacingU[cellIndex] = static_cast<float>(geometry.spacingMetersU);
                kinematicOut.spacingV[cellIndex] = static_cast<float>(geometry.spacingMetersV);
                kinematicOut.cellArea[cellIndex] =
                    static_cast<float>(geometry.spacingMetersU * geometry.spacingMetersV);
                kinematicOut.tangentUnitU[cellIndex] = toFloatVector3(geometry.tangentUnitU);
                kinematicOut.tangentUnitV[cellIndex] = toFloatVector3(geometry.tangentUnitV);

                const auto location = world::voronoiSphere::locateDelaunayBarycentricWithHint(
                    surfaceGrid, geometry.unitDirection, triangleHint);
                const auto& first = readCachedCell(location.vertexCellIndices[0U]);
                const auto& second = readCachedCell(location.vertexCellIndices[1U]);
                const auto& third = readCachedCell(location.vertexCellIndices[2U]);
                const double weightFirst = location.barycentricWeights[0U];
                const double weightSecond = location.barycentricWeights[1U];
                const double weightThird = location.barycentricWeights[2U];

                // Clean linear barycentric L_surface initialization: escarpment localization belongs strictly to
                // Stage A conservative brittle flux and Stage B scarp refinement (no stacked pre-sharpening pass).
                const double baseElevation = weightFirst * first.elevationMeters +
                                             weightSecond * second.elevationMeters +
                                             weightThird * third.elevationMeters;
                const double interpolatedDamage =
                    sourceView.hasPlasticDamage
                        ? std::clamp(weightFirst * static_cast<double>(first.plasticDamage) +
                                         weightSecond * static_cast<double>(second.plasticDamage) +
                                         weightThird * static_cast<double>(third.plasticDamage),
                                     0.0, 1.0)
                        : 0.0;

                const auto blendFloat = [&](float firstValue, float secondValue, float thirdValue) noexcept {
                    return static_cast<float>(weightFirst * firstValue + weightSecond * secondValue +
                                              weightThird * thirdValue);
                };
                const double horizonElevation = weightFirst * first.horizonElevationMeters +
                                                weightSecond * second.horizonElevationMeters +
                                                weightThird * third.horizonElevationMeters;
                const double planetRadiusSquared =
                    std::max(sourceView.planetRadiusMeters, 1'000.0) * std::max(sourceView.planetRadiusMeters, 1'000.0);
                const float emplacedFluid = blendFloat(
                    computeLocalizedExcessFluidMeanThicknessMeters(
                        surfaceGrid, sourceView.crustalSurface, ownedSpeciesLookup, location.vertexCellIndices[0U],
                        planetRadiusSquared, first.surfaceFluidViscosityPascalSeconds),
                    computeLocalizedExcessFluidMeanThicknessMeters(
                        surfaceGrid, sourceView.crustalSurface, ownedSpeciesLookup, location.vertexCellIndices[1U],
                        planetRadiusSquared, second.surfaceFluidViscosityPascalSeconds),
                    computeLocalizedExcessFluidMeanThicknessMeters(
                        surfaceGrid, sourceView.crustalSurface, ownedSpeciesLookup, location.vertexCellIndices[2U],
                        planetRadiusSquared, third.surfaceFluidViscosityPascalSeconds));
                const float strainRate =
                    blendFloat(first.strainRateInvariantPerSecond, second.strainRateInvariantPerSecond,
                               third.strainRateInvariantPerSecond);
                const float crustalThickness =
                    blendFloat(first.totalCrustalThicknessMeters, second.totalCrustalThicknessMeters,
                               third.totalCrustalThicknessMeters);
                std::array<float, 3U> upperThicknesses{};
                for (std::size_t slot = 0U; slot < 3U; ++slot) {
                    upperThicknesses[slot] = blendFloat(first.stratigraphy.upperLayerThicknessesMeters[slot],
                                                        second.stratigraphy.upperLayerThicknessesMeters[slot],
                                                        third.stratigraphy.upperLayerThicknessesMeters[slot]);
                }
                std::array<float, surfaceExplorer::surfaceStratigraphyLayerCount> layerCompetence{};
                for (std::size_t slot = 0U; slot < layerCompetence.size(); ++slot) {
                    layerCompetence[slot] =
                        blendFloat(first.stratigraphy.layerCompetence[slot], second.stratigraphy.layerCompetence[slot],
                                   third.stratigraphy.layerCompetence[slot]);
                }

                const double exhumation = std::max(0.0, horizonElevation - baseElevation);
                const float competence =
                    evaluateStratigraphicCompetenceAtDepth(exhumation, upperThicknesses, layerCompetence, 12.0f);
                const core::Vector3Double plateVelocity = core::addVectors(
                    core::addVectors(core::scaleVector(first.plateVelocity3DMetersPerSecond, weightFirst),
                                     core::scaleVector(second.plateVelocity3DMetersPerSecond, weightSecond)),
                    core::scaleVector(third.plateVelocity3DMetersPerSecond, weightThird));

                tileOut.elevationMeters[cellIndex] = static_cast<float>(baseElevation);
                tileOut.intactElevationMeters[cellIndex] = static_cast<float>(baseElevation) - emplacedFluid;
                tileOut.rockDamage[cellIndex] = static_cast<float>(interpolatedDamage);
                tileOut.exhumationDepthMeters[cellIndex] = static_cast<float>(exhumation);
                tileOut.caprockCompetence[cellIndex] = competence;
                tileOut.emplacedFluidThicknessMeters[cellIndex] = emplacedFluid;

                kinematicOut.horizonElevationMeters[cellIndex] = static_cast<float>(horizonElevation);
                kinematicOut.velocityU[cellIndex] =
                    static_cast<float>(core::computeDotProduct(plateVelocity, geometry.tangentUnitU));
                kinematicOut.velocityV[cellIndex] =
                    static_cast<float>(core::computeDotProduct(plateVelocity, geometry.tangentUnitV));
                kinematicOut.initialDamage[cellIndex] = static_cast<float>(interpolatedDamage);
                kinematicOut.fluidDensityKilogramsPerCubicMeter[cellIndex] = blendFloat(
                    first.surfaceFluidDensityKilogramsPerCubicMeter, second.surfaceFluidDensityKilogramsPerCubicMeter,
                    third.surfaceFluidDensityKilogramsPerCubicMeter);
                kinematicOut.fluidViscosityPascalSeconds[cellIndex] =
                    blendFloat(first.surfaceFluidViscosityPascalSeconds, second.surfaceFluidViscosityPascalSeconds,
                               third.surfaceFluidViscosityPascalSeconds);
                kinematicOut.rockCohesionPascals[cellIndex] =
                    blendFloat(first.surfaceRockCohesionPascals, second.surfaceRockCohesionPascals,
                               third.surfaceRockCohesionPascals);

                computeStageAFlexuralParameters(static_cast<double>(crustalThickness), static_cast<double>(competence),
                                                interpolatedDamage, geometry.spacingMetersU * geometry.spacingMetersV,
                                                kinematicOut.flexuralWavenumberSquared[cellIndex],
                                                kinematicOut.flexuralYieldScale[cellIndex],
                                                planetGravityMetersPerSecondSquared);

                reduction.minimumElevation = std::min(reduction.minimumElevation, baseElevation);
                reduction.maximumElevation = std::max(reduction.maximumElevation, baseElevation);
                reduction.maximumDamage = std::max(reduction.maximumDamage, static_cast<float>(interpolatedDamage));
                reduction.maximumStrainRate = std::max(reduction.maximumStrainRate, strainRate);
                reduction.maximumFluid = std::max(reduction.maximumFluid, emplacedFluid);
            }
        }
        reduction.touchedCells.reserve(cellCache.size());
        for (const auto& [cellIdentifier, unused] : cellCache) {
            reduction.touchedCells.push_back(cellIdentifier);
        }
    };

    if (workQueue != nullptr && batchCount > 1U) {
        workQueue->runBatch(batchCount, initializeBatch);
    } else {
        for (std::size_t batchIndex = 0U; batchIndex < batchCount; ++batchIndex) {
            initializeBatch(batchIndex);
        }
    }

    summary.minimumBaseElevationMeters = std::numeric_limits<double>::infinity();
    summary.maximumBaseElevationMeters = -std::numeric_limits<double>::infinity();
    for (const auto& reduction : batchReductions) {
        summary.minimumBaseElevationMeters = std::min(summary.minimumBaseElevationMeters, reduction.minimumElevation);
        summary.maximumBaseElevationMeters = std::max(summary.maximumBaseElevationMeters, reduction.maximumElevation);
        summary.maximumPlasticDamage = std::max(summary.maximumPlasticDamage, reduction.maximumDamage);
        summary.maximumStrainRatePerSecond = std::max(summary.maximumStrainRatePerSecond, reduction.maximumStrainRate);
        summary.maximumEmplacedFluidMeters = std::max(summary.maximumEmplacedFluidMeters, reduction.maximumFluid);
        summary.touchedVoronoiCells.insert(summary.touchedVoronoiCells.end(), reduction.touchedCells.begin(),
                                           reduction.touchedCells.end());
    }
    std::sort(summary.touchedVoronoiCells.begin(), summary.touchedVoronoiCells.end());
    summary.touchedVoronoiCells.erase(
        std::unique(summary.touchedVoronoiCells.begin(), summary.touchedVoronoiCells.end()),
        summary.touchedVoronoiCells.end());
    if (!summary.touchedVoronoiCells.empty()) {
        double cohesionSum = 0.0;
        double solidusSum = 0.0;
        double liquidusSum = 0.0;
        double emissivitySum = 0.0;
        double ambientSkinSum = 0.0;
        for (const std::uint32_t cellIdentifier : summary.touchedVoronoiCells) {
            const auto cell = readRegionalCrustSourceCell(sourceView, ownedSpeciesLookup, cellIdentifier);
            cohesionSum += static_cast<double>(cell.surfaceRockCohesionPascals);
            solidusSum += static_cast<double>(cell.surfaceSolidusKelvin);
            liquidusSum += static_cast<double>(cell.surfaceLiquidusKelvin);
            emissivitySum += static_cast<double>(cell.surfaceThermalEmissivity);
            ambientSkinSum +=
                cell.skinTemperatureKelvin > 50.0f ? static_cast<double>(cell.skinTemperatureKelvin) : 280.0;
        }
        const double inverseCount = 1.0 / static_cast<double>(summary.touchedVoronoiCells.size());
        summary.referenceRockCohesionPascals = static_cast<float>(cohesionSum * inverseCount);
        summary.referenceSolidusKelvin = static_cast<float>(solidusSum * inverseCount);
        summary.referenceLiquidusKelvin = static_cast<float>(liquidusSum * inverseCount);
        summary.referenceThermalEmissivity = static_cast<float>(emissivitySum * inverseCount);
        summary.referenceAmbientSkinKelvin = static_cast<float>(std::clamp(ambientSkinSum * inverseCount, 50.0, 900.0));
    }
    return summary;
}

} // namespace derivean::engine::regionalCrustCascade
