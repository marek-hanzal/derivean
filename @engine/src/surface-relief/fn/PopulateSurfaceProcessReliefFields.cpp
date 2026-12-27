// Cohesive planetary surface process-field builder evaluating column deformation, wind, drainage, aeolian transport,
// ocean circulation, multiscale landform eligibility, and per-column geological surface optics (255 lines).
#include "surface-relief/fn/PopulateSurfaceProcessReliefFields.hpp"

#include "column-aeolian/fn/EvaluateColumnAeolianTransport.hpp"
#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-climate/fn/EvaluatePlanetaryOceanCirculation.hpp"
#include "column-hydrosphere/fn/EvaluateColumnHydrologicDrainage.hpp"
#include "column-hydrosphere/fn/EvaluatePlanetarySurfaceWindField.hpp"
#include "column-tectonics/fn/EvaluateColumnDeformationField.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "regional-landscape/service/RegionalLandscapeCache.hpp"
#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "surface-relief/fn/EvaluateGeologicalSurfaceOptics.hpp"
#include "surface-relief/fn/InternalSurfaceProcessTopography.hpp"
#include "surface-relief/fn/InterpolateSurfaceProcessFields.hpp"
#include "surface-relief/fn/PopulateColumnLithologyProcessFields.hpp"
#include "surface-relief/fn/SurfaceAccessibleMeltFraction.hpp"
#include "surface-relief/fn/SurfaceOpticalPropertiesHelpers.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/common.hpp>
#include <memory>

namespace derivean::engine::surfaceExplorer {
namespace {

[[nodiscard]] double computeAtmosphericEnvironmentalLapseRateKelvinPerMeter(
    const simulation::planetColumns::PlanetColumns& columns, bool hasAtmosphere, bool hasSurfaceHydrosphere) noexcept {
    if (!hasAtmosphere) {
        return 0.0;
    }
    const auto& atmosphere = columns.atmosphere;
    const double nitrogenMass = std::max(0.0, atmosphere.atmosphericNitrogenMassKilograms);
    const double oxygenMass = std::max(0.0, atmosphere.atmosphericOxygenMassKilograms);
    const double carbonDioxideMass = std::max(0.0, atmosphere.atmosphericCarbonDioxideMassKilograms);
    const double waterVaporMass = std::max(0.0, atmosphere.atmosphericWaterVaporMassKilograms);
    const double silicateVaporMass = std::max(0.0, atmosphere.atmosphericSilicateVaporMassKilograms);
    const double totalGasMass = nitrogenMass + oxygenMass + carbonDioxideMass + waterVaporMass + silicateVaporMass;

    double massWeightedSpecificHeat = simulation::columnAtmosphere::nitrogenGasSpecificHeatJoulesPerKilogramKelvin;
    if (totalGasMass > 0.0) {
        const double weightedSum =
            nitrogenMass * simulation::columnAtmosphere::nitrogenGasSpecificHeatJoulesPerKilogramKelvin +
            oxygenMass * simulation::columnAtmosphere::oxygenGasSpecificHeatJoulesPerKilogramKelvin +
            carbonDioxideMass * simulation::columnAtmosphere::carbonDioxideGasSpecificHeatJoulesPerKilogramKelvin +
            waterVaporMass * simulation::columnAtmosphere::waterVaporSpecificHeatJoulesPerKilogramKelvin +
            silicateVaporMass * simulation::columnAtmosphere::silicateVaporSpecificHeatJoulesPerKilogramKelvin;
        massWeightedSpecificHeat = std::max(weightedSum / totalGasMass, 200.0);
    }

    const double gravity = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.0);
    const double dryAdiabaticLapseRate = gravity / massWeightedSpecificHeat;
    const double moistRatio =
        hasSurfaceHydrosphere ? moistEnvironmentalLapseDryAdiabaticRatio : dryEnvironmentalLapseDryAdiabaticRatio;
    const double pressureCoupling = simulation::math::evaluateSmoothStep(
        0.0, environmentalLapseThinAtmospherePressureScalePascals, atmosphere.surfacePressurePascals);
    return std::clamp(dryAdiabaticLapseRate * moistRatio * pressureCoupling, 0.0,
                      maximumEnvironmentalLapseRateKelvinPerMeter);
}

} // namespace

void populateSurfaceProcessReliefFields(
    const planetRun::Snapshot& snapshot, bool anySurfaceWater,
    const simulation::columnClimate::TwoDimensionalSurfaceWindField& sharedSurfaceWindField, core::WorkQueue* workQueue,
    AuthoritativeCrustalReliefData& dataInOut) {
    const auto* columns = snapshot.columns();
    if (columns == nullptr || !columns->grid || columns->columnCount() == 0U) {
        return;
    }

    PlanetarySurfaceRelief& relief = dataInOut.relief;
    const auto& grid = *columns->grid;
    const std::uint32_t cellCount = columns->columnCount();
    const double elapsedSeconds = snapshot.sample ? snapshot.sample->time.elapsedSeconds.toDouble() : 0.0;
    const bool hasAtmosphere = columns->parameters.enableAtmosphere && columns->atmosphere.surfacePressurePascals > 0.0;

    SurfaceProcessReliefFields& processFields = relief.processFields;
    processFields.deformation = simulation::columnTectonics::evaluateColumnDeformationField(*columns);
    processFields.surfaceWind =
        simulation::columnHydrosphere::evaluatePlanetarySurfaceWindField(*columns, sharedSurfaceWindField, workQueue);
    processFields.drainage =
        simulation::columnHydrosphere::evaluateColumnHydrologicDrainage(*columns, sharedSurfaceWindField, workQueue);
    processFields.aeolian = simulation::columnAeolian::evaluateColumnAeolianTransport(
        *columns, processFields.surfaceWind, processFields.drainage, elapsedSeconds, workQueue);
    processFields.oceanCirculation.reset();
    processFields.regionalLandscapeCache.reset();
    if (hasAtmosphere && anySurfaceWater) {
        auto oceanCirculation = std::make_shared<simulation::columnClimate::PlanetaryOceanCirculationField>(
            simulation::columnClimate::evaluatePlanetaryOceanCirculation(*columns, sharedSurfaceWindField, workQueue));
        if (oceanCirculation->hasActiveOceanCirculation) {
            processFields.oceanCirculation = std::move(oceanCirculation);
        }
    }

    const bool anyPrecipitation =
        std::ranges::any_of(processFields.drainage.grossPrecipitationMetersPerSecond, [](float precipitation) noexcept {
            return precipitation > 1.0e-12f;
        });
    const bool hasSurfaceHydrosphere = anySurfaceWater || anyPrecipitation;

    bool anySolidNonAbyssalColumn = false;
    double wetAreaSum = 0.0;
    double wetElevationAreaSum = 0.0;
    double allAreaSum = 0.0;
    double allElevationAreaSum = 0.0;
    for (std::size_t index = 0; index < cellCount; ++index) {
        const double area =
            (index < grid.cellAreasSquareMeters.size() && std::isfinite(grid.cellAreasSquareMeters[index]) &&
             grid.cellAreasSquareMeters[index] > 0.0)
                ? grid.cellAreasSquareMeters[index]
                : 1.0;
        const double bedElevationMeters = relief.cellElevationsMeters[index];
        if (std::isfinite(bedElevationMeters)) {
            allAreaSum += area;
            allElevationAreaSum += area * bedElevationMeters;
        }
        const double temperatureKelvin = static_cast<double>(relief.cellSurfaceTemperaturesKelvin[index]);
        const double liquidFraction = evaluateColumnEffectiveSurfaceLiquidFraction(
            *columns, static_cast<std::uint32_t>(index), static_cast<double>(relief.cellLiquidMassFractions[index]));
        const double waterDepthMeters =
            index < relief.hydrosphere.cellWaterDepthMeters.size()
                ? std::max(0.0, static_cast<double>(relief.hydrosphere.cellWaterDepthMeters[index]))
                : 0.0;
        if (hasSurfaceHydrosphere && waterDepthMeters > 0.0 &&
            index < relief.hydrosphere.cellWaterSurfaceElevationMeters.size()) {
            const double waterElevationMeters = relief.hydrosphere.cellWaterSurfaceElevationMeters[index];
            if (std::isfinite(waterElevationMeters)) {
                wetAreaSum += area;
                wetElevationAreaSum += area * waterElevationMeters;
            }
        }
        if (!anySolidNonAbyssalColumn && temperatureKelvin < 1100.0 && liquidFraction < 0.05 &&
            !(waterDepthMeters > 510.0)) {
            anySolidNonAbyssalColumn = true;
        }
    }

    processFields.hasAtmosphere = hasAtmosphere;
    processFields.hasSurfaceHydrosphere = hasSurfaceHydrosphere;
    processFields.oxygenPartialPressurePascals =
        hasAtmosphere ? static_cast<float>(std::max(0.0, columns->atmosphere.oxygenPartialPressurePascals)) : 0.0f;
    processFields.hasActiveMultiscaleLandforms = anySolidNonAbyssalColumn;
    processFields.environmentalLapseRateKelvinPerMeter =
        computeAtmosphericEnvironmentalLapseRateKelvinPerMeter(*columns, hasAtmosphere, hasSurfaceHydrosphere);
    processFields.referenceBaseElevationMeters = (hasSurfaceHydrosphere && wetAreaSum > 0.0)
                                                     ? (wetElevationAreaSum / wetAreaSum)
                                                     : (allAreaSum > 0.0 ? (allElevationAreaSum / allAreaSum) : 0.0);
    detail::resizeColumnLithologyProcessFields(processFields, cellCount);
    processFields.cellTopographicReliefSlope.resize(cellCount, 0.0f);
    processFields.cellTopographicLaplacianPerMeter.resize(cellCount, 0.0f);
    processFields.cellDrainageAreaRatio.resize(cellCount, 1.0f);
    processFields.valid = true;

    relief.cellOpticalProperties.resize(cellCount);
    const std::size_t chunkSize = simulation::planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    simulation::planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const auto columnIndex = static_cast<std::uint32_t>(index);
                const double cellAreaSquareMeters =
                    columnIndex < grid.cellAreasSquareMeters.size() ? grid.cellAreasSquareMeters[columnIndex] : 0.0;
                detail::populateColumnLithologyProcessFieldsForCell(*columns, cellAreaSquareMeters, columnIndex,
                                                                    processFields);
                processFields.cellTopographicReliefSlope[columnIndex] = detail::computeCellTopographicReliefSlope(
                    grid, relief.cellElevationsMeters, relief.referenceRadiusMeters, cellCount, columnIndex,
                    readSafeProcessVectorValue(processFields.deformation.topographicGradientEast, columnIndex, 0.0f),
                    readSafeProcessVectorValue(processFields.deformation.topographicGradientNorth, columnIndex, 0.0f));
                processFields.cellTopographicLaplacianPerMeter[columnIndex] =
                    detail::computeCellTopographicLaplacianPerMeter(grid, relief.cellElevationsMeters, cellCount,
                                                                    columnIndex);
                processFields.cellDrainageAreaRatio[columnIndex] = detail::computeCellDrainageAreaRatio(
                    grid, processFields.drainage.catchmentAreaSquareMeters, columnIndex);

                const SurfaceProcessPointSample cellProcess =
                    gatherSurfaceProcessCornerSample(processFields, relief.cellPlasticDamages, columnIndex);
                relief.cellSlopeMagnitudes[columnIndex] = cellProcess.macroSlopeMagnitude;

                const double waterDepthMeters =
                    columnIndex < relief.hydrosphere.cellWaterDepthMeters.size()
                        ? std::max(0.0, static_cast<double>(relief.hydrosphere.cellWaterDepthMeters[columnIndex]))
                        : 0.0;
                const bool isSubmerged = waterDepthMeters > 0.0;
                double adjacentWaterElevationMeters = 0.0;
                const bool hasAdjacentWetCell =
                    !isSubmerged && hasSurfaceHydrosphere &&
                    detail::detectAdjacentWetBasinElevation(grid, relief.hydrosphere.cellWaterDepthMeters,
                                                            relief.hydrosphere.cellWaterSurfaceElevationMeters,
                                                            cellCount, columnIndex, adjacentWaterElevationMeters);
                const auto& direction = grid.cellDirections[columnIndex];
                const double temperatureKelvin = static_cast<double>(relief.cellSurfaceTemperaturesKelvin[columnIndex]);
                const double liquidFraction = evaluateColumnEffectiveSurfaceLiquidFraction(
                    *columns, columnIndex, static_cast<double>(relief.cellLiquidMassFractions[columnIndex]));
                const double lithosphereThicknessMeters = columnIndex < columns->lithosphereThicknessMeters.size()
                                                              ? columns->lithosphereThicknessMeters[columnIndex]
                                                              : 0.0;
                const GeologicalSurfaceOpticsSample optics =
                    evaluateGeologicalSurfaceOptics(GeologicalSurfaceOpticsQuery{
                        .surfaceDirectionUnit =
                            glm::dvec3{direction.coordinateX, direction.coordinateY, direction.coordinateZ},
                        .planetRadiusMeters = relief.referenceRadiusMeters,
                        .planetSeed = relief.planetSeed,
                        .localElevationMeters = relief.cellElevationsMeters[columnIndex],
                        .macroBaseElevationMeters = relief.cellElevationsMeters[columnIndex],
                        .seaLevelElevationMeters = std::isfinite(processFields.referenceBaseElevationMeters)
                                                       ? processFields.referenceBaseElevationMeters
                                                       : 0.0,
                        .surfaceTemperatureKelvin = temperatureKelvin,
                        .lithosphereThicknessMeters = lithosphereThicknessMeters,
                        .liquidMassFraction = liquidFraction,
                        .filterWidthMeters = relief.characteristicCellSpacingMeters,
                        .hasAtmosphere = hasAtmosphere,
                        .hasSurfaceHydrosphere = hasSurfaceHydrosphere,
                        .environmentalLapseRateKelvinPerMeter = processFields.environmentalLapseRateKelvinPerMeter,
                        .hasNearbyWetBasin = isSubmerged || hasAdjacentWetCell,
                        .isSubmerged = isSubmerged,
                        .heightAboveWaterlineMeters =
                            isSubmerged ? -waterDepthMeters
                                        : (hasAdjacentWetCell ? std::max(0.0, relief.cellElevationsMeters[columnIndex] -
                                                                                  adjacentWaterElevationMeters)
                                                              : 1.0e6),
                        .wetDomainWeight = isSubmerged ? 1.0 : (hasAdjacentWetCell ? 0.55 : 0.0),
                        .process = cellProcess,
                    });
                SurfaceOpticalProperties cellOptical =
                    sanitizeSurfaceOpticalProperties(SurfaceOpticalProperties{}, static_cast<float>(temperatureKelvin));
                if (optics.applied) {
                    relief.cellMatteAlbedoRgb[columnIndex] =
                        glm::mix(relief.cellMatteAlbedoRgb[columnIndex], optics.matteAlbedoRgb, optics.blendWeight);
                    cellOptical =
                        blendSurfaceOpticalProperties(cellOptical, optics.opticalProperties, optics.blendWeight);
                }
                relief.cellOpticalProperties[columnIndex] =
                    sanitizeSurfaceOpticalProperties(cellOptical, static_cast<float>(temperatureKelvin));
            }
        });

    if (processFields.hasActiveMultiscaleLandforms && snapshot.sample && snapshot.sample->columns && columns->grid) {
        processFields.regionalLandscapeCache = std::make_shared<regionalLandscape::RegionalLandscapeCache>(
            regionalLandscape::RegionalLandscapeCacheConfiguration{
                .grid = columns->grid,
                .sourceColumns = snapshot.sample->columns,
                .planetRadiusMeters = relief.referenceRadiusMeters,
                .planetSeed = relief.planetSeed,
            });
    }
}

} // namespace derivean::engine::surfaceExplorer
