#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"

#include "column-atmosphere/fn/SampleColumnAtmosphereSurfaceTotalsInternal.hpp"
#include "column-biosphere/fn/EvaluateColumnVegetationTraits.hpp"
#include "column-climate/fn/EvaluateLateralClimateHeatTransport.hpp"
#include "column-hydrosphere/fn/ComputeColumnSurfaceBondAlbedo.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyEvaporiteAndSoluteView.hpp"
#include "column-thermal/fn/ColumnThermalEvolutionSteps.hpp"
#include "column-thermal/fn/RadiativeEquilibrium.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnAtmosphere {

GlobalColumnSurfaceSummary summarizeGlobalSurfaceColumns(const planetColumns::PlanetColumns& columns,
                                                         core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = columns.columnCount();
    const auto& grid = *columns.grid;
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<detail::SurfaceTotalsSample> chunkTotalsBuffer(chunkCount);
    detail::SurfaceTotalsSample* chunkTotals = chunkTotalsBuffer.data();
    const auto evaporiteAndSoluteView =
        columnStratigraphy::buildColumnStratigraphyEvaporiteAndSoluteTotalsView(columns.stratigraphy, cellCount);
    const bool uniformInsolationControl = columns.parameters.uniformInsolationControl;

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            detail::SurfaceTotalsAccumulator chunkAccumulator{};
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
                const double basaltMass = columns.basaltMassKilograms[columnIndex];
                const double felsicMass = columns.felsicMassKilograms[columnIndex];
                const double surfaceIronMass = columns.surfaceIronMassKilograms[columnIndex];
                const double crustMass = basaltMass + felsicMass + surfaceIronMass;
                const double felsicFraction = crustMass > 0.0 ? std::clamp(felsicMass / crustMass, 0.0, 1.0) : 0.0;
                const double ironFraction = crustMass > 0.0 ? std::clamp(surfaceIronMass / crustMass, 0.0, 1.0) : 0.0;
                const double basaltFraction = std::max(0.0, 1.0 - felsicFraction - ironFraction);
                const double cellArea = std::max(grid.cellAreasSquareMeters[columnIndex], 0.0);
                double evaporitePerArea = 0.0;
                double carbonateSolutePerArea = 0.0;
                double silicaSolutePerArea = 0.0;
                double haliteSolutePerArea = 0.0;
                columnStratigraphy::readColumnEvaporiteAndSolutePerArea(
                    columns.stratigraphy, evaporiteAndSoluteView, columnIndex, evaporitePerArea, carbonateSolutePerArea,
                    silicaSolutePerArea, haliteSolutePerArea);
                const double waterDepthMeters =
                    cellArea > 0.0 ? (columns.waterMassKilograms[columnIndex] /
                                      (cellArea * planetColumns::referenceWaterDensityKilogramsPerCubicMeter))
                                   : 0.0;
                const double vegetationCarbonMass = columns.vegetationCarbonMassKilograms[columnIndex];
                const double vegetationCarbonDensity =
                    (vegetationCarbonMass > 0.0 && cellArea > 0.0) ? (vegetationCarbonMass / cellArea) : 0.0;
                const auto vegetationTraits = columnBiosphere::evaluateColumnVegetationTraits(vegetationCarbonDensity);
                const double bareAlbedo = columnHydrosphere::computeColumnSurfaceBondAlbedo(
                    basaltFraction, felsicFraction, ironFraction, waterDepthMeters,
                    columns.surfaceIceFraction[columnIndex], columns.surfaceTemperatureKelvin[columnIndex], 0.0,
                    vegetationCarbonDensity);
                const double insolationFactor = uniformInsolationControl
                                                    ? 1.0
                                                    : columnThermal::annualMeanLatitudeInsolationFactor(
                                                          grid.cellDirections[columnIndex].coordinateY);
                const double insolationWeight = solidAngle * insolationFactor;
                const double emissivity =
                    basaltFraction * thermodynamics::basaltEquationOfState.surfaceThermalEmissivity +
                    felsicFraction * thermodynamics::felsicEquationOfState.surfaceThermalEmissivity +
                    ironFraction * thermodynamics::ironEquationOfState.surfaceThermalEmissivity;
                const auto phase = planetColumns::computeCrustPhaseProperties(felsicFraction, ironFraction);
                const double crustTemperature = columns.crustTemperatureKelvin[columnIndex];
                const double meltingSpan =
                    std::max(phase.liquidusTemperatureKelvin - phase.solidusTemperatureKelvin, 1.0);
                const double effectiveSpecificHeat =
                    (crustTemperature > phase.solidusTemperatureKelvin &&
                     crustTemperature < phase.liquidusTemperatureKelvin)
                        ? (phase.specificHeatJoulesPerKilogramKelvin + phase.latentHeatJoulesPerKilogram / meltingSpan)
                        : phase.specificHeatJoulesPerKilogramKelvin;
                const double landWeight =
                    math::evaluateSmoothStep(3000.0, 12000.0, columns.felsicThicknessMeters[columnIndex]);
                const double bioticActivity =
                    0.5 * (vegetationTraits.rootCohesionFraction + vegetationTraits.canopyCoverFraction);

                detail::accumulateSurfaceTotals(
                    chunkAccumulator,
                    detail::SurfaceTotalsSample{
                        .solidAngle = solidAngle,
                        .area = grid.cellAreasSquareMeters[columnIndex],
                        .mantleMass = columns.mantleMassKilograms[columnIndex],
                        .mantleEnergy = columns.mantleInternalEnergyJoules[columnIndex],
                        .basaltMass = basaltMass,
                        .spatialWaterMass = columns.waterMassKilograms[columnIndex] > 0.0
                                                ? columns.waterMassKilograms[columnIndex]
                                                : std::max(0.0, columns.surfaceIceMassKilograms[columnIndex]),
                        .crustalPoreFluidMass = columns.crustalPoreFluidMassKilograms[columnIndex],
                        .spatialEvaporiteMass = evaporitePerArea * cellArea,
                        .crustalPoreCarbonateSoluteMass = carbonateSolutePerArea * cellArea,
                        .crustalPoreSilicaSoluteMass = silicaSolutePerArea * cellArea,
                        .crustalPoreHaliteSoluteMass = haliteSolutePerArea * cellArea,
                        .spatialIceMass = columns.surfaceIceMassKilograms[columnIndex],
                        .spatialVegetationCarbonMass = vegetationCarbonMass,
                        .crustEnergy = columns.crustInternalEnergyJoules[columnIndex],
                        .crustHeatCapacity = crustMass * effectiveSpecificHeat,
                        .weightedSurfaceTemperature = solidAngle * columns.surfaceTemperatureKelvin[columnIndex],
                        .weightedCrustTemperature = solidAngle * crustTemperature,
                        .weightedMantleTemperature = solidAngle * columns.mantleTemperatureKelvin[columnIndex],
                        .weightedLiquidFraction = solidAngle * columns.surfaceLiquidFraction[columnIndex],
                        .weightedAlbedo = insolationWeight * bareAlbedo,
                        .insolationSolidAngle = insolationWeight,
                        .weightedEmissivity = solidAngle * emissivity,
                        .weightedBasalHeatFlux = solidAngle * columns.basalHeatFluxWattsPerSquareMeter[columnIndex],
                        .continentalSolidAngle = solidAngle * landWeight,
                        .continentalBioticActivitySolidAngle = solidAngle * landWeight * bioticActivity,
                        .minimumSurfaceTemperatureKelvin = columns.surfaceTemperatureKelvin[columnIndex],
                    });
            }
            chunkTotals[chunkIndex] = detail::combineSurfaceTotals(chunkAccumulator);
        });

    detail::SurfaceTotalsAccumulator globalAccumulator{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        detail::accumulateSurfaceTotals(globalAccumulator, chunkTotals[chunkIndex]);
    }
    const detail::SurfaceTotalsSample globalTotals = detail::combineSurfaceTotals(globalAccumulator);

    GlobalColumnSurfaceSummary summary{};
    summary.totalSolidAngle = std::max(globalTotals.solidAngle, 1.0e-12);
    summary.totalSurfaceAreaSquareMeters = std::max(globalTotals.area, 1.0);
    summary.totalMantleMassKilograms = globalTotals.mantleMass;
    summary.totalMantleEnergyJoules = globalTotals.mantleEnergy;
    summary.totalBasaltMassKilograms = globalTotals.basaltMass;
    summary.totalSpatialSurfaceWaterMassKilograms = globalTotals.spatialWaterMass;
    summary.totalCrustalPoreFluidMassKilograms = globalTotals.crustalPoreFluidMass;
    summary.totalSpatialEvaporiteMassKilograms = globalTotals.spatialEvaporiteMass;
    summary.totalCrustalPoreCarbonateSoluteMassKilograms = globalTotals.crustalPoreCarbonateSoluteMass;
    summary.totalCrustalPoreSilicaSoluteMassKilograms = globalTotals.crustalPoreSilicaSoluteMass;
    summary.totalCrustalPoreHaliteSoluteMassKilograms = globalTotals.crustalPoreHaliteSoluteMass;
    summary.totalSpatialSurfaceIceMassKilograms = globalTotals.spatialIceMass;
    summary.totalSpatialVegetationCarbonMassKilograms = globalTotals.spatialVegetationCarbonMass;
    summary.totalCrustEnergyJoules = globalTotals.crustEnergy;
    summary.totalCrustHeatCapacityJoulesPerKelvin = globalTotals.crustHeatCapacity;
    summary.meanSurfaceTemperatureKelvin = globalTotals.weightedSurfaceTemperature / summary.totalSolidAngle;
    summary.meanCrustTemperatureKelvin = globalTotals.weightedCrustTemperature / summary.totalSolidAngle;
    summary.meanMantleTemperatureKelvin = globalTotals.weightedMantleTemperature / summary.totalSolidAngle;
    summary.meanSurfaceLiquidFraction =
        std::clamp(globalTotals.weightedLiquidFraction / summary.totalSolidAngle, 0.0, 1.0);
    const double totalInsolationSolidAngle = std::max(globalTotals.insolationSolidAngle, 1.0e-12);
    summary.meanBareBondAlbedo = std::clamp(globalTotals.weightedAlbedo / totalInsolationSolidAngle, 0.0, 0.9);
    const bool atmosphereActive =
        columns.parameters.enableAtmosphere && columns.atmosphere.surfacePressurePascals > 0.0;
    const bool hasCondensedSurfaceWater =
        summary.totalSpatialSurfaceWaterMassKilograms > 0.0 ||
        (atmosphereActive && columns.atmosphere.condensedSurfaceWaterMassKilograms > 0.0);
    const bool surfaceHotAndSnowFree =
        summary.meanSurfaceTemperatureKelvin > 380.0 && globalTotals.minimumSurfaceTemperatureKelvin > 300.0;
    if (atmosphereActive && !columns.parameters.uniformInsolationControl && hasCondensedSurfaceWater &&
        !surfaceHotAndSnowFree) {
        const auto latitudeFactors = columnThermal::detail::acquireNormalizedLatitudeInsolationFactors(grid);
        scratchMemory::ScopedPooledVector<double> terrestrialSnowCoverScratch(cellCount);
        auto& terrestrialSnowCoverFraction = terrestrialSnowCoverScratch.get();
        summary.meanBareBondAlbedo =
            std::clamp(columnClimate::evaluateTerrestrialSnowCoverAndMeanBareAlbedo(
                           columns, *latitudeFactors, true, summary.totalSpatialSurfaceWaterMassKilograms,
                           terrestrialSnowCoverFraction, workQueue, nullptr, summary.meanSurfaceTemperatureKelvin),
                       0.0, 0.9);
    }
    summary.meanSurfaceThermalEmissivity =
        std::clamp(globalTotals.weightedEmissivity / summary.totalSolidAngle, 0.1, 1.0);
    summary.meanBasalHeatFluxWattsPerSquareMeter = globalTotals.weightedBasalHeatFlux / summary.totalSolidAngle;
    summary.continentalAreaFraction =
        std::clamp(globalTotals.continentalSolidAngle / summary.totalSolidAngle, 0.0, 1.0);
    const double meanContinentalBioticActivity =
        globalTotals.continentalSolidAngle > 0.0
            ? std::clamp(globalTotals.continentalBioticActivitySolidAngle / globalTotals.continentalSolidAngle, 0.0,
                         1.0)
            : 0.0;
    summary.continentalBioticWeatheringMultiplier = columnBiosphere::evaluateGeocarbBioticWeatheringMultiplier(
        meanContinentalBioticActivity, columns.parameters.enableBiosphere);
    return summary;
}

} // namespace derivean::simulation::columnAtmosphere
