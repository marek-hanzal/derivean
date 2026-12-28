// Cohesive deterministic global surface column summary pass (263 lines): accumulates compensated mass, energy,
// temperature, weathering, and snow-aware bare Bond albedo totals with exact 1T == NT parity.
#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"

#include "column-biosphere/fn/EvaluateColumnVegetationTraits.hpp"
#include "column-climate/fn/EvaluateLateralClimateHeatTransport.hpp"
#include "column-hydrosphere/fn/ComputeColumnSurfaceBondAlbedo.hpp"
#include "column-thermal/fn/ColumnThermalEvolutionSteps.hpp"
#include "column-thermal/fn/RadiativeEquilibrium.hpp"
#include "math/fn/Smoothstep.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnAtmosphere {
namespace {

struct SurfaceTotalsSample {
    double solidAngle = 0.0;
    double area = 0.0;
    double mantleMass = 0.0;
    double mantleEnergy = 0.0;
    double basaltMass = 0.0;
    double spatialWaterMass = 0.0;
    double crustalPoreFluidMass = 0.0;
    double spatialIceMass = 0.0;
    double spatialVegetationCarbonMass = 0.0;
    double crustEnergy = 0.0;
    double crustHeatCapacity = 0.0;
    double weightedSurfaceTemperature = 0.0;
    double weightedCrustTemperature = 0.0;
    double weightedMantleTemperature = 0.0;
    double weightedLiquidFraction = 0.0;
    double weightedAlbedo = 0.0;
    double insolationSolidAngle = 0.0;
    double weightedEmissivity = 0.0;
    double weightedBasalHeatFlux = 0.0;
    double continentalSolidAngle = 0.0;
    double continentalBioticActivitySolidAngle = 0.0;
};

struct SurfaceTotalsAccumulator {
    world::CompensatedSum solidAngle{};
    world::CompensatedSum area{};
    world::CompensatedSum mantleMass{};
    world::CompensatedSum mantleEnergy{};
    world::CompensatedSum basaltMass{};
    world::CompensatedSum spatialWaterMass{};
    world::CompensatedSum crustalPoreFluidMass{};
    world::CompensatedSum spatialIceMass{};
    world::CompensatedSum spatialVegetationCarbonMass{};
    world::CompensatedSum crustEnergy{};
    world::CompensatedSum crustHeatCapacity{};
    world::CompensatedSum weightedSurfaceTemperature{};
    world::CompensatedSum weightedCrustTemperature{};
    world::CompensatedSum weightedMantleTemperature{};
    world::CompensatedSum weightedLiquidFraction{};
    world::CompensatedSum weightedAlbedo{};
    world::CompensatedSum insolationSolidAngle{};
    world::CompensatedSum weightedEmissivity{};
    world::CompensatedSum weightedBasalHeatFlux{};
    world::CompensatedSum continentalSolidAngle{};
    world::CompensatedSum continentalBioticActivitySolidAngle{};
};

void accumulateSurfaceTotals(SurfaceTotalsAccumulator& accumulator, const SurfaceTotalsSample& sample) noexcept {
    world::accumulate(accumulator.solidAngle, sample.solidAngle);
    world::accumulate(accumulator.area, sample.area);
    world::accumulate(accumulator.mantleMass, sample.mantleMass);
    world::accumulate(accumulator.mantleEnergy, sample.mantleEnergy);
    world::accumulate(accumulator.basaltMass, sample.basaltMass);
    world::accumulate(accumulator.spatialWaterMass, sample.spatialWaterMass);
    world::accumulate(accumulator.crustalPoreFluidMass, sample.crustalPoreFluidMass);
    world::accumulate(accumulator.spatialIceMass, sample.spatialIceMass);
    world::accumulate(accumulator.spatialVegetationCarbonMass, sample.spatialVegetationCarbonMass);
    world::accumulate(accumulator.crustEnergy, sample.crustEnergy);
    world::accumulate(accumulator.crustHeatCapacity, sample.crustHeatCapacity);
    world::accumulate(accumulator.weightedSurfaceTemperature, sample.weightedSurfaceTemperature);
    world::accumulate(accumulator.weightedCrustTemperature, sample.weightedCrustTemperature);
    world::accumulate(accumulator.weightedMantleTemperature, sample.weightedMantleTemperature);
    world::accumulate(accumulator.weightedLiquidFraction, sample.weightedLiquidFraction);
    world::accumulate(accumulator.weightedAlbedo, sample.weightedAlbedo);
    world::accumulate(accumulator.insolationSolidAngle, sample.insolationSolidAngle);
    world::accumulate(accumulator.weightedEmissivity, sample.weightedEmissivity);
    world::accumulate(accumulator.weightedBasalHeatFlux, sample.weightedBasalHeatFlux);
    world::accumulate(accumulator.continentalSolidAngle, sample.continentalSolidAngle);
    world::accumulate(accumulator.continentalBioticActivitySolidAngle, sample.continentalBioticActivitySolidAngle);
}

[[nodiscard]] SurfaceTotalsSample combineSurfaceTotals(const SurfaceTotalsAccumulator& accumulator) noexcept {
    return SurfaceTotalsSample{
        .solidAngle = world::combined(accumulator.solidAngle),
        .area = world::combined(accumulator.area),
        .mantleMass = world::combined(accumulator.mantleMass),
        .mantleEnergy = world::combined(accumulator.mantleEnergy),
        .basaltMass = world::combined(accumulator.basaltMass),
        .spatialWaterMass = world::combined(accumulator.spatialWaterMass),
        .crustalPoreFluidMass = world::combined(accumulator.crustalPoreFluidMass),
        .spatialIceMass = world::combined(accumulator.spatialIceMass),
        .spatialVegetationCarbonMass = world::combined(accumulator.spatialVegetationCarbonMass),
        .crustEnergy = world::combined(accumulator.crustEnergy),
        .crustHeatCapacity = world::combined(accumulator.crustHeatCapacity),
        .weightedSurfaceTemperature = world::combined(accumulator.weightedSurfaceTemperature),
        .weightedCrustTemperature = world::combined(accumulator.weightedCrustTemperature),
        .weightedMantleTemperature = world::combined(accumulator.weightedMantleTemperature),
        .weightedLiquidFraction = world::combined(accumulator.weightedLiquidFraction),
        .weightedAlbedo = world::combined(accumulator.weightedAlbedo),
        .insolationSolidAngle = world::combined(accumulator.insolationSolidAngle),
        .weightedEmissivity = world::combined(accumulator.weightedEmissivity),
        .weightedBasalHeatFlux = world::combined(accumulator.weightedBasalHeatFlux),
        .continentalSolidAngle = world::combined(accumulator.continentalSolidAngle),
        .continentalBioticActivitySolidAngle = world::combined(accumulator.continentalBioticActivitySolidAngle),
    };
}

} // namespace

GlobalColumnSurfaceSummary summarizeGlobalSurfaceColumns(const planetColumns::PlanetColumns& columns,
                                                         core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = columns.columnCount();
    const auto& grid = *columns.grid;
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<SurfaceTotalsSample> chunkTotalsBuffer(chunkCount);
    SurfaceTotalsSample* chunkTotals = chunkTotalsBuffer.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            SurfaceTotalsAccumulator chunkAccumulator{};
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
                const double basaltMass = columns.basaltMassKilograms[columnIndex];
                const double felsicMass = columns.felsicMassKilograms[columnIndex];
                const double surfaceIronMass = columns.surfaceIronMassKilograms[columnIndex];
                const double crustMass = basaltMass + felsicMass + surfaceIronMass;
                const double felsicFraction = crustMass > 0.0 ? std::clamp(felsicMass / crustMass, 0.0, 1.0) : 0.0;
                const double ironFraction = crustMass > 0.0 ? std::clamp(surfaceIronMass / crustMass, 0.0, 1.0) : 0.0;
                const double basaltFraction = std::max(0.0, 1.0 - felsicFraction - ironFraction);
                const double cellArea = grid.cellAreasSquareMeters[columnIndex];
                const double waterDepthMeters =
                    cellArea > 0.0 ? (columns.waterMassKilograms[columnIndex] /
                                      (cellArea * planetColumns::referenceWaterDensityKilogramsPerCubicMeter))
                                   : 0.0;
                const double vegetationCarbonMass = columns.vegetationCarbonMassKilograms[columnIndex];
                const double vegetationCarbonDensity = cellArea > 0.0 ? (vegetationCarbonMass / cellArea) : 0.0;
                const auto vegetationTraits = columnBiosphere::evaluateColumnVegetationTraits(vegetationCarbonDensity);
                const double bareAlbedo = columnHydrosphere::computeColumnSurfaceBondAlbedo(
                    basaltFraction, felsicFraction, ironFraction, waterDepthMeters,
                    columns.surfaceIceFraction[columnIndex], columns.surfaceTemperatureKelvin[columnIndex], 0.0,
                    vegetationCarbonDensity);
                // Planetary Bond albedo weights each surface element by incident annual-mean solar insolation.
                const double insolationFactor = columns.parameters.uniformInsolationControl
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
                // Continental silicate weathering scales with emerged felsic crust fraction (>= 3..12 km felsic).
                const double landWeight =
                    math::evaluateSmoothStep(3000.0, 12000.0, columns.felsicThicknessMeters[columnIndex]);
                const double bioticActivity =
                    0.5 * (vegetationTraits.rootCohesionFraction + vegetationTraits.canopyCoverFraction);

                accumulateSurfaceTotals(
                    chunkAccumulator,
                    SurfaceTotalsSample{
                        .solidAngle = solidAngle,
                        .area = grid.cellAreasSquareMeters[columnIndex],
                        .mantleMass = columns.mantleMassKilograms[columnIndex],
                        .mantleEnergy = columns.mantleInternalEnergyJoules[columnIndex],
                        .basaltMass = basaltMass,
                        .spatialWaterMass = columns.waterMassKilograms[columnIndex] > 0.0
                                                ? columns.waterMassKilograms[columnIndex]
                                                : std::max(0.0, columns.surfaceIceMassKilograms[columnIndex]),
                        .crustalPoreFluidMass = columns.crustalPoreFluidMassKilograms[columnIndex],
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
                    });
            }
            chunkTotals[chunkIndex] = combineSurfaceTotals(chunkAccumulator);
        });

    SurfaceTotalsAccumulator globalAccumulator{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        accumulateSurfaceTotals(globalAccumulator, chunkTotals[chunkIndex]);
    }
    const SurfaceTotalsSample globalTotals = combineSurfaceTotals(globalAccumulator);

    GlobalColumnSurfaceSummary summary{};
    summary.totalSolidAngle = std::max(globalTotals.solidAngle, 1.0e-12);
    summary.totalSurfaceAreaSquareMeters = std::max(globalTotals.area, 1.0);
    summary.totalMantleMassKilograms = globalTotals.mantleMass;
    summary.totalMantleEnergyJoules = globalTotals.mantleEnergy;
    summary.totalBasaltMassKilograms = globalTotals.basaltMass;
    summary.totalSpatialSurfaceWaterMassKilograms = globalTotals.spatialWaterMass;
    summary.totalCrustalPoreFluidMassKilograms = globalTotals.crustalPoreFluidMass;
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
    if (atmosphereActive && !columns.parameters.uniformInsolationControl && hasCondensedSurfaceWater) {
        const auto latitudeFactors = columnThermal::detail::acquireNormalizedLatitudeInsolationFactors(grid);
        thread_local std::vector<double> terrestrialSnowCoverFraction;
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
