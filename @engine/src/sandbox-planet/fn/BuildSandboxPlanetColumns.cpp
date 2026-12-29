#include "sandbox-planet/fn/BuildSandboxPlanetColumns.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-impacts/fn/EvolveColumnImpacts.hpp"
#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-columns/fn/PlanetColumnInitialization.hpp"
#include "planet-columns/fn/SyncBiogenicCarbonateSubpartition.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "sandbox-planet/fn/EvaluateSandboxColumnTemplate.hpp"
#include "sandbox-planet/fn/InternalSandboxColumnPopulation.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <utility>

namespace derivean::engine::sandboxPlanet {

std::expected<simulation::planetColumns::PlanetColumns, std::string> buildSandboxPlanetColumns(
    const simulation::planetColumns::PlanetParameters& parameters, core::WorkQueue* workQueue,
    std::stop_token cancellation) {
    using namespace simulation::chronology;
    using namespace simulation::columnStratigraphy;
    using namespace simulation::planetColumns;

    if (auto valid = validatePlanetParameters(parameters); !valid) {
        return std::unexpected(std::move(valid.error()));
    }
    if (cancellation.stop_requested()) {
        return std::unexpected("Sandbox planet initialization cancelled");
    }

    auto allocated = allocateInitialPlanetColumns(parameters, 0.0, cancellation);
    if (!allocated) {
        return std::unexpected(std::move(allocated.error()));
    }

    PlanetColumns columns = std::move(allocated->columns);
    ensureStratigraphySlotCapacity(columns.stratigraphy, 2U);

    const std::uint32_t cellCount = columns.columnCount();
    const auto& grid = *columns.grid;
    const std::size_t chunkSize = chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = computeDeterministicChunkCount(cellCount, chunkSize);
    DeterministicChunkBuffer<detail::SandboxChunkAccumulators> chunkTotalsBuffer(chunkCount);
    detail::SandboxChunkAccumulators* chunkTotals = chunkTotalsBuffer.data();

    dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum solidAngleSum{};
            world::CompensatedSum surfaceTemperatureSum{};
            world::CompensatedSum mantleTemperatureSum{};
            world::CompensatedSum waterMassSum{};
            world::CompensatedSum iceMassSum{};
            world::CompensatedSum carbonateSum{};
            world::CompensatedSum vegetationSum{};
            world::CompensatedSum poreFluidSum{};
            world::CompensatedSum evaporiteSum{};

            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                const SandboxColumnTemplate columnTemplate =
                    evaluateSandboxColumnTemplateAtDirection(grid.cellDirections[columnIndex]);
                const double cellAreaSquareMeters = std::max(grid.cellAreasSquareMeters[columnIndex], 1.0);
                const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
                const double initialTotalSilicateMass = columns.mantleMassKilograms[columnIndex] +
                                                        columns.basaltMassKilograms[columnIndex] +
                                                        columns.felsicMassKilograms[columnIndex];

                detail::writeColumnStratigraphyFromTemplate(columns, columnIndex, columnTemplate);
                columns.crustTemperatureKelvin[columnIndex] = std::max(columnTemplate.crustTemperatureKelvin, 100.0);
                refreshColumnDerivedAggregatesFromStratigraphy(columns, columnIndex);

                const double basaltMass = columns.basaltMassKilograms[columnIndex];
                const double felsicMass = columns.felsicMassKilograms[columnIndex];
                const double totalCrustSilicateMass = basaltMass + felsicMass;
                columns.mantleMassKilograms[columnIndex] =
                    std::max(1.0e6, initialTotalSilicateMass - totalCrustSilicateMass);
                columns.mantleTemperatureKelvin[columnIndex] = std::max(columnTemplate.mantleTemperatureKelvin, 300.0);
                columns.mantleInternalEnergyJoules[columnIndex] =
                    columns.mantleMassKilograms[columnIndex] *
                    mantleSpecificEnthalpyJoulesPerKilogram(columns.mantleTemperatureKelvin[columnIndex]);

                const double totalCrustMass = totalCrustSilicateMass + columns.surfaceIronMassKilograms[columnIndex];
                const double felsicMassFraction =
                    totalCrustMass > 0.0 ? std::clamp(felsicMass / totalCrustMass, 0.0, 1.0) : 0.0;
                const double ironMassFraction =
                    totalCrustMass > 0.0
                        ? std::clamp(columns.surfaceIronMassKilograms[columnIndex] / totalCrustMass, 0.0, 1.0)
                        : 0.0;
                columns.crustInternalEnergyJoules[columnIndex] =
                    totalCrustMass * crustSpecificEnthalpyJoulesPerKilogram(columns.crustTemperatureKelvin[columnIndex],
                                                                            felsicMassFraction, ironMassFraction);
                columns.surfaceLiquidFraction[columnIndex] = crustLiquidFractionFromTemperature(
                    columns.crustTemperatureKelvin[columnIndex], felsicMassFraction, ironMassFraction);
                columns.surfaceTemperatureKelvin[columnIndex] =
                    std::max(columnTemplate.surfaceTemperatureKelvin, 100.0);
                columns.surfaceHeatFluxWattsPerSquareMeter[columnIndex] =
                    columnTemplate.surfaceHeatFluxWattsPerSquareMeter;
                columns.basalHeatFluxWattsPerSquareMeter[columnIndex] = columnTemplate.basalHeatFluxWattsPerSquareMeter;

                double lithosphereMeters = columnTemplate.lithosphereThicknessMeters;
                double keelMeters = columnTemplate.cratonicKeelThicknessMeters;
                enforceColumnLithosphereKeelInvariant(lithosphereMeters, keelMeters,
                                                      columns.crustalTotalThicknessMeters[columnIndex]);
                columns.lithosphereThicknessMeters[columnIndex] = lithosphereMeters;
                columns.cratonicKeelThicknessMeters[columnIndex] = keelMeters;
                columns.crustAgeSeconds[columnIndex] =
                    std::max(0.0, columnTemplate.crustAgeGigayears) * 1.0e9 * secondsPerJulianYear;
                columns.elevationMeters[columnIndex] = columnTemplate.elevationMeters;
                columns.flexuralDeflectionMeters[columnIndex] = 0.0;

                const double waterDepth = std::max(0.0, columnTemplate.waterDepthMeters);
                const double waterMass =
                    waterDepth * referenceWaterDensityKilogramsPerCubicMeter * cellAreaSquareMeters;
                columns.waterMassKilograms[columnIndex] = waterMass;
                double surfaceIceMass =
                    std::max(0.0, columnTemplate.surfaceIceMassPerSquareMeter) * cellAreaSquareMeters;
                if (waterMass > 0.0) {
                    surfaceIceMass = std::min(surfaceIceMass, waterMass);
                }
                const double surfaceIceFraction =
                    surfaceIceMass > 0.0 ? std::clamp(columnTemplate.surfaceIceFraction, 1.0e-4, 1.0) : 0.0;
                columns.surfaceIceMassKilograms[columnIndex] = surfaceIceFraction > 0.0 ? surfaceIceMass : 0.0;
                columns.surfaceIceFraction[columnIndex] = surfaceIceFraction;

                const double maximumSoilMass =
                    std::max(0.0, totalCrustSilicateMass - columns.coarseSiliciclasticMassKilograms[columnIndex] -
                                      columns.fineSiliciclasticMassKilograms[columnIndex]);
                columns.soilRegolithMassKilograms[columnIndex] =
                    std::clamp(std::max(0.0, columnTemplate.soilThicknessMeters) *
                                   soilRegolithDensityKilogramsPerCubicMeter * cellAreaSquareMeters,
                               0.0, maximumSoilMass);
                columns.vegetationCarbonMassKilograms[columnIndex] =
                    std::max(0.0, columnTemplate.vegetationCarbonKilogramsPerSquareMeter) * cellAreaSquareMeters;
                columns.biogenicCarbonateCarbonDioxideMassKilograms[columnIndex] =
                    columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex] *
                    std::clamp(columnTemplate.biogenicCarbonateShareFraction, 0.0, 1.0);
                columns.glacialErosionDepthMeters[columnIndex] =
                    std::clamp(columnTemplate.glacialErosionDepthMeters, 0.0, maximumGlacialErosionDepthMeters);
                columns.maficVolcanicEdificeThicknessMeters[columnIndex] = std::clamp(
                    columnTemplate.maficVolcanicEdificeThicknessMeters, 0.0, maximumVolcanicEdificeThicknessMeters);
                columns.felsicVolcanicEdificeThicknessMeters[columnIndex] = std::clamp(
                    columnTemplate.felsicVolcanicEdificeThicknessMeters, 0.0, maximumVolcanicEdificeThicknessMeters);
                columns.brittleDamage[columnIndex] =
                    std::clamp(columnTemplate.brittleDamage, 0.0, maximumBrittleDamageValue);
                columns.lithosphereFabric[columnIndex] = std::clamp(columnTemplate.lithosphereFabric, -1.0, 1.0);
                columns.strainRatePerSecond[columnIndex] = std::max(0.0, columnTemplate.strainRatePerSecond);
                columns.plateVelocityEastMetersPerSecond[columnIndex] = columnTemplate.plateVelocityEastMetersPerSecond;
                columns.plateVelocityNorthMetersPerSecond[columnIndex] =
                    columnTemplate.plateVelocityNorthMetersPerSecond;
                columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[columnIndex] =
                    computeColumnFlexuralCrustMassPerAreaKilogramsPerSquareMeter(columns, columnIndex,
                                                                                 1.0 / cellAreaSquareMeters);
                columns.climatePotentialTemperatureWarmStartKelvin[columnIndex] =
                    static_cast<float>(columns.surfaceTemperatureKelvin[columnIndex]);
                columns.moisturePrecipitableWaterWarmStartKilogramsPerSquareMeter[columnIndex] = 22.0F;

                world::accumulate(solidAngleSum, solidAngle);
                world::accumulate(surfaceTemperatureSum, solidAngle * columns.surfaceTemperatureKelvin[columnIndex]);
                world::accumulate(mantleTemperatureSum, solidAngle * columns.mantleTemperatureKelvin[columnIndex]);
                world::accumulate(waterMassSum, waterMass);
                world::accumulate(iceMassSum, columns.surfaceIceMassKilograms[columnIndex]);
                world::accumulate(carbonateSum, columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex]);
                world::accumulate(vegetationSum, columns.vegetationCarbonMassKilograms[columnIndex]);
                world::accumulate(poreFluidSum, columns.crustalPoreFluidMassKilograms[columnIndex]);
                world::accumulate(evaporiteSum, columns.evaporiteThicknessMeters[columnIndex] *
                                                    evaporiteGrainDensityKilogramsPerCubicMeter * cellAreaSquareMeters);
            }
            chunkTotals[chunkIndex] = detail::SandboxChunkAccumulators{
                .solidAngle = world::combined(solidAngleSum),
                .weightedSurfaceTemperature = world::combined(surfaceTemperatureSum),
                .weightedMantleTemperature = world::combined(mantleTemperatureSum),
                .spatialWaterMass = world::combined(waterMassSum),
                .spatialIceMass = world::combined(iceMassSum),
                .spatialCarbonateCarbonDioxideMass = world::combined(carbonateSum),
                .spatialVegetationCarbonMass = world::combined(vegetationSum),
                .spatialPoreFluidMass = world::combined(poreFluidSum),
                .spatialEvaporiteMass = world::combined(evaporiteSum),
            };
        });

    detail::SandboxChunkAccumulators totals{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        totals.solidAngle += chunkTotals[chunkIndex].solidAngle;
        totals.weightedSurfaceTemperature += chunkTotals[chunkIndex].weightedSurfaceTemperature;
        totals.weightedMantleTemperature += chunkTotals[chunkIndex].weightedMantleTemperature;
        totals.spatialWaterMass += chunkTotals[chunkIndex].spatialWaterMass;
        totals.spatialIceMass += chunkTotals[chunkIndex].spatialIceMass;
        totals.spatialCarbonateCarbonDioxideMass += chunkTotals[chunkIndex].spatialCarbonateCarbonDioxideMass;
        totals.spatialVegetationCarbonMass += chunkTotals[chunkIndex].spatialVegetationCarbonMass;
        totals.spatialPoreFluidMass += chunkTotals[chunkIndex].spatialPoreFluidMass;
        totals.spatialEvaporiteMass += chunkTotals[chunkIndex].spatialEvaporiteMass;
    }

    detail::populateSandboxAtmosphere(columns, totals);
    simulation::columnImpacts::initializeColumnImpactCatalog(columns);
    if (auto valid = validatePlanetColumnsState(columns, workQueue); !valid) {
        return std::unexpected(std::move(valid.error()));
    }
    return columns;
}

} // namespace derivean::engine::sandboxPlanet
