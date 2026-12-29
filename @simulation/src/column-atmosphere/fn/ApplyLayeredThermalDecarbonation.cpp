#include "column-atmosphere/fn/EvolveColumnAtmosphereInternal.hpp"

#include "column-atmosphere/fn/TransferUreyCarbonateCation.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyThermalAndDiagenesis.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/SurfaceSoluteExchangeHelpers.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnAtmosphere::detail {

void applyLayeredThermalDecarbonationAndDehydration(planetColumns::PlanetColumns& columns,
                                                    GlobalColumnSurfaceSummary& workingSurface, double durationSeconds,
                                                    double gravityMetersPerSecondSquared,
                                                    AtmosphereOutgassingStepResult& outgassingResult,
                                                    ColumnAtmosphereStepSummary& summary, core::WorkQueue* workQueue) {
    auto& atmosphere = columns.atmosphere;
    if (!(atmosphere.crustCarbonateCarbonDioxideMassKilograms > 0.0) &&
        !(workingSurface.totalCrustalPoreFluidMassKilograms > 0.0)) {
        return;
    }
    if (!columns.grid || columns.columnCount() == 0U) {
        return;
    }

    const std::uint32_t cellCount = columns.columnCount();
    const auto& grid = *columns.grid;
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    const double safeEnthalpyPerKilogramCaO = computeSafeCationReturnEnthalpyPerKilogram(
        columns, atmosphere.crustCarbonateCarbonDioxideMassKilograms, workingSurface.meanSurfaceTemperatureKelvin);

    planetColumns::DeterministicChunkBuffer<double> chunkDecarbonatedBuffer(chunkCount, 0.0);
    planetColumns::DeterministicChunkBuffer<double> chunkDeltaVolatileEnergyBuffer(chunkCount, 0.0);
    planetColumns::DeterministicChunkBuffer<planetColumns::SurfaceFluidAndSoluteExchange> chunkSurfaceExchangeBuffer(
        chunkCount);
    double* chunkDecarbonatedPointer = chunkDecarbonatedBuffer.data();
    double* chunkEnergyPointer = chunkDeltaVolatileEnergyBuffer.data();
    auto* chunkExchangePointer = chunkSurfaceExchangeBuffer.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localDecarbonated{};
            world::CompensatedSum localDeltaEnergy{};
            planetColumns::CompensatedSurfaceFluidAndSoluteExchange localExchange{};
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                if (!(columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex] > 0.0) &&
                    !(columns.crustalPoreFluidMassKilograms[columnIndex] > 0.0)) {
                    continue;
                }
                const double surfaceAccessibleLiquidFraction = planetColumns::computeSurfaceAccessibleCrustMeltFraction(
                    columns.surfaceTemperatureKelvin[columnIndex], columns.surfaceLiquidFraction[columnIndex],
                    columns.lithosphereThicknessMeters[columnIndex]);
                const auto result = columnStratigraphy::evolveSingleColumnLayeredDecarbonationAndDehydration(
                    columns.stratigraphy, columnIndex, columns.surfaceTemperatureKelvin[columnIndex],
                    columns.crustTemperatureKelvin[columnIndex], surfaceAccessibleLiquidFraction,
                    columns.basalHeatFluxWattsPerSquareMeter[columnIndex], gravityMetersPerSecondSquared,
                    durationSeconds, columns.mantleTemperatureKelvin[columnIndex],
                    columns.lithosphereThicknessMeters[columnIndex]);
                const bool anyReleased = result.decarbonatedCarbonDioxideMassPerAreaKilogramsPerSquareMeter > 0.0 ||
                                         result.dehydratedPoreFluidMassPerAreaKilogramsPerSquareMeter > 0.0 ||
                                         result.dehydratedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter > 0.0 ||
                                         result.dehydratedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter > 0.0 ||
                                         result.dehydratedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter > 0.0;
                if (!anyReleased) {
                    continue;
                }
                const double cellArea = std::max(grid.cellAreasSquareMeters[columnIndex], 1.0);
                const double previousCarbonate = columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex];
                const double decarbonatedCarbonDioxide =
                    result.decarbonatedCarbonDioxideMassPerAreaKilogramsPerSquareMeter * cellArea;
                if (decarbonatedCarbonDioxide > 0.0) {
                    const double deltaEnergy = creditUreyCarbonateCationToColumnSilicate(
                        columns, columnIndex, cellArea, decarbonatedCarbonDioxide, false, safeEnthalpyPerKilogramCaO,
                        true);
                    if (deltaEnergy != 0.0) {
                        world::accumulate(localDeltaEnergy, deltaEnergy);
                    }
                    world::accumulate(localDecarbonated, decarbonatedCarbonDioxide);
                }
                planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(columns, columnIndex);
                if (decarbonatedCarbonDioxide > 0.0) {
                    refreshColumnCrustThermalStateAfterCationTransfer(columns, columnIndex);
                }
                if (previousCarbonate > 0.0) {
                    const double retentionScale = std::clamp(
                        columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex] / previousCarbonate, 0.0, 1.0);
                    columns.biogenicCarbonateCarbonDioxideMassKilograms[columnIndex] =
                        std::min(columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex],
                                 columns.biogenicCarbonateCarbonDioxideMassKilograms[columnIndex] * retentionScale);
                }
                localExchange.accumulate(planetColumns::SurfaceFluidAndSoluteExchange{
                    .surfaceRunoffWaterMassKilograms =
                        result.dehydratedPoreFluidMassPerAreaKilogramsPerSquareMeter * cellArea,
                    .dissolvedCarbonateSoluteMassKilograms =
                        result.dehydratedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter * cellArea,
                    .dissolvedSilicaSoluteMassKilograms =
                        result.dehydratedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter * cellArea,
                    .dissolvedHaliteSaltMassKilograms =
                        result.dehydratedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter * cellArea,
                });
            }
            chunkDecarbonatedPointer[chunkIndex] = world::combined(localDecarbonated);
            chunkEnergyPointer[chunkIndex] = world::combined(localDeltaEnergy);
            chunkExchangePointer[chunkIndex] = localExchange.combined();
        });

    const double totalDeltaEnergy = planetColumns::sumDeterministicChunkTotals(chunkDeltaVolatileEnergyBuffer.span());
    if (totalDeltaEnergy != 0.0) {
        atmosphere.volatileAndAtmosphereInternalEnergyJoules =
            std::max(0.0, atmosphere.volatileAndAtmosphereInternalEnergyJoules + totalDeltaEnergy);
    }
    const double totalLocalDecarbonated = planetColumns::sumDeterministicChunkTotals(chunkDecarbonatedBuffer.span());
    if (totalLocalDecarbonated > 0.0) {
        const double actualDecarbonated =
            std::min(atmosphere.crustCarbonateCarbonDioxideMassKilograms, totalLocalDecarbonated);
        atmosphere.crustCarbonateCarbonDioxideMassKilograms =
            std::max(0.0, atmosphere.crustCarbonateCarbonDioxideMassKilograms - actualDecarbonated);
        outgassingResult.stepCarbonDioxideSupplyKilograms += actualDecarbonated;
        summary.thermallyDecarbonatedMassKilograms += actualDecarbonated;
        outgassingResult.alreadyAppliedSpatialThermalDecarbonationKilograms += actualDecarbonated;
    }
    const auto totalExchange = planetColumns::sumDeterministicSurfaceExchangeChunks(chunkSurfaceExchangeBuffer.span());
    planetColumns::commitSurfaceFluidAndSoluteExchangeToAtmosphere(columns, totalExchange);
    if (totalExchange.surfaceRunoffWaterMassKilograms > 0.0) {
        workingSurface.totalCrustalPoreFluidMassKilograms = std::max(
            0.0, workingSurface.totalCrustalPoreFluidMassKilograms - totalExchange.surfaceRunoffWaterMassKilograms);
    }
}

} // namespace derivean::simulation::columnAtmosphere::detail
