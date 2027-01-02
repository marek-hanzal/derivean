#include "column-erosion/fn/EvolveColumnSedimentDiagenesis.hpp"

#include "atmosphere-state/constant/AtmosphereConstants.hpp"
#include "column-erosion/constant/RockCycleLithologyConstants.hpp"
#include "column-erosion/fn/ApplySurfaceLithologyThermalReset.hpp"
#include "column-erosion/fn/ColumnSedimentDiagenesisHelpers.hpp"
#include "column-hydrosphere/schema/HydrosphereErosionClimateContext.hpp"
#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyExcavation.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyThermalAndDiagenesis.hpp"
#include "math/fn/Smoothstep.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/ColumnMechanicalEnergy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/SurfaceSoluteExchangeHelpers.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnErosion {

bool evolveColumnSedimentDiagenesis(planetColumns::PlanetColumns& columns, double durationSeconds,
                                    bool dissolveSubmergedEvaporites, core::WorkQueue* workQueue,
                                    const columnHydrosphere::HydrosphereErosionClimateContext* climateContext) {
    if (!columns.grid || columns.columnCount() == 0U || !(durationSeconds > 0.0)) {
        return false;
    }
    planetColumns::ColumnMechanicalEnergyCapture mechanicalCapture(columns, workQueue);
    const auto& grid = *columns.grid;
    const std::size_t cellCount = columns.columnCount();
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<std::uint8_t> chunkMutatedBuffer(chunkCount, 0U);
    planetColumns::DeterministicChunkBuffer<planetColumns::SurfaceFluidAndSoluteExchange> chunkSurfaceExchangeBuffer(
        chunkCount);
    planetColumns::DeterministicChunkBuffer<double> chunkPrecipitatedCarbonateBuffer(chunkCount, 0.0);
    planetColumns::DeterministicChunkBuffer<double> chunkDeltaVolatileEnergyBuffer(chunkCount, 0.0);
    std::uint8_t* chunkMutatedPointer = chunkMutatedBuffer.data();
    auto* chunkExchangePointer = chunkSurfaceExchangeBuffer.data();
    double* chunkPrecipCarbonatePointer = chunkPrecipitatedCarbonateBuffer.data();
    double* chunkEnergyPointer = chunkDeltaVolatileEnergyBuffer.data();

    const double submergedEvaporiteRetention =
        dissolveSubmergedEvaporites ? std::exp(-std::min(durationSeconds / evaporiteDissolutionTimescaleSeconds, 80.0))
                                    : 1.0;
    const double compactionRelaxation =
        -std::expm1(-durationSeconds / columnStratigraphy::compactionMechanicalRelaxationTimescaleSeconds);
    const double gravity = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.1);
    const bool hasActiveAtmosphere =
        columns.parameters.enableAtmosphere && columns.atmosphere.surfacePressurePascals > 0.0;
    const bool hasLocalClimateContext = hasActiveAtmosphere && climateContext != nullptr && climateContext->valid;
    const auto sharedDerivedOutputs = planetColumns::buildStratigraphyDerivedOutputBuffers(columns);

    // Safe per-kg silica enthalpy transfer bound when pore SiO2(aq) precipitates into solid felsic crust.
    const double totalPoreFluidUpperBound =
        std::max(1.0, columns.atmosphere.condensedSurfaceWaterMassKilograms + 1.0e22);
    const double maxSilicaSoluteBound =
        totalPoreFluidUpperBound *
        columnStratigraphy::aqueousPoreSoluteTable[columnStratigraphy::silicaAndIronAqueousSoluteIndex]
            .maximumPhysicalSolutionMassFraction;
    const double safeSilicaCementEnthalpyPerKilogram =
        (columns.parameters.enableAtmosphere && columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules > 0.0)
            ? std::min(atmosphereState::dissolvedSilicaSpecificHeatJoulesPerKilogramKelvin * 300.0,
                       (0.25 * columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules) / maxSilicaSoluteBound)
            : 0.0;

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            std::uint8_t localMutated = 0U;
            planetColumns::CompensatedSurfaceFluidAndSoluteExchange localExchange{};
            world::CompensatedSum localPrecipitatedCarbonate{};
            world::CompensatedSum localDeltaVolatileEnergy{};
            constexpr std::size_t tileColumnCount = 64U;
            for (std::size_t blockBegin = beginIndex; blockBegin < endIndex; blockBegin += tileColumnCount) {
                const std::size_t blockEnd = std::min(blockBegin + tileColumnCount, endIndex);
                std::uint64_t mutatedMask = 0ULL;
                std::uint64_t silicaCementedMask = 0ULL;
                for (std::size_t index = blockBegin; index < blockEnd; ++index) {
                    const double cellArea = std::max(grid.cellAreasSquareMeters[index], 1.0);
                    bool stratigraphyMutated = false;

                    if (dissolveSubmergedEvaporites && columns.waterMassKilograms[index] > 0.0 &&
                        columns.evaporiteThicknessMeters[index] > 0.0) {
                        const double currentThickness = columns.evaporiteThicknessMeters[index];
                        const double targetThickness = (currentThickness * submergedEvaporiteRetention) > 1.0e-9
                                                           ? (currentThickness * submergedEvaporiteRetention)
                                                           : 0.0;
                        const double removedPerArea = std::max(0.0, currentThickness - targetThickness) *
                                                      columnStratigraphy::evaporiteGrainDensityKilogramsPerCubicMeter;
                        if (removedPerArea > 0.0) {
                            const auto removal =
                                columnStratigraphy::removeExplicitConstituentsTopDownFromColumnStratigraphy(
                                    columns.stratigraphy, index, 0.0, 0.0, 0.0, 0.0, 0.0, removedPerArea, 0.0, false);
                            const double runoff =
                                removal.liberatedPoreFluidMassPerAreaKilogramsPerSquareMeter > 0.0
                                    ? planetColumns::returnLiberatedPoreFluidToColumnOrAtmosphereRunoff(
                                          columns, index,
                                          removal.liberatedPoreFluidMassPerAreaKilogramsPerSquareMeter * cellArea)
                                    : 0.0;
                            localExchange.accumulate(planetColumns::SurfaceFluidAndSoluteExchange{
                                .surfaceRunoffWaterMassKilograms = runoff,
                                .dissolvedCarbonateSoluteMassKilograms =
                                    removal.liberatedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter * cellArea,
                                .dissolvedSilicaSoluteMassKilograms =
                                    removal.liberatedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter * cellArea,
                                .dissolvedHaliteSaltMassKilograms =
                                    (removal.removedEvaporiteMassPerAreaKilogramsPerSquareMeter +
                                     removal.liberatedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter) *
                                    cellArea,
                            });
                            stratigraphyMutated = true;
                        }
                    }

                    if (hasLocalClimateContext) {
                        detail::decayColumnVolcanicEdificesHydrologically(columns, index, cellArea, durationSeconds,
                                                                          *climateContext);
                    }

                    const double surfaceTemperatureKelvin = columns.surfaceTemperatureKelvin[index];
                    const double surfaceAccessibleLiquidFraction =
                        planetColumns::computeSurfaceAccessibleCrustMeltFraction(
                            surfaceTemperatureKelvin, columns.surfaceLiquidFraction[index],
                            columns.lithosphereThicknessMeters[index]);

                    bool hasAnyPorousHorizon = false;
                    const std::uint32_t diagenesisActiveCount =
                        std::min(static_cast<std::uint32_t>(columns.stratigraphy.activeUnitCount[index]),
                                 static_cast<std::uint32_t>(columns.stratigraphy.layers.size()));
                    for (std::uint32_t unitIndex = 0U; unitIndex < diagenesisActiveCount; ++unitIndex) {
                        if (columns.stratigraphy.layers[unitIndex].porosityFraction[index] > 0.0F) {
                            hasAnyPorousHorizon = true;
                            break;
                        }
                    }
                    const bool hasAnySedimentOrPoreFluid =
                        hasAnyPorousHorizon || columns.coarseSiliciclasticMassKilograms[index] > 0.0 ||
                        columns.fineSiliciclasticMassKilograms[index] > 0.0 ||
                        columns.crustCarbonateCarbonDioxideMassKilograms[index] > 0.0 ||
                        columns.evaporiteThicknessMeters[index] > 0.0 ||
                        columns.crustalPoreFluidMassKilograms[index] > 0.0;
                    if (hasAnySedimentOrPoreFluid) {
                        const auto diagenesisOutput = columnStratigraphy::evolveSingleColumnStratigraphyDiagenesis(
                            columns.stratigraphy, index, surfaceTemperatureKelvin,
                            columns.crustTemperatureKelvin[index], surfaceAccessibleLiquidFraction,
                            columns.basalHeatFluxWattsPerSquareMeter[index], gravity, durationSeconds,
                            columns.mantleTemperatureKelvin[index], columns.lithosphereThicknessMeters[index],
                            compactionRelaxation);
                        const double runoff =
                            diagenesisOutput.expelledPoreFluidMassPerAreaKilogramsPerSquareMeter > 0.0
                                ? planetColumns::returnLiberatedPoreFluidToColumnOrAtmosphereRunoff(
                                      columns, index,
                                      diagenesisOutput.expelledPoreFluidMassPerAreaKilogramsPerSquareMeter * cellArea)
                                : 0.0;
                        localExchange.accumulate(planetColumns::SurfaceFluidAndSoluteExchange{
                            .surfaceRunoffWaterMassKilograms = runoff,
                            .dissolvedCarbonateSoluteMassKilograms =
                                diagenesisOutput.expelledCarbonateSoluteMassPerAreaKilogramsPerSquareMeter * cellArea,
                            .dissolvedSilicaSoluteMassKilograms =
                                diagenesisOutput.expelledSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter *
                                cellArea,
                            .dissolvedHaliteSaltMassKilograms =
                                diagenesisOutput.expelledHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter * cellArea,
                        });
                        if (diagenesisOutput.precipitatedCarbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter >
                            0.0) {
                            world::accumulate(
                                localPrecipitatedCarbonate,
                                diagenesisOutput.precipitatedCarbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter *
                                    cellArea);
                        }
                        if (diagenesisOutput.precipitatedSilicaMassPerAreaKilogramsPerSquareMeter > 0.0) {
                            const double silicaMass =
                                diagenesisOutput.precipitatedSilicaMassPerAreaKilogramsPerSquareMeter * cellArea;
                            const double cementEnergy = silicaMass * safeSilicaCementEnthalpyPerKilogram;
                            columns.crustInternalEnergyJoules[index] += cementEnergy;
                            if (cementEnergy > 0.0) {
                                world::accumulate(localDeltaVolatileEnergy, -cementEnergy);
                            }
                            silicaCementedMask |= (1ULL << (index - blockBegin));
                        }
                        if (diagenesisOutput.anyHorizonMutated) {
                            stratigraphyMutated = true;
                        }
                    }

                    if (detail::applySurfaceThermalAndMagmaticLithologyReset(
                            columns, index, cellArea, surfaceTemperatureKelvin, surfaceAccessibleLiquidFraction,
                            durationSeconds, localExchange)) {
                        stratigraphyMutated = true;
                    }

                    if (stratigraphyMutated) {
                        mutatedMask |= (1ULL << (index - blockBegin));
                        localMutated = 1U;
                    }
                }
                planetColumns::refreshMutatedColumnStratigraphyMaskInBlock(columns.stratigraphy, blockBegin,
                                                                           mutatedMask, sharedDerivedOutputs);
                while (silicaCementedMask != 0ULL) {
                    const unsigned int offset = static_cast<unsigned int>(std::countr_zero(silicaCementedMask));
                    detail::refreshCrustTemperatureAfterSilicaCementation(columns, blockBegin + offset);
                    silicaCementedMask &= (silicaCementedMask - 1ULL);
                }
            }
            chunkMutatedPointer[chunkIndex] = localMutated;
            chunkExchangePointer[chunkIndex] = localExchange.combined();
            chunkPrecipCarbonatePointer[chunkIndex] = world::combined(localPrecipitatedCarbonate);
            chunkEnergyPointer[chunkIndex] = world::combined(localDeltaVolatileEnergy);
        });

    planetColumns::commitSurfaceFluidAndSoluteExchangeToAtmosphere(
        columns, planetColumns::sumDeterministicSurfaceExchangeChunks(chunkSurfaceExchangeBuffer.span()));
    const double totalPrecipitatedCarbonate =
        planetColumns::sumDeterministicChunkTotals(chunkPrecipitatedCarbonateBuffer.span());
    if (totalPrecipitatedCarbonate > 0.0) {
        columns.atmosphere.crustCarbonateCarbonDioxideMassKilograms += totalPrecipitatedCarbonate;
    }
    const double totalDeltaEnergy = planetColumns::sumDeterministicChunkTotals(chunkDeltaVolatileEnergyBuffer.span());
    if (totalDeltaEnergy != 0.0) {
        columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules =
            std::max(0.0, columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules + totalDeltaEnergy);
    }
    planetColumns::reconcileColumnMechanicalEnergy(columns, mechanicalCapture, workQueue);
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        if (chunkMutatedPointer[chunkIndex] != 0U) {
            return true;
        }
    }
    return false;
}

} // namespace derivean::simulation::columnErosion
