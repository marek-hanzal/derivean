#include "column-erosion/fn/EvolveColumnSedimentDiagenesis.hpp"

#include "column-erosion/constant/RockCycleLithologyConstants.hpp"
#include "column-hydrosphere/schema/HydrosphereErosionClimateContext.hpp"
#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyExcavation.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyThermalAndDiagenesis.hpp"
#include "column-stratigraphy/fn/HorizonPhysicalProperties.hpp"
#include "math/fn/Smoothstep.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"

#include <algorithm>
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
    const auto& grid = *columns.grid;
    const std::size_t cellCount = columns.columnCount();
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<std::uint8_t> chunkMutatedBuffer(chunkCount, 0U);
    planetColumns::DeterministicChunkBuffer<double> chunkRunoffSeepageBuffer(chunkCount, 0.0);
    std::uint8_t* chunkMutatedPointer = chunkMutatedBuffer.data();
    double* chunkRunoffPointer = chunkRunoffSeepageBuffer.data();
    const double submergedEvaporiteRetention =
        dissolveSubmergedEvaporites ? std::exp(-std::min(durationSeconds / evaporiteDissolutionTimescaleSeconds, 80.0))
                                    : 1.0;
    const double gravity = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.1);
    const bool hasActiveAtmosphere =
        columns.parameters.enableAtmosphere && columns.atmosphere.surfacePressurePascals > 0.0;
    const bool hasLocalClimateContext = hasActiveAtmosphere && climateContext != nullptr && climateContext->valid;

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            std::uint8_t localMutated = 0U;
            world::CompensatedSum localRunoff{};
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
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
                        const double liberatedFluid =
                            columnStratigraphy::removeExplicitConstituentsTopDownFromColumnStratigraphy(
                                columns.stratigraphy, index, 0.0, 0.0, 0.0, 0.0, 0.0, removedPerArea, 0.0, false);
                        if (liberatedFluid > 0.0) {
                            const double runoff = planetColumns::returnLiberatedPoreFluidToColumnOrAtmosphereRunoff(
                                columns, index, liberatedFluid * cellArea);
                            if (runoff > 0.0) {
                                world::accumulate(localRunoff, runoff);
                            }
                        }
                        stratigraphyMutated = true;
                    }
                }

                // Local subaerial hydrologic volcanic edifice topographic decay (Karatson et al. 1999).
                if (hasLocalClimateContext && index < climateContext->grossPrecipitationMetersPerSecond.size() &&
                    (columns.felsicVolcanicEdificeThicknessMeters[index] > 0.0 ||
                     columns.maficVolcanicEdificeThicknessMeters[index] > 0.0)) {
                    const double cellWaterDepthMeters =
                        std::max(0.0, columns.waterMassKilograms[index]) /
                        (cellArea * planetColumns::referenceWaterDensityKilogramsPerCubicMeter);
                    const double subaerialFactor =
                        1.0 - math::evaluateSmoothStep(0.0, volcanicEdificeSubaerialSubmergenceDepthMeters,
                                                       cellWaterDepthMeters);
                    const double liquidClimateFactor = math::evaluateSmoothStep(
                        volcanicEdificeLiquidClimateLowerTemperatureKelvin,
                        volcanicEdificeLiquidClimateUpperTemperatureKelvin, columns.surfaceTemperatureKelvin[index]);
                    const double rawPrecipitation = climateContext->grossPrecipitationMetersPerSecond[index];
                    const double localPrecipitation =
                        std::isfinite(rawPrecipitation) ? std::max(0.0, rawPrecipitation) : 0.0;
                    const double localHydrologicIntensity =
                        std::clamp(localPrecipitation / volcanicEdificeReferencePrecipitationMetersPerSecond, 0.0,
                                   volcanicEdificeMaximumHydrologicIntensityFactor) *
                        liquidClimateFactor * subaerialFactor;
                    if (localHydrologicIntensity > 0.0) {
                        const double effectiveDurationSeconds = localHydrologicIntensity * durationSeconds;
                        if (columns.felsicVolcanicEdificeThicknessMeters[index] > 0.0) {
                            const double decayedFelsic =
                                columns.felsicVolcanicEdificeThicknessMeters[index] *
                                std::exp(-std::min(effectiveDurationSeconds /
                                                       felsicVolcanicEdificeTopographicDecayTimescaleSeconds,
                                                   60.0));
                            columns.felsicVolcanicEdificeThicknessMeters[index] =
                                decayedFelsic >= volcanicEdificeTopographicDecayZeroSnapMeters ? decayedFelsic : 0.0;
                        }
                        if (columns.maficVolcanicEdificeThicknessMeters[index] > 0.0) {
                            const double decayedMafic =
                                columns.maficVolcanicEdificeThicknessMeters[index] *
                                std::exp(-std::min(effectiveDurationSeconds /
                                                       maficVolcanicEdificeTopographicDecayTimescaleSeconds,
                                                   60.0));
                            columns.maficVolcanicEdificeThicknessMeters[index] =
                                decayedMafic >= volcanicEdificeTopographicDecayZeroSnapMeters ? decayedMafic : 0.0;
                        }
                    }
                }

                const double surfaceTemperatureKelvin = columns.surfaceTemperatureKelvin[index];
                const double surfaceAccessibleLiquidFraction = planetColumns::computeSurfaceAccessibleCrustMeltFraction(
                    surfaceTemperatureKelvin, columns.surfaceLiquidFraction[index],
                    columns.lithosphereThicknessMeters[index]);

                // Layered burial compaction dewatering (Sclater & Christie 1980), reactive cementation (Walderhaug
                // 1996; Steefel & Lasaga 1994), and greenschist metamorphic recrystallization across all horizons.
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
                    columns.evaporiteThicknessMeters[index] > 0.0 || columns.crustalPoreFluidMassKilograms[index] > 0.0;
                if (hasAnySedimentOrPoreFluid) {
                    const auto diagenesisOutput = columnStratigraphy::evolveSingleColumnStratigraphyDiagenesis(
                        columns.stratigraphy, index, surfaceTemperatureKelvin, columns.crustTemperatureKelvin[index],
                        surfaceAccessibleLiquidFraction, columns.basalHeatFluxWattsPerSquareMeter[index], gravity,
                        durationSeconds, columns.mantleTemperatureKelvin[index],
                        columns.lithosphereThicknessMeters[index]);
                    if (diagenesisOutput.expelledPoreFluidMassPerAreaKilogramsPerSquareMeter > 0.0) {
                        const double runoff = planetColumns::returnLiberatedPoreFluidToColumnOrAtmosphereRunoff(
                            columns, index,
                            diagenesisOutput.expelledPoreFluidMassPerAreaKilogramsPerSquareMeter * cellArea);
                        if (runoff > 0.0) {
                            world::accumulate(localRunoff, runoff);
                        }
                    }
                    stratigraphyMutated = true;
                }

                // Surface thermal/magmatic reset of surficial overlays (soil, biogenic reefs, evaporites, edifices,
                // glacial relief) and molten-crust clastic resetting.
                const double surfaceMetamorphicIntensity =
                    surfaceTemperatureKelvin > metamorphicRecrystallizationLowerTemperatureKelvin
                        ? math::evaluateSmoothStep(metamorphicRecrystallizationLowerTemperatureKelvin,
                                                   metamorphicRecrystallizationUpperTemperatureKelvin,
                                                   surfaceTemperatureKelvin)
                        : 0.0;
                const double magmaticIntensity =
                    surfaceAccessibleLiquidFraction > magmaticLithologyResetLiquidFractionLowerThreshold
                        ? math::evaluateSmoothStep(magmaticLithologyResetLiquidFractionLowerThreshold,
                                                   magmaticLithologyResetLiquidFractionUpperThreshold,
                                                   surfaceAccessibleLiquidFraction)
                        : 0.0;
                const double surfaceResetRatePerSecond =
                    (surfaceMetamorphicIntensity / metamorphicRecrystallizationTimescaleSeconds) +
                    (magmaticIntensity / magmaticLithologyResetTimescaleSeconds);
                if (surfaceResetRatePerSecond > 0.0) {
                    const double surfaceRetention =
                        std::exp(-std::min(surfaceResetRatePerSecond * durationSeconds, 80.0));
                    auto attenuateAndSnap = [](double& field, double retention) noexcept {
                        const double updated = field * retention;
                        field = updated > 1.0e-12 ? updated : 0.0;
                    };
                    attenuateAndSnap(columns.soilRegolithMassKilograms[index], surfaceRetention);
                    attenuateAndSnap(columns.biogenicCarbonateCarbonDioxideMassKilograms[index], surfaceRetention);
                    attenuateAndSnap(columns.maficVolcanicEdificeThicknessMeters[index], surfaceRetention);
                    attenuateAndSnap(columns.felsicVolcanicEdificeThicknessMeters[index], surfaceRetention);
                    attenuateAndSnap(columns.glacialErosionDepthMeters[index], surfaceRetention);

                    const std::uint32_t activeCount =
                        std::min(static_cast<std::uint32_t>(columns.stratigraphy.activeUnitCount[index]),
                                 static_cast<std::uint32_t>(columns.stratigraphy.layers.size()));
                    for (std::uint32_t unitIndex = 0U; unitIndex < activeCount; ++unitIndex) {
                        auto unit =
                            columnStratigraphy::readStratigraphicHorizonUnit(columns.stratigraphy, index, unitIndex);
                        unit.evaporiteMassPerAreaKilogramsPerSquareMeter *= surfaceRetention;
                        if (unit.evaporiteMassPerAreaKilogramsPerSquareMeter <= 1.0e-12) {
                            unit.evaporiteMassPerAreaKilogramsPerSquareMeter = 0.0;
                        }
                        if (magmaticIntensity > 0.0) {
                            unit.coarseClasticMassPerAreaKilogramsPerSquareMeter *= surfaceRetention;
                            unit.fineClasticMassPerAreaKilogramsPerSquareMeter *= surfaceRetention;
                            unit.porosityFraction = static_cast<float>(unit.porosityFraction * surfaceRetention);
                            unit.cementationFraction =
                                static_cast<float>(1.0 - (1.0 - unit.cementationFraction) * surfaceRetention);
                            const auto properties = columnStratigraphy::evaluateHorizonPhysicalProperties(unit);
                            if (unit.poreFluidMassPerAreaKilogramsPerSquareMeter >
                                properties.poreFluidCapacityPerAreaKilogramsPerSquareMeter) {
                                const double expelled = unit.poreFluidMassPerAreaKilogramsPerSquareMeter -
                                                        properties.poreFluidCapacityPerAreaKilogramsPerSquareMeter;
                                unit.poreFluidMassPerAreaKilogramsPerSquareMeter =
                                    properties.poreFluidCapacityPerAreaKilogramsPerSquareMeter;
                                const double runoff = planetColumns::returnLiberatedPoreFluidToColumnOrAtmosphereRunoff(
                                    columns, index, expelled * cellArea);
                                if (runoff > 0.0) {
                                    world::accumulate(localRunoff, runoff);
                                }
                            }
                        }
                        columnStratigraphy::writeStratigraphicHorizonUnit(columns.stratigraphy, index, unitIndex, unit);
                    }
                    columnStratigraphy::compactEmptyStratigraphicHorizons(columns.stratigraphy, index);
                    stratigraphyMutated = true;
                }

                if (stratigraphyMutated) {
                    planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(columns, index);
                    localMutated = 1U;
                }
            }
            chunkMutatedPointer[chunkIndex] = localMutated;
            chunkRunoffPointer[chunkIndex] = world::combined(localRunoff);
        });
    const double totalRunoffSeepage = planetColumns::sumDeterministicChunkTotals(chunkRunoffSeepageBuffer.span());
    if (totalRunoffSeepage > 0.0) {
        columns.atmosphere.condensedSurfaceWaterMassKilograms += totalRunoffSeepage;
    }
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        if (chunkMutatedPointer[chunkIndex] != 0U) {
            return true;
        }
    }
    return false;
}

} // namespace derivean::simulation::columnErosion
