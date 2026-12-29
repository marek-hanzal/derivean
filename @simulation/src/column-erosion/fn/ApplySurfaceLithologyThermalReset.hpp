#pragma once

#include "column-erosion/constant/RockCycleLithologyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyExcavation.hpp"
#include "column-stratigraphy/fn/HorizonPhysicalProperties.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/fn/SurfaceSoluteExchangeHelpers.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnErosion::detail {

// Surface thermal/magmatic reset of surficial overlays (soil, biogenic reefs, evaporites, edifices, glacial relief)
// and molten-crust clastic resetting. Conservatively returns all removed evaporite salt and expelled pore fluid &
// dissolved solutes via localExchange. Returns true if column stratigraphy was mutated.
[[nodiscard]] inline bool applySurfaceThermalAndMagmaticLithologyReset(
    planetColumns::PlanetColumns& columns, std::size_t index, double cellArea, double surfaceTemperatureKelvin,
    double surfaceAccessibleLiquidFraction, double durationSeconds,
    planetColumns::CompensatedSurfaceFluidAndSoluteExchange& localExchange) noexcept {
    const double surfaceMetamorphicIntensity =
        surfaceTemperatureKelvin > metamorphicRecrystallizationLowerTemperatureKelvin
            ? math::evaluateSmoothStep(metamorphicRecrystallizationLowerTemperatureKelvin,
                                       metamorphicRecrystallizationUpperTemperatureKelvin, surfaceTemperatureKelvin)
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
    if (!(surfaceResetRatePerSecond > 0.0)) {
        return false;
    }

    const double surfaceRetention = std::exp(-std::min(surfaceResetRatePerSecond * durationSeconds, 80.0));
    auto attenuateAndSnap = [](double& field, double retention) noexcept {
        const double updated = field * retention;
        field = updated > 1.0e-12 ? updated : 0.0;
    };
    attenuateAndSnap(columns.soilRegolithMassKilograms[index], surfaceRetention);
    attenuateAndSnap(columns.biogenicCarbonateCarbonDioxideMassKilograms[index], surfaceRetention);
    attenuateAndSnap(columns.maficVolcanicEdificeThicknessMeters[index], surfaceRetention);
    attenuateAndSnap(columns.felsicVolcanicEdificeThicknessMeters[index], surfaceRetention);
    attenuateAndSnap(columns.glacialErosionDepthMeters[index], surfaceRetention);

    const std::uint32_t activeCount = std::min(static_cast<std::uint32_t>(columns.stratigraphy.activeUnitCount[index]),
                                               static_cast<std::uint32_t>(columns.stratigraphy.layers.size()));
    for (std::uint32_t unitIndex = 0U; unitIndex < activeCount; ++unitIndex) {
        auto unit = columnStratigraphy::readStratigraphicHorizonUnit(columns.stratigraphy, index, unitIndex);
        if (unit.evaporiteMassPerAreaKilogramsPerSquareMeter > 0.0) {
            const double beforeEvaporite = unit.evaporiteMassPerAreaKilogramsPerSquareMeter;
            double afterEvaporite = beforeEvaporite * surfaceRetention;
            if (afterEvaporite <= 1.0e-12) {
                afterEvaporite = 0.0;
            }
            const double removedEvaporite = std::max(0.0, beforeEvaporite - afterEvaporite);
            unit.evaporiteMassPerAreaKilogramsPerSquareMeter = afterEvaporite;
            if (removedEvaporite > 0.0) {
                localExchange.accumulate(planetColumns::SurfaceFluidAndSoluteExchange{
                    .dissolvedHaliteSaltMassKilograms = removedEvaporite * cellArea,
                });
            }
        }
        if (magmaticIntensity > 0.0) {
            unit.coarseClasticMassPerAreaKilogramsPerSquareMeter *= surfaceRetention;
            unit.fineClasticMassPerAreaKilogramsPerSquareMeter *= surfaceRetention;
            unit.porosityFraction = static_cast<float>(unit.porosityFraction * surfaceRetention);
            unit.cementationFraction = static_cast<float>(1.0 - (1.0 - unit.cementationFraction) * surfaceRetention);
            const auto properties = columnStratigraphy::evaluateHorizonPhysicalProperties(unit);
            if (unit.poreFluidMassPerAreaKilogramsPerSquareMeter >
                properties.poreFluidCapacityPerAreaKilogramsPerSquareMeter) {
                const double beforeFluid = unit.poreFluidMassPerAreaKilogramsPerSquareMeter;
                const double retainedFluid = properties.poreFluidCapacityPerAreaKilogramsPerSquareMeter;
                const double expelled = beforeFluid - retainedFluid;
                const double soluteExpelFraction =
                    (retainedFluid > 0.0 && beforeFluid > 0.0) ? std::clamp(expelled / beforeFluid, 0.0, 1.0) : 1.0;
                const double expelledCarb =
                    unit.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter * soluteExpelFraction;
                const double expelledSil =
                    unit.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter * soluteExpelFraction;
                const double expelledSalt =
                    unit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter * soluteExpelFraction;
                unit.poreFluidMassPerAreaKilogramsPerSquareMeter = retainedFluid;
                unit.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter =
                    std::max(0.0, unit.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter - expelledCarb);
                unit.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter =
                    std::max(0.0, unit.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter - expelledSil);
                unit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter =
                    std::max(0.0, unit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter - expelledSalt);
                columnStratigraphy::syncStratigraphicUnitSoluteFractionsFromMasses(unit);
                const double runoff = planetColumns::returnLiberatedPoreFluidToColumnOrAtmosphereRunoff(
                    columns, index, expelled * cellArea);
                localExchange.accumulate(planetColumns::SurfaceFluidAndSoluteExchange{
                    .surfaceRunoffWaterMassKilograms = runoff,
                    .dissolvedCarbonateSoluteMassKilograms = expelledCarb * cellArea,
                    .dissolvedSilicaSoluteMassKilograms = expelledSil * cellArea,
                    .dissolvedHaliteSaltMassKilograms = expelledSalt * cellArea,
                });
            }
        }
        columnStratigraphy::writeStratigraphicHorizonUnit(columns.stratigraphy, index, unitIndex, unit);
    }
    columnStratigraphy::compactEmptyStratigraphicHorizons(columns.stratigraphy, index);
    return true;
}

} // namespace derivean::simulation::columnErosion::detail
