#pragma once

#include "column-biosphere/constant/ColumnBiosphereConstants.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "column-hydrosphere/fn/EvaluateColumnHydrologicDrainage.hpp"
#include "column-hydrosphere/schema/HydrosphereErosionClimateContext.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/HorizonPhysicalProperties.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnBiosphere::detail {

[[nodiscard]] inline double readTerrestrialColumnClimate(
    const columnHydrosphere::HydrosphereErosionClimateContext* climate, std::size_t index,
    double& grossPrecipitationOut, double& cryosphereFractionOut, bool& isSubBoilingOut) noexcept {
    grossPrecipitationOut = 0.0;
    cryosphereFractionOut = 0.0;
    isSubBoilingOut = false;
    if (climate == nullptr || !climate->valid || index >= climate->subBoilingMask.size()) {
        return columnHydrosphere::maximumBudykoAridityIndex;
    }
    isSubBoilingOut = climate->subBoilingMask[index] != 0U;
    if (!isSubBoilingOut) {
        return columnHydrosphere::maximumBudykoAridityIndex;
    }
    grossPrecipitationOut = index < climate->grossPrecipitationMetersPerSecond.size()
                                ? std::max(0.0, climate->grossPrecipitationMetersPerSecond[index])
                                : 0.0;
    const double potentialEvaporation = index < climate->potentialEvaporationMetersPerSecond.size()
                                            ? std::max(0.0, climate->potentialEvaporationMetersPerSecond[index])
                                            : 0.0;
    const double glacier = index < climate->equilibriumGlacierFraction.size()
                               ? std::clamp(static_cast<double>(climate->equilibriumGlacierFraction[index]), 0.0, 1.0)
                               : 0.0;
    const double snow = index < climate->equilibriumSnowIceFraction.size()
                            ? std::clamp(static_cast<double>(climate->equilibriumSnowIceFraction[index]), 0.0, 1.0)
                            : 0.0;
    cryosphereFractionOut = std::clamp(std::max(glacier, 0.85 * snow), 0.0, 1.0);
    if (!(grossPrecipitationOut > 0.0)) {
        return columnHydrosphere::maximumBudykoAridityIndex;
    }
    return std::clamp(potentialEvaporation / std::max(grossPrecipitationOut,
                                                      columnHydrosphere::budykoAridityDenominatorFloorMetersPerSecond),
                      0.0, columnHydrosphere::maximumBudykoAridityIndex);
}

inline void adjustTopHorizonClasticSubPartitionKilograms(planetColumns::PlanetColumns& columns, std::size_t index,
                                                         double deltaCoarseKilograms,
                                                         double deltaFineKilograms) noexcept {
    if (deltaCoarseKilograms == 0.0 && deltaFineKilograms == 0.0) {
        return;
    }
    if (!columns.grid || index >= columns.stratigraphy.activeUnitCount.size() || columns.stratigraphy.layers.empty() ||
        columns.stratigraphy.activeUnitCount[index] == 0U) {
        columns.coarseSiliciclasticMassKilograms[index] =
            std::max(0.0, columns.coarseSiliciclasticMassKilograms[index] + deltaCoarseKilograms);
        columns.fineSiliciclasticMassKilograms[index] =
            std::max(0.0, columns.fineSiliciclasticMassKilograms[index] + deltaFineKilograms);
        return;
    }
    const std::uint8_t activeCount = columns.stratigraphy.activeUnitCount[index];
    const double cellArea = std::max(columns.grid->cellAreasSquareMeters[index], 1.0);
    const double inverseArea = 1.0 / cellArea;
    double removeCoarsePerArea = std::max(0.0, -deltaCoarseKilograms) * inverseArea;
    double removeFinePerArea = std::max(0.0, -deltaFineKilograms) * inverseArea;
    for (std::uint32_t reverseSlot = activeCount;
         reverseSlot > 0U && (removeCoarsePerArea > 0.0 || removeFinePerArea > 0.0); --reverseSlot) {
        const std::uint32_t unitIndex = reverseSlot - 1U;
        auto unit = columnStratigraphy::readStratigraphicHorizonUnit(columns.stratigraphy, index, unitIndex);
        const double takeCoarse = std::min(unit.coarseClasticMassPerAreaKilogramsPerSquareMeter, removeCoarsePerArea);
        const double takeFine = std::min(unit.fineClasticMassPerAreaKilogramsPerSquareMeter, removeFinePerArea);
        unit.coarseClasticMassPerAreaKilogramsPerSquareMeter -= takeCoarse;
        unit.fineClasticMassPerAreaKilogramsPerSquareMeter -= takeFine;
        removeCoarsePerArea -= takeCoarse;
        removeFinePerArea -= takeFine;
        columnStratigraphy::clampStratigraphicHorizonUnitInPlace(unit);
        columnStratigraphy::writeStratigraphicHorizonUnit(columns.stratigraphy, index, unitIndex, unit);
    }
    const double addCoarsePerArea = std::max(0.0, deltaCoarseKilograms) * inverseArea;
    const double addFinePerArea = std::max(0.0, deltaFineKilograms) * inverseArea;
    if (addCoarsePerArea > 0.0 || addFinePerArea > 0.0) {
        const std::uint32_t topIndex = static_cast<std::uint32_t>(activeCount - 1U);
        auto topUnit = columnStratigraphy::readStratigraphicHorizonUnit(columns.stratigraphy, index, topIndex);
        topUnit.coarseClasticMassPerAreaKilogramsPerSquareMeter += addCoarsePerArea;
        topUnit.fineClasticMassPerAreaKilogramsPerSquareMeter += addFinePerArea;
        columnStratigraphy::clampStratigraphicHorizonUnitInPlace(topUnit);
        columnStratigraphy::writeStratigraphicHorizonUnit(columns.stratigraphy, index, topIndex, topUnit);
    }
    planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(columns, index);
}

// Updates soilRegolithMassKilograms strictly inside coarse + fine + soil <= basalt + felsic, drawing preferentially
// from unlithified surficial clastics before crystalline basement and returning eroded soil to fineSiliciclastic.
inline void applyColumnSoilMassChange(planetColumns::PlanetColumns& columns, std::size_t index,
                                      double targetSoilMassKilograms) noexcept {
    const double clampedTarget = std::max(0.0, targetSoilMassKilograms);
    const double currentSoil = std::max(0.0, columns.soilRegolithMassKilograms[index]);
    const double deltaSoil = clampedTarget - currentSoil;
    if (deltaSoil > 0.0) {
        const double silicateMass =
            std::max(0.0, columns.basaltMassKilograms[index]) + std::max(0.0, columns.felsicMassKilograms[index]);
        const double initialCoarse = std::max(0.0, columns.coarseSiliciclasticMassKilograms[index]);
        const double initialFine = std::max(0.0, columns.fineSiliciclasticMassKilograms[index]);
        double coarse = initialCoarse;
        double fine = initialFine;
        const double clasticMass = coarse + fine;
        const double unlithifiedFraction = 1.0 - std::clamp(columns.sedimentLithificationFraction[index], 0.0, 1.0);
        const double fromUnlithified = std::min(deltaSoil, clasticMass * unlithifiedFraction);
        double takenUnlithified = 0.0;
        if (fromUnlithified > 0.0 && clasticMass > 0.0) {
            const double coarseShare = std::clamp(coarse / clasticMass, 0.0, 1.0);
            const double takeCoarse = std::min(coarse, fromUnlithified * coarseShare);
            const double takeFine = std::min(fine, std::max(0.0, fromUnlithified - takeCoarse));
            coarse -= takeCoarse;
            fine -= takeFine;
            takenUnlithified = takeCoarse + takeFine;
        }
        const double remainingNeeded = std::max(0.0, deltaSoil - takenUnlithified);
        const double basementRoom = std::max(0.0, silicateMass - (coarse + fine + currentSoil + takenUnlithified));
        const double fromBasement = std::min(remainingNeeded, basementRoom);
        double addedSoil = takenUnlithified + fromBasement;
        const double leftoverNeeded = std::max(0.0, deltaSoil - addedSoil);
        if (leftoverNeeded > 0.0 && (coarse + fine) > 0.0) {
            const double remainingClastics = coarse + fine;
            const double takeExtra = std::min(leftoverNeeded, remainingClastics);
            const double coarseShare = std::clamp(coarse / remainingClastics, 0.0, 1.0);
            const double takeCoarse = std::min(coarse, takeExtra * coarseShare);
            const double takeFine = std::min(fine, std::max(0.0, takeExtra - takeCoarse));
            coarse -= takeCoarse;
            fine -= takeFine;
            addedSoil += takeCoarse + takeFine;
        }
        columns.soilRegolithMassKilograms[index] = currentSoil + addedSoil;
        adjustTopHorizonClasticSubPartitionKilograms(columns, index, coarse - initialCoarse, fine - initialFine);
    } else if (deltaSoil < 0.0) {
        const double erodedSoil = std::min(currentSoil, -deltaSoil);
        columns.soilRegolithMassKilograms[index] = std::max(0.0, currentSoil - erodedSoil);
        adjustTopHorizonClasticSubPartitionKilograms(columns, index, 0.0, erodedSoil);
    }
    const double maximumSoil = std::max(
        0.0, (columns.basaltMassKilograms[index] + columns.felsicMassKilograms[index]) -
                 (columns.coarseSiliciclasticMassKilograms[index] + columns.fineSiliciclasticMassKilograms[index]));
    columns.soilRegolithMassKilograms[index] = std::clamp(columns.soilRegolithMassKilograms[index], 0.0, maximumSoil);
}

// Builds a fallback read-only climate context when evolveColumnBiosphere is invoked standalone without hydrosphere.
[[nodiscard]] inline columnHydrosphere::HydrosphereErosionClimateContext buildFallbackBiosphereClimateContext(
    const planetColumns::PlanetColumns& columns, double elapsedSeconds, core::WorkQueue* workQueue) {
    columnHydrosphere::HydrosphereErosionClimateContext context{};
    if (!columns.grid || columns.columnCount() == 0U || !columns.parameters.enableAtmosphere ||
        !(columns.atmosphere.surfacePressurePascals > 0.0)) {
        return context;
    }
    const auto drainage = columnHydrosphere::evaluateColumnHydrologicDrainage(columns, elapsedSeconds, workQueue);
    const std::size_t cellCount = columns.columnCount();
    if (drainage.grossPrecipitationMetersPerSecond.size() != cellCount ||
        drainage.potentialEvaporationMetersPerSecond.size() != cellCount) {
        return context;
    }
    context.subBoilingMask.assign(cellCount, 0U);
    context.grossPrecipitationMetersPerSecond.assign(cellCount, 0.0);
    context.potentialEvaporationMetersPerSecond.assign(cellCount, 0.0);
    context.equilibriumSnowIceFraction = drainage.equilibriumSnowIceFraction;
    context.equilibriumGlacierFraction = drainage.equilibriumGlacierFraction;
    bool anySubBoiling = false;
    for (std::size_t index = 0U; index < cellCount; ++index) {
        const double potential = static_cast<double>(drainage.potentialEvaporationMetersPerSecond[index]);
        const double gross = static_cast<double>(drainage.grossPrecipitationMetersPerSecond[index]);
        const bool subBoiling = potential > 0.0 || gross > 0.0;
        if (subBoiling) {
            context.subBoilingMask[index] = 1U;
            context.grossPrecipitationMetersPerSecond[index] = std::max(0.0, gross);
            context.potentialEvaporationMetersPerSecond[index] = std::max(0.0, potential);
            anySubBoiling = true;
        }
    }
    context.valid = anySubBoiling;
    return context;
}

} // namespace derivean::simulation::columnBiosphere::detail
