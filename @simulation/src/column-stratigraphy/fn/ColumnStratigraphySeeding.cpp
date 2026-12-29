#include "column-stratigraphy/fn/ColumnStratigraphySummary.hpp"

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/HorizonPhysicalProperties.hpp"

#include <algorithm>
#include <cstdint>

namespace derivean::simulation::columnStratigraphy {

void populatePreallocatedColumnStratigraphyFromBulkArealDensities(
    ColumnStratigraphyState& state, std::size_t columnIndex, double maficMassPerAreaKilogramsPerSquareMeter,
    double felsicMassPerAreaKilogramsPerSquareMeter, double coarseClasticMassPerAreaKilogramsPerSquareMeter,
    double fineClasticMassPerAreaKilogramsPerSquareMeter,
    double carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter, double evaporiteMassPerAreaKilogramsPerSquareMeter,
    double surfaceIronMassPerAreaKilogramsPerSquareMeter, double poreFluidMassPerAreaKilogramsPerSquareMeter,
    double sedimentLithificationFraction, float brittleDamageFraction, float depositionTimeGigayears) noexcept {
    if (columnIndex >= state.activeUnitCount.size() || state.layers.empty()) {
        return;
    }
    const double mafic = std::max(0.0, maficMassPerAreaKilogramsPerSquareMeter);
    const double felsic = std::max(0.0, felsicMassPerAreaKilogramsPerSquareMeter);
    const double totalSilicate = mafic + felsic;
    double coarse = std::max(0.0, coarseClasticMassPerAreaKilogramsPerSquareMeter);
    double fine = std::max(0.0, fineClasticMassPerAreaKilogramsPerSquareMeter);
    if (coarse + fine > totalSilicate) {
        if (totalSilicate > 0.0) {
            const double scale = totalSilicate / (coarse + fine);
            coarse = std::min(totalSilicate, coarse * scale);
            fine = std::max(0.0, std::min(fine * scale, totalSilicate - coarse));
        } else {
            coarse = 0.0;
            fine = 0.0;
        }
    }
    const double clasticTotal = coarse + fine;
    const double clasticFelsic = std::min(felsic, clasticTotal);
    const double clasticMafic = std::min(mafic, std::max(0.0, clasticTotal - clasticFelsic));
    const double crystallineMafic = std::max(0.0, mafic - clasticMafic);
    const double crystallineFelsic = std::max(0.0, felsic - clasticFelsic);
    const double carbonate = std::max(0.0, carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter);
    const double evaporite = std::max(0.0, evaporiteMassPerAreaKilogramsPerSquareMeter);
    const double iron = std::max(0.0, surfaceIronMassPerAreaKilogramsPerSquareMeter);
    const double poreFluid = std::max(0.0, poreFluidMassPerAreaKilogramsPerSquareMeter);

    const bool hasBasalMaficOrIron = (crystallineMafic > 0.0 || iron > 0.0);
    const bool hasCrystallineFelsic = crystallineFelsic > 0.0;
    const bool hasSurficialCover = (clasticTotal > 0.0 || carbonate > 0.0 || evaporite > 0.0 || poreFluid > 0.0);

    const std::uint32_t previousActive = std::min(static_cast<std::uint32_t>(state.activeUnitCount[columnIndex]),
                                                  static_cast<std::uint32_t>(state.layers.size()));
    std::uint32_t writeSlot = 0U;
    const auto writeIfCapacity = [&](const StratigraphicHorizonUnit& unit) noexcept {
        if (writeSlot < state.layers.size()) {
            writeStratigraphicHorizonUnit(state, columnIndex, writeSlot++, unit);
        }
    };
    if (hasBasalMaficOrIron) {
        StratigraphicHorizonUnit basal{};
        basal.maficSilicateMassPerAreaKilogramsPerSquareMeter = crystallineMafic;
        basal.surfaceIronMassPerAreaKilogramsPerSquareMeter = iron;
        basal.porosityFraction = intrusiveCrystallineInitialPorosityFraction;
        basal.cementationFraction = 1.0F;
        basal.brittleDamageFraction = std::clamp(brittleDamageFraction, 0.0F, 1.0F);
        basal.depositionTimeGigayears = std::max(0.0F, depositionTimeGigayears);
        writeIfCapacity(basal);
    }
    if (hasCrystallineFelsic) {
        StratigraphicHorizonUnit felsicUnit{};
        felsicUnit.felsicSilicateMassPerAreaKilogramsPerSquareMeter = crystallineFelsic;
        felsicUnit.porosityFraction = intrusiveCrystallineInitialPorosityFraction;
        felsicUnit.cementationFraction = 1.0F;
        felsicUnit.brittleDamageFraction = std::clamp(brittleDamageFraction, 0.0F, 1.0F);
        felsicUnit.depositionTimeGigayears = std::max(0.0F, depositionTimeGigayears);
        writeIfCapacity(felsicUnit);
    }
    if (hasSurficialCover) {
        StratigraphicHorizonUnit cover{};
        cover.maficSilicateMassPerAreaKilogramsPerSquareMeter = clasticMafic;
        cover.felsicSilicateMassPerAreaKilogramsPerSquareMeter = clasticFelsic;
        cover.coarseClasticMassPerAreaKilogramsPerSquareMeter = coarse;
        cover.fineClasticMassPerAreaKilogramsPerSquareMeter = fine;
        cover.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter = carbonate;
        cover.evaporiteMassPerAreaKilogramsPerSquareMeter = evaporite;
        cover.poreFluidMassPerAreaKilogramsPerSquareMeter = poreFluid;
        cover.cementationFraction = static_cast<float>(std::clamp(sedimentLithificationFraction, 0.0, 1.0));
        const double carbonateRock = carbonate * stoichiometricCarbonateMassPerCarbonDioxideMass;
        const double solidVolume = clasticMafic / maficGrainDensityKilogramsPerCubicMeter +
                                   clasticFelsic / felsicGrainDensityKilogramsPerCubicMeter +
                                   carbonateRock / carbonateGrainDensityKilogramsPerCubicMeter +
                                   evaporite / evaporiteGrainDensityKilogramsPerCubicMeter;
        if (poreFluid > 0.0 && solidVolume > 0.0) {
            const double poreVolume = poreFluid / poreFluidReferenceDensityKilogramsPerCubicMeter;
            cover.porosityFraction =
                static_cast<float>(std::clamp(poreVolume / (solidVolume + poreVolume), 0.0,
                                              static_cast<double>(maximumStratigraphicPorosityFraction)));
        } else {
            cover.porosityFraction = 0.0F;
        }
        cover.brittleDamageFraction = std::clamp(brittleDamageFraction, 0.0F, 1.0F);
        cover.depositionTimeGigayears = std::max(0.0F, depositionTimeGigayears);
        clampStratigraphicHorizonUnitInPlace(cover);
        writeIfCapacity(cover);
    }
    for (std::uint32_t clearSlot = writeSlot; clearSlot < previousActive; ++clearSlot) {
        clearStratigraphicHorizonSlot(state, columnIndex, clearSlot);
    }
    state.activeUnitCount[columnIndex] = static_cast<std::uint8_t>(writeSlot);
    state.erosionHiatusPending[columnIndex] = 0U;
    const auto summary = evaluateColumnStratigraphyDerivedSummary(state, columnIndex, 300.0);
    writeEvaporiteAndSoluteTotalsForColumn(state, columnIndex, summary);
    writeExposedSurfaceSummaryForColumn(state, columnIndex, summary);
}

void populateColumnStratigraphyFromBulkArealDensities(
    ColumnStratigraphyState& state, std::size_t columnIndex, double maficMassPerAreaKilogramsPerSquareMeter,
    double felsicMassPerAreaKilogramsPerSquareMeter, double coarseClasticMassPerAreaKilogramsPerSquareMeter,
    double fineClasticMassPerAreaKilogramsPerSquareMeter,
    double carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter, double evaporiteMassPerAreaKilogramsPerSquareMeter,
    double surfaceIronMassPerAreaKilogramsPerSquareMeter, double poreFluidMassPerAreaKilogramsPerSquareMeter,
    double sedimentLithificationFraction, float brittleDamageFraction, float depositionTimeGigayears) {
    if (columnIndex >= state.activeUnitCount.size()) {
        return;
    }
    ensureStratigraphySlotCapacity(state, 3U);
    populatePreallocatedColumnStratigraphyFromBulkArealDensities(
        state, columnIndex, maficMassPerAreaKilogramsPerSquareMeter, felsicMassPerAreaKilogramsPerSquareMeter,
        coarseClasticMassPerAreaKilogramsPerSquareMeter, fineClasticMassPerAreaKilogramsPerSquareMeter,
        carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter, evaporiteMassPerAreaKilogramsPerSquareMeter,
        surfaceIronMassPerAreaKilogramsPerSquareMeter, poreFluidMassPerAreaKilogramsPerSquareMeter,
        sedimentLithificationFraction, brittleDamageFraction, depositionTimeGigayears);
}

} // namespace derivean::simulation::columnStratigraphy
