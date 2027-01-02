// Cohesive L1-tiled Google Highway SIMD stratigraphic derived-aggregate evaluator (592 lines; see docs/credits.md:
// Google Highway). Uses sequential L1 tile staging and full Highway SIMD evaluation for ALL active horizons 0..15 (both
// pure-crystalline and porous/sedimentary layers), direct-store unit-0 initialization, and aligned aggregate
// projection.
#include "column-stratigraphy/fn/ColumnStratigraphySummary.hpp"

#include "column-stratigraphy/fn/ColumnStratigraphyDerivedTileStorage.hpp"
#include "column-stratigraphy/fn/HighwayStratigraphyDerivedKernels.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>

namespace derivean::simulation::columnStratigraphy {
namespace {

template <bool FirstUnit>
inline void accumulateStagedTileUnitAtOffset(std::uint32_t unitIndex, std::size_t offset, bool writeExposedSurface,
                                             detail::DerivedRangeTileScratch& scratch) noexcept {
    const auto& tile = scratch.layerTile;
    const double mafic = std::max(0.0, tile.mafic[offset]);
    const double felsic = std::max(0.0, tile.felsic[offset]);
    const double silicate = mafic + felsic;
    const double coarse = std::min(std::max(0.0, tile.coarse[offset]), silicate);
    const double fine = std::min(std::max(0.0, tile.fine[offset]), std::max(0.0, silicate - coarse));
    const double carbonateCarbonDioxide = std::max(0.0, tile.carbonateCarbonDioxide[offset]);
    const double evaporite = std::max(0.0, tile.evaporite[offset]);
    const double iron = std::max(0.0, tile.iron[offset]);
    const double poreFluid = std::max(0.0, tile.poreFluid[offset]);
    const double dissolvedCarbonate = std::max(0.0, tile.dissolvedCarbonateSolute[offset]);
    const double dissolvedSilica = std::max(0.0, tile.dissolvedSilicaSolute[offset]);
    const double dissolvedHalite = std::max(0.0, tile.dissolvedHaliteSolute[offset]);
    const double dissolvedSolute = dissolvedCarbonate + dissolvedSilica + dissolvedHalite;
    const float rawPorosity = tile.porosity[offset];
    const double porosity =
        std::clamp(static_cast<double>(rawPorosity), 0.0, static_cast<double>(maximumStratigraphicPorosityFraction));

    const double carbonateRock = carbonateCarbonDioxide * stoichiometricCarbonateMassPerCarbonDioxideMass;
    const double solidMass = silicate + carbonateRock + evaporite + iron;
    const double totalMass = solidMass + poreFluid + dissolvedSolute;
    double bulkThickness = 0.0;
    double thermalResistance = 0.0;
    if (totalMass > 0.0) {
        detail::evaluateHorizonThicknessAndResistanceFromConstituents(
            mafic, felsic, silicate, coarse, fine, carbonateCarbonDioxide, carbonateRock, evaporite, iron, poreFluid,
            solidMass, porosity, scratch.sedimentaryAttenuations[offset], bulkThickness, thermalResistance);
    }
    scratch.unitThickness[unitIndex][offset] = bulkThickness;
    scratch.unitMass[unitIndex][offset] = totalMass;
    scratch.unitResistance[unitIndex][offset] = thermalResistance;

    const double unitSedimentMass = coarse + fine + carbonateRock + evaporite;
    const float rawCementation = tile.cementation[offset];
    const double weightedCementation =
        unitSedimentMass > 0.0 ? (unitSedimentMass * std::clamp(static_cast<double>(rawCementation), 0.0, 1.0)) : 0.0;

    if constexpr (FirstUnit) {
        scratch.sumMafic[offset] = mafic;
        scratch.sumFelsic[offset] = felsic;
        scratch.sumCoarse[offset] = coarse;
        scratch.sumFine[offset] = fine;
        scratch.sumCarbonate[offset] = carbonateCarbonDioxide;
        scratch.outputTile.evaporitePerArea[offset] = evaporite;
        scratch.sumIron[offset] = iron;
        scratch.sumPoreFluid[offset] = poreFluid;
        scratch.outputTile.dissolvedCarbonateSolutePerArea[offset] = dissolvedCarbonate;
        scratch.outputTile.dissolvedSilicaSolutePerArea[offset] = dissolvedSilica;
        scratch.outputTile.dissolvedHaliteSolutePerArea[offset] = dissolvedHalite;
        scratch.outputTile.totalThickness[offset] = bulkThickness;
        scratch.outputTile.totalMassPerArea[offset] = totalMass;
        scratch.outputTile.thermalResistance[offset] = thermalResistance;
        scratch.sumSedimentMass[offset] = unitSedimentMass;
        scratch.sumWeightedCementation[offset] = weightedCementation;
    } else {
        scratch.sumMafic[offset] += mafic;
        scratch.sumFelsic[offset] += felsic;
        scratch.sumCoarse[offset] += coarse;
        scratch.sumFine[offset] += fine;
        scratch.sumCarbonate[offset] += carbonateCarbonDioxide;
        scratch.outputTile.evaporitePerArea[offset] += evaporite;
        scratch.sumIron[offset] += iron;
        scratch.sumPoreFluid[offset] += poreFluid;
        scratch.outputTile.dissolvedCarbonateSolutePerArea[offset] += dissolvedCarbonate;
        scratch.outputTile.dissolvedSilicaSolutePerArea[offset] += dissolvedSilica;
        scratch.outputTile.dissolvedHaliteSolutePerArea[offset] += dissolvedHalite;
        scratch.outputTile.totalThickness[offset] += bulkThickness;
        scratch.outputTile.totalMassPerArea[offset] += totalMass;
        scratch.outputTile.thermalResistance[offset] += thermalResistance;
        if (unitSedimentMass > 0.0) {
            scratch.sumSedimentMass[offset] += unitSedimentMass;
            scratch.sumWeightedCementation[offset] += weightedCementation;
        }
    }

    if (writeExposedSurface && (FirstUnit || unitIndex + 1U == scratch.activeCounts[offset])) {
        scratch.topUnitTile.mafic[offset] = mafic;
        scratch.topUnitTile.felsic[offset] = felsic;
        scratch.topUnitTile.coarse[offset] = coarse;
        scratch.topUnitTile.fine[offset] = fine;
        scratch.topUnitTile.carbonateCarbonDioxide[offset] = carbonateRock;
        scratch.topUnitTile.evaporite[offset] = evaporite;
        scratch.topUnitTile.iron[offset] = iron;
        scratch.topUnitTile.porosity[offset] = rawPorosity;
        scratch.topUnitTile.cementation[offset] = rawCementation;
        scratch.topUnitTile.damage[offset] = tile.damage[offset];
    }
}

template <bool FirstUnit>
void accumulateStagedTileUnitRangeHighway(std::uint32_t unitIndex, std::size_t count, bool writeExposedSurface,
                                          detail::DerivedRangeTileScratch& scratch) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const detail::StratigraphyDoubleTag doubleTag;
    const detail::StratigraphyFloatTag floatTag;
    const detail::StratigraphyUint32Tag uint32Tag;
    const detail::StratigraphyInt64Tag int64Tag;
    const std::size_t laneCount = highway::Lanes(doubleTag);
    const auto zero = highway::Zero(doubleTag);
    const auto one = highway::Set(doubleTag, 1.0);
    const auto maximumPorosity = highway::Set(doubleTag, static_cast<double>(maximumStratigraphicPorosityFraction));
    const auto carbonateStoichiometry = highway::Set(doubleTag, stoichiometricCarbonateMassPerCarbonDioxideMass);
    const auto unitIndexVector = highway::Set(int64Tag, static_cast<std::int64_t>(unitIndex));
    const auto unitIndexPlusOneVector = highway::Set(int64Tag, static_cast<std::int64_t>(unitIndex) + 1LL);

    const auto& tile = scratch.layerTile;
    auto& currentThickness = scratch.unitThickness[unitIndex];
    auto& currentMass = scratch.unitMass[unitIndex];
    auto& currentResistance = scratch.unitResistance[unitIndex];

    if constexpr (FirstUnit) {
        if (writeExposedSurface) {
            const std::size_t floatBytes = count * sizeof(float);
            std::memcpy(scratch.topUnitTile.porosity.data(), tile.porosity.data(), floatBytes);
            std::memcpy(scratch.topUnitTile.cementation.data(), tile.cementation.data(), floatBytes);
            std::memcpy(scratch.topUnitTile.damage.data(), tile.damage.data(), floatBytes);
        }
    }

    std::size_t offset = 0U;
    for (; offset + laneCount <= count; offset += laneCount) {
        auto activeMask = highway::FirstN(doubleTag, laneCount);
        auto isTopUnitMask = highway::FirstN(doubleTag, 0U);
        bool allLanesActive = true;
        if constexpr (!FirstUnit) {
            const auto activeCountVector =
                highway::PromoteTo(int64Tag, highway::LoadU(uint32Tag, scratch.activeCounts.data() + offset));
            activeMask = highway::RebindMask(doubleTag, highway::Lt(unitIndexVector, activeCountVector));
            if (highway::AllFalse(doubleTag, activeMask)) {
                continue;
            }
            allLanesActive = highway::AllTrue(doubleTag, activeMask);
            if (writeExposedSurface) {
                isTopUnitMask = highway::And(
                    activeMask, highway::RebindMask(doubleTag, highway::Eq(unitIndexPlusOneVector, activeCountVector)));
            }
        }

        const auto mafic = highway::Max(zero, highway::Load(doubleTag, tile.mafic.data() + offset));
        const auto felsic = highway::Max(zero, highway::Load(doubleTag, tile.felsic.data() + offset));
        const auto silicate = highway::Add(mafic, felsic);
        const auto coarse =
            highway::Min(highway::Max(zero, highway::Load(doubleTag, tile.coarse.data() + offset)), silicate);
        const auto fine = highway::Min(highway::Max(zero, highway::Load(doubleTag, tile.fine.data() + offset)),
                                       highway::Max(zero, highway::Sub(silicate, coarse)));
        const auto carbonateCarbonDioxide =
            highway::Max(zero, highway::Load(doubleTag, tile.carbonateCarbonDioxide.data() + offset));
        const auto evaporite = highway::Max(zero, highway::Load(doubleTag, tile.evaporite.data() + offset));
        const auto iron = highway::Max(zero, highway::Load(doubleTag, tile.iron.data() + offset));
        const auto poreFluid = highway::Max(zero, highway::Load(doubleTag, tile.poreFluid.data() + offset));
        const auto dissolvedCarbonate =
            highway::Max(zero, highway::Load(doubleTag, tile.dissolvedCarbonateSolute.data() + offset));
        const auto dissolvedSilica =
            highway::Max(zero, highway::Load(doubleTag, tile.dissolvedSilicaSolute.data() + offset));
        const auto dissolvedHalite =
            highway::Max(zero, highway::Load(doubleTag, tile.dissolvedHaliteSolute.data() + offset));
        const auto dissolvedSolute = highway::Add(highway::Add(dissolvedCarbonate, dissolvedSilica), dissolvedHalite);
        const auto porosity =
            highway::Clamp(highway::PromoteTo(doubleTag, highway::LoadU(floatTag, tile.porosity.data() + offset)), zero,
                           maximumPorosity);

        const auto carbonateRock = highway::Mul(carbonateCarbonDioxide, carbonateStoichiometry);
        const auto solidMass = highway::Add(highway::Add(silicate, carbonateRock), highway::Add(evaporite, iron));
        const auto totalMass = highway::Add(highway::Add(solidMass, poreFluid), dissolvedSolute);

        const auto nonPureMask =
            highway::Or(highway::Or(highway::Gt(porosity, zero), highway::Gt(coarse, zero)),
                        highway::Or(highway::Or(highway::Gt(fine, zero), highway::Gt(carbonateCarbonDioxide, zero)),
                                    highway::Or(highway::Gt(evaporite, zero), highway::Gt(poreFluid, zero))));
        const auto activeNonPureMask = FirstUnit ? nonPureMask : highway::And(activeMask, nonPureMask);

        detail::StratigraphyDoubleVector bulkThickness{};
        detail::StratigraphyDoubleVector thermalResistance{};
        if (highway::AllFalse(doubleTag, activeNonPureMask)) {
            detail::evaluatePureCrystallineThicknessAndResistanceHighway(mafic, felsic, iron, solidMass, totalMass,
                                                                         bulkThickness, thermalResistance);
        } else {
            const auto attenuation = highway::Load(doubleTag, scratch.sedimentaryAttenuations.data() + offset);
            detail::evaluatePorousOrSedimentaryThicknessAndResistanceHighway(
                mafic, felsic, silicate, coarse, fine, carbonateRock, evaporite, iron, poreFluid, porosity, attenuation,
                totalMass, bulkThickness, thermalResistance);
            if (!highway::AllTrue(doubleTag,
                                  FirstUnit ? nonPureMask : highway::Or(highway::Not(activeMask), nonPureMask))) {
                detail::StratigraphyDoubleVector pureThickness{};
                detail::StratigraphyDoubleVector pureResistance{};
                detail::evaluatePureCrystallineThicknessAndResistanceHighway(mafic, felsic, iron, solidMass, totalMass,
                                                                             pureThickness, pureResistance);
                bulkThickness = highway::IfThenElse(nonPureMask, bulkThickness, pureThickness);
                thermalResistance = highway::IfThenElse(nonPureMask, thermalResistance, pureResistance);
            }
        }

        const auto unitSedimentMass = highway::Add(highway::Add(coarse, fine), highway::Add(carbonateRock, evaporite));
        const auto cementation = highway::Clamp(
            highway::PromoteTo(doubleTag, highway::LoadU(floatTag, tile.cementation.data() + offset)), zero, one);
        const auto hasSediment = highway::Gt(unitSedimentMass, zero);
        const auto weightedCementation =
            highway::IfThenElseZero(hasSediment, highway::Mul(unitSedimentMass, cementation));

        if constexpr (FirstUnit) {
            highway::Store(bulkThickness, doubleTag, currentThickness.data() + offset);
            highway::Store(totalMass, doubleTag, currentMass.data() + offset);
            highway::Store(thermalResistance, doubleTag, currentResistance.data() + offset);
            highway::Store(mafic, doubleTag, scratch.sumMafic.data() + offset);
            highway::Store(felsic, doubleTag, scratch.sumFelsic.data() + offset);
            highway::Store(coarse, doubleTag, scratch.sumCoarse.data() + offset);
            highway::Store(fine, doubleTag, scratch.sumFine.data() + offset);
            highway::Store(carbonateCarbonDioxide, doubleTag, scratch.sumCarbonate.data() + offset);
            highway::Store(evaporite, doubleTag, scratch.outputTile.evaporitePerArea.data() + offset);
            highway::Store(iron, doubleTag, scratch.sumIron.data() + offset);
            highway::Store(poreFluid, doubleTag, scratch.sumPoreFluid.data() + offset);
            highway::Store(dissolvedCarbonate, doubleTag,
                           scratch.outputTile.dissolvedCarbonateSolutePerArea.data() + offset);
            highway::Store(dissolvedSilica, doubleTag, scratch.outputTile.dissolvedSilicaSolutePerArea.data() + offset);
            highway::Store(dissolvedHalite, doubleTag, scratch.outputTile.dissolvedHaliteSolutePerArea.data() + offset);
            highway::Store(bulkThickness, doubleTag, scratch.outputTile.totalThickness.data() + offset);
            highway::Store(totalMass, doubleTag, scratch.outputTile.totalMassPerArea.data() + offset);
            highway::Store(thermalResistance, doubleTag, scratch.outputTile.thermalResistance.data() + offset);
            highway::Store(unitSedimentMass, doubleTag, scratch.sumSedimentMass.data() + offset);
            highway::Store(weightedCementation, doubleTag, scratch.sumWeightedCementation.data() + offset);

            if (writeExposedSurface) {
                highway::Store(mafic, doubleTag, scratch.topUnitTile.mafic.data() + offset);
                highway::Store(felsic, doubleTag, scratch.topUnitTile.felsic.data() + offset);
                highway::Store(coarse, doubleTag, scratch.topUnitTile.coarse.data() + offset);
                highway::Store(fine, doubleTag, scratch.topUnitTile.fine.data() + offset);
                highway::Store(carbonateRock, doubleTag, scratch.topUnitTile.carbonateCarbonDioxide.data() + offset);
                highway::Store(evaporite, doubleTag, scratch.topUnitTile.evaporite.data() + offset);
                highway::Store(iron, doubleTag, scratch.topUnitTile.iron.data() + offset);
            }
        } else {
            const auto addMasked = [&](double* target, detail::StratigraphyDoubleVector delta) noexcept {
                const auto gated = allLanesActive ? delta : highway::IfThenElseZero(activeMask, delta);
                highway::Store(highway::Add(highway::Load(doubleTag, target + offset), gated), doubleTag,
                               target + offset);
            };
            highway::Store(allLanesActive ? bulkThickness : highway::IfThenElseZero(activeMask, bulkThickness),
                           doubleTag, currentThickness.data() + offset);
            highway::Store(allLanesActive ? totalMass : highway::IfThenElseZero(activeMask, totalMass), doubleTag,
                           currentMass.data() + offset);
            highway::Store(allLanesActive ? thermalResistance : highway::IfThenElseZero(activeMask, thermalResistance),
                           doubleTag, currentResistance.data() + offset);
            addMasked(scratch.sumMafic.data(), mafic);
            addMasked(scratch.sumFelsic.data(), felsic);
            addMasked(scratch.sumCoarse.data(), coarse);
            addMasked(scratch.sumFine.data(), fine);
            addMasked(scratch.sumCarbonate.data(), carbonateCarbonDioxide);
            addMasked(scratch.outputTile.evaporitePerArea.data(), evaporite);
            addMasked(scratch.sumIron.data(), iron);
            addMasked(scratch.sumPoreFluid.data(), poreFluid);
            addMasked(scratch.outputTile.dissolvedCarbonateSolutePerArea.data(), dissolvedCarbonate);
            addMasked(scratch.outputTile.dissolvedSilicaSolutePerArea.data(), dissolvedSilica);
            addMasked(scratch.outputTile.dissolvedHaliteSolutePerArea.data(), dissolvedHalite);
            addMasked(scratch.outputTile.totalThickness.data(), bulkThickness);
            addMasked(scratch.outputTile.totalMassPerArea.data(), totalMass);
            addMasked(scratch.outputTile.thermalResistance.data(), thermalResistance);
            addMasked(scratch.sumSedimentMass.data(), unitSedimentMass);
            addMasked(scratch.sumWeightedCementation.data(), weightedCementation);

            if (writeExposedSurface && !highway::AllFalse(doubleTag, isTopUnitMask)) {
                const auto blendTop = [&](double* target, detail::StratigraphyDoubleVector value) noexcept {
                    highway::Store(highway::IfThenElse(isTopUnitMask, value, highway::Load(doubleTag, target + offset)),
                                   doubleTag, target + offset);
                };
                blendTop(scratch.topUnitTile.mafic.data(), mafic);
                blendTop(scratch.topUnitTile.felsic.data(), felsic);
                blendTop(scratch.topUnitTile.coarse.data(), coarse);
                blendTop(scratch.topUnitTile.fine.data(), fine);
                blendTop(scratch.topUnitTile.carbonateCarbonDioxide.data(), carbonateRock);
                blendTop(scratch.topUnitTile.evaporite.data(), evaporite);
                blendTop(scratch.topUnitTile.iron.data(), iron);
                for (std::size_t lane = 0U; lane < laneCount; ++lane) {
                    const std::size_t laneOffset = offset + lane;
                    if (unitIndex + 1U == scratch.activeCounts[laneOffset]) {
                        scratch.topUnitTile.porosity[laneOffset] = tile.porosity[laneOffset];
                        scratch.topUnitTile.cementation[laneOffset] = tile.cementation[laneOffset];
                        scratch.topUnitTile.damage[laneOffset] = tile.damage[laneOffset];
                    }
                }
            }
        }
    }
    for (; offset < count; ++offset) {
        if constexpr (FirstUnit) {
            accumulateStagedTileUnitAtOffset<true>(unitIndex, offset, writeExposedSurface, scratch);
        } else if (unitIndex < scratch.activeCounts[offset]) {
            accumulateStagedTileUnitAtOffset<false>(unitIndex, offset, writeExposedSurface, scratch);
        }
    }
}

void evaluateAndWriteDerivedBlockWithPointers(ColumnStratigraphyState& state,
                                              const detail::StratigraphicLayerReadPointers* layerPointers,
                                              std::uint32_t allocatedLayerCount, std::size_t blockBegin,
                                              std::size_t count, bool writeExposedSurface,
                                              bool writeEvaporiteAndSoluteTotals,
                                              const ColumnStratigraphyDerivedOutputBuffers& outputs,
                                              detail::DerivedRangeTileScratch& scratch) noexcept {
    const std::uint8_t* activeUnitCount = state.activeUnitCount.data();
    std::uint32_t minimumActiveInBlock = allocatedLayerCount;
    std::uint32_t maximumActiveInBlock = 0U;
    for (std::size_t offset = 0U; offset < count; ++offset) {
        const std::uint32_t active =
            std::min(static_cast<std::uint32_t>(activeUnitCount[blockBegin + offset]), allocatedLayerCount);
        scratch.activeCounts[offset] = active;
        minimumActiveInBlock = std::min(minimumActiveInBlock, active);
        maximumActiveInBlock = std::max(maximumActiveInBlock, active);
    }
    std::memcpy(scratch.cellAreas.data(), outputs.cellAreasSquareMeters + blockBegin, count * sizeof(double));

    namespace highway = hwy::HWY_NAMESPACE;
    const detail::StratigraphyDoubleTag doubleTag;
    const std::size_t laneCount = highway::Lanes(doubleTag);
    const auto zero = highway::Zero(doubleTag);
    const auto one = highway::Set(doubleTag, 1.0);
    if (outputs.crustTemperaturesKelvin != nullptr) {
        const double* temperatures = outputs.crustTemperaturesKelvin + blockBegin;
        const auto referenceTemperature = highway::Set(doubleTag, 300.0);
        const auto coefficient = highway::Set(doubleTag, sedimentaryThermalConductivityTemperatureCoefficientPerKelvin);
        std::size_t offset = 0U;
        for (; offset + laneCount <= count; offset += laneCount) {
            const auto excess = highway::Max(
                zero, highway::Sub(highway::LoadU(doubleTag, temperatures + offset), referenceTemperature));
            highway::Store(highway::Div(one, highway::MulAdd(coefficient, excess, one)), doubleTag,
                           scratch.sedimentaryAttenuations.data() + offset);
        }
        for (; offset < count; ++offset) {
            const double excess = std::max(0.0, temperatures[offset] - 300.0);
            scratch.sedimentaryAttenuations[offset] =
                1.0 / (1.0 + sedimentaryThermalConductivityTemperatureCoefficientPerKelvin * excess);
        }
    } else {
        std::fill_n(scratch.sedimentaryAttenuations.data(), count, 1.0);
    }

    std::uint32_t startUnitIndex = 0U;
    if (minimumActiveInBlock >= 1U) {
        detail::gatherLayerTile(layerPointers[0U], blockBegin, count, writeExposedSurface, scratch.layerTile);
        accumulateStagedTileUnitRangeHighway<true>(0U, count, writeExposedSurface, scratch);
        startUnitIndex = 1U;
    } else {
        detail::resetDerivedRangeTileAccumulators(scratch, count);
    }

    for (std::uint32_t unitIndex = startUnitIndex; unitIndex < maximumActiveInBlock; ++unitIndex) {
        detail::gatherLayerTile(layerPointers[unitIndex], blockBegin, count, writeExposedSurface, scratch.layerTile);
        accumulateStagedTileUnitRangeHighway<false>(unitIndex, count, writeExposedSurface, scratch);
    }

    const auto inverseEvaporite = highway::Set(doubleTag, detail::inverseEvaporiteDensity);
    const auto inverseMafic = highway::Set(doubleTag, detail::inverseMaficDensity);
    const auto inverseFelsic = highway::Set(doubleTag, detail::inverseFelsicDensity);
    const auto mantleDensity = highway::Set(doubleTag, outputs.referenceMantleDensityKilogramsPerCubicMeter);
    std::size_t offset = 0U;
    for (; offset + laneCount <= count; offset += laneCount) {
        const auto cellArea = highway::Max(highway::Load(doubleTag, scratch.cellAreas.data() + offset), one);
        const auto sumMafic = highway::Load(doubleTag, scratch.sumMafic.data() + offset);
        const auto sumFelsic = highway::Load(doubleTag, scratch.sumFelsic.data() + offset);
        const auto maficMass = highway::Mul(sumMafic, cellArea);
        const auto felsicMass = highway::Mul(sumFelsic, cellArea);
        const auto totalSilicate = highway::Add(maficMass, felsicMass);
        const auto coarseMass = highway::Min(
            highway::Mul(highway::Load(doubleTag, scratch.sumCoarse.data() + offset), cellArea), totalSilicate);
        const auto fineMass =
            highway::Min(highway::Mul(highway::Load(doubleTag, scratch.sumFine.data() + offset), cellArea),
                         highway::Max(zero, highway::Sub(totalSilicate, coarseMass)));
        const auto sumSediment = highway::Load(doubleTag, scratch.sumSedimentMass.data() + offset);
        const auto hasSediment = highway::Gt(sumSediment, zero);
        const auto lithification = highway::IfThenElseZero(
            hasSediment,
            highway::Clamp(highway::Div(highway::Load(doubleTag, scratch.sumWeightedCementation.data() + offset),
                                        highway::IfThenElse(hasSediment, sumSediment, one)),
                           zero, one));
        const auto totalThickness = highway::Load(doubleTag, scratch.outputTile.totalThickness.data() + offset);
        const auto totalMassPerArea = highway::Load(doubleTag, scratch.outputTile.totalMassPerArea.data() + offset);

        highway::Store(maficMass, doubleTag, scratch.outputTile.maficSilicateMass.data() + offset);
        highway::Store(felsicMass, doubleTag, scratch.outputTile.felsicMass.data() + offset);
        highway::Store(coarseMass, doubleTag, scratch.outputTile.coarseMass.data() + offset);
        highway::Store(fineMass, doubleTag, scratch.outputTile.fineMass.data() + offset);
        highway::Store(highway::Mul(highway::Load(doubleTag, scratch.sumCarbonate.data() + offset), cellArea),
                       doubleTag, scratch.outputTile.carbonateMass.data() + offset);
        highway::Store(
            highway::Max(zero,
                         highway::Mul(highway::Load(doubleTag, scratch.outputTile.evaporitePerArea.data() + offset),
                                      inverseEvaporite)),
            doubleTag, scratch.outputTile.evaporiteThickness.data() + offset);
        highway::Store(highway::Mul(highway::Load(doubleTag, scratch.sumIron.data() + offset), cellArea), doubleTag,
                       scratch.outputTile.ironMass.data() + offset);
        highway::Store(highway::Mul(highway::Load(doubleTag, scratch.sumPoreFluid.data() + offset), cellArea),
                       doubleTag, scratch.outputTile.poreFluidMass.data() + offset);
        highway::Store(lithification, doubleTag, scratch.outputTile.lithification.data() + offset);
        highway::Store(highway::Mul(sumMafic, inverseMafic), doubleTag,
                       scratch.outputTile.maficSilicateThickness.data() + offset);
        highway::Store(highway::Mul(sumFelsic, inverseFelsic), doubleTag,
                       scratch.outputTile.felsicThickness.data() + offset);
        highway::Store(highway::Sub(totalThickness, highway::Div(totalMassPerArea, mantleDensity)), doubleTag,
                       scratch.outputTile.airyElevation.data() + offset);
    }
    for (; offset < count; ++offset) {
        const double cellArea = std::max(scratch.cellAreas[offset], 1.0);
        const double maficMass = scratch.sumMafic[offset] * cellArea;
        const double felsicMass = scratch.sumFelsic[offset] * cellArea;
        const double totalSilicate = maficMass + felsicMass;
        const double coarseMass = std::min(scratch.sumCoarse[offset] * cellArea, totalSilicate);
        scratch.outputTile.maficSilicateMass[offset] = maficMass;
        scratch.outputTile.felsicMass[offset] = felsicMass;
        scratch.outputTile.coarseMass[offset] = coarseMass;
        scratch.outputTile.fineMass[offset] =
            std::min(scratch.sumFine[offset] * cellArea, std::max(0.0, totalSilicate - coarseMass));
        scratch.outputTile.carbonateMass[offset] = scratch.sumCarbonate[offset] * cellArea;
        scratch.outputTile.evaporiteThickness[offset] =
            std::max(0.0, scratch.outputTile.evaporitePerArea[offset] * detail::inverseEvaporiteDensity);
        scratch.outputTile.ironMass[offset] = scratch.sumIron[offset] * cellArea;
        scratch.outputTile.poreFluidMass[offset] = scratch.sumPoreFluid[offset] * cellArea;
        scratch.outputTile.lithification[offset] =
            scratch.sumSedimentMass[offset] > 0.0
                ? std::clamp(scratch.sumWeightedCementation[offset] / scratch.sumSedimentMass[offset], 0.0, 1.0)
                : 0.0;
        scratch.outputTile.maficSilicateThickness[offset] = scratch.sumMafic[offset] * detail::inverseMaficDensity;
        scratch.outputTile.felsicThickness[offset] = scratch.sumFelsic[offset] * detail::inverseFelsicDensity;
        scratch.outputTile.airyElevation[offset] =
            scratch.outputTile.totalThickness[offset] -
            (scratch.outputTile.totalMassPerArea[offset] / outputs.referenceMantleDensityKilogramsPerCubicMeter);
    }

    for (std::size_t columnOffset = 0U; columnOffset < count; ++columnOffset) {
        const std::uint32_t activeCount = scratch.activeCounts[columnOffset];
        if (activeCount == 0U) {
            detail::clearEmptyDerivedColumnAtOffset(scratch.outputTile, columnOffset, writeExposedSurface);
            continue;
        }
        if (activeCount == 1U) {
            const double thickness = scratch.unitThickness[0U][columnOffset];
            const double mass = scratch.unitMass[0U][columnOffset];
            scratch.outputTile.hydrostaticMoment[columnOffset] = 0.5 * thickness * mass;
            scratch.outputTile.upperHalfResistance[columnOffset] = 0.5 * scratch.unitResistance[0U][columnOffset];
            if (writeExposedSurface) {
                const double topCoarse = scratch.topUnitTile.coarse[columnOffset];
                const double topFine = scratch.topUnitTile.fine[columnOffset];
                const double topCarbonate = scratch.topUnitTile.carbonateCarbonDioxide[columnOffset];
                const double topEvaporite = scratch.topUnitTile.evaporite[columnOffset];
                if (!(topCoarse > 0.0) && !(topFine > 0.0) && !(topCarbonate > 0.0) && !(topEvaporite > 0.0)) {
                    const double topMafic = scratch.topUnitTile.mafic[columnOffset];
                    const double topFelsic = scratch.topUnitTile.felsic[columnOffset];
                    const double topSolidMass = topMafic + topFelsic + scratch.topUnitTile.iron[columnOffset];
                    scratch.outputTile.exposedThickness[columnOffset] = static_cast<float>(thickness);
                    if (thickness > 0.0 && topSolidMass > 0.0) {
                        scratch.outputTile.exposedMafic[columnOffset] =
                            static_cast<float>(std::clamp(topMafic / topSolidMass, 0.0, 1.0));
                        scratch.outputTile.exposedFelsic[columnOffset] =
                            static_cast<float>(std::clamp(topFelsic / topSolidMass, 0.0, 1.0));
                    } else {
                        scratch.outputTile.exposedMafic[columnOffset] = 0.0F;
                        scratch.outputTile.exposedFelsic[columnOffset] = 0.0F;
                    }
                    scratch.outputTile.exposedCoarse[columnOffset] = 0.0F;
                    scratch.outputTile.exposedFine[columnOffset] = 0.0F;
                    scratch.outputTile.exposedCarbonate[columnOffset] = 0.0F;
                    scratch.outputTile.exposedEvaporite[columnOffset] = 0.0F;
                    scratch.outputTile.exposedCementation[columnOffset] =
                        thickness > 0.0 ? std::clamp(scratch.topUnitTile.cementation[columnOffset], 0.0F, 1.0F) : 0.0F;
                } else {
                    detail::ExposedSurfaceMaskAccumulator mask{};
                    mask.accumulateHorizon(thickness, scratch.topUnitTile.mafic[columnOffset],
                                           scratch.topUnitTile.felsic[columnOffset], topCoarse, topFine, topCarbonate,
                                           topEvaporite, scratch.topUnitTile.iron[columnOffset],
                                           static_cast<double>(scratch.topUnitTile.porosity[columnOffset]),
                                           static_cast<double>(scratch.topUnitTile.cementation[columnOffset]),
                                           static_cast<double>(scratch.topUnitTile.damage[columnOffset]));
                    detail::writeExposedSampleToDerivedTile(scratch.outputTile, columnOffset,
                                                            mask.finalizeSample(static_cast<float>(thickness), 0.0F));
                }
            }
            continue;
        }
        const double halfThicknessTarget = 0.5 * scratch.outputTile.totalThickness[columnOffset];
        double hydrostaticMoment = 0.0;
        double overburdenAbove = 0.0;
        double depthFromSurface = 0.0;
        double upperHalfResistance = 0.0;
        detail::ExposedSurfaceMaskAccumulator mask{};
        for (std::uint32_t reverseOffset = 0U; reverseOffset < activeCount; ++reverseOffset) {
            const std::uint32_t unitIndex = (activeCount - 1U) - reverseOffset;
            const double thickness = scratch.unitThickness[unitIndex][columnOffset];
            const double mass = scratch.unitMass[unitIndex][columnOffset];
            hydrostaticMoment += thickness * (overburdenAbove + 0.5 * mass);
            overburdenAbove += mass;
            if (thickness > 0.0 && depthFromSurface < halfThicknessTarget) {
                const double halfFraction = std::clamp((halfThicknessTarget - depthFromSurface) / thickness, 0.0, 1.0);
                upperHalfResistance += scratch.unitResistance[unitIndex][columnOffset] * halfFraction;
            }
            depthFromSurface += thickness;
            if (writeExposedSurface) {
                if (reverseOffset == 0U) {
                    mask.accumulateHorizon(
                        thickness, scratch.topUnitTile.mafic[columnOffset], scratch.topUnitTile.felsic[columnOffset],
                        scratch.topUnitTile.coarse[columnOffset], scratch.topUnitTile.fine[columnOffset],
                        scratch.topUnitTile.carbonateCarbonDioxide[columnOffset],
                        scratch.topUnitTile.evaporite[columnOffset], scratch.topUnitTile.iron[columnOffset],
                        static_cast<double>(scratch.topUnitTile.porosity[columnOffset]),
                        static_cast<double>(scratch.topUnitTile.cementation[columnOffset]),
                        static_cast<double>(scratch.topUnitTile.damage[columnOffset]));
                } else if (mask.remainingMaskDepth > 0.0) {
                    mask.accumulateHorizonFromLayerPointers(layerPointers[unitIndex], blockBegin + columnOffset,
                                                            thickness);
                }
            }
        }
        scratch.outputTile.hydrostaticMoment[columnOffset] = hydrostaticMoment;
        scratch.outputTile.upperHalfResistance[columnOffset] = upperHalfResistance;
        if (writeExposedSurface) {
            detail::writeExposedSampleToDerivedTile(
                scratch.outputTile, columnOffset,
                mask.finalizeSample(static_cast<float>(scratch.unitThickness[activeCount - 1U][columnOffset]), 0.0F));
        }
    }
    detail::scatterDerivedOutputsTile(state, outputs, writeExposedSurface, writeEvaporiteAndSoluteTotals, blockBegin,
                                      count, scratch.outputTile);
}

} // namespace

void evaluateAndWriteColumnStratigraphyDerivedRangeWithPointers(
    ColumnStratigraphyState& state, const detail::StratigraphicLayerReadPointers* layerPointers,
    std::uint32_t allocatedLayerCount, std::size_t beginIndex, std::size_t endIndex,
    const ColumnStratigraphyDerivedOutputBuffers& outputs) noexcept {
    const std::size_t columnLimit = std::min(endIndex, state.activeUnitCount.size());
    if (beginIndex >= columnLimit || outputs.cellAreasSquareMeters == nullptr) {
        return;
    }
    if (columnLimit - beginIndex == 1U) {
        evaluateAndWriteColumnStratigraphyDerivedForColumn(state, beginIndex, outputs);
        return;
    }
    const bool writeExposedSurface =
        !state.deferExposedSurfaceRefresh && state.exposedSurface.exposedThicknessMeters.size() >= columnLimit;
    const bool writeEvaporiteAndSoluteTotals =
        state.evaporiteAndSoluteTotals.evaporiteMassPerAreaKilogramsPerSquareMeter.size() >= columnLimit;
    thread_local detail::DerivedRangeTileScratch scratch{};
    for (std::size_t blockBegin = beginIndex; blockBegin < columnLimit; blockBegin += detail::cacheTileColumnCount) {
        const std::size_t count = std::min(detail::cacheTileColumnCount, columnLimit - blockBegin);
        evaluateAndWriteDerivedBlockWithPointers(state, layerPointers, allocatedLayerCount, blockBegin, count,
                                                 writeExposedSurface, writeEvaporiteAndSoluteTotals, outputs, scratch);
    }
}

void evaluateAndWriteColumnStratigraphyDerivedRange(ColumnStratigraphyState& state, std::size_t beginIndex,
                                                    std::size_t endIndex,
                                                    const ColumnStratigraphyDerivedOutputBuffers& outputs) noexcept {
    const std::size_t columnLimit = std::min(endIndex, state.activeUnitCount.size());
    if (beginIndex >= columnLimit || outputs.cellAreasSquareMeters == nullptr) {
        return;
    }
    if (columnLimit - beginIndex == 1U) {
        evaluateAndWriteColumnStratigraphyDerivedForColumn(state, beginIndex, outputs);
        return;
    }
    const std::uint32_t allocatedLayerCount =
        std::min(maximumStratigraphicUnitsPerColumn, static_cast<std::uint32_t>(state.layers.size()));
    std::array<detail::StratigraphicLayerReadPointers, maximumStratigraphicUnitsPerColumn> layerPointers{};
    for (std::uint32_t unitIndex = 0U; unitIndex < allocatedLayerCount; ++unitIndex) {
        layerPointers[unitIndex] = detail::buildLayerReadPointers(state.layers[unitIndex]);
    }
    evaluateAndWriteColumnStratigraphyDerivedRangeWithPointers(state, layerPointers.data(), allocatedLayerCount,
                                                               beginIndex, columnLimit, outputs);
}

} // namespace derivean::simulation::columnStratigraphy
