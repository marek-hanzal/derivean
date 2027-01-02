// Cohesive register-bounded Google Highway SIMD planetary mass/energy balance and validator (344 lines; see
// docs/credits.md: Google Highway): splits 22 compensated sums into 3 L1-resident passes of <= 8 accumulators each.
#include "planet-columns/fn/PlanetColumnBalance.hpp"

#include "column-stratigraphy/fn/ColumnStratigraphyEvaporiteAndSoluteView.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/ColumnMechanicalEnergy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/HighwayCompensatedReduction.hpp"
#include "planet-columns/fn/HighwayPlanetColumnValidation.hpp"
#include "planet-columns/fn/PlanetColumnBalanceInternal.hpp"
#include "planet-columns/schema/ChunkBalanceTotals.hpp"
#include "planet-columns/schema/CompensatedBalanceAccumulator.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>
#include <limits>
#include <utility>

namespace derivean::simulation::planetColumns {
namespace {

inline void accumulateScalarColumnIntoBalance(
    const PlanetColumns& columns, const double* solidAngles, const double* cellAreas,
    const columnStratigraphy::ColumnStratigraphyEvaporiteAndSoluteTotalsView& evaporiteAndSoluteView,
    std::size_t columnIndex, CompensatedBalanceAccumulator& accumulator) noexcept {
    world::accumulate(accumulator.mantleMass, columns.mantleMassKilograms[columnIndex]);
    world::accumulate(accumulator.basaltMass, columns.basaltMassKilograms[columnIndex]);
    world::accumulate(accumulator.felsicMass, columns.felsicMassKilograms[columnIndex]);
    world::accumulate(accumulator.surfaceIronMass, columns.surfaceIronMassKilograms[columnIndex]);
    world::accumulate(accumulator.crustalPoreFluidMass, columns.crustalPoreFluidMassKilograms[columnIndex]);
    const double cellArea = std::max(cellAreas[columnIndex], 0.0);
    double columnEvaporitePerArea = 0.0;
    double columnCarbonateSolutePerArea = 0.0;
    double columnSilicaSolutePerArea = 0.0;
    double columnHaliteSolutePerArea = 0.0;
    columnStratigraphy::readColumnEvaporiteAndSolutePerArea(columns.stratigraphy, evaporiteAndSoluteView, columnIndex,
                                                            columnEvaporitePerArea, columnCarbonateSolutePerArea,
                                                            columnSilicaSolutePerArea, columnHaliteSolutePerArea);
    if (columnEvaporitePerArea != 0.0) {
        world::accumulate(accumulator.spatialEvaporiteMass, columnEvaporitePerArea * cellArea);
    }
    if (columnCarbonateSolutePerArea != 0.0) {
        world::accumulate(accumulator.crustalPoreCarbonateSoluteMass, columnCarbonateSolutePerArea * cellArea);
    }
    if (columnSilicaSolutePerArea != 0.0) {
        world::accumulate(accumulator.crustalPoreSilicaAndIronSoluteMass, columnSilicaSolutePerArea * cellArea);
    }
    if (columnHaliteSolutePerArea != 0.0) {
        world::accumulate(accumulator.crustalPoreHaliteSoluteMass, columnHaliteSolutePerArea * cellArea);
    }
    const double solidAngle = solidAngles[columnIndex];
    const double columnWaterMass = columns.waterMassKilograms[columnIndex];
    const double columnIceMass = columns.surfaceIceMassKilograms[columnIndex];
    world::accumulate(accumulator.waterMass, columnWaterMass);
    world::accumulate(accumulator.surfaceIceMass, columnIceMass);
    if (!(columnWaterMass > 0.0) && columnIceMass > 0.0) {
        world::accumulate(accumulator.continentalIceMass, columnIceMass);
    }
    world::accumulate(accumulator.spatialCrustCarbonateMass,
                      columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex]);
    world::accumulate(accumulator.spatialVegetationCarbonMass, columns.vegetationCarbonMassKilograms[columnIndex]);
    if (columnWaterMass > 0.0) {
        world::accumulate(accumulator.weightedSeaIceSolidAngle, solidAngle * columns.surfaceIceFraction[columnIndex]);
    }
    world::accumulate(accumulator.mantleEnergy, columns.mantleInternalEnergyJoules[columnIndex]);
    world::accumulate(accumulator.crustEnergy, columns.crustInternalEnergyJoules[columnIndex]);
    world::accumulate(accumulator.totalAbsoluteBasalHeatPowerWatts,
                      cellArea * std::abs(columns.basalHeatFluxWattsPerSquareMeter[columnIndex]));
    world::accumulate(accumulator.totalNetSurfaceHeatPowerWatts,
                      cellArea * columns.surfaceHeatFluxWattsPerSquareMeter[columnIndex]);
    accumulator.maximumCrustAgeSeconds =
        std::max(accumulator.maximumCrustAgeSeconds, columns.crustAgeSeconds[columnIndex]);

    const double surfaceTemperature = columns.surfaceTemperatureKelvin[columnIndex];
    const double mantleTemperature = columns.mantleTemperatureKelvin[columnIndex];
    const double elevation = columns.elevationMeters[columnIndex];
    world::accumulate(accumulator.weightedSurfaceTemperature, solidAngle * surfaceTemperature);
    world::accumulate(accumulator.weightedMantleTemperature, solidAngle * mantleTemperature);
    world::accumulate(accumulator.solidAngleSum, solidAngle);

    accumulator.minimumSurfaceTemperature = std::min(accumulator.minimumSurfaceTemperature, surfaceTemperature);
    accumulator.maximumSurfaceTemperature = std::max(accumulator.maximumSurfaceTemperature, surfaceTemperature);
    accumulator.minimumElevation = std::min(accumulator.minimumElevation, elevation);
    accumulator.maximumElevation = std::max(accumulator.maximumElevation, elevation);
}

// Register-pressure-bounded Highway SIMD balance reduction over [beginIndex, vectorEnd): splits the 22 compensated
// accumulators into three L1-resident passes of <= 8 accumulators each so NEON and AVX2 keep every accumulator in
// SIMD registers with zero stack spill traffic while preserving exact chunked 1T == NT bitwise parity.
inline void accumulateVectorSliceIntoBalance(
    const PlanetColumns& columns, const double* solidAngles, const double* cellAreas,
    const columnStratigraphy::ColumnStratigraphyEvaporiteAndSoluteTotalsView& evaporiteAndSoluteView,
    std::size_t beginIndex, std::size_t vectorEnd, CompensatedBalanceAccumulator& accumulator) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::ScalableTag<double> doubleTag;
    const std::size_t laneCount = highway::Lanes(doubleTag);
    const auto zeroVector = highway::Zero(doubleTag);

    {
        HighwayCompensatedAccumulator mantleMassSum(doubleTag);
        HighwayCompensatedAccumulator basaltMassSum(doubleTag);
        HighwayCompensatedAccumulator felsicMassSum(doubleTag);
        HighwayCompensatedAccumulator surfaceIronMassSum(doubleTag);
        HighwayCompensatedAccumulator poreFluidMassSum(doubleTag);
        HighwayCompensatedAccumulator crustCarbonateSum(doubleTag);
        HighwayCompensatedAccumulator vegetationCarbonSum(doubleTag);
        for (std::size_t columnIndex = beginIndex; columnIndex < vectorEnd; columnIndex += laneCount) {
            mantleMassSum.accumulate(highway::LoadU(doubleTag, columns.mantleMassKilograms.data() + columnIndex));
            basaltMassSum.accumulate(highway::LoadU(doubleTag, columns.basaltMassKilograms.data() + columnIndex));
            felsicMassSum.accumulate(highway::LoadU(doubleTag, columns.felsicMassKilograms.data() + columnIndex));
            surfaceIronMassSum.accumulate(
                highway::LoadU(doubleTag, columns.surfaceIronMassKilograms.data() + columnIndex));
            poreFluidMassSum.accumulate(
                highway::LoadU(doubleTag, columns.crustalPoreFluidMassKilograms.data() + columnIndex));
            crustCarbonateSum.accumulate(
                highway::LoadU(doubleTag, columns.crustCarbonateCarbonDioxideMassKilograms.data() + columnIndex));
            vegetationCarbonSum.accumulate(
                highway::LoadU(doubleTag, columns.vegetationCarbonMassKilograms.data() + columnIndex));
        }
        mantleMassSum.flushInto(accumulator.mantleMass);
        basaltMassSum.flushInto(accumulator.basaltMass);
        felsicMassSum.flushInto(accumulator.felsicMass);
        surfaceIronMassSum.flushInto(accumulator.surfaceIronMass);
        poreFluidMassSum.flushInto(accumulator.crustalPoreFluidMass);
        crustCarbonateSum.flushInto(accumulator.spatialCrustCarbonateMass);
        vegetationCarbonSum.flushInto(accumulator.spatialVegetationCarbonMass);
    }

    {
        HighwayCompensatedAccumulator evaporiteMassSum(doubleTag);
        HighwayCompensatedAccumulator carbonateSoluteSum(doubleTag);
        HighwayCompensatedAccumulator silicaSoluteSum(doubleTag);
        HighwayCompensatedAccumulator haliteSoluteSum(doubleTag);
        HighwayCompensatedAccumulator waterMassSum(doubleTag);
        HighwayCompensatedAccumulator surfaceIceMassSum(doubleTag);
        HighwayCompensatedAccumulator continentalIceMassSum(doubleTag);
        HighwayCompensatedAccumulator weightedSeaIceSum(doubleTag);
        for (std::size_t columnIndex = beginIndex; columnIndex < vectorEnd; columnIndex += laneCount) {
            const auto areaVector = highway::Max(highway::LoadU(doubleTag, cellAreas + columnIndex), zeroVector);
            const auto solidAngleVector = highway::LoadU(doubleTag, solidAngles + columnIndex);
            const auto waterVector = highway::LoadU(doubleTag, columns.waterMassKilograms.data() + columnIndex);
            const auto iceVector = highway::LoadU(doubleTag, columns.surfaceIceMassKilograms.data() + columnIndex);
            const auto hasWaterMask = highway::Gt(waterVector, zeroVector);
            const auto continentalIceMask = highway::AndNot(hasWaterMask, highway::Gt(iceVector, zeroVector));
            evaporiteMassSum.accumulate(highway::Mul(
                highway::LoadU(doubleTag, evaporiteAndSoluteView.evaporitePerArea + columnIndex), areaVector));
            carbonateSoluteSum.accumulate(highway::Mul(
                highway::LoadU(doubleTag, evaporiteAndSoluteView.dissolvedCarbonateSolutePerArea + columnIndex),
                areaVector));
            silicaSoluteSum.accumulate(highway::Mul(
                highway::LoadU(doubleTag, evaporiteAndSoluteView.dissolvedSilicaSolutePerArea + columnIndex),
                areaVector));
            haliteSoluteSum.accumulate(highway::Mul(
                highway::LoadU(doubleTag, evaporiteAndSoluteView.dissolvedHaliteSolutePerArea + columnIndex),
                areaVector));
            waterMassSum.accumulate(waterVector);
            surfaceIceMassSum.accumulate(iceVector);
            continentalIceMassSum.accumulate(highway::IfThenElseZero(continentalIceMask, iceVector));
            weightedSeaIceSum.accumulate(highway::IfThenElseZero(
                hasWaterMask,
                highway::Mul(solidAngleVector,
                             highway::LoadU(doubleTag, columns.surfaceIceFraction.data() + columnIndex))));
        }
        evaporiteMassSum.flushInto(accumulator.spatialEvaporiteMass);
        carbonateSoluteSum.flushInto(accumulator.crustalPoreCarbonateSoluteMass);
        silicaSoluteSum.flushInto(accumulator.crustalPoreSilicaAndIronSoluteMass);
        haliteSoluteSum.flushInto(accumulator.crustalPoreHaliteSoluteMass);
        waterMassSum.flushInto(accumulator.waterMass);
        surfaceIceMassSum.flushInto(accumulator.surfaceIceMass);
        continentalIceMassSum.flushInto(accumulator.continentalIceMass);
        weightedSeaIceSum.flushInto(accumulator.weightedSeaIceSolidAngle);
    }

    {
        HighwayCompensatedAccumulator mantleEnergySum(doubleTag);
        HighwayCompensatedAccumulator crustEnergySum(doubleTag);
        HighwayCompensatedAccumulator absoluteBasalHeatSum(doubleTag);
        HighwayCompensatedAccumulator netSurfaceHeatSum(doubleTag);
        HighwayCompensatedAccumulator weightedSurfaceTemperatureSum(doubleTag);
        HighwayCompensatedAccumulator weightedMantleTemperatureSum(doubleTag);
        HighwayCompensatedAccumulator solidAngleSum(doubleTag);
        auto maximumCrustAgeVector = zeroVector;
        auto minimumSurfaceTemperatureVector = highway::Set(doubleTag, std::numeric_limits<double>::infinity());
        auto maximumSurfaceTemperatureVector = highway::Set(doubleTag, -std::numeric_limits<double>::infinity());
        auto minimumElevationVector = highway::Set(doubleTag, std::numeric_limits<double>::infinity());
        auto maximumElevationVector = highway::Set(doubleTag, -std::numeric_limits<double>::infinity());

        for (std::size_t columnIndex = beginIndex; columnIndex < vectorEnd; columnIndex += laneCount) {
            const auto areaVector = highway::Max(highway::LoadU(doubleTag, cellAreas + columnIndex), zeroVector);
            const auto solidAngleVector = highway::LoadU(doubleTag, solidAngles + columnIndex);
            const auto surfaceTemperatureVector =
                highway::LoadU(doubleTag, columns.surfaceTemperatureKelvin.data() + columnIndex);
            const auto mantleTemperatureVector =
                highway::LoadU(doubleTag, columns.mantleTemperatureKelvin.data() + columnIndex);
            const auto elevationVector = highway::LoadU(doubleTag, columns.elevationMeters.data() + columnIndex);

            mantleEnergySum.accumulate(
                highway::LoadU(doubleTag, columns.mantleInternalEnergyJoules.data() + columnIndex));
            crustEnergySum.accumulate(
                highway::LoadU(doubleTag, columns.crustInternalEnergyJoules.data() + columnIndex));
            absoluteBasalHeatSum.accumulate(highway::Mul(
                areaVector, highway::Abs(highway::LoadU(doubleTag, columns.basalHeatFluxWattsPerSquareMeter.data() +
                                                                       columnIndex))));
            netSurfaceHeatSum.accumulate(highway::Mul(
                areaVector,
                highway::LoadU(doubleTag, columns.surfaceHeatFluxWattsPerSquareMeter.data() + columnIndex)));
            weightedSurfaceTemperatureSum.accumulate(highway::Mul(solidAngleVector, surfaceTemperatureVector));
            weightedMantleTemperatureSum.accumulate(highway::Mul(solidAngleVector, mantleTemperatureVector));
            solidAngleSum.accumulate(solidAngleVector);

            maximumCrustAgeVector = highway::Max(
                maximumCrustAgeVector, highway::LoadU(doubleTag, columns.crustAgeSeconds.data() + columnIndex));
            minimumSurfaceTemperatureVector = highway::Min(minimumSurfaceTemperatureVector, surfaceTemperatureVector);
            maximumSurfaceTemperatureVector = highway::Max(maximumSurfaceTemperatureVector, surfaceTemperatureVector);
            minimumElevationVector = highway::Min(minimumElevationVector, elevationVector);
            maximumElevationVector = highway::Max(maximumElevationVector, elevationVector);
        }
        mantleEnergySum.flushInto(accumulator.mantleEnergy);
        crustEnergySum.flushInto(accumulator.crustEnergy);
        absoluteBasalHeatSum.flushInto(accumulator.totalAbsoluteBasalHeatPowerWatts);
        netSurfaceHeatSum.flushInto(accumulator.totalNetSurfaceHeatPowerWatts);
        weightedSurfaceTemperatureSum.flushInto(accumulator.weightedSurfaceTemperature);
        weightedMantleTemperatureSum.flushInto(accumulator.weightedMantleTemperature);
        solidAngleSum.flushInto(accumulator.solidAngleSum);
        accumulator.maximumCrustAgeSeconds =
            std::max(accumulator.maximumCrustAgeSeconds, highway::ReduceMax(doubleTag, maximumCrustAgeVector));
        accumulator.minimumSurfaceTemperature = std::min(
            accumulator.minimumSurfaceTemperature, highway::ReduceMin(doubleTag, minimumSurfaceTemperatureVector));
        accumulator.maximumSurfaceTemperature = std::max(
            accumulator.maximumSurfaceTemperature, highway::ReduceMax(doubleTag, maximumSurfaceTemperatureVector));
        accumulator.minimumElevation =
            std::min(accumulator.minimumElevation, highway::ReduceMin(doubleTag, minimumElevationVector));
        accumulator.maximumElevation =
            std::max(accumulator.maximumElevation, highway::ReduceMax(doubleTag, maximumElevationVector));
    }
}

template <bool ValidateColumns>
void accumulatePlanetColumnBalanceChunks(const PlanetColumns& columns, std::size_t cellCount, std::size_t chunkSize,
                                         ChunkBalanceTotals* chunkTotals, core::WorkQueue* workQueue) {
    const double* solidAngles = columns.grid->cellSolidAnglesSteradians.data();
    const double* cellAreas = columns.grid->cellAreasSquareMeters.data();
    const auto evaporiteAndSoluteView =
        columnStratigraphy::buildColumnStratigraphyEvaporiteAndSoluteTotalsView(columns.stratigraphy, cellCount);

    dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            namespace highway = hwy::HWY_NAMESPACE;
            const highway::ScalableTag<double> doubleTag;
            const std::size_t laneCount = highway::Lanes(doubleTag);
            CompensatedBalanceAccumulator accumulator{};
            std::size_t columnIndex = beginIndex;

            if (laneCount <= 16U && evaporiteAndSoluteView.hasCachedTotals) {
                const std::size_t fullVectorCount = (endIndex - beginIndex) / laneCount;
                const std::size_t vectorEnd = beginIndex + fullVectorCount * laneCount;
                if constexpr (ValidateColumns) {
                    if (vectorEnd > beginIndex &&
                        !detail::arePlanetColumnChunkFieldsValidHighway(columns, beginIndex, vectorEnd)) {
                        for (std::size_t validateIndex = beginIndex; validateIndex < vectorEnd; ++validateIndex) {
                            if (!detail::isValidColumnAtIndex(columns, validateIndex)) {
                                chunkTotals[chunkIndex].firstFailedColumn = validateIndex;
                                return;
                            }
                        }
                    }
                }
                if (vectorEnd > beginIndex) {
                    accumulateVectorSliceIntoBalance(columns, solidAngles, cellAreas, evaporiteAndSoluteView,
                                                     beginIndex, vectorEnd, accumulator);
                    columnIndex = vectorEnd;
                }
            }

            for (; columnIndex < endIndex; ++columnIndex) {
                if constexpr (ValidateColumns) {
                    if (!detail::isValidColumnAtIndex(columns, columnIndex)) {
                        chunkTotals[chunkIndex].firstFailedColumn = columnIndex;
                        return;
                    }
                }
                accumulateScalarColumnIntoBalance(columns, solidAngles, cellAreas, evaporiteAndSoluteView, columnIndex,
                                                  accumulator);
            }
            for (std::size_t mechanicalIndex = beginIndex; mechanicalIndex < endIndex; ++mechanicalIndex) {
                const auto mechanical =
                    computeColumnMechanicalEnergyBreakdown(columns, static_cast<std::uint32_t>(mechanicalIndex));
                world::accumulate(accumulator.lithosphericGravitationalPotentialEnergy,
                                  mechanical.gravitationalPotentialEnergyJoules);
                world::accumulate(accumulator.lithosphericKineticEnergy, mechanical.lithosphericKineticEnergyJoules);
                world::accumulate(accumulator.mantleKineticEnergy, mechanical.mantleKineticEnergyJoules);
            }
            chunkTotals[chunkIndex] = detail::combineChunkBalanceTotals(accumulator, cellCount);
        });
}

} // namespace

PlanetColumnBalance computePlanetColumnBalance(const PlanetColumns& columns, core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = columns.columnCount();
    if (cellCount == 0U) {
        PlanetColumnBalance balance{};
        detail::populatePlanetColumnBalanceGlobalLedgers(columns, balance);
        balance.totalMassKilograms = balance.coreMassKilograms;
        balance.totalInternalEnergyJoules = balance.coreInternalEnergyJoules;
        balance.totalMechanicalEnergyJoules = 0.0;
        balance.totalEnergyJoules = balance.totalInternalEnergyJoules;
        return balance;
    }

    const std::size_t chunkSize = chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = computeDeterministicChunkCount(cellCount, chunkSize);
    DeterministicChunkBuffer<ChunkBalanceTotals> chunkTotalsBuffer(chunkCount);
    accumulatePlanetColumnBalanceChunks<false>(columns, cellCount, chunkSize, chunkTotalsBuffer.data(), workQueue);
    return detail::finalizePlanetColumnBalanceFromChunks(columns, chunkTotalsBuffer.data(), chunkCount);
}

std::expected<PlanetColumnBalance, std::string> validateAndComputePlanetColumnBalance(const PlanetColumns& columns,
                                                                                      core::WorkQueue* workQueue) {
    if (auto validScalars = detail::validatePlanetColumnsScalarsAndLedgers(columns, workQueue); !validScalars) {
        return std::unexpected(std::move(validScalars.error()));
    }
    const std::size_t cellCount = columns.grid->totalCellCount;
    const std::size_t chunkSize = chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = computeDeterministicChunkCount(cellCount, chunkSize);
    DeterministicChunkBuffer<ChunkBalanceTotals> chunkTotalsBuffer(chunkCount);
    accumulatePlanetColumnBalanceChunks<true>(columns, cellCount, chunkSize, chunkTotalsBuffer.data(), workQueue);
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        if (chunkTotalsBuffer[chunkIndex].firstFailedColumn < cellCount) {
            return std::unexpected(std::format("PlanetColumns validation failed at column {}",
                                               chunkTotalsBuffer[chunkIndex].firstFailedColumn));
        }
    }
    return detail::finalizePlanetColumnBalanceFromChunks(columns, chunkTotalsBuffer.data(), chunkCount);
}

} // namespace derivean::simulation::planetColumns
