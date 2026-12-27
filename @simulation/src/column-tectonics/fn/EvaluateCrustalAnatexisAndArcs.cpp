#include "column-tectonics/fn/EvaluateCrustalDifferentiationStages.hpp"

#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/ColumnDecompressionMelting.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {
namespace {

[[nodiscard]] double computeNeighborMeanFelsicMeters(const planetColumns::PlanetColumns& columns,
                                                     const std::uint32_t* incidentNeighbors,
                                                     std::uint32_t columnIndex) noexcept {
    const std::uint8_t count = columns.grid->cellPolygonVertexCounts[columnIndex];
    if (count == 0U) {
        return 0.0;
    }
    const std::size_t base = static_cast<std::size_t>(columnIndex) * 6U;
    double sumMeters = 0.0;
    for (std::uint8_t slot = 0U; slot < count; ++slot) {
        sumMeters += columns.felsicThicknessMeters[incidentNeighbors[base + slot]];
    }
    return sumMeters / static_cast<double>(count);
}

[[nodiscard]] double computeLiveLocalBuoyancyHeightMeters(const planetColumns::PlanetColumns& columns,
                                                          std::uint32_t index) noexcept {
    constexpr double mantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double basaltBuoyancyFactor =
        (mantleDensity - planetColumns::referenceBasaltDensityKilogramsPerCubicMeter) / mantleDensity;
    constexpr double felsicBuoyancyFactor =
        (mantleDensity - planetColumns::referenceFelsicDensityKilogramsPerCubicMeter) / mantleDensity;
    constexpr double ironBuoyancyFactor =
        (mantleDensity - planetColumns::referenceIronDensityKilogramsPerCubicMeter) / mantleDensity;
    const auto lithosphereGeometry = planetColumns::computeColumnLithosphereGeometry(columns, index);
    const double ironThickness = planetColumns::computeColumnSurfaceIronThicknessMeters(columns, index);
    const double thermalSubsidence =
        0.5 * planetColumns::mantleThermalExpansionCoefficientPerKelvin *
        std::max(0.0, columns.mantleTemperatureKelvin[index] - columns.surfaceTemperatureKelvin[index]) *
        lithosphereGeometry.thermalLithosphereThicknessMeters;
    const double keelLift = (planetColumns::cratonicKeelDensityDeficitKilogramsPerCubicMeter / mantleDensity) *
                            lithosphereGeometry.effectiveSubMohoKeelThicknessMeters;
    return basaltBuoyancyFactor * columns.basaltThicknessMeters[index] +
           felsicBuoyancyFactor * columns.felsicThicknessMeters[index] + ironBuoyancyFactor * ironThickness -
           std::max(0.0, thermalSubsidence - keelLift);
}

} // namespace

void routeCellSubductionArcMagma(const planetColumns::PlanetColumns& columns,
                                 const planetColumns::CompactColumnGridGeometry& compactGeometry, std::size_t cellIndex,
                                 CrustalDifferentiationWorkspace& workspace, CellDifferentiationDelta& delta) noexcept {
    if (!delta.hasSubductionOrDelamination || !(delta.arcFelsicMassKilograms > 0.0)) {
        return;
    }

    const auto& grid = *columns.grid;
    const std::uint32_t* incidentNeighbors = compactGeometry.cellIncidentNeighbors.data();
    const std::uint32_t selfColumnIndex = static_cast<std::uint32_t>(cellIndex);
    workspace.cellSelfArcCeilingMeters[cellIndex] = computeConfinedMagmaticFelsicCeilingMeters(
        computeNeighborMeanFelsicMeters(columns, incidentNeighbors, selfColumnIndex));

    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
    const std::size_t baseSlot = cellIndex * 6U;
    double overridingWeightSum = 0.0;
    std::array<double, 6U> overridingWeights{};
    const double selfBuoyancyHeight = computeLiveLocalBuoyancyHeightMeters(columns, selfColumnIndex);
    const double slabLoad = delta.slabLoadKilogramsPerSquareMeter;
    const double slabLoadScale = std::max(slabLoad, 1.0e5);

    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t neighborIndex = incidentNeighbors[baseSlot + slot];
        const double buoyancyAdvantage =
            std::max(0.0, slabLoad - columns.slabPullLoadKilogramsPerSquareMeter[neighborIndex]);
        const double elevationAdvantage =
            std::max(0.0, computeLiveLocalBuoyancyHeightMeters(columns, neighborIndex) - selfBuoyancyHeight);
        const double overridingBaseWeight = buoyancyAdvantage / slabLoadScale + elevationAdvantage / 1000.0;
        const double neighborFelsic = columns.felsicThicknessMeters[neighborIndex];
        const double neighborArcCeilingMeters = computeConfinedMagmaticFelsicCeilingMeters(
            computeNeighborMeanFelsicMeters(columns, incidentNeighbors, neighborIndex));
        // Bounded saturating continental focus (<= 3x) with lateral-backstop-confined hydrostatic magmatic ceiling
        // (20 km unconfined -> 36 km Andean continental margin; Stern 2002; Profeta et al. 2015; Ryan 1987) prevents
        // isolated 1-cell oceanic arcs from towering while enabling linear continental cordilleras.
        const double continentalFocus =
            overridingBaseWeight > 0.0 ? (1.0 + 2.0 * (neighborFelsic / (neighborFelsic + 8'000.0))) : 0.0;
        const double capacityTaper =
            std::clamp((neighborArcCeilingMeters - neighborFelsic) / std::max(neighborArcCeilingMeters, 1.0), 0.0, 1.0);
        const double weight = overridingBaseWeight * continentalFocus * capacityTaper;
        overridingWeights[slot] = weight;
        overridingWeightSum += weight;
    }
    if (overridingWeightSum > 0.0) {
        // Emplace 100% of subduction volcanic-arc magma onto the overriding plate wedge (Stern 2002) rather than
        // dumping un-routed remainder onto the subducting oceanic trench floor.
        auto& rawShares = workspace.cellRawOverridingShare[cellIndex];
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            rawShares[slot] = delta.arcFelsicMassKilograms * (overridingWeights[slot] / overridingWeightSum);
        }
        workspace.cellHasOverridingArc[cellIndex] = 1U;
        delta.hasOverridingArc = true;
    }
}

void computeIncomingArcLimiters(const planetColumns::PlanetColumns& columns,
                                const planetColumns::CompactColumnGridGeometry& compactGeometry,
                                CrustalDifferentiationWorkspace& workspace, core::WorkQueue* workQueue) {
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::uint32_t* incidentNeighbors = compactGeometry.cellIncidentNeighbors.data();
    const std::uint8_t* incidentReverseSlots = compactGeometry.cellIncidentReverseSlots.data();
    const std::uint8_t* hasArcPointer = workspace.cellHasOverridingArc.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const std::uint32_t receiver = static_cast<std::uint32_t>(cellIndex);
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[receiver];
                const std::size_t baseSlot = cellIndex * 6U;
                double totalIncoming = 0.0;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t sender = incidentNeighbors[baseSlot + slot];
                    if (hasArcPointer[sender] == 0U) {
                        continue;
                    }
                    const std::uint8_t reverseSlot = incidentReverseSlots[baseSlot + slot];
                    totalIncoming += workspace.cellRawOverridingShare[sender][reverseSlot];
                }
                if (!(totalIncoming > 0.0)) {
                    workspace.cellIncomingArcLimiter[receiver] = 1.0;
                    workspace.cellIncomingArcMass[receiver] = 0.0;
                    continue;
                }
                const double receiverArea = std::max(grid.cellAreasSquareMeters[receiver], 1.0);
                const double receiverArcCeilingMeters = computeConfinedMagmaticFelsicCeilingMeters(
                    computeNeighborMeanFelsicMeters(columns, incidentNeighbors, receiver));
                const double receiverCapacity =
                    std::max(0.0, (receiverArcCeilingMeters - columns.felsicThicknessMeters[receiver]) * felsicDensity *
                                          receiverArea -
                                      workspace.cellArcheanTtgMass[receiver]);
                const double mantleMass = columns.mantleMassKilograms[receiver];
                const double maximumIncoming = std::min(receiverCapacity, 0.10 * mantleMass);
                const double incomingLimiter =
                    totalIncoming > maximumIncoming ? (maximumIncoming / totalIncoming) : 1.0;
                workspace.cellIncomingArcLimiter[receiver] = incomingLimiter;
                workspace.cellIncomingArcMass[receiver] = totalIncoming * incomingLimiter;
                workspace.cellMantleSpecificEnergy[receiver] =
                    columns.mantleInternalEnergyJoules[receiver] / std::max(mantleMass, 1.0);
            }
        });
}

} // namespace derivean::simulation::columnTectonics::detail
