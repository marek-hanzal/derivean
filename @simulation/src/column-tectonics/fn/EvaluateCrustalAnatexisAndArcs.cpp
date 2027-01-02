// Cohesive overriding-plate arc emplacement at physical Syracuse & Abers (2006) geodesic trench-to-arc distance,
// lower-crustal anatexis, and joint magmatic total-crust ceiling evaluation (364 lines).
#include "column-tectonics/fn/EvaluateCrustalDifferentiationStages.hpp"

#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/ColumnDecompressionMelting.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>

namespace derivean::simulation::columnTectonics::detail {
namespace {

constexpr std::size_t maximumArcSearchVisitedCells = 64U;
constexpr std::uint8_t maximumArcSearchRingDepth = 4U;

struct OverridingArcCandidate {
    std::uint32_t cellIndex = 0U;
    double weight = 0.0;
};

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
    const auto thermalProfile = planetColumns::computeColumnSubMohoThermalProfile(
        columns, index, lithosphereGeometry.totalCrustThicknessMeters);
    const double ironThickness = planetColumns::computeColumnSurfaceIronThicknessMeters(columns, index);
    return basaltBuoyancyFactor * columns.basaltThicknessMeters[index] +
           felsicBuoyancyFactor * columns.felsicThicknessMeters[index] + ironBuoyancyFactor * ironThickness -
           thermalProfile.netTotalThermalSubsidenceMeters;
}

// Syracuse & Abers (2006) global trench-to-volcanic-arc distance kernel (~100-250 km, peak 175 km): suppresses
// cold forearc magmatism (< 65-100 km) and smoothly tapers beyond 240-300 km rear-arc depth.
[[nodiscard]] double computeTrenchToArcDistanceWeight(double geodesicDistanceMeters) noexcept {
    constexpr double coldForearcCutoffMeters = 65'000.0;
    constexpr double rearArcTaperStartMeters = 240'000.0;
    const double forearcRamp =
        math::evaluateSmoothStep(coldForearcCutoffMeters, trenchToArcMinimumDistanceMeters, geodesicDistanceMeters);
    if (!(forearcRamp > 0.0)) {
        return 0.0;
    }
    const double rearArcRetention =
        1.0 -
        math::evaluateSmoothStep(rearArcTaperStartMeters, trenchToArcMaximumDistanceMeters, geodesicDistanceMeters);
    if (!(rearArcRetention > 0.0)) {
        return 0.0;
    }
    const double normalizedOffset =
        (geodesicDistanceMeters - trenchToArcPreferredDistanceMeters) / std::max(trenchToArcDistanceSpreadMeters, 1.0);
    return forearcRamp * rearArcRetention * std::exp(-0.5 * normalizedOffset * normalizedOffset);
}

[[nodiscard]] double computeMaximumCosineToTrenchMidpoints(const core::Vector3Double& candidateDirection,
                                                           const std::array<core::Vector3Double, 6U>& trenchMidpoints,
                                                           std::uint8_t midpointCount) noexcept {
    double maximumCosine = -1.0;
    for (std::uint8_t index = 0U; index < midpointCount; ++index) {
        maximumCosine = std::max(maximumCosine, core::computeDotProduct(candidateDirection, trenchMidpoints[index]));
    }
    return std::clamp(maximumCosine, -1.0, 1.0);
}

[[nodiscard]] double computeMinimumGeodesicDistanceToTrenchMidpointsMeters(
    const core::Vector3Double& candidateDirection, const std::array<core::Vector3Double, 6U>& trenchMidpoints,
    std::uint8_t midpointCount, double planetRadiusMeters) noexcept {
    return planetRadiusMeters *
           std::acos(computeMaximumCosineToTrenchMidpoints(candidateDirection, trenchMidpoints, midpointCount));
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
    const double planetRadiusMeters = std::max(grid.planetRadiusMeters, 1.0);
    const auto& selfDirection = grid.cellDirections[selfColumnIndex];
    workspace.cellSelfArcCeilingMeters[cellIndex] = computeConfinedMagmaticTotalCrustCeilingMeters(
        computeNeighborMeanFelsicMeters(columns, incidentNeighbors, selfColumnIndex));

    const double selfBuoyancyHeight = computeLiveLocalBuoyancyHeightMeters(columns, selfColumnIndex);
    const double slabLoad = delta.slabLoadKilogramsPerSquareMeter;
    const double slabLoadScale = std::max(slabLoad, 1.0e5);
    const auto computeOverridingBaseWeight = [&](std::uint32_t candidateCell) noexcept -> double {
        const double buoyancyAdvantage =
            std::max(0.0, slabLoad - columns.slabPullLoadKilogramsPerSquareMeter[candidateCell]);
        const double elevationAdvantage =
            std::max(0.0, computeLiveLocalBuoyancyHeightMeters(columns, candidateCell) - selfBuoyancyHeight);
        return buoyancyAdvantage / slabLoadScale + elevationAdvantage / 1000.0;
    };

    // Pass A: Seed stack-allocated deterministic BFS from overriding 1-ring neighbors and record trench edge midpoints.
    std::array<std::uint32_t, maximumArcSearchVisitedCells> visitedCells{};
    std::array<std::uint8_t, maximumArcSearchVisitedCells> visitedDepth{};
    std::array<double, maximumArcSearchVisitedCells> visitedOverridingWeight{};
    std::array<core::Vector3Double, 6U> trenchMidpoints{};
    std::uint8_t trenchMidpointCount = 0U;
    std::size_t visitedCount = 0U;

    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[selfColumnIndex];
    const std::size_t selfBaseSlot = cellIndex * 6U;
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t neighborIndex = incidentNeighbors[selfBaseSlot + slot];
        const double overridingBaseWeight = computeOverridingBaseWeight(neighborIndex);
        if (!(overridingBaseWeight > 0.0)) {
            continue;
        }
        const core::Vector3Double rawMidpoint = core::addVectors(selfDirection, grid.cellDirections[neighborIndex]);
        const double midpointLength = core::computeVectorLength(rawMidpoint);
        if (trenchMidpointCount < trenchMidpoints.size()) {
            trenchMidpoints[trenchMidpointCount++] =
                midpointLength > 1.0e-12 ? core::scaleVector(rawMidpoint, 1.0 / midpointLength) : selfDirection;
        }
        if (visitedCount < maximumArcSearchVisitedCells) {
            visitedCells[visitedCount] = neighborIndex;
            visitedDepth[visitedCount] = 1U;
            visitedOverridingWeight[visitedCount] = overridingBaseWeight;
            ++visitedCount;
        }
    }
    if (visitedCount == 0U || trenchMidpointCount == 0U) {
        return;
    }

    // Pass B: Expand up to 4 rings across overriding-plate interior within trenchToArcMaximumDistanceMeters (300 km),
    // never crossing back onto negatively buoyant subducting slab columns.
    const std::size_t seedCount = visitedCount;
    for (std::size_t queueIndex = 0U; queueIndex < visitedCount; ++queueIndex) {
        const std::uint8_t currentDepth = visitedDepth[queueIndex];
        if (currentDepth >= maximumArcSearchRingDepth) {
            continue;
        }
        const std::uint32_t currentCell = visitedCells[queueIndex];
        const double currentDistanceMeters = computeMinimumGeodesicDistanceToTrenchMidpointsMeters(
            grid.cellDirections[currentCell], trenchMidpoints, trenchMidpointCount, planetRadiusMeters);
        if (currentDistanceMeters >= trenchToArcMaximumDistanceMeters) {
            continue;
        }
        const std::uint8_t degree = grid.cellPolygonVertexCounts[currentCell];
        const std::size_t baseSlot = static_cast<std::size_t>(currentCell) * 6U;
        for (std::uint8_t slot = 0U; slot < degree; ++slot) {
            const std::uint32_t nextCell = incidentNeighbors[baseSlot + slot];
            if (nextCell == selfColumnIndex || visitedCount >= maximumArcSearchVisitedCells) {
                continue;
            }
            bool alreadyVisited = false;
            for (std::size_t checkIndex = 0U; checkIndex < visitedCount; ++checkIndex) {
                if (visitedCells[checkIndex] == nextCell) {
                    alreadyVisited = true;
                    break;
                }
            }
            if (alreadyVisited) {
                continue;
            }
            const double nextOverridingWeight = computeOverridingBaseWeight(nextCell);
            if (!(nextOverridingWeight > 0.0)) {
                continue;
            }
            const double nextMaximumTrenchCosine = computeMaximumCosineToTrenchMidpoints(
                grid.cellDirections[nextCell], trenchMidpoints, trenchMidpointCount);
            const double nextSelfCosine =
                std::clamp(core::computeDotProduct(grid.cellDirections[nextCell], selfDirection), -1.0, 1.0);
            const double maximumArcAngleRadians = trenchToArcMaximumDistanceMeters / planetRadiusMeters;
            const double trenchToArcMaximumCosine =
                (maximumArcAngleRadians < std::numbers::pi) ? std::cos(maximumArcAngleRadians) : -1.0;
            // acos is strictly decreasing on [-1, 1]: dist(next, self) > dist(next, trench) <=> cosSelf < cosTrench.
            if (!(nextSelfCosine < nextMaximumTrenchCosine) || nextMaximumTrenchCosine <= trenchToArcMaximumCosine) {
                continue;
            }
            visitedCells[visitedCount] = nextCell;
            visitedDepth[visitedCount] = static_cast<std::uint8_t>(currentDepth + 1U);
            visitedOverridingWeight[visitedCount] = nextOverridingWeight;
            ++visitedCount;
        }
    }

    // Pass C: Score candidates with Syracuse & Abers (2006) trench-to-arc distance kernel + bounded continental focus
    // + confined magmatic ceiling capacity; on coarse meshes (e.g. L3 > 300 km) fall back cleanly to 1-ring seeds.
    std::array<OverridingArcCandidate, maximumArcSearchVisitedCells> candidates{};
    std::size_t candidateCount = 0U;
    const auto scoreCandidates = [&](std::size_t rangeCount, bool applyDistanceKernel) noexcept {
        candidateCount = 0U;
        for (std::size_t index = 0U; index < rangeCount; ++index) {
            const std::uint32_t candidateCell = visitedCells[index];
            double distanceWeight = 1.0;
            if (applyDistanceKernel) {
                const double distanceMeters = computeMinimumGeodesicDistanceToTrenchMidpointsMeters(
                    grid.cellDirections[candidateCell], trenchMidpoints, trenchMidpointCount, planetRadiusMeters);
                distanceWeight = computeTrenchToArcDistanceWeight(distanceMeters);
                if (!(distanceWeight > 0.0)) {
                    continue;
                }
            }
            const double candidateFelsic = columns.felsicThicknessMeters[candidateCell];
            const double candidateTotalCrust = std::max(columns.basaltThicknessMeters[candidateCell] + candidateFelsic,
                                                        candidateCell < columns.crustalTotalThicknessMeters.size()
                                                            ? columns.crustalTotalThicknessMeters[candidateCell]
                                                            : 0.0);
            const double candidateArcCeilingMeters = computeConfinedMagmaticTotalCrustCeilingMeters(
                computeNeighborMeanFelsicMeters(columns, incidentNeighbors, candidateCell));
            const double continentalFocus = 1.0 + 2.0 * (candidateFelsic / (candidateFelsic + 8'000.0));
            const double capacityTaper = std::clamp(
                (candidateArcCeilingMeters - candidateTotalCrust) / std::max(candidateArcCeilingMeters, 1.0), 0.0, 1.0);
            const double weight = visitedOverridingWeight[index] * distanceWeight * continentalFocus * capacityTaper;
            if (weight > 0.0) {
                candidates[candidateCount++] = OverridingArcCandidate{
                    .cellIndex = candidateCell,
                    .weight = weight,
                };
            }
        }
    };

    scoreCandidates(visitedCount, true);
    if (candidateCount == 0U) {
        scoreCandidates(seedCount, false);
    }
    if (candidateCount == 0U) {
        return;
    }

    std::sort(candidates.begin(), candidates.begin() + static_cast<std::ptrdiff_t>(candidateCount),
              [](const OverridingArcCandidate& firstCandidate, const OverridingArcCandidate& secondCandidate) noexcept {
                  if (firstCandidate.weight != secondCandidate.weight) {
                      return firstCandidate.weight > secondCandidate.weight;
                  }
                  return firstCandidate.cellIndex < secondCandidate.cellIndex;
              });

    const std::size_t selectedCount =
        std::min(candidateCount, CrustalDifferentiationWorkspace::maximumOverridingArcTargetsPerTrench);
    double selectedWeightSum = 0.0;
    for (std::size_t slot = 0U; slot < selectedCount; ++slot) {
        selectedWeightSum += candidates[slot].weight;
    }
    if (!(selectedWeightSum > 0.0)) {
        return;
    }

    auto& targetCells = workspace.cellArcTargetCells[cellIndex];
    auto& rawShares = workspace.cellArcRawShares[cellIndex];
    for (std::size_t slot = 0U; slot < selectedCount; ++slot) {
        const std::uint32_t targetCell = candidates[slot].cellIndex;
        // Hildreth & Moorbath (1988) MASH zone & Jagoutz & Kelemen (2015): intra-oceanic island arcs yield ~25% net
        // buoyant felsic crust (75% mafic lower-arc cumulate stays in the mantle), whereas continental-margin
        // Cordilleran arcs (>= 12 km felsic) differentiate and assimilate 100% into buoyant granitoid crust.
        const double mashFelsicEfficiency =
            intraOceanicArcFelsicFraction + (1.0 - intraOceanicArcFelsicFraction) *
                                                math::evaluateSmoothStep(continentalMashArcOnsetFelsicThicknessMeters,
                                                                         continentalMashArcFullFelsicThicknessMeters,
                                                                         columns.felsicThicknessMeters[targetCell]);
        targetCells[slot] = targetCell;
        rawShares[slot] =
            delta.arcFelsicMassKilograms * (candidates[slot].weight / selectedWeightSum) * mashFelsicEfficiency;
    }
    workspace.cellArcTargetCount[cellIndex] = static_cast<std::uint8_t>(selectedCount);
    workspace.cellHasOverridingArc[cellIndex] = 1U;
    delta.hasOverridingArc = true;
}

void computeIncomingArcLimiters(const planetColumns::PlanetColumns& columns,
                                const planetColumns::CompactColumnGridGeometry& compactGeometry,
                                CrustalDifferentiationWorkspace& workspace, core::WorkQueue* workQueue) {
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::uint32_t* incidentNeighbors = compactGeometry.cellIncidentNeighbors.data();
    const std::uint8_t* hasArcPointer = workspace.cellHasOverridingArc.data();

    workspace.cellTotalIncomingArcRawMass.assign(cellCount, 0.0);
    double* totalIncomingRawMass = workspace.cellTotalIncomingArcRawMass.data();
    // Sparse deterministic ascending-sender accumulation guarantees exact 1T == NT bitwise parity for multi-ring arcs.
    for (std::uint32_t sender = 0U; sender < cellCount; ++sender) {
        if (hasArcPointer[sender] == 0U) {
            continue;
        }
        const std::uint8_t targetCount = workspace.cellArcTargetCount[sender];
        const auto& targetCells = workspace.cellArcTargetCells[sender];
        const auto& rawShares = workspace.cellArcRawShares[sender];
        for (std::uint8_t slot = 0U; slot < targetCount; ++slot) {
            totalIncomingRawMass[targetCells[slot]] += rawShares[slot];
        }
    }

    const std::size_t cellChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const std::uint32_t receiver = static_cast<std::uint32_t>(cellIndex);
                const double totalIncoming = totalIncomingRawMass[receiver];
                if (!(totalIncoming > 0.0)) {
                    workspace.cellIncomingArcLimiter[receiver] = 1.0;
                    workspace.cellIncomingArcMass[receiver] = 0.0;
                    continue;
                }
                const double receiverArea = std::max(grid.cellAreasSquareMeters[receiver], 1.0);
                const double receiverTotalCrust =
                    std::max(columns.basaltThicknessMeters[receiver] + columns.felsicThicknessMeters[receiver],
                             receiver < columns.crustalTotalThicknessMeters.size()
                                 ? columns.crustalTotalThicknessMeters[receiver]
                                 : 0.0);
                const double receiverArcCeilingMeters = computeConfinedMagmaticTotalCrustCeilingMeters(
                    computeNeighborMeanFelsicMeters(columns, incidentNeighbors, receiver));
                const double receiverArcheanCratonMass = (workspace.cellBaseActivityFlags[receiver] &
                                                          CrustalDifferentiationWorkspace::activityArcheanTtgBit) != 0U
                                                             ? workspace.cellArcheanTtgMass[receiver]
                                                             : 0.0;
                const double receiverCapacity =
                    std::max(0.0, (receiverArcCeilingMeters - receiverTotalCrust) * felsicDensity * receiverArea -
                                      receiverArcheanCratonMass);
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
