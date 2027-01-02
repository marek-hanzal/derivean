// Cohesive local mechanical energy (lithospheric GPE + kinetic) capture and 106-bit TwoSum reconciler (267 lines).
#include "planet-columns/fn/ColumnMechanicalEnergy.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::planetColumns {
namespace {

thread_local std::uint32_t activeMechanicalEnergyCaptureDepth = 0U;

struct ChunkMechanicalReconciliationTotals {
    double roundingRemainderJoules = 0.0;
    double roundingRemainderCompensationJoules = 0.0;
    double mechanicalToInternalWorkJoules = 0.0;
    double mechanicalToInternalWorkCompensationJoules = 0.0;
    double viscousMechanicalDissipationJoules = 0.0;
    double viscousMechanicalDissipationCompensationJoules = 0.0;
    double buoyancyMechanicalWorkJoules = 0.0;
    double buoyancyMechanicalWorkCompensationJoules = 0.0;
};

inline void accumulateCompensatedPair(double& sumInOut, double& compensationInOut, double value) noexcept {
    world::CompensatedSum compensated{
        .sum = sumInOut,
        .remainder = compensationInOut,
    };
    world::accumulate(compensated, value);
    sumInOut = compensated.sum;
    compensationInOut = compensated.remainder;
}

} // namespace

ColumnMechanicalEnergyBreakdown computeColumnMechanicalEnergyBreakdown(const PlanetColumns& columns,
                                                                       std::uint32_t columnIndex,
                                                                       double elapsedSeconds) noexcept {
    const double cellAreaSquareMeters = std::max(columns.grid->cellAreasSquareMeters[columnIndex], 0.0);
    const double gravitationalPotentialEnergyJoules =
        cellAreaSquareMeters *
        computeColumnLithosphericGravitationalPotentialEnergyPerSquareMeter(columns, columnIndex, elapsedSeconds);

    const double totalCrustThicknessMeters = columns.crustalTotalThicknessMeters[columnIndex];
    const auto geometry =
        computeColumnLithosphereGeometryForCrustThickness(columns, columnIndex, totalCrustThicknessMeters);
    const double subMohoThicknessMeters =
        std::max(0.0, geometry.thermalLithosphereThicknessMeters - geometry.totalCrustThicknessMeters);
    const double effectiveKeelThicknessMeters =
        std::clamp(geometry.effectiveSubMohoKeelThicknessMeters, 0.0, subMohoThicknessMeters);
    const double subMohoMantleMassPerAreaKilogramsPerSquareMeter =
        std::max(0.0, referenceMantleDensityKilogramsPerCubicMeter * subMohoThicknessMeters -
                          cratonicKeelDensityDeficitKilogramsPerCubicMeter * effectiveKeelThicknessMeters);
    const double mantleMassKilograms = std::max(0.0, columns.mantleMassKilograms[columnIndex]);
    const double subMohoMantleMassKilograms =
        std::min(mantleMassKilograms, cellAreaSquareMeters * subMohoMantleMassPerAreaKilogramsPerSquareMeter);
    const double crustalMassKilograms =
        cellAreaSquareMeters * std::max(0.0, columns.crustalTotalMassPerAreaKilogramsPerSquareMeter[columnIndex]);
    const double lithosphericMassKilograms = crustalMassKilograms + subMohoMantleMassKilograms;
    const double convectingMantleMassKilograms = std::max(0.0, mantleMassKilograms - subMohoMantleMassKilograms);

    const double plateVelocityEast = columns.plateVelocityEastMetersPerSecond[columnIndex];
    const double plateVelocityNorth = columns.plateVelocityNorthMetersPerSecond[columnIndex];
    const double plateSpeedSquared = plateVelocityEast * plateVelocityEast + plateVelocityNorth * plateVelocityNorth;
    const double mantleVelocityEast = columns.mantleVelocityEastMetersPerSecond[columnIndex];
    const double mantleVelocityNorth = columns.mantleVelocityNorthMetersPerSecond[columnIndex];
    const double mantleSpeedSquared =
        mantleVelocityEast * mantleVelocityEast + mantleVelocityNorth * mantleVelocityNorth;

    return ColumnMechanicalEnergyBreakdown{
        .gravitationalPotentialEnergyJoules = gravitationalPotentialEnergyJoules,
        .lithosphericKineticEnergyJoules = 0.5 * lithosphericMassKilograms * plateSpeedSquared,
        .mantleKineticEnergyJoules = 0.5 * convectingMantleMassKilograms * mantleSpeedSquared,
    };
}

ColumnMechanicalEnergyCapture::ColumnMechanicalEnergyCapture(const PlanetColumns& columns, core::WorkQueue* workQueue)
    : beforeMechanicalComponentsJoules(
          (activeMechanicalEnergyCaptureDepth == 0U && columns.grid && columns.columnCount() > 0U)
              ? (3U * static_cast<std::size_t>(columns.columnCount()))
              : 0U) {
    ++activeMechanicalEnergyCaptureDepth;
    enteredNestingScope = true;
    if (activeMechanicalEnergyCaptureDepth > 1U || !columns.grid || columns.columnCount() == 0U) {
        return;
    }
    capturedColumnCount = columns.columnCount();
    auto& components = beforeMechanicalComponentsJoules.get();
    components.resize(3U * static_cast<std::size_t>(capturedColumnCount));
    double* componentsData = components.data();
    const std::size_t chunkSize = chooseDeterministicColumnChunkSize(capturedColumnCount);
    dispatchDeterministicChunks(capturedColumnCount, chunkSize, workQueue,
                                [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                                    for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                                        const auto breakdown = computeColumnMechanicalEnergyBreakdown(
                                            columns, static_cast<std::uint32_t>(columnIndex));
                                        const std::size_t baseOffset = 3U * columnIndex;
                                        componentsData[baseOffset] = breakdown.gravitationalPotentialEnergyJoules;
                                        componentsData[baseOffset + 1U] = breakdown.lithosphericKineticEnergyJoules;
                                        componentsData[baseOffset + 2U] = breakdown.mantleKineticEnergyJoules;
                                    }
                                });
    pendingReconciliation = true;
}

ColumnMechanicalEnergyCapture::~ColumnMechanicalEnergyCapture() noexcept {
    if (enteredNestingScope && activeMechanicalEnergyCaptureDepth > 0U) {
        --activeMechanicalEnergyCaptureDepth;
    }
}

void reconcileColumnMechanicalEnergy(PlanetColumns& columns, ColumnMechanicalEnergyCapture& capture,
                                     core::WorkQueue* workQueue) {
    if (!capture.pendingReconciliation) {
        return;
    }
    capture.pendingReconciliation = false;
    if (!columns.grid || columns.columnCount() != capture.capturedColumnCount || capture.capturedColumnCount == 0U) {
        return;
    }

    const std::uint32_t cellCount = capture.capturedColumnCount;
    const double* beforeComponents = capture.beforeMechanicalComponentsJoules.get().data();
    const double* cellAreas = columns.grid->cellAreasSquareMeters.data();
    const std::size_t chunkSize = chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = computeDeterministicChunkCount(cellCount, chunkSize);
    DeterministicChunkBuffer<ChunkMechanicalReconciliationTotals> chunkTotalsBuffer(chunkCount);
    ChunkMechanicalReconciliationTotals* chunkTotals = chunkTotalsBuffer.data();

    dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localRoundingRemainder{};
            world::CompensatedSum localMechanicalToInternal{};
            world::CompensatedSum localViscousDissipation{};
            world::CompensatedSum localBuoyancyWork{};

            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                const std::uint32_t columnUnsigned = static_cast<std::uint32_t>(columnIndex);
                const std::size_t baseOffset = 3U * columnIndex;
                const double beforeGravitationalPotential = beforeComponents[baseOffset];
                const double beforeLithosphericKinetic = beforeComponents[baseOffset + 1U];
                const double beforeMantleKinetic = beforeComponents[baseOffset + 2U];

                const auto initialAfter = computeColumnMechanicalEnergyBreakdown(columns, columnUnsigned);
                const double initialDeltaGravitationalPotential =
                    initialAfter.gravitationalPotentialEnergyJoules - beforeGravitationalPotential;
                const double deltaKineticEnergy =
                    (initialAfter.lithosphericKineticEnergyJoules - beforeLithosphericKinetic) +
                    (initialAfter.mantleKineticEnergyJoules - beforeMantleKinetic);
                const double initialDeltaMechanical = initialDeltaGravitationalPotential + deltaKineticEnergy;
                if (initialDeltaMechanical == 0.0 || !std::isfinite(initialDeltaMechanical)) {
                    continue;
                }

                const double mantleMassKilograms = columns.mantleMassKilograms[columnIndex];
                const double baseMantleEnergyJoules = columns.mantleInternalEnergyJoules[columnIndex];
                if (!(mantleMassKilograms > 0.0) || !std::isfinite(baseMantleEnergyJoules) ||
                    baseMantleEnergyJoules < 0.0) {
                    continue;
                }

                const double cellAreaSquareMeters = std::max(cellAreas[columnIndex], 0.0);
                const double convergenceScaleJoules =
                    std::max({std::abs(beforeGravitationalPotential),
                              std::abs(initialAfter.gravitationalPotentialEnergyJoules), 1.0});
                const double minimumAllowedMantleEnergyDeltaJoules = -0.5 * baseMantleEnergyJoules;
                double mantleEnergyDeltaJoules = -initialDeltaMechanical;
                for (std::uint32_t iteration = 0U; iteration < 6U; ++iteration) {
                    const double trialMantleEnergyDeltaJoules =
                        std::max(mantleEnergyDeltaJoules, minimumAllowedMantleEnergyDeltaJoules);
                    const double trialMantleEnergy = baseMantleEnergyJoules + trialMantleEnergyDeltaJoules;
                    columns.mantleTemperatureKelvin[columnIndex] =
                        invertMantleSpecificEnthalpy(trialMantleEnergy / mantleMassKilograms).temperatureKelvin;
                    const double updatedGravitationalPotential =
                        cellAreaSquareMeters *
                        computeColumnLithosphericGravitationalPotentialEnergyPerSquareMeter(columns, columnUnsigned);
                    const double nextMantleEnergyDeltaJoules =
                        -((updatedGravitationalPotential - beforeGravitationalPotential) + deltaKineticEnergy);
                    const double iterationShift = std::abs(nextMantleEnergyDeltaJoules - mantleEnergyDeltaJoules);
                    mantleEnergyDeltaJoules = nextMantleEnergyDeltaJoules;
                    if (iterationShift <= 1.0e-15 * convergenceScaleJoules) {
                        break;
                    }
                }

                const bool wasClamped = mantleEnergyDeltaJoules < minimumAllowedMantleEnergyDeltaJoules;
                const double finalMantleEnergyDeltaJoules =
                    wasClamped ? minimumAllowedMantleEnergyDeltaJoules : mantleEnergyDeltaJoules;
                const double solvedMantleEnergyJoules = baseMantleEnergyJoules + finalMantleEnergyDeltaJoules;
                const double appliedMantleDelta = solvedMantleEnergyJoules - baseMantleEnergyJoules;
                const double virtualTerm = solvedMantleEnergyJoules - appliedMantleDelta;
                const double roundingRemainder =
                    (baseMantleEnergyJoules - virtualTerm) + (finalMantleEnergyDeltaJoules - appliedMantleDelta);

                columns.mantleInternalEnergyJoules[columnIndex] = solvedMantleEnergyJoules;
                columns.mantleTemperatureKelvin[columnIndex] =
                    invertMantleSpecificEnthalpy(solvedMantleEnergyJoules / mantleMassKilograms).temperatureKelvin;

                const double committedGravitationalPotential =
                    cellAreaSquareMeters *
                    computeColumnLithosphericGravitationalPotentialEnergyPerSquareMeter(columns, columnUnsigned);
                const double committedDeltaMechanical =
                    (committedGravitationalPotential - beforeGravitationalPotential) + deltaKineticEnergy;
                const double effectiveMechanicalToInternal =
                    wasClamped ? finalMantleEnergyDeltaJoules : -committedDeltaMechanical;
                const double residualCorrection =
                    wasClamped ? 0.0 : (-committedDeltaMechanical - finalMantleEnergyDeltaJoules);

                world::accumulate(localRoundingRemainder, roundingRemainder + residualCorrection);
                world::accumulate(localMechanicalToInternal, effectiveMechanicalToInternal);
                if (effectiveMechanicalToInternal > 0.0) {
                    world::accumulate(localViscousDissipation, effectiveMechanicalToInternal);
                } else if (effectiveMechanicalToInternal < 0.0) {
                    world::accumulate(localBuoyancyWork, -effectiveMechanicalToInternal);
                }
            }

            chunkTotals[chunkIndex] = ChunkMechanicalReconciliationTotals{
                .roundingRemainderJoules = localRoundingRemainder.sum,
                .roundingRemainderCompensationJoules = localRoundingRemainder.remainder,
                .mechanicalToInternalWorkJoules = localMechanicalToInternal.sum,
                .mechanicalToInternalWorkCompensationJoules = localMechanicalToInternal.remainder,
                .viscousMechanicalDissipationJoules = localViscousDissipation.sum,
                .viscousMechanicalDissipationCompensationJoules = localViscousDissipation.remainder,
                .buoyancyMechanicalWorkJoules = localBuoyancyWork.sum,
                .buoyancyMechanicalWorkCompensationJoules = localBuoyancyWork.remainder,
            };
        });

    world::CompensatedSum totalRoundingRemainder{};
    world::CompensatedSum totalMechanicalToInternal{};
    world::CompensatedSum totalViscousDissipation{};
    world::CompensatedSum totalBuoyancyWork{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        const auto& chunk = chunkTotals[chunkIndex];
        world::accumulate(totalRoundingRemainder, chunk.roundingRemainderJoules);
        world::accumulate(totalRoundingRemainder, chunk.roundingRemainderCompensationJoules);
        world::accumulate(totalMechanicalToInternal, chunk.mechanicalToInternalWorkJoules);
        world::accumulate(totalMechanicalToInternal, chunk.mechanicalToInternalWorkCompensationJoules);
        world::accumulate(totalViscousDissipation, chunk.viscousMechanicalDissipationJoules);
        world::accumulate(totalViscousDissipation, chunk.viscousMechanicalDissipationCompensationJoules);
        world::accumulate(totalBuoyancyWork, chunk.buoyancyMechanicalWorkJoules);
        world::accumulate(totalBuoyancyWork, chunk.buoyancyMechanicalWorkCompensationJoules);
    }

    columns.mantleMechanicalDissipationRemainderJoules += world::combined(totalRoundingRemainder);
    accumulateCompensatedPair(columns.cumulativeMechanicalToInternalWorkJoules,
                              columns.cumulativeMechanicalToInternalWorkCompensationJoules,
                              world::combined(totalMechanicalToInternal));
    accumulateCompensatedPair(columns.cumulativeViscousMechanicalDissipationJoules,
                              columns.cumulativeViscousMechanicalDissipationCompensationJoules,
                              world::combined(totalViscousDissipation));
    accumulateCompensatedPair(columns.cumulativeBuoyancyMechanicalWorkJoules,
                              columns.cumulativeBuoyancyMechanicalWorkCompensationJoules,
                              world::combined(totalBuoyancyWork));
}

} // namespace derivean::simulation::planetColumns
