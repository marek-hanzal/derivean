#include "thermodynamics/fn/RecoverMaterialStates.hpp"

#include "matter/fn/MaterialFields.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include "thermodynamics/fn/MixtureComposition.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <atomic>
#include <mutex>
#include <optional>

namespace derivean::simulation::thermodynamics {

std::expected<std::vector<ThermodynamicState>, MaterialRecoveryError> recoverMaterialStates(
    const world::MaterialFields& fields, std::span<const ComponentLaw> laws, core::WorkQueue* workQueue,
    std::span<const ThermodynamicState> warmStartStates) {
    const std::size_t totalCells = world::cellCount(fields);
    if (fields.componentOffsets.size() != totalCells + 1U || fields.internalEnergyJoules.size() != totalCells) {
        return std::unexpected(MaterialRecoveryError{
            std::nullopt, {ThermodynamicFailure::invalidInput, "Inconsistent material field sizes"}});
    }
    std::vector<ThermodynamicState> states(totalCells);
    if (totalCells == 0U) {
        return states;
    }
    const auto validatedLaws = validateComponentLaws(laws);
    if (!validatedLaws) {
        // Preserve exact error precedence: invalid volume/energy at cell 0 takes precedence over invalid laws.
        if (!std::isfinite(fields.volumeCubicMeters[0]) || fields.volumeCubicMeters[0] <= 0.0 ||
            !std::isfinite(fields.internalEnergyJoules[0])) {
            return std::unexpected(
                MaterialRecoveryError{0U,
                                      {ThermodynamicFailure::invalidInput,
                                       "Require positive finite volume in m^3 and finite internal energy in J"}});
        }
        return std::unexpected(MaterialRecoveryError{0U, validatedLaws.error()});
    }

    const bool hasWarmStart = warmStartStates.size() == totalCells;
    const auto warmStartPressureAt = [&](std::size_t cellIndex) noexcept -> double {
        return hasWarmStart ? warmStartStates[cellIndex].pressurePascals : -1.0;
    };

    constexpr std::size_t parallelCellThreshold = 128U;
    if (workQueue == nullptr || totalCells < parallelCellThreshold) {
        for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
            auto recovered = recoverFromVolumeAndEnergy(
                world::componentsAt(fields, cellIndex), *validatedLaws, fields.volumeCubicMeters[cellIndex],
                fields.internalEnergyJoules[cellIndex], warmStartPressureAt(cellIndex));
            if (!recovered) {
                return std::unexpected(MaterialRecoveryError{cellIndex, std::move(recovered.error())});
            }
            states[cellIndex] = std::move(*recovered);
        }
        return states;
    }

    constexpr std::size_t chunkSize = 64U;
    const std::size_t chunkCount = (totalCells + chunkSize - 1U) / chunkSize;
    std::atomic<std::size_t> firstFailureCell{totalCells};
    std::mutex failureMutex;
    std::optional<MaterialRecoveryError> firstFailure;

    workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) {
        const std::size_t beginCell = chunkIndex * chunkSize;
        const std::size_t endCell = std::min(beginCell + chunkSize, totalCells);
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            if (cellIndex >= firstFailureCell.load(std::memory_order_relaxed)) {
                return;
            }
            auto recovered = recoverFromVolumeAndEnergy(
                world::componentsAt(fields, cellIndex), *validatedLaws, fields.volumeCubicMeters[cellIndex],
                fields.internalEnergyJoules[cellIndex], warmStartPressureAt(cellIndex));
            if (!recovered) {
                const std::lock_guard lock{failureMutex};
                if (cellIndex < firstFailureCell.load(std::memory_order_relaxed)) {
                    firstFailureCell.store(cellIndex, std::memory_order_relaxed);
                    firstFailure = MaterialRecoveryError{cellIndex, std::move(recovered.error())};
                }
                return;
            }
            states[cellIndex] = std::move(*recovered);
        }
    });

    if (firstFailure) {
        return std::unexpected(std::move(*firstFailure));
    }
    return states;
}

std::expected<std::vector<ThermodynamicState>, MaterialRecoveryError> recoverMaterialStates(
    const world::MaterialFields& fields, core::WorkQueue* workQueue,
    std::span<const ThermodynamicState> warmStartStates) {
    return recoverMaterialStates(fields, defaultComponentLaws(), workQueue, warmStartStates);
}

} // namespace derivean::simulation::thermodynamics
