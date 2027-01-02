#pragma once

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/HorizonConstituentBreakdown.hpp"
#include "column-stratigraphy/schema/PoreFluidSolutePartitionResult.hpp"
#include "column-stratigraphy/schema/StratigraphicHorizonLayer.hpp"
#include "column-stratigraphy/schema/StratigraphicHorizonUnit.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::columnStratigraphy {

// Computes initialMass * exp(-decayExponent) without catastrophic cancellation at either small exponents
// (using -expm1) or large exponents (using exp directly), keeping retained in [0, initialMass].
[[nodiscard]] inline double computeExponentiallyRetainedMass(double initialMass, double decayExponent) noexcept {
    if (!(initialMass > 0.0)) {
        return 0.0;
    }
    if (!(decayExponent > 0.0)) {
        return initialMass;
    }
    if (decayExponent < 0.5) {
        const double removedMass = initialMass * (-std::expm1(-decayExponent));
        return std::max(0.0, initialMass - removedMass);
    }
    return std::min(initialMass, initialMass * std::exp(-decayExponent));
}

// Enforces normal-precision pore-fluid floor and data-driven aqueous solubility bounds on a retained horizon solution
// by transferring any sub-floor trace or excess solute mass conservatively into the released outgoing flux.
inline void enforceRetainedPoreSolutePhysicalCaps(PoreFluidSolutePartitionResult& partition) noexcept {
    const double retainedFluid = partition.retainedPoreFluidMassPerAreaKilogramsPerSquareMeter;
    if (!(retainedFluid >= minimumNormalPoreFluidMassPerAreaKilogramsPerSquareMeter)) {
        partition.releasedPoreFluidMassPerAreaKilogramsPerSquareMeter += retainedFluid;
        partition.releasedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter +=
            partition.retainedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter;
        partition.releasedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter +=
            partition.retainedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter;
        partition.releasedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter +=
            partition.retainedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter;
        partition.retainedPoreFluidMassPerAreaKilogramsPerSquareMeter = 0.0;
        partition.retainedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter = 0.0;
        partition.retainedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter = 0.0;
        partition.retainedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter = 0.0;
        return;
    }

    std::array<double, aqueousPoreSoluteSpeciesCount> retainedSolutes{
        partition.retainedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter,
        partition.retainedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter,
        partition.retainedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter,
    };
    const double totalSoluteMass = retainedSolutes[0U] + retainedSolutes[1U] + retainedSolutes[2U];
    const double totalSolutionMass = retainedFluid + totalSoluteMass;
    const bool exceedsAnyCap =
        retainedSolutes[carbonateAqueousSoluteIndex] >
            aqueousPoreSoluteTable[carbonateAqueousSoluteIndex].maximumPhysicalSolutionMassFraction *
                totalSolutionMass ||
        retainedSolutes[silicaAndIronAqueousSoluteIndex] >
            aqueousPoreSoluteTable[silicaAndIronAqueousSoluteIndex].maximumPhysicalSolutionMassFraction *
                totalSolutionMass ||
        retainedSolutes[haliteSaltsAqueousSoluteIndex] >
            aqueousPoreSoluteTable[haliteSaltsAqueousSoluteIndex].maximumPhysicalSolutionMassFraction *
                totalSolutionMass ||
        totalSoluteMass > maximumTotalPoreSoluteSolutionMassFraction * totalSolutionMass;
    if (!exceedsAnyCap) {
        return;
    }

    std::array<double, aqueousPoreSoluteSpeciesCount> releasedSolutes{
        partition.releasedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter,
        partition.releasedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter,
        partition.releasedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter,
    };

    const double maximumCombinedSoluteMass =
        retainedFluid * (maximumTotalPoreSoluteSolutionMassFraction /
                         std::max(1.0 - maximumTotalPoreSoluteSolutionMassFraction, 1.0e-6));
    if (totalSoluteMass > maximumCombinedSoluteMass && totalSoluteMass > 0.0) {
        const double combinedScale = maximumCombinedSoluteMass / totalSoluteMass;
        for (std::size_t speciesIndex = 0U; speciesIndex < aqueousPoreSoluteSpeciesCount; ++speciesIndex) {
            const double scaledMass =
                std::min(retainedSolutes[speciesIndex], retainedSolutes[speciesIndex] * combinedScale);
            releasedSolutes[speciesIndex] += std::max(0.0, retainedSolutes[speciesIndex] - scaledMass);
            retainedSolutes[speciesIndex] = scaledMass;
        }
    }

    for (int iteration = 0; iteration < 4; ++iteration) {
        bool trimmedAnySpecies = false;
        for (std::size_t speciesIndex = 0U; speciesIndex < aqueousPoreSoluteSpeciesCount; ++speciesIndex) {
            const double otherSolutesMass =
                (retainedSolutes[0U] + retainedSolutes[1U] + retainedSolutes[2U]) - retainedSolutes[speciesIndex];
            const double maximumFraction = aqueousPoreSoluteTable[speciesIndex].maximumPhysicalSolutionMassFraction;
            const double maximumSpeciesMass =
                (retainedFluid + otherSolutesMass) * (maximumFraction / std::max(1.0 - maximumFraction, 1.0e-6));
            if (retainedSolutes[speciesIndex] > maximumSpeciesMass) {
                releasedSolutes[speciesIndex] += retainedSolutes[speciesIndex] - maximumSpeciesMass;
                retainedSolutes[speciesIndex] = maximumSpeciesMass;
                trimmedAnySpecies = true;
            }
        }
        if (!trimmedAnySpecies) {
            break;
        }
    }

    partition.retainedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter = retainedSolutes[carbonateAqueousSoluteIndex];
    partition.retainedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter =
        retainedSolutes[silicaAndIronAqueousSoluteIndex];
    partition.retainedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter =
        retainedSolutes[haliteSaltsAqueousSoluteIndex];
    partition.releasedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter = releasedSolutes[carbonateAqueousSoluteIndex];
    partition.releasedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter =
        releasedSolutes[silicaAndIronAqueousSoluteIndex];
    partition.releasedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter =
        releasedSolutes[haliteSaltsAqueousSoluteIndex];
}

// Conservatively partitions available pore fluid and dissolved solutes into retained and released shares given a target
// retained fluid mass, eliminating catastrophic cancellation near 100% release and subnormal concentration inflation.
[[nodiscard]] inline PoreFluidSolutePartitionResult partitionPoreFluidAndSolutesByRetainedFluid(
    double availableFluidPerArea, double availableCarbonateSolutePerArea, double availableSilicaSolutePerArea,
    double availableHaliteSolutePerArea, double desiredRetainedFluidPerArea) noexcept {
    const double fluid = std::max(0.0, availableFluidPerArea);
    const double carbonate = std::max(0.0, availableCarbonateSolutePerArea);
    const double silica = std::max(0.0, availableSilicaSolutePerArea);
    const double halite = std::max(0.0, availableHaliteSolutePerArea);
    const double retainedFluid = std::clamp(desiredRetainedFluidPerArea, 0.0, fluid);

    PoreFluidSolutePartitionResult result{};
    if (!(fluid > 0.0) || !(retainedFluid >= minimumNormalPoreFluidMassPerAreaKilogramsPerSquareMeter)) {
        result.releasedPoreFluidMassPerAreaKilogramsPerSquareMeter = fluid;
        result.releasedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter = carbonate;
        result.releasedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter = silica;
        result.releasedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter = halite;
        return result;
    }

    const double releasedFluid = std::max(0.0, fluid - retainedFluid);
    result.retainedPoreFluidMassPerAreaKilogramsPerSquareMeter = retainedFluid;
    result.releasedPoreFluidMassPerAreaKilogramsPerSquareMeter = releasedFluid;

    const double retentionFraction = std::clamp(retainedFluid / fluid, 0.0, 1.0);
    if (retentionFraction <= 0.5) {
        result.retainedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter =
            std::min(carbonate, carbonate * retentionFraction);
        result.retainedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter =
            std::min(silica, silica * retentionFraction);
        result.retainedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter =
            std::min(halite, halite * retentionFraction);
        result.releasedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter =
            std::max(0.0, carbonate - result.retainedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter);
        result.releasedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter =
            std::max(0.0, silica - result.retainedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter);
        result.releasedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter =
            std::max(0.0, halite - result.retainedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter);
    } else {
        const double releaseFraction = std::clamp(releasedFluid / fluid, 0.0, 1.0);
        result.releasedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter =
            std::min(carbonate, carbonate * releaseFraction);
        result.releasedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter =
            std::min(silica, silica * releaseFraction);
        result.releasedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter = std::min(halite, halite * releaseFraction);
        result.retainedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter =
            std::max(0.0, carbonate - result.releasedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter);
        result.retainedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter =
            std::max(0.0, silica - result.releasedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter);
        result.retainedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter =
            std::max(0.0, halite - result.releasedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter);
    }

    enforceRetainedPoreSolutePhysicalCaps(result);
    return result;
}

[[nodiscard]] inline PoreFluidSolutePartitionResult partitionUnitPoreFluidAndSolutesByRetainedFluid(
    StratigraphicHorizonUnit& unit, double desiredRetainedFluidPerArea) noexcept {
    const PoreFluidSolutePartitionResult partition = partitionPoreFluidAndSolutesByRetainedFluid(
        unit.poreFluidMassPerAreaKilogramsPerSquareMeter,
        unit.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter,
        unit.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter,
        unit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter, desiredRetainedFluidPerArea);
    unit.poreFluidMassPerAreaKilogramsPerSquareMeter = partition.retainedPoreFluidMassPerAreaKilogramsPerSquareMeter;
    unit.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter =
        partition.retainedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter;
    unit.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter =
        partition.retainedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter;
    unit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter =
        partition.retainedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter;
    syncStratigraphicUnitSoluteFractionsFromMasses(unit);
    return partition;
}

[[nodiscard]] inline PoreFluidSolutePartitionResult partitionUnitPoreFluidAndSolutesByRemovalFraction(
    StratigraphicHorizonUnit& unit, double removalFraction) noexcept {
    const double initialFluid = std::max(0.0, unit.poreFluidMassPerAreaKilogramsPerSquareMeter);
    const double clampedRemoval = std::clamp(removalFraction, 0.0, 1.0);
    const double desiredRetainedFluid =
        clampedRemoval <= 0.5 ? std::max(0.0, initialFluid - initialFluid * clampedRemoval)
                              : std::min(initialFluid, initialFluid * std::max(0.0, 1.0 - clampedRemoval));
    return partitionUnitPoreFluidAndSolutesByRetainedFluid(unit, desiredRetainedFluid);
}

[[nodiscard]] inline PoreFluidSolutePartitionResult sanitizeUnitPoreFluidAndSolutesConservatively(
    StratigraphicHorizonUnit& unit) noexcept {
    return partitionUnitPoreFluidAndSolutesByRetainedFluid(
        unit, std::max(0.0, unit.poreFluidMassPerAreaKilogramsPerSquareMeter));
}

[[nodiscard]] inline PoreFluidSolutePartitionResult partitionLayerPoreFluidAndSolutesByRemovalFraction(
    StratigraphicHorizonLayer& layer, std::size_t columnIndex, double removalFraction) noexcept {
    const double initialFluid = std::max(0.0, layer.poreFluidMassPerAreaKilogramsPerSquareMeter[columnIndex]);
    const double clampedRemoval = std::clamp(removalFraction, 0.0, 1.0);
    const double desiredRetainedFluid =
        clampedRemoval <= 0.5 ? std::max(0.0, initialFluid - initialFluid * clampedRemoval)
                              : std::min(initialFluid, initialFluid * std::max(0.0, 1.0 - clampedRemoval));
    const PoreFluidSolutePartitionResult partition = partitionPoreFluidAndSolutesByRetainedFluid(
        initialFluid, layer.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex],
        layer.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex],
        layer.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex], desiredRetainedFluid);
    const double retainedFluid = partition.retainedPoreFluidMassPerAreaKilogramsPerSquareMeter;
    const double retainedCarbonate = partition.retainedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter;
    const double retainedSilica = partition.retainedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter;
    const double retainedHalite = partition.retainedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter;
    layer.poreFluidMassPerAreaKilogramsPerSquareMeter[columnIndex] = retainedFluid;
    layer.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex] = retainedCarbonate;
    layer.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex] = retainedSilica;
    layer.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex] = retainedHalite;
    if (columnIndex < layer.dissolvedCarbonateSoluteFraction.size() &&
        columnIndex < layer.dissolvedSilicaAndIronSoluteFraction.size() &&
        columnIndex < layer.dissolvedHaliteSaltsSoluteFraction.size()) {
        const double totalSolution = retainedFluid + retainedCarbonate + retainedSilica + retainedHalite;
        const bool hasSolution = retainedFluid > 0.0 && totalSolution > 0.0;
        layer.dissolvedCarbonateSoluteFraction[columnIndex] =
            hasSolution ? static_cast<float>(retainedCarbonate / totalSolution) : 0.0F;
        layer.dissolvedSilicaAndIronSoluteFraction[columnIndex] =
            hasSolution ? static_cast<float>(retainedSilica / totalSolution) : 0.0F;
        layer.dissolvedHaliteSaltsSoluteFraction[columnIndex] =
            hasSolution ? static_cast<float>(retainedHalite / totalSolution) : 0.0F;
    }
    return partition;
}

} // namespace derivean::simulation::columnStratigraphy
