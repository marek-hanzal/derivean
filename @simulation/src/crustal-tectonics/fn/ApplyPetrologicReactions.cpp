#include "crustal-tectonics/fn/ApplyPetrologicReactions.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "crustal-tectonics/fn/CompilePetrologicRules.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "matter/fn/SpeciesInventoryOperations.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace derivean::simulation::crustalTectonics {
namespace {

constexpr double igneousFractionalCrystallizationTimescaleYears = 8.0e6;
constexpr double metamorphicOverstepPressureScalePascals = 2.5e8;

} // namespace

std::expected<PetrologicReactionSummary, std::string> applyPetrologicReactions(
    world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const thermodynamics::ComponentLaw> laws, double durationSeconds, core::WorkQueue* workQueue) {
    const std::size_t totalCells = world::cellCount(fields);
    if (totalCells == 0U || states.size() != totalCells || !(durationSeconds > 0.0) ||
        !std::isfinite(durationSeconds)) {
        return PetrologicReactionSummary{};
    }

    const std::vector<std::uint32_t> extraKeys = collectReachablePetrologicProductKeys(laws);
    if (extraKeys.empty()) {
        return PetrologicReactionSummary{};
    }

    matter::DenseSpeciesTable table = matter::unpackDenseSpeciesTable(fields, extraKeys);
    const std::size_t speciesCount = table.componentKeys.size();
    const std::vector<CompiledReactionRule> rules = compilePetrologicReactionRules(table, laws);
    if (rules.empty()) {
        return PetrologicReactionSummary{};
    }

    const double differentiationTimescaleSeconds =
        igneousFractionalCrystallizationTimescaleYears * chronology::secondsPerJulianYear;
    const double differentiationStepFactor = -std::expm1(-durationSeconds / differentiationTimescaleSeconds);

    const std::uint32_t columnCount = fields.grid ? fields.grid->totalCellCount : 0U;
    const std::uint32_t surfaceLayerIndex = fields.radialLayerCount > 0U ? (fields.radialLayerCount - 1U) : 0U;
    double referenceMantleDensity = 3300.0;
    for (const auto& law : laws) {
        if (law.equationOfState.partialMeltProductComponent != 0U &&
            law.equationOfState.metamorphicProductComponent == 0U) {
            referenceMantleDensity =
                std::max(referenceMantleDensity, law.equationOfState.referenceDensityKilogramsPerCubicMeter);
        }
    }

    constexpr std::size_t petrologyChunkSize = 2048U;
    const std::size_t activeCells = totalCells > 1U ? (totalCells - 1U) : 0U;
    const std::size_t chunkCount =
        std::max<std::size_t>(1U, (activeCells + petrologyChunkSize - 1U) / petrologyChunkSize);
    std::vector<double> chunkDifferentiatedMass(chunkCount, 0.0);
    std::vector<double> chunkMetamorphosedMass(chunkCount, 0.0);
    std::vector<std::uint8_t> chunkModifiedFlag(chunkCount, 0U);
    std::vector<std::vector<crustalSurface::ColumnCrustDifferentiationIncrement>> chunkCrustIncrements(chunkCount);

    const auto processChunk = [&](std::size_t chunkIndex) {
        const std::size_t beginCell = 1U + chunkIndex * petrologyChunkSize;
        const std::size_t endCell = std::min(beginCell + petrologyChunkSize, totalCells);
        world::CompensatedSum localDifferentiated{};
        world::CompensatedSum localMetamorphosed{};
        bool localChanged = false;
        std::vector<double> cellDeltas(speciesCount, 0.0);
        auto& localIncrements = chunkCrustIncrements[chunkIndex];

        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const double pressurePascals = std::max(0.0, states[cellIndex].pressurePascals);
            const double temperatureKelvin = std::max(0.0, states[cellIndex].temperatureKelvin);
            const std::size_t cellOffset = cellIndex * speciesCount;
            std::ranges::fill(cellDeltas, 0.0);
            bool cellModified = false;

            for (const auto& rule : rules) {
                const double sourceMass = table.cellSpeciesMassesKilograms[cellOffset + rule.sourceSpeciesIndex];
                if (!(sourceMass > 0.0)) {
                    continue;
                }
                const auto& equation = *rule.sourceEquation;
                const auto [solidusKelvin, liquidusKelvin] =
                    thermodynamics::solidusAndLiquidusTemperaturesKelvin(equation, pressurePascals);
                const double liquidFraction =
                    thermodynamics::liquidMassFraction(temperatureKelvin, solidusKelvin, liquidusKelvin);

                double convertedTotal = 0.0;
                if (rule.hasMeltReaction && pressurePascals >= equation.minimumDifferentiationPressurePascals &&
                    pressurePascals <= equation.maximumDifferentiationPressurePascals &&
                    liquidFraction > equation.porousMeltExtractionThreshold && liquidFraction < 0.85) {
                    const double mushWindowWeight = 4.0 * liquidFraction * (1.0 - liquidFraction);
                    const double reactionFraction = std::clamp(equation.partialMeltDifferentiationFraction *
                                                                   mushWindowWeight * differentiationStepFactor,
                                                               0.0, 0.35);
                    const double deltaMass = reactionFraction * (sourceMass * liquidFraction);
                    if (deltaMass > 0.0 && deltaMass < sourceMass) {
                        cellDeltas[rule.sourceSpeciesIndex] -= deltaMass;
                        cellDeltas[rule.meltProductSpeciesIndex] += deltaMass;
                        convertedTotal += deltaMass;
                        world::accumulate(localDifferentiated, deltaMass);
                        cellModified = true;
                        if (fields.grid && cellIndex < fields.layerIndexByCell.size() &&
                            fields.layerIndexByCell[cellIndex] == surfaceLayerIndex &&
                            rule.meltProductEquation != nullptr) {
                            const std::uint32_t columnIndex = fields.columnIndexByCell[cellIndex];
                            if (columnIndex < columnCount) {
                                const double productDensity =
                                    std::max(rule.meltProductEquation->referenceDensityKilogramsPerCubicMeter, 1.0);
                                const double productVolumeCubicMeters = deltaMass / productDensity;
                                const bool isBuoyantEndmember =
                                    productDensity < referenceMantleDensity &&
                                    rule.meltProductEquation->partialMeltProductComponent == 0U &&
                                    rule.meltProductEquation->metamorphicProductComponent == 0U;
                                const std::uint8_t productKey = static_cast<std::uint8_t>(
                                    std::min<std::uint32_t>(rule.meltProductEquation->component, 255U));
                                const std::uint32_t targetLayerIndex = isBuoyantEndmember
                                                                           ? crustalSurface::upperCrustLayerIndex
                                                                           : crustalSurface::lowerCrustLayerIndex;
                                if (productVolumeCubicMeters > 0.0 && productKey != 0U) {
                                    localIncrements.push_back(crustalSurface::ColumnCrustDifferentiationIncrement{
                                        .mantleColumnIndex = columnIndex,
                                        .targetLayerIndex = targetLayerIndex,
                                        .productSpeciesKey = productKey,
                                        .productVolumeCubicMeters = productVolumeCubicMeters,
                                        .productReferenceDensityKilogramsPerCubicMeter = productDensity,
                                    });
                                }
                            }
                        }
                    }
                }

                const double remainingSolidMass = std::max(0.0, sourceMass * (1.0 - liquidFraction) - convertedTotal);
                if (rule.hasMetamorphicReaction && remainingSolidMass > 0.0 &&
                    temperatureKelvin >= equation.metamorphicMinimumReactionTemperatureKelvin) {
                    const double equilibriumPressure =
                        std::max(0.0, equation.metamorphicTransitionPressurePascals +
                                          equation.metamorphicClapeyronSlopePascalsPerKelvin *
                                              (temperatureKelvin - equation.metamorphicTransitionTemperatureKelvin));
                    const double pressureOverstep = equation.metamorphicConvertsAbovePressure
                                                        ? (pressurePascals - equilibriumPressure)
                                                        : (equilibriumPressure - pressurePascals);
                    if (pressureOverstep > 0.0) {
                        const double overstepFactor =
                            pressureOverstep / (pressureOverstep + metamorphicOverstepPressureScalePascals);
                        const double kineticProgress =
                            -std::expm1(-durationSeconds / equation.metamorphicTimescaleSeconds);
                        const double deltaMass = remainingSolidMass * overstepFactor * kineticProgress;
                        if (deltaMass > 0.0 && convertedTotal + deltaMass < sourceMass) {
                            cellDeltas[rule.sourceSpeciesIndex] -= deltaMass;
                            cellDeltas[rule.metamorphicProductSpeciesIndex] += deltaMass;
                            world::accumulate(localMetamorphosed, deltaMass);
                            cellModified = true;
                        }
                    }
                }
            }

            if (cellModified) {
                for (std::size_t speciesIndex = 0U; speciesIndex < speciesCount; ++speciesIndex) {
                    const double updatedMass =
                        table.cellSpeciesMassesKilograms[cellOffset + speciesIndex] + cellDeltas[speciesIndex];
                    table.cellSpeciesMassesKilograms[cellOffset + speciesIndex] = std::max(0.0, updatedMass);
                }
                localChanged = true;
            }
        }
        chunkDifferentiatedMass[chunkIndex] = world::combined(localDifferentiated);
        chunkMetamorphosedMass[chunkIndex] = world::combined(localMetamorphosed);
        chunkModifiedFlag[chunkIndex] = localChanged ? 1U : 0U;
    };

    if (workQueue != nullptr && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, processChunk);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            processChunk(chunkIndex);
        }
    }

    world::CompensatedSum differentiatedMassSum{};
    world::CompensatedSum metamorphosedMassSum{};
    bool compositionChanged = false;
    std::size_t totalIncrementCount = 0U;
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        world::accumulate(differentiatedMassSum, chunkDifferentiatedMass[chunkIndex]);
        world::accumulate(metamorphosedMassSum, chunkMetamorphosedMass[chunkIndex]);
        compositionChanged = compositionChanged || (chunkModifiedFlag[chunkIndex] != 0U);
        totalIncrementCount += chunkCrustIncrements[chunkIndex].size();
    }

    std::vector<crustalSurface::ColumnCrustDifferentiationIncrement> mergedIncrements;
    mergedIncrements.reserve(totalIncrementCount);
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        mergedIncrements.insert(mergedIncrements.end(), chunkCrustIncrements[chunkIndex].begin(),
                                chunkCrustIncrements[chunkIndex].end());
    }
    std::ranges::sort(mergedIncrements, [](const crustalSurface::ColumnCrustDifferentiationIncrement& left,
                                           const crustalSurface::ColumnCrustDifferentiationIncrement& right) noexcept {
        if (left.mantleColumnIndex != right.mantleColumnIndex) {
            return left.mantleColumnIndex < right.mantleColumnIndex;
        }
        if (left.targetLayerIndex != right.targetLayerIndex) {
            return left.targetLayerIndex < right.targetLayerIndex;
        }
        return left.productSpeciesKey < right.productSpeciesKey;
    });

    std::vector<crustalSurface::ColumnCrustDifferentiationIncrement> compactedIncrements;
    compactedIncrements.reserve(mergedIncrements.size());
    for (const auto& entry : mergedIncrements) {
        if (!compactedIncrements.empty() && compactedIncrements.back().mantleColumnIndex == entry.mantleColumnIndex &&
            compactedIncrements.back().targetLayerIndex == entry.targetLayerIndex &&
            compactedIncrements.back().productSpeciesKey == entry.productSpeciesKey) {
            compactedIncrements.back().productVolumeCubicMeters += entry.productVolumeCubicMeters;
        } else {
            compactedIncrements.push_back(entry);
        }
    }

    if (compositionChanged) {
        if (auto repacked = matter::repackDenseSpeciesTable(table, fields, "Petrologic reactions"); !repacked) {
            return std::unexpected(std::move(repacked.error()));
        }
    }

    return PetrologicReactionSummary{
        .differentiatedMassKilograms = world::combined(differentiatedMassSum),
        .metamorphosedMassKilograms = world::combined(metamorphosedMassSum),
        .compositionChanged = compositionChanged,
        .columnDifferentiatedCrustIncrements = std::move(compactedIncrements),
    };
}

} // namespace derivean::simulation::crustalTectonics
