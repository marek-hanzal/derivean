// Cohesive 3D petrologic differentiation & metamorphism kernel (~380 lines): applies mass-conserving partial-melt
// differentiation with complementary dense restite splitting (Rapp & Watson 1995), unified McKenzie & Bickle (1988)
// adiabatic decompression melt column ceiling on surface-shell mantle peridotite extraction (tagging mantle-peridotite
// melt increments explicitly for depleted harzburgite keel formation), and Clapeyron solid-state metamorphism with
// 1T == NT bitwise determinism.
#include "crustal-tectonics/fn/ApplyPetrologicReactions.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-surface/fn/ApplyContinuousRidgeDecompression.hpp"
#include "crustal-surface/fn/EvaluateDifferentiationEligibility.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "crustal-tectonics/fn/CompilePetrologicRules.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "matter/fn/SpeciesInventoryOperations.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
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
    std::span<const thermodynamics::ComponentLaw> laws, double durationSeconds, core::WorkQueue* workQueue,
    bool enableSurfaceShellIntracrustalAnatexis, std::span<const double> authoritativeColumnCrustThicknessMeters,
    std::span<const double> authoritativeColumnLithosphereThicknessMeters) {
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

    const std::uint32_t columnCount = fields.grid ? fields.grid->totalCellCount : 0U;
    const std::uint32_t surfaceLayerIndex = fields.radialLayerCount > 0U ? (fields.radialLayerCount - 1U) : 0U;
    const double totalPlanetMassKilograms = world::componentMassKilograms(fields.components);
    constexpr double gravitationalConstant = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;
    double referenceMantleDensity = 3300.0;
    for (const auto& law : laws) {
        if (law.equationOfState.partialMeltProductComponent != 0U &&
            law.equationOfState.metamorphicProductComponent == 0U) {
            referenceMantleDensity =
                std::max(referenceMantleDensity, law.equationOfState.referenceDensityKilogramsPerCubicMeter);
        }
    }

    std::vector<double> speciesBuoyantInverseDensity(speciesCount, 0.0);
    std::vector<const thermodynamics::MaterialEquationOfState*> speciesEquations(speciesCount, nullptr);
    for (std::size_t speciesIndex = 0U; speciesIndex < speciesCount; ++speciesIndex) {
        const auto* speciesEquation =
            thermodynamics::findMaterialEquationOfState(laws, table.componentKeys[speciesIndex]);
        speciesEquations[speciesIndex] = speciesEquation;
        if (speciesEquation != nullptr && speciesEquation->referenceDensityKilogramsPerCubicMeter > 0.0 &&
            speciesEquation->referenceDensityKilogramsPerCubicMeter < referenceMantleDensity &&
            speciesEquation->volatileCondensationTemperatureKelvin <= 0.0) {
            speciesBuoyantInverseDensity[speciesIndex] = 1.0 / speciesEquation->referenceDensityKilogramsPerCubicMeter;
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
            const bool isSurfaceShellCell = fields.grid && cellIndex < fields.layerIndexByCell.size() &&
                                            fields.layerIndexByCell[cellIndex] == surfaceLayerIndex;
            // In the outermost coarse radial shell (~90-105 km thick), buoyant crustal species float at the top of the
            // column: evaluate their partial-melt differentiation pressure at the buoyant crustal layer's Moho-base
            // overburden (2 * P_midpoint * buoyantVolumeFraction) matching ApplyStratigraphicPetrology (Rapp & Watson
            // 1995; Moyen & Martin 2012) so thin oceanic basalt and flood plateaus remain mafic while thickened >= 28
            // km arcs and orogens differentiate.
            double surfaceBuoyantCrustPressurePascals = pressurePascals;
            double effectiveOverlyingCrustThicknessMeters = 0.0;
            double columnSurfaceGravityMetersPerSecondSquared = 9.81;
            const std::uint32_t cellColumnIndex =
                cellIndex < fields.columnIndexByCell.size() ? fields.columnIndexByCell[cellIndex] : columnCount;
            if (isSurfaceShellCell && cellIndex < fields.volumeCubicMeters.size() &&
                fields.volumeCubicMeters[cellIndex] > 0.0) {
                double buoyantCrustVolumeCubicMeters = 0.0;
                for (std::size_t speciesIndex = 0U; speciesIndex < speciesCount; ++speciesIndex) {
                    const double inverseDensity = speciesBuoyantInverseDensity[speciesIndex];
                    if (inverseDensity > 0.0) {
                        const double speciesMass = table.cellSpeciesMassesKilograms[cellOffset + speciesIndex];
                        if (speciesMass > 0.0) {
                            buoyantCrustVolumeCubicMeters += speciesMass * inverseDensity;
                        }
                    }
                }
                const double buoyantVolumeFraction =
                    std::clamp(buoyantCrustVolumeCubicMeters / fields.volumeCubicMeters[cellIndex], 0.0, 1.0);
                surfaceBuoyantCrustPressurePascals =
                    std::min(2.0 * pressurePascals * buoyantVolumeFraction, 2.0 * pressurePascals);
                const double shellThicknessMeters =
                    std::max(fields.outerRadiusMeters[cellIndex] - fields.innerRadiusMeters[cellIndex], 1.0);
                effectiveOverlyingCrustThicknessMeters = buoyantVolumeFraction * shellThicknessMeters;
                if (cellColumnIndex < authoritativeColumnCrustThicknessMeters.size()) {
                    effectiveOverlyingCrustThicknessMeters =
                        std::max(authoritativeColumnCrustThicknessMeters[cellColumnIndex], 0.0);
                }
                const double surfaceRadius = (cellColumnIndex < fields.surfaceRadiusMeters.size() &&
                                              fields.surfaceRadiusMeters[cellColumnIndex] > 0.0)
                                                 ? fields.surfaceRadiusMeters[cellColumnIndex]
                                                 : std::max(fields.outerRadiusMeters[cellIndex], 1.0);
                if (totalPlanetMassKilograms > 0.0) {
                    columnSurfaceGravityMetersPerSecondSquared = std::max(
                        (gravitationalConstant * totalPlanetMassKilograms) / (surfaceRadius * surfaceRadius), 0.1);
                }
            }
            std::ranges::fill(cellDeltas, 0.0);
            bool cellModified = false;

            for (const auto& rule : rules) {
                const double sourceMass = table.cellSpeciesMassesKilograms[cellOffset + rule.sourceSpeciesIndex];
                if (!(sourceMass > 0.0)) {
                    continue;
                }
                const auto& equation = *rule.sourceEquation;
                const bool isBuoyantCrustSource =
                    isSurfaceShellCell && equation.referenceDensityKilogramsPerCubicMeter < referenceMantleDensity &&
                    equation.volatileCondensationTemperatureKelvin <= 0.0;
                const double differentiationPressurePascals =
                    isBuoyantCrustSource ? surfaceBuoyantCrustPressurePascals : pressurePascals;
                const auto* restiteEquation =
                    rule.hasMetamorphicReaction ? speciesEquations[rule.metamorphicProductSpeciesIndex] : nullptr;
                const auto [solidusKelvin, liquidusKelvin] =
                    thermodynamics::solidusAndLiquidusTemperaturesKelvin(equation, differentiationPressurePascals);
                const double liquidFraction =
                    thermodynamics::liquidMassFraction(temperatureKelvin, solidusKelvin, liquidusKelvin);

                double convertedTotal = 0.0;
                const bool allowMeltDifferentiation =
                    rule.hasMeltReaction && !(isBuoyantCrustSource && !enableSurfaceShellIntracrustalAnatexis);
                if (allowMeltDifferentiation) {
                    const auto eligibility = crustalSurface::evaluatePartialMeltDifferentiationEligibility(
                        equation, restiteEquation, differentiationPressurePascals, temperatureKelvin, true, true);
                    if (eligibility.eligible) {
                        double extractionGate = 1.0;
                        double remainingPrimaryCrustBudgetMeters = -1.0;
                        if (!isBuoyantCrustSource && isSurfaceShellCell && rule.meltProductEquation != nullptr &&
                            cellColumnIndex < columnCount) {
                            // Unified McKenzie & Bickle (1988) adiabatic decompression melt column ceiling evaluated
                            // from P_LAB = rho_m * g * H_lith upward (using full thermal/mechanical lithosphere
                            // thickness, never crust-only), converting in-situ shell temperature back to potential
                            // temperature via the exact EOS pressure-compressed thermal expansivity integral.
                            const double productDensity =
                                std::max(rule.meltProductEquation->referenceDensityKilogramsPerCubicMeter, 1.0);
                            const double thermalExpansion =
                                std::max(equation.thermalExpansionCoefficientPerKelvin, 0.0);
                            const double specificHeat =
                                std::max(equation.specificHeatCapacityJoulesPerKilogramKelvin, 100.0);
                            const double sourceReferenceDensity =
                                std::max(equation.referenceDensityKilogramsPerCubicMeter, 1.0);
                            const double pressureIntegralPascals =
                                thermodynamics::thermalExpansionPressureIntegralPascals(equation, pressurePascals);
                            const double adiabatExponent =
                                (thermalExpansion * pressureIntegralPascals) / (sourceReferenceDensity * specificHeat);
                            const double potentialTemperatureKelvin =
                                temperatureKelvin * std::exp(-std::clamp(adiabatExponent, 0.0, 2.0));
                            const double columnLithosphereThicknessMeters =
                                (cellColumnIndex < authoritativeColumnLithosphereThicknessMeters.size())
                                    ? std::max(authoritativeColumnLithosphereThicknessMeters[cellColumnIndex], 0.0)
                                    : 0.0;
                            const double effectiveOverburdenLithosphereThicknessMeters =
                                std::max(columnLithosphereThicknessMeters, effectiveOverlyingCrustThicknessMeters);
                            const auto meltColumn = crustalSurface::evaluateAdiabaticDecompressionMeltColumn(
                                equation, potentialTemperatureKelvin, effectiveOverburdenLithosphereThicknessMeters,
                                referenceMantleDensity, productDensity, columnSurfaceGravityMetersPerSecondSquared);
                            remainingPrimaryCrustBudgetMeters = std::max(
                                0.0, meltColumn.meltColumnThicknessMeters - effectiveOverlyingCrustThicknessMeters);
                            extractionGate = (meltColumn.meltColumnThicknessMeters > 0.0)
                                                 ? std::clamp(remainingPrimaryCrustBudgetMeters /
                                                                  meltColumn.meltColumnThicknessMeters,
                                                              0.0, 1.0)
                                                 : 0.0;
                        }
                        const double reactedFraction = crustalSurface::computeDifferentiationReactedParentFraction(
                            eligibility, equation.partialMeltDifferentiationFraction, differentiationTimescaleSeconds,
                            durationSeconds, extractionGate);
                        double deltaMass = std::min(reactedFraction * sourceMass, sourceMass);
                        if (remainingPrimaryCrustBudgetMeters >= 0.0 && rule.meltProductEquation != nullptr &&
                            cellColumnIndex < columnCount) {
                            const double surfaceFaceAreaSquareMeters = world::radialFaceAreaSquareMeters(
                                fields.grid->cellSolidAnglesSteradians[cellColumnIndex],
                                fields.outerRadiusMeters[cellIndex]);
                            const double productDensity =
                                std::max(rule.meltProductEquation->referenceDensityKilogramsPerCubicMeter, 1.0);
                            const double productMassFraction =
                                std::max(eligibility.productMassFractionOfReacted, 1.0e-12);
                            const double maximumAllowedMeltMassKilograms =
                                remainingPrimaryCrustBudgetMeters * surfaceFaceAreaSquareMeters * productDensity;
                            const double maximumAllowedReactedMassKilograms =
                                maximumAllowedMeltMassKilograms / productMassFraction;
                            deltaMass = std::min(deltaMass, maximumAllowedReactedMassKilograms);
                        }
                        if (deltaMass > 0.0) {
                            // Rapp & Watson (1995): metabasalt partial melting splits conservatively into buoyant
                            // felsic TTG melt (~30%) plus complementary dense garnet-pyroxenite/eclogitic restite
                            // (~70%), matching ApplyStratigraphicPetrology.
                            const double meltMass = deltaMass * eligibility.productMassFractionOfReacted;
                            const double restiteMass = deltaMass - meltMass;
                            cellDeltas[rule.sourceSpeciesIndex] -= deltaMass;
                            cellDeltas[rule.meltProductSpeciesIndex] += meltMass;
                            if (restiteMass > 0.0) {
                                cellDeltas[rule.metamorphicProductSpeciesIndex] += restiteMass;
                            }
                            convertedTotal += deltaMass;
                            world::accumulate(localDifferentiated, deltaMass);
                            cellModified = true;
                            // Emit 2D L_surface crust increments strictly for primary mantle-to-crust melt extraction
                            // (!isBuoyantCrustSource, e.g. peridotite -> basalt); intracrustal basalt -> felsic +
                            // eclogite anatexis is modeled once at full L_surface resolution in
                            // ApplyStratigraphicPetrology without double-depositing coarse L_mantle granite domes.
                            if (!isBuoyantCrustSource && fields.grid && cellIndex < fields.layerIndexByCell.size() &&
                                fields.layerIndexByCell[cellIndex] == surfaceLayerIndex &&
                                rule.meltProductEquation != nullptr && meltMass > 0.0) {
                                if (cellColumnIndex < columnCount) {
                                    const double productDensity =
                                        std::max(rule.meltProductEquation->referenceDensityKilogramsPerCubicMeter, 1.0);
                                    const double productVolumeCubicMeters = meltMass / productDensity;
                                    const double surfaceFaceAreaSquareMeters = world::radialFaceAreaSquareMeters(
                                        fields.grid->cellSolidAnglesSteradians[cellColumnIndex],
                                        fields.outerRadiusMeters[cellIndex]);
                                    if (surfaceFaceAreaSquareMeters > 0.0) {
                                        effectiveOverlyingCrustThicknessMeters +=
                                            productVolumeCubicMeters / surfaceFaceAreaSquareMeters;
                                    }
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
                                            .mantleColumnIndex = cellColumnIndex,
                                            .targetLayerIndex = targetLayerIndex,
                                            .productSpeciesKey = productKey,
                                            .productVolumeCubicMeters = productVolumeCubicMeters,
                                            .productReferenceDensityKilogramsPerCubicMeter = productDensity,
                                            .fromMantlePeridotiteMelting = true,
                                        });
                                    }
                                }
                            }
                        }
                    }
                }

                // Liquid-extracted mass comes from the melt pool; never subtract liquid extraction from the unmelted
                // solid pool (bounded only by remaining total source mass).
                const double remainingSolidMass =
                    std::max(0.0, std::min(sourceMass * (1.0 - liquidFraction), sourceMass - convertedTotal));
                // Evaluate buoyant crustal metamorphism in the coarse outermost shell at crustal midpoint overburden
                // (~0.1-0.4 GPa for 7-25 km crust) rather than the ~100 km shell midpoint (~1.5 GPa > 1.2 GPa),
                // preventing 7 km surface oceanic basalt from spontaneously eclogitizing at the surface.
                const double metamorphicPressurePascals =
                    isBuoyantCrustSource ? (0.5 * surfaceBuoyantCrustPressurePascals) : pressurePascals;
                if (rule.hasMetamorphicReaction && remainingSolidMass > 0.0 &&
                    temperatureKelvin >= equation.metamorphicMinimumReactionTemperatureKelvin) {
                    const double equilibriumPressure =
                        std::max(0.0, equation.metamorphicTransitionPressurePascals +
                                          equation.metamorphicClapeyronSlopePascalsPerKelvin *
                                              (temperatureKelvin - equation.metamorphicTransitionTemperatureKelvin));
                    const double pressureOverstep = equation.metamorphicConvertsAbovePressure
                                                        ? (metamorphicPressurePascals - equilibriumPressure)
                                                        : (equilibriumPressure - metamorphicPressurePascals);
                    if (pressureOverstep > 0.0) {
                        const double overstepFactor =
                            pressureOverstep / (pressureOverstep + metamorphicOverstepPressureScalePascals);
                        const double kineticProgress =
                            -std::expm1(-durationSeconds / equation.metamorphicTimescaleSeconds);
                        const double deltaMass = remainingSolidMass * overstepFactor * kineticProgress;
                        if (deltaMass > 0.0 && convertedTotal + deltaMass <= sourceMass) {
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
        if (left.productSpeciesKey != right.productSpeciesKey) {
            return left.productSpeciesKey < right.productSpeciesKey;
        }
        return left.fromMantlePeridotiteMelting < right.fromMantlePeridotiteMelting;
    });

    std::vector<crustalSurface::ColumnCrustDifferentiationIncrement> compactedIncrements;
    compactedIncrements.reserve(mergedIncrements.size());
    for (const auto& entry : mergedIncrements) {
        if (!compactedIncrements.empty() && compactedIncrements.back().mantleColumnIndex == entry.mantleColumnIndex &&
            compactedIncrements.back().targetLayerIndex == entry.targetLayerIndex &&
            compactedIncrements.back().productSpeciesKey == entry.productSpeciesKey &&
            compactedIncrements.back().fromMantlePeridotiteMelting == entry.fromMantlePeridotiteMelting) {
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
