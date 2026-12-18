// Cohesive continuous spreading-ridge decompression basalt accretion & oceanic thermal-lid evolution (~374 lines):
// integrates McKenzie (1978) pure-shear stretching, McKenzie & Bickle (1988) / Langmuir et al. (1992) lid-pressure
// decompression melting, unified igneous damage annealing, and closed-form Parsons & Sclater (1977) / Stein & Stein
// (1992) cooling continuously across micro-steps for timestep-invariant accretion without per-step threshold cliffs.
#include "crustal-surface/fn/ApplyContinuousRidgeDecompression.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-surface/constant/CratonicKeelConstants.hpp"
#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"
#include "crustal-surface/fn/TransportCrustalProvenance.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::crustalSurface {
namespace {

constexpr double effectiveThermalDiffusivitySquareMetersPerSecond = 1.15e-6;
constexpr double asymptoticPlateThicknessMeters = 95000.0;
constexpr double maximumThermalLithosphereThicknessMeters = 120000.0;
constexpr double spreadingRidgeAccretionThicknessMeters = 4000.0;
constexpr double magmaOceanRemeltTimescaleSeconds = 0.5e6 * chronology::secondsPerJulianYear;
constexpr double minimumRidgeDecompressionPressurePascals = 0.5e9;
constexpr double referenceOceanicRidgeCrustThicknessMeters = 7000.0;
constexpr double maximumMicroStepDivergenceFraction = 0.02;

constexpr double thermalCoolingSolidCoherenceTransitionLow = 0.35;
constexpr double thermalCoolingSolidCoherenceTransitionHigh = 0.65;

[[nodiscard]] double advanceSingleCellThermalLithosphereCooling(double currentThicknessMeters, double solidCoherence,
                                                                double durationSeconds) noexcept {
    if (!(durationSeconds > 0.0)) {
        return std::clamp(currentThicknessMeters, 0.0, maximumThermalLithosphereThicknessMeters);
    }
    const double clampedCurrent = std::clamp(currentThicknessMeters, 0.0, maximumThermalLithosphereThicknessMeters);
    const double clampedCoherence = std::clamp(solidCoherence, 0.0, 1.0);
    const double baseCoolingRatePerSecond = (4.0 * effectiveThermalDiffusivitySquareMetersPerSecond) /
                                            (asymptoticPlateThicknessMeters * asymptoticPlateThicknessMeters);

    // C1 cubic Hermite blend of ODE equilibrium thickness and relaxation rate across solidCoherence in [0.35, 0.65]
    // centered at 0.50: eliminates the 32.9 km step cliff at solidCoherence == 0.5 while preserving exact solid-lid
    // cooling for solidCoherence >= 0.65, exact magma-ocean remelt decay at solidCoherence == 0.0, and exact
    // 1*dt == 2*(dt/2) semigroup invariance across the entire transition band.
    const double transitionProgress =
        std::clamp((clampedCoherence - thermalCoolingSolidCoherenceTransitionLow) /
                       (thermalCoolingSolidCoherenceTransitionHigh - thermalCoolingSolidCoherenceTransitionLow),
                   0.0, 1.0);
    const double solidCoolingWeight = transitionProgress * transitionProgress * (3.0 - (2.0 * transitionProgress));
    const double moltenRemeltWeight = 1.0 - solidCoolingWeight;

    const double solidEquilibriumThickness = asymptoticPlateThicknessMeters * clampedCoherence;
    const double moltenEquilibriumThickness = spreadingRidgeAccretionThicknessMeters * clampedCoherence;
    const double effectiveEquilibriumThickness =
        (moltenRemeltWeight * moltenEquilibriumThickness) + (solidCoolingWeight * solidEquilibriumThickness);
    const double effectiveEquilibriumSquared = effectiveEquilibriumThickness * effectiveEquilibriumThickness;
    const double moltenSquaredRelaxationRatePerSecond = 2.0 / magmaOceanRemeltTimescaleSeconds;
    const double solidSquaredRelaxationRatePerSecond = baseCoolingRatePerSecond * clampedCoherence;
    const double effectiveRelaxationRatePerSecond = (moltenRemeltWeight * moltenSquaredRelaxationRatePerSecond) +
                                                    (solidCoolingWeight * solidSquaredRelaxationRatePerSecond);
    const double decayFactor = std::exp(-std::min(effectiveRelaxationRatePerSecond * durationSeconds, 60.0));
    const double updatedSquared =
        effectiveEquilibriumSquared + (((clampedCurrent * clampedCurrent) - effectiveEquilibriumSquared) * decayFactor);
    const double updatedThickness = std::sqrt(std::max(updatedSquared, 0.0));
    return std::clamp(updatedThickness, 0.0, maximumThermalLithosphereThicknessMeters);
}

} // namespace

void advanceOceanicThermalLithosphereCooling(std::uint32_t cellCount, std::span<const double> fluidMobilityFactors,
                                             double durationSeconds, std::vector<float>& thermalThicknessMetersInOut,
                                             core::WorkQueue* workQueue) {
    if (!(durationSeconds > 0.0) || thermalThicknessMetersInOut.size() != cellCount) {
        return;
    }
    const bool hasFluidMobility = fluidMobilityFactors.size() == cellCount;
    dispatchStratigraphyAdvectionChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const double solidCoherence =
                    hasFluidMobility ? std::clamp(1.0 - fluidMobilityFactors[cellIndex], 0.0, 1.0) : 1.0;
                const double updatedThickness = advanceSingleCellThermalLithosphereCooling(
                    static_cast<double>(thermalThicknessMetersInOut[cellIndex]), solidCoherence, durationSeconds);
                thermalThicknessMetersInOut[cellIndex] = static_cast<float>(updatedThickness);
            }
        });
}

RidgeDecompressionSubstepSummary applyContinuousRidgeDecompressionSubstep(
    std::uint32_t cellCount, const PrecomputedAdvectionStencil& stencil, const SpeciesPropertyLookup& lookup,
    const StratigraphyEvolutionInputs& inputs, double substepDurationSeconds, CrustalSurfaceState& stateInOut,
    std::vector<double>& cellAccretedMassKilogramsInOut, core::WorkQueue* workQueue,
    std::vector<float>* cellSeafloorCreationFractionInOut) {
    const auto* basementEquation = (lookup.defaultMantleSpeciesKey < maximumIndexedSpeciesKey)
                                       ? lookup.equations[lookup.defaultMantleSpeciesKey]
                                       : nullptr;
    const std::uint8_t ridgeMeltProductKey =
        (basementEquation != nullptr && basementEquation->partialMeltProductComponent > 0U &&
         basementEquation->partialMeltProductComponent < maximumIndexedSpeciesKey)
            ? static_cast<std::uint8_t>(basementEquation->partialMeltProductComponent)
            : 0U;
    const auto* ridgeMeltEquation = (ridgeMeltProductKey > 0U && ridgeMeltProductKey < maximumIndexedSpeciesKey)
                                        ? lookup.equations[ridgeMeltProductKey]
                                        : nullptr;
    const bool canAccreteRidgeBasalt =
        basementEquation != nullptr && ridgeMeltEquation != nullptr &&
        ridgeMeltEquation->conservedChemicalFamily != thermodynamics::volatileChemicalFamily &&
        ridgeMeltEquation->conservedChemicalFamily != thermodynamics::hydrousChemicalFamily &&
        !(ridgeMeltEquation->volatileCondensationTemperatureKelvin > 0.0) &&
        inputs.upperMantleTemperatureKelvin.size() == cellCount;

    if (!canAccreteRidgeBasalt || !(substepDurationSeconds > 0.0)) {
        advanceOceanicThermalLithosphereCooling(cellCount, inputs.fluidMobilityFactors, substepDurationSeconds,
                                                stateInOut.thermalLithosphereThicknessMeters, workQueue);
        return RidgeDecompressionSubstepSummary{};
    }

    const double minimumDecompressionSolidusKelvin =
        thermodynamics::solidusTemperatureKelvin(*basementEquation, minimumRidgeDecompressionPressurePascals);
    const double minimumDecompressionLiquidusKelvin =
        thermodynamics::liquidusTemperatureKelvin(*basementEquation, minimumRidgeDecompressionPressurePascals);
    const double minimumMeltingSpanKelvin =
        std::max(minimumDecompressionLiquidusKelvin - minimumDecompressionSolidusKelvin, 150.0);
    const double ridgeBasaltDensity = std::max(speciesReferenceDensity(lookup, ridgeMeltProductKey), 1.0);
    const bool hasFluidMobility = inputs.fluidMobilityFactors.size() == cellCount;
    const bool hasUpperMantleDivergence = inputs.upperMantleHorizontalDivergencesPerSecond.size() == cellCount;
    const bool hasUpperMantleDensity = inputs.upperMantleDensityKilogramsPerCubicMeter.size() == cellCount;
    const bool hasSurfaceGravity = inputs.surfaceGravityMetersPerSecondSquared.size() == cellCount;
    const bool hasThermalLithosphere = stateInOut.thermalLithosphereThicknessMeters.size() == cellCount;
    const bool hasDepletedKeel = stateInOut.depletedMantleKeelThicknessMeters.size() == cellCount;
    const bool hasPlasticDamage = stateInOut.plasticDamage.size() == cellCount;
    const bool trackProvenance = isCrustalProvenanceActive(stateInOut.provenanceState, cellCount);
    const bool trackSeafloorResurfacing =
        cellSeafloorCreationFractionInOut != nullptr && cellSeafloorCreationFractionInOut->size() == cellCount;

    const auto& lowerCells = stateInOut.layerMultiSpeciesInventories[lowerCrustLayerIndex].cellIndices;
    const std::size_t chunkCount =
        std::max<std::size_t>(1U, (static_cast<std::size_t>(cellCount) + stratigraphyAdvectionChunkSize - 1U) /
                                      stratigraphyAdvectionChunkSize);
    std::vector<std::vector<StratigraphyCellSpeciesUpdate>> chunkLowerUpdates(chunkCount);
    std::vector<double> chunkAccretedVolumes(chunkCount, 0.0);
    std::vector<double> chunkAccretedMasses(chunkCount, 0.0);

    dispatchStratigraphyAdvectionChunks(
        cellCount, workQueue, [&](std::size_t chunkIndex, std::size_t beginCell, std::size_t endCell) {
            auto& localUpdates = chunkLowerUpdates[chunkIndex];
            std::size_t lowerCursor =
                findStratigraphyInventoryCursorStart(lowerCells, static_cast<std::uint32_t>(beginCell));
            world::CompensatedSum localVolume{};
            world::CompensatedSum localMass{};

            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const auto currentCell = static_cast<std::uint32_t>(cellIndex);
                const double cellArea = stencil.cellAreaSquareMeters[currentCell];
                const double solidCoherence =
                    hasFluidMobility ? std::clamp(1.0 - inputs.fluidMobilityFactors[currentCell], 0.0, 1.0) : 1.0;

                const std::size_t baseSlot = cellIndex * maximumAdvectionNeighborsPerCell;
                const std::uint8_t outgoingCount = stencil.outgoingCounts[currentCell];
                const std::uint8_t incomingCount = stencil.incomingCounts[currentCell];
                double substepOutflowArea = 0.0;
                for (std::uint8_t slot = 0U; slot < outgoingCount; ++slot) {
                    substepOutflowArea += stencil.edgeSafeFlowAreaSquareMeters[stencil.outgoingEdges[baseSlot + slot]];
                }
                double substepInflowArea = 0.0;
                for (std::uint8_t slot = 0U; slot < incomingCount; ++slot) {
                    substepInflowArea += stencil.edgeSafeFlowAreaSquareMeters[stencil.incomingEdges[baseSlot + slot]];
                }
                const double substepDivergenceFraction = (cellArea > 0.0 && substepOutflowArea > substepInflowArea)
                                                             ? ((substepOutflowArea - substepInflowArea) / cellArea)
                                                             : 0.0;
                const double mantleTemperature = inputs.upperMantleTemperatureKelvin[currentCell];
                const bool isHotDivergentCell =
                    (cellArea > 0.0) && !(hasFluidMobility && inputs.fluidMobilityFactors[currentCell] >= 0.85) &&
                    (mantleTemperature > minimumDecompressionSolidusKelvin) && (substepDivergenceFraction > 1.0e-12);

                if (!isHotDivergentCell) {
                    if (hasThermalLithosphere) {
                        const double cooledThickness = advanceSingleCellThermalLithosphereCooling(
                            static_cast<double>(stateInOut.thermalLithosphereThicknessMeters[currentCell]),
                            solidCoherence, substepDurationSeconds);
                        stateInOut.thermalLithosphereThicknessMeters[currentCell] = static_cast<float>(cooledThickness);
                    }
                    continue;
                }

                const double existingLowerThickness = std::max(
                    static_cast<double>(stateInOut.layerThicknessMeters[lowerCrustLayerIndex][currentCell]), 0.0);
                const double existingUpperThickness = std::max(
                    static_cast<double>(stateInOut.layerThicknessMeters[upperCrustLayerIndex][currentCell]), 0.0);
                double localCrustThickness = existingLowerThickness + existingUpperThickness;
                double localThermalThickness =
                    hasThermalLithosphere
                        ? std::clamp(static_cast<double>(stateInOut.thermalLithosphereThicknessMeters[currentCell]),
                                     0.0, maximumThermalLithosphereThicknessMeters)
                        : 0.0;
                double localDepletedKeelThickness =
                    hasDepletedKeel
                        ? std::clamp(static_cast<double>(stateInOut.depletedMantleKeelThicknessMeters[currentCell]),
                                     0.0, maximumDepletedMantleKeelThicknessMeters)
                        : 0.0;
                double localDamage =
                    hasPlasticDamage ? std::clamp(static_cast<double>(stateInOut.plasticDamage[currentCell]), 0.0, 1.0)
                                     : 0.0;
                const double localMantleDensity =
                    hasUpperMantleDensity ? std::max(inputs.upperMantleDensityKilogramsPerCubicMeter[currentCell], 1.0)
                                          : lookup.defaultMantleDensityKilogramsPerCubicMeter;
                const double localGravity =
                    hasSurfaceGravity ? std::max(inputs.surfaceGravityMetersPerSecondSquared[currentCell], 0.1) : 9.81;
                const double upwellingSuperSolidusFraction = std::clamp(
                    (mantleTemperature - minimumDecompressionSolidusKelvin) / (0.25 * minimumMeltingSpanKelvin), 0.0,
                    1.0);

                const std::uint32_t microStepCount = static_cast<std::uint32_t>(
                    std::clamp(std::ceil(substepDivergenceFraction / maximumMicroStepDivergenceFraction), 1.0, 32.0));
                const double microDivergence = substepDivergenceFraction / static_cast<double>(microStepCount);
                const double microDurationSeconds = substepDurationSeconds / static_cast<double>(microStepCount);
                const double microDivergentAreaFraction = -std::expm1(-std::clamp(microDivergence, 0.0, 20.0));

                double totalAccretedThicknessMeters = 0.0;
                double cellOldSeafloorRetention = 1.0;
                for (std::uint32_t microStep = 0U; microStep < microStepCount; ++microStep) {
                    // McKenzie & Bickle (1988): lithostatic overburden controlling mantle decompression solidus is
                    // governed by the real solid thermal lithosphere and crustal column thickness — localized brittle
                    // damage inside an intact cold plate cannot collapse overburden pressure to 0.5 GPa.
                    const double effectiveLidThicknessMeters =
                        solidCoherence * std::max(localThermalThickness, localCrustThickness);
                    const double localDecompressionPressurePascals =
                        std::max(minimumRidgeDecompressionPressurePascals,
                                 localMantleDensity * localGravity * effectiveLidThicknessMeters);
                    const double localDecompressionSolidusKelvin =
                        thermodynamics::solidusTemperatureKelvin(*basementEquation, localDecompressionPressurePascals);

                    double microSeafloorCreationFraction = 0.0;
                    if (mantleTemperature > localDecompressionSolidusKelvin) {
                        const double localDecompressionLiquidusKelvin = thermodynamics::liquidusTemperatureKelvin(
                            *basementEquation, localDecompressionPressurePascals);
                        const double localMeltingSpanKelvin =
                            std::max(localDecompressionLiquidusKelvin - localDecompressionSolidusKelvin, 150.0);
                        const double decompressionSuperSolidusFraction = std::clamp(
                            (mantleTemperature - localDecompressionSolidusKelvin) / (0.25 * localMeltingSpanKelvin),
                            0.0, 1.0);
                        const double targetRidgeCrustThicknessMeters =
                            referenceOceanicRidgeCrustThicknessMeters * decompressionSuperSolidusFraction;
                        const double ridgeDeficitMeters =
                            std::max(0.0, targetRidgeCrustThicknessMeters - localCrustThickness);
                        const double microAccretedMeters =
                            std::min(microDivergence * targetRidgeCrustThicknessMeters, ridgeDeficitMeters);
                        if (targetRidgeCrustThicknessMeters > 0.0) {
                            microSeafloorCreationFraction =
                                std::clamp(microAccretedMeters / targetRidgeCrustThicknessMeters, 0.0, 1.0);
                        }
                        if (microAccretedMeters > 0.0) {
                            localDamage = annealDamageFromNewIntactCrustalEmplacement(localDamage, localCrustThickness,
                                                                                      microAccretedMeters);
                            localCrustThickness += microAccretedMeters;
                            totalAccretedThicknessMeters += microAccretedMeters;
                        }
                    }

                    double microPureShearThinningFraction = 0.0;
                    if (hasThermalLithosphere) {
                        // Gate non-upwelling pure-shear thermal rejuvenation to actively rifted crust (< 10 km,
                        // covering both thinned continental rifts undergoing breakup and active ~7 km mid-ocean ridges)
                        // while blocking spontaneous H_th collapse beneath thick plateaus and intact continents.
                        const double crustalRiftExposure =
                            std::clamp((10000.0 - localCrustThickness) / 4000.0, 0.0, 1.0);
                        microPureShearThinningFraction =
                            microDivergentAreaFraction * crustalRiftExposure * upwellingSuperSolidusFraction;
                        double microMantleUpwellingThinningFraction = 0.0;
                        if (hasUpperMantleDivergence &&
                            inputs.upperMantleHorizontalDivergencesPerSecond[currentCell] > 0.0) {
                            const double microMantleAreaFraction = -std::expm1(-std::clamp(
                                inputs.upperMantleHorizontalDivergencesPerSecond[currentCell] * microDurationSeconds,
                                0.0, 20.0));
                            microMantleUpwellingThinningFraction =
                                std::min(microDivergentAreaFraction, microMantleAreaFraction) *
                                upwellingSuperSolidusFraction;
                        }
                        const double microRejuvenationFraction =
                            std::max({microSeafloorCreationFraction, microPureShearThinningFraction,
                                      microMantleUpwellingThinningFraction});
                        if (microRejuvenationFraction > 1.0e-12) {
                            localThermalThickness =
                                ((1.0 - microRejuvenationFraction) * localThermalThickness) +
                                (microRejuvenationFraction * spreadingRidgeAccretionThicknessMeters);
                        }
                        if (microSeafloorCreationFraction > 1.0e-12 && localDepletedKeelThickness > 0.0) {
                            localDepletedKeelThickness *= (1.0 - microSeafloorCreationFraction);
                        }
                        localThermalThickness = advanceSingleCellThermalLithosphereCooling(
                            localThermalThickness, solidCoherence, microDurationSeconds);
                    }
                    const double microResurfacingFraction = std::clamp(
                        std::max(microSeafloorCreationFraction, 0.5 * microPureShearThinningFraction), 0.0, 1.0);
                    cellOldSeafloorRetention *= (1.0 - microResurfacingFraction);
                }

                if (trackSeafloorResurfacing) {
                    const double substepResurfacedFraction = std::clamp(1.0 - cellOldSeafloorRetention, 0.0, 1.0);
                    if (substepResurfacedFraction > 0.0) {
                        const double priorResurfaced = std::clamp(
                            static_cast<double>((*cellSeafloorCreationFractionInOut)[currentCell]), 0.0, 1.0);
                        const double combinedResurfaced =
                            1.0 - ((1.0 - priorResurfaced) * (1.0 - substepResurfacedFraction));
                        (*cellSeafloorCreationFractionInOut)[currentCell] =
                            static_cast<float>(std::clamp(combinedResurfaced, 0.0, 1.0));
                    }
                }

                if (hasThermalLithosphere) {
                    stateInOut.thermalLithosphereThicknessMeters[currentCell] =
                        static_cast<float>(localThermalThickness);
                }
                if (hasDepletedKeel) {
                    stateInOut.depletedMantleKeelThicknessMeters[currentCell] =
                        static_cast<float>(localDepletedKeelThickness);
                }
                if (!(totalAccretedThicknessMeters > 1.0e-12)) {
                    continue;
                }

                const std::uint32_t existingSlot =
                    advanceStratigraphyInventoryCursor(lowerCells, lowerCursor, currentCell);
                const SpeciesThicknessContribution ridgeBasaltEntry{
                    .speciesKey = ridgeMeltProductKey,
                    .thicknessMeters = totalAccretedThicknessMeters,
                };
                mixLayerMultiSpeciesCompositionIntoBuffer(
                    stateInOut, lowerCrustLayerIndex, currentCell, existingLowerThickness,
                    std::span<const SpeciesThicknessContribution>(&ridgeBasaltEntry, 1U), localUpdates, existingSlot,
                    true);
                if (hasPlasticDamage) {
                    stateInOut.plasticDamage[currentCell] = static_cast<float>(localDamage);
                }
                const double addedVolume = totalAccretedThicknessMeters * cellArea;
                const double addedMass = addedVolume * ridgeBasaltDensity;
                if (trackProvenance) {
                    injectMantleExtractionProvenance(stateInOut.provenanceState, provenanceLowerCrustReservoirIndex,
                                                     currentCell, addedMass,
                                                     stateInOut.provenanceState.currentElapsedSeconds, false);
                }
                cellAccretedMassKilogramsInOut[currentCell] += addedMass;
                world::accumulate(localVolume, addedVolume);
                world::accumulate(localMass, addedMass);
            }

            chunkAccretedVolumes[chunkIndex] = world::combined(localVolume);
            chunkAccretedMasses[chunkIndex] = world::combined(localMass);
        });

    applyStratigraphyMultiSpeciesUpdates(stateInOut.layerMultiSpeciesInventories[lowerCrustLayerIndex],
                                         chunkLowerUpdates);

    world::CompensatedSum totalVolume{};
    world::CompensatedSum totalMass{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        world::accumulate(totalVolume, chunkAccretedVolumes[chunkIndex]);
        world::accumulate(totalMass, chunkAccretedMasses[chunkIndex]);
    }
    return RidgeDecompressionSubstepSummary{
        .accretedVolumeCubicMeters = world::combined(totalVolume),
        .accretedMassKilograms = world::combined(totalMass),
    };
}

} // namespace derivean::simulation::crustalSurface
