#include "column-mantle/fn/MantleEnergyTransportSteps.hpp"

#include "column-mantle/constant/ColumnMantleConstants.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "spherical-multigrid/fn/ScreenedHelmholtzSolver.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnMantle::detail {

bool applyMantleOverturningSourceSubstep(planetColumns::PlanetColumns& columns, const MantleAdvectionContext& context,
                                         double convectionDepthMeters, MantleTransportWorkspace& workspace,
                                         core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = columns.columnCount();
    planetColumns::dispatchDeterministicChunks(
        cellCount, context.cellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localRawSourceSum{};
            double localMaximumAbsoluteRawSource = 0.0;
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double currentEnthalpy = workspace.specificEnthalpyJoulesPerKilogram[cellIndex];
                const double currentTemperature =
                    planetColumns::invertMantleSpecificEnthalpy(currentEnthalpy).temperatureKelvin;
                const double mantleDivergence = workspace.cellMantleDivergencePerSecond[cellIndex];
                const double plateDivergence = workspace.cellPlateDivergencePerSecond[cellIndex];
                const double felsicRatio =
                    columns.felsicThicknessMeters[cellIndex] / continentalBlanketingHalfThicknessMeters;
                const double blanketingFactor = (felsicRatio * felsicRatio) / (1.0 + felsicRatio * felsicRatio);

                // Continental thermal blanketing (Gurnis 1988; Coltice et al. 2007; Rolf, Coltice & Tackley 2012):
                // warms on the physical ~360 Myr whole-column timescale toward 1.65 * effectiveConvectionExcessKelvin
                // (~85-110 K beneath thick supercontinents) without upperChannelEnergyFraction attenuation, while
                // upper-channel overturning, slab cooling, and passive ridge upwelling scale by
                // upperChannelEnergyFraction.
                const double channelRateScale = context.upperChannelEnergyFraction;
                const double blanketingRate = blanketingFactor / continentalThermalBlanketingTimescaleSeconds;
                const double blanketingTargetAnomalyKelvin =
                    continentalThermalBlanketingExcessMultiplier * context.effectiveConvectionExcessKelvin;
                double totalEffectiveRate = blanketingRate;
                double weightedTargetAnomalyKelvin = blanketingRate * blanketingTargetAnomalyKelvin;

                if (mantleDivergence > 0.0) {
                    const double upwellingRate = channelRateScale * 0.5 * mantleDivergence;
                    totalEffectiveRate += upwellingRate;
                    weightedTargetAnomalyKelvin += upwellingRate * context.upwellingReturnExcessKelvin;
                } else if (mantleDivergence < 0.0) {
                    const double downwellingRate =
                        channelRateScale * 0.5 * std::abs(mantleDivergence) * (1.0 - blanketingFactor);
                    totalEffectiveRate += downwellingRate;
                    weightedTargetAnomalyKelvin -= downwellingRate * context.effectiveConvectionExcessKelvin;
                }

                const double lithosphereChannelRatio = std::clamp(
                    columns.lithosphereThicknessMeters[cellIndex] / std::max(convectionDepthMeters, 1000.0), 0.01, 0.5);
                if (plateDivergence < 0.0) {
                    const double slabLoad = columns.slabPullLoadKilogramsPerSquareMeter[cellIndex];
                    if (slabLoad > 0.0) {
                        const double slabSubductionWeight = slabLoad / (slabLoad + 1.0e6);
                        const double slabMeanDeficitKelvin =
                            0.5 * std::max(0.0, currentTemperature - columns.surfaceTemperatureKelvin[cellIndex]);
                        const double thermalContrastRatio = std::clamp(
                            slabMeanDeficitKelvin / std::max(context.effectiveConvectionExcessKelvin, 10.0), 0.5, 6.0);
                        const double slabCoolingRate = channelRateScale * std::abs(plateDivergence) *
                                                       lithosphereChannelRatio * slabSubductionWeight *
                                                       thermalContrastRatio * (1.0 - blanketingFactor);
                        totalEffectiveRate += slabCoolingRate;
                        weightedTargetAnomalyKelvin -= slabCoolingRate * context.effectiveConvectionExcessKelvin;
                    }
                } else if (plateDivergence > 0.0) {
                    // Passive mid-ocean ridge divergence upwells ambient meanMantleTemperature (zero CMB
                    // plume excess; Dalton, Langmuir & Gale 2014).
                    totalEffectiveRate += channelRateScale * 2.0 * plateDivergence * lithosphereChannelRatio;
                }

                double rawEnergyDelta = 0.0;
                if (totalEffectiveRate > 0.0) {
                    const double effectiveTargetTemperature =
                        std::max(1.0, context.enthalpyMeanMantleTemperatureKelvin +
                                          (weightedTargetAnomalyKelvin / totalEffectiveRate));
                    const double targetSpecificEnthalpy =
                        planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(effectiveTargetTemperature);
                    const double relaxationFraction = -std::expm1(-totalEffectiveRate * context.substepDurationSeconds);
                    rawEnergyDelta = columns.mantleMassKilograms[cellIndex] * relaxationFraction *
                                     (targetSpecificEnthalpy - currentEnthalpy);
                }
                workspace.cellRawSourceEnergyDeltaJoules[cellIndex] = rawEnergyDelta;
                world::accumulate(localRawSourceSum, rawEnergyDelta);
                localMaximumAbsoluteRawSource = std::max(localMaximumAbsoluteRawSource, std::abs(rawEnergyDelta));
            }
            workspace.chunkRawSourceEnergySums[chunkIndex] = world::combined(localRawSourceSum);
            workspace.chunkMaximumAbsoluteRawSource[chunkIndex] = localMaximumAbsoluteRawSource;
        });

    double maximumAbsoluteRawSource = 0.0;
    for (const double value : workspace.chunkMaximumAbsoluteRawSource) {
        maximumAbsoluteRawSource = std::max(maximumAbsoluteRawSource, value);
    }
    if (!(maximumAbsoluteRawSource > 0.0 && context.totalMantleMassKilograms > 0.0)) {
        return false;
    }

    const double meanSourceSpecificEnergyOffset =
        planetColumns::sumDeterministicChunkTotals(workspace.chunkRawSourceEnergySums) /
        context.totalMantleMassKilograms;
    planetColumns::dispatchDeterministicChunks(
        cellCount, context.cellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localScale = 1.0;
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double balancedDelta = workspace.cellRawSourceEnergyDeltaJoules[cellIndex] -
                                             columns.mantleMassKilograms[cellIndex] * meanSourceSpecificEnergyOffset;
                if (balancedDelta < 0.0) {
                    const double maximumRemovableEnergy =
                        std::max(0.0, 0.95 * columns.mantleInternalEnergyJoules[cellIndex]);
                    if (-balancedDelta > maximumRemovableEnergy) {
                        localScale = std::min(localScale, maximumRemovableEnergy / (-balancedDelta));
                    }
                }
            }
            workspace.chunkMinimumPositivityScale[chunkIndex] = localScale;
        });
    double positivityScale = 1.0;
    for (const double value : workspace.chunkMinimumPositivityScale) {
        positivityScale = std::min(positivityScale, value);
    }

    planetColumns::dispatchDeterministicChunks(
        cellCount, context.cellChunkSize, workQueue,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double balancedDelta = workspace.cellRawSourceEnergyDeltaJoules[cellIndex] -
                                             columns.mantleMassKilograms[cellIndex] * meanSourceSpecificEnergyOffset;
                const double updatedEnergy =
                    columns.mantleInternalEnergyJoules[cellIndex] + positivityScale * balancedDelta;
                columns.mantleInternalEnergyJoules[cellIndex] = updatedEnergy;
                const double mantleMass = columns.mantleMassKilograms[cellIndex];
                workspace.specificEnthalpyJoulesPerKilogram[cellIndex] =
                    mantleMass > 0.0 ? (updatedEnergy / mantleMass) : 0.0;
            }
        });
    return true;
}

bool applyMantleConservativeLateralDiffusion(planetColumns::PlanetColumns& columns,
                                             const MantleAdvectionContext& context, double durationSeconds,
                                             MantleTransportWorkspace& workspace, core::WorkQueue* workQueue) {
    const double diffusionLengthSquared =
        context.upperChannelEnergyFraction * context.lateralDiffusivitySquareMetersPerSecond * durationSeconds;
    if (!(diffusionLengthSquared > 1.0 && context.meanMantleMassPerSquareMeter > 0.0)) {
        return false;
    }

    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();

    workspace.cellMassWeightsSquareMeters.resize(cellCount);
    workspace.enthalpyAnomalyInputJoulesPerKilogram.resize(cellCount);
    workspace.diffusedEnthalpyAnomalyJoulesPerKilogram.resize(cellCount);
    workspace.chunkMaximumAbsoluteAnomaly.resize(context.cellChunkCount);
    const double inverseMeanMassPerSquareMeter = 1.0 / context.meanMantleMassPerSquareMeter;

    planetColumns::dispatchDeterministicChunks(
        cellCount, context.cellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localMaximumAbsoluteAnomaly = 0.0;
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                workspace.cellMassWeightsSquareMeters[cellIndex] =
                    columns.mantleMassKilograms[cellIndex] * inverseMeanMassPerSquareMeter;
                const double anomaly = workspace.specificEnthalpyJoulesPerKilogram[cellIndex] -
                                       context.meanSpecificEnthalpyJoulesPerKilogram;
                workspace.enthalpyAnomalyInputJoulesPerKilogram[cellIndex] = anomaly;
                workspace.diffusedEnthalpyAnomalyJoulesPerKilogram[cellIndex] = anomaly;
                localMaximumAbsoluteAnomaly = std::max(localMaximumAbsoluteAnomaly, std::abs(anomaly));
            }
            workspace.chunkMaximumAbsoluteAnomaly[chunkIndex] = localMaximumAbsoluteAnomaly;
        });

    double maximumAbsoluteAnomaly = 0.0;
    for (const double value : workspace.chunkMaximumAbsoluteAnomaly) {
        maximumAbsoluteAnomaly = std::max(maximumAbsoluteAnomaly, value);
    }
    if (!(maximumAbsoluteAnomaly > 1.0e-12 * std::max(context.meanSpecificEnthalpyJoulesPerKilogram, 1.0))) {
        return false;
    }

    static_cast<void>(sphericalMultigrid::solveMassWeightedScreenedHelmholtzScalar(
        grid, workspace.cellMassWeightsSquareMeters, std::sqrt(diffusionLengthSquared),
        workspace.enthalpyAnomalyInputJoulesPerKilogram, workspace.diffusedEnthalpyAnomalyJoulesPerKilogram, true,
        workQueue, conservativeDiffusionRelativeTolerance));

    const double edgeConductanceScaleKilograms = context.meanMantleMassPerSquareMeter * diffusionLengthSquared;
    planetColumns::dispatchDeterministicChunks(
        edgeCount, context.edgeChunkSize, workQueue,
        [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const auto& edge = grid.edges[edgeIndex];
                if (!(columns.mantleMassKilograms[edge.firstCellIndex] > 0.0) ||
                    !(columns.mantleMassKilograms[edge.secondCellIndex] > 0.0)) {
                    workspace.edgeEnergyFluxJoules[edgeIndex] = 0.0;
                    continue;
                }
                const double geometricFactor = edge.edgeLengthMeters / std::max(edge.centerDistanceMeters, 1.0);
                workspace.edgeEnergyFluxJoules[edgeIndex] =
                    (edgeConductanceScaleKilograms * geometricFactor) *
                    (workspace.diffusedEnthalpyAnomalyJoulesPerKilogram[edge.firstCellIndex] -
                     workspace.diffusedEnthalpyAnomalyJoulesPerKilogram[edge.secondCellIndex]);
            }
        });

    planetColumns::dispatchDeterministicChunks(
        cellCount, context.cellChunkSize, workQueue,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double energyDelta =
                    gatherAntisymmetricCellEnergyDelta(grid, workspace.edgeEnergyFluxJoules, cellIndex);
                const double updatedEnergy = columns.mantleInternalEnergyJoules[cellIndex] + energyDelta;
                columns.mantleInternalEnergyJoules[cellIndex] = updatedEnergy;
                const double mantleMass = columns.mantleMassKilograms[cellIndex];
                columns.mantleTemperatureKelvin[cellIndex] =
                    mantleMass > 0.0
                        ? planetColumns::invertMantleSpecificEnthalpy(updatedEnergy / mantleMass).temperatureKelvin
                        : 0.0;
            }
        });
    return true;
}

} // namespace derivean::simulation::columnMantle::detail
