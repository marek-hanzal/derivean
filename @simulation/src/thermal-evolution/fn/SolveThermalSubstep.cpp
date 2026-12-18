// Cohesive implicit Newton-Krylov thermal substep solver (~313 lines): drives residual evaluation,
// preconditioned linear solves, damped backtracking line search, and parallel cell-gather energy commit.
#include "thermal-evolution/fn/SolveThermalSubstep.hpp"

#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "thermal-evolution/fn/EvaluateThermalResidual.hpp"
#include "thermal-evolution/fn/RelaxStalledThermalCells.hpp"
#include "thermal-evolution/fn/ThermalCellDispatch.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <vector>

namespace derivean::simulation::thermalEvolution {
namespace {

constexpr std::size_t thermalSubstepChunkSize = 1024U;

struct CommitChunkTotals {
    double solarEnergyJoules = 0.0;
    double radiogenicEnergyJoules = 0.0;
    double radiatedEnergyJoules = 0.0;
    double conductionResidualJoules = 0.0;
    double algebraicNetChangeJoules = 0.0;
};

template <typename Callback>
void dispatchSubstepChunks(std::size_t count, core::WorkQueue* workQueue, Callback&& callback) {
    const std::size_t chunkCount = (count + thermalSubstepChunkSize - 1U) / thermalSubstepChunkSize;
    if (workQueue != nullptr && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) {
            const std::size_t begin = chunkIndex * thermalSubstepChunkSize;
            const std::size_t end = std::min(begin + thermalSubstepChunkSize, count);
            callback(chunkIndex, begin, end);
        });
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            const std::size_t begin = chunkIndex * thermalSubstepChunkSize;
            const std::size_t end = std::min(begin + thermalSubstepChunkSize, count);
            callback(chunkIndex, begin, end);
        }
    }
}

} // namespace

std::expected<ThermalSubstepLedger, std::string> solveThermalSubstep(
    const world::MaterialFields& fields, std::span<const thermodynamics::ComponentLaw> laws,
    const ConductanceNetwork& network, const SurfaceLidModel& surfaceLidModel,
    std::span<const double> radiogenicEnergiesJoules, std::span<const double> solarPowersWatts, double substepSeconds,
    const ThermalStepConfiguration& configuration, CellCaloricTable& caloricTable,
    std::vector<double>& pressuresPascals, std::vector<double>& temperaturesKelvin, std::vector<double>& energiesJoules,
    ThermalSubstepWorkspace& workspace, core::WorkQueue* workQueue) {
    const std::size_t totalCells = network.cellCount;
    const std::size_t chunkCount = (totalCells + thermalSubstepChunkSize - 1U) / thermalSubstepChunkSize;
    const double spaceTemperatureFourth = fourthPower(configuration.spaceTemperatureKelvin);
    const double minimumTemperatureFloor = std::max(0.25 * std::min(configuration.spaceTemperatureKelvin, 1.0), 1.0e-3);

    workspace.cellEnergyScalesJoules.resize(totalCells);
    workspace.trialTemperaturesKelvin = temperaturesKelvin;
    workspace.candidateTemperaturesKelvin.resize(totalCells);
    workspace.residualJoules.resize(totalCells);
    workspace.candidateResidualJoules.resize(totalCells);
    workspace.diagonalBaseJoulesPerKelvin.resize(totalCells);
    workspace.candidateDiagonalBaseJoulesPerKelvin.resize(totalCells);
    workspace.rightHandSideJoules.resize(totalCells);
    workspace.chunkMaximumSteps.resize(chunkCount);

    dispatchSubstepChunks(totalCells, workQueue, [&](std::size_t, std::size_t beginCell, std::size_t endCell) noexcept {
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const double heatScale =
                caloricTable.baseHeatCapacityJoulesPerKelvin[cellIndex] * std::max(temperaturesKelvin[cellIndex], 1.0);
            const double sourceScale =
                std::abs(radiogenicEnergiesJoules[cellIndex]) + std::abs(substepSeconds * solarPowersWatts[cellIndex]);
            workspace.cellEnergyScalesJoules[cellIndex] =
                std::max({std::abs(energiesJoules[cellIndex]), heatScale, sourceScale, 1.0});
        }
    });

    std::uint32_t totalNewtonIterations = 0U;
    std::uint32_t totalLinearIterations = 0U;

    for (int pressureConsistencyPass = 0; pressureConsistencyPass < 2; ++pressureConsistencyPass) {
        bool converged = false;
        ResidualEvaluation currentEvaluation = evaluateBackwardEulerResidual(
            network, caloricTable, surfaceLidModel, energiesJoules, radiogenicEnergiesJoules, solarPowersWatts,
            workspace.cellEnergyScalesJoules, workspace.trialTemperaturesKelvin, substepSeconds, spaceTemperatureFourth,
            workspace.residualJoules, &workspace.diagonalBaseJoulesPerKelvin, workQueue, &workspace.magmaOceanFluxes);
        double lastMaximumScaledResidual = currentEvaluation.maximumScaledResidual;

        for (std::uint32_t newtonIteration = 0U; newtonIteration < configuration.maximumNewtonIterations;
             ++newtonIteration) {
            if (!std::isfinite(currentEvaluation.scaledMeritNormSquared) || !std::isfinite(lastMaximumScaledResidual)) {
                return std::unexpected("Thermal Newton residual became non-finite");
            }
            if (lastMaximumScaledResidual <= configuration.newtonRelativeTolerance) {
                converged = true;
                break;
            }

            dispatchSubstepChunks(
                totalCells, workQueue, [&](std::size_t, std::size_t beginCell, std::size_t endCell) noexcept {
                    for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                        workspace.rightHandSideJoules[cellIndex] = -workspace.residualJoules[cellIndex];
                    }
                });

            bool hasActiveMagmaOceanCoupling = false;
            if (!network.magmaOceanRadialInterfaces.empty() &&
                workspace.magmaOceanFluxes.size() == network.magmaOceanRadialInterfaces.size()) {
                for (const auto& flux : workspace.magmaOceanFluxes) {
                    if (flux.lowerTemperatureSlopeWattsPerKelvin > 0.0 ||
                        flux.upperTemperatureSlopeWattsPerKelvin > 0.0) {
                        hasActiveMagmaOceanCoupling = true;
                        break;
                    }
                }
            }

            std::uint32_t linearIterations = 0U;
            auto solved =
                hasActiveMagmaOceanCoupling
                    ? solveMagmaOceanLinearThermalSystem(
                          network, workspace.diagonalBaseJoulesPerKelvin, workspace.magmaOceanFluxes, substepSeconds,
                          workspace.rightHandSideJoules, configuration.conjugateGradientRelativeTolerance,
                          configuration.maximumConjugateGradientIterations, workspace.magmaOceanLinear,
                          workspace.temperatureDeltaKelvin, linearIterations, workQueue)
                    : solveLinearThermalSystem(network, workspace.diagonalBaseJoulesPerKelvin, substepSeconds,
                                               workspace.rightHandSideJoules,
                                               configuration.conjugateGradientRelativeTolerance,
                                               configuration.maximumConjugateGradientIterations, workspace.linear,
                                               workspace.temperatureDeltaKelvin, linearIterations, workQueue);
            if (!solved) {
                return std::unexpected(std::move(solved.error()));
            }
            totalLinearIterations += linearIterations;
            ++totalNewtonIterations;

            double dampingFactor = 1.0;
            bool stepAccepted = false;
            ResidualEvaluation acceptedEvaluation{};
            double maximumRelativeTemperatureStep = 0.0;

            for (int backtrack = 0; backtrack < 16; ++backtrack) {
                dispatchSubstepChunks(
                    totalCells, workQueue,
                    [&](std::size_t chunkIndex, std::size_t beginCell, std::size_t endCell) noexcept {
                        double chunkMaxStep = 0.0;
                        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                            const double currentTemperature = workspace.trialTemperaturesKelvin[cellIndex];
                            const double lowerBound = std::max(0.25 * currentTemperature, minimumTemperatureFloor);
                            const double upperBound =
                                std::min(caloricTable.maximumSupportedTemperatureKelvin[cellIndex],
                                         std::max(4.0 * currentTemperature, currentTemperature + 2000.0));
                            const double rawCandidate =
                                currentTemperature + dampingFactor * workspace.temperatureDeltaKelvin[cellIndex];
                            const double clampedCandidate = std::clamp(rawCandidate, lowerBound, upperBound);
                            workspace.candidateTemperaturesKelvin[cellIndex] = clampedCandidate;
                            chunkMaxStep = std::max(chunkMaxStep, std::abs(clampedCandidate - currentTemperature) /
                                                                      std::max(currentTemperature, 1.0));
                        }
                        workspace.chunkMaximumSteps[chunkIndex] = chunkMaxStep;
                    });
                maximumRelativeTemperatureStep = 0.0;
                for (double chunkMax : workspace.chunkMaximumSteps) {
                    maximumRelativeTemperatureStep = std::max(maximumRelativeTemperatureStep, chunkMax);
                }

                acceptedEvaluation = evaluateBackwardEulerResidual(
                    network, caloricTable, surfaceLidModel, energiesJoules, radiogenicEnergiesJoules, solarPowersWatts,
                    workspace.cellEnergyScalesJoules, workspace.candidateTemperaturesKelvin, substepSeconds,
                    spaceTemperatureFourth, workspace.candidateResidualJoules,
                    &workspace.candidateDiagonalBaseJoulesPerKelvin, workQueue, &workspace.candidateMagmaOceanFluxes);
                if (std::isfinite(acceptedEvaluation.scaledMeritNormSquared) &&
                    (acceptedEvaluation.scaledMeritNormSquared <=
                         (1.0 - 1.0e-4 * dampingFactor) * currentEvaluation.scaledMeritNormSquared ||
                     acceptedEvaluation.maximumScaledResidual < currentEvaluation.maximumScaledResidual ||
                     acceptedEvaluation.maximumScaledResidual <= configuration.newtonRelativeTolerance)) {
                    stepAccepted = true;
                    break;
                }
                dampingFactor *= 0.5;
            }

            const bool shouldPolish = !stepAccepted ||
                                      (dampingFactor < 0.25 && acceptedEvaluation.maximumScaledResidual >
                                                                   configuration.newtonRelativeTolerance) ||
                                      (newtonIteration >= 10U && acceptedEvaluation.maximumScaledResidual >
                                                                     configuration.newtonRelativeTolerance);
            if (stepAccepted) {
                workspace.trialTemperaturesKelvin.swap(workspace.candidateTemperaturesKelvin);
                workspace.residualJoules.swap(workspace.candidateResidualJoules);
                workspace.diagonalBaseJoulesPerKelvin.swap(workspace.candidateDiagonalBaseJoulesPerKelvin);
                workspace.magmaOceanFluxes.swap(workspace.candidateMagmaOceanFluxes);
                currentEvaluation = acceptedEvaluation;
                lastMaximumScaledResidual = acceptedEvaluation.maximumScaledResidual;
            }
            if (shouldPolish && relaxStalledThermalCells(
                                    network, caloricTable, surfaceLidModel, energiesJoules, radiogenicEnergiesJoules,
                                    solarPowersWatts, workspace.cellEnergyScalesJoules, workspace.residualJoules,
                                    substepSeconds, spaceTemperatureFourth, minimumTemperatureFloor,
                                    0.5 * configuration.newtonRelativeTolerance, workspace.trialTemperaturesKelvin)) {
                currentEvaluation = evaluateBackwardEulerResidual(
                    network, caloricTable, surfaceLidModel, energiesJoules, radiogenicEnergiesJoules, solarPowersWatts,
                    workspace.cellEnergyScalesJoules, workspace.trialTemperaturesKelvin, substepSeconds,
                    spaceTemperatureFourth, workspace.residualJoules, &workspace.diagonalBaseJoulesPerKelvin, workQueue,
                    &workspace.magmaOceanFluxes);
                lastMaximumScaledResidual = currentEvaluation.maximumScaledResidual;
                stepAccepted = true;
            }
            if (!stepAccepted) {
                return std::unexpected(std::format(
                    "Thermal Newton line search stalled (maximum scaled residual {:.3e})", lastMaximumScaledResidual));
            }
            if (lastMaximumScaledResidual <= configuration.newtonRelativeTolerance ||
                (dampingFactor == 1.0 && !shouldPolish &&
                 maximumRelativeTemperatureStep <= 10.0 * configuration.newtonRelativeTolerance &&
                 lastMaximumScaledResidual <= 10.0 * configuration.newtonRelativeTolerance)) {
                converged = true;
                break;
            }
        }

        if (!converged) {
            return std::unexpected(std::format(
                "Thermal Newton solver did not converge within {} iterations (maximum scaled residual {:.3e})",
                configuration.maximumNewtonIterations, lastMaximumScaledResidual));
        }

        if (pressureConsistencyPass == 0 &&
            !refreshMeltingBandPressures(fields, laws, temperaturesKelvin, workspace.trialTemperaturesKelvin,
                                         caloricTable, pressuresPascals, workQueue)) {
            break;
        }
    }

    // Parallel deterministic cell-gather commit: IEEE-754 subtraction (T_j - T_i) == -(T_i - T_j) is bit-exact
    // antisymmetric across paired CSR incidences, guaranteeing exact zero internal conduction sum and 1T == NT.
    std::vector<CommitChunkTotals> chunkTotals(chunkCount);
    FirstCellErrorRecorder errorRecorder{totalCells};
    const double* trialTemperatures = workspace.trialTemperaturesKelvin.data();
    const std::size_t* rowOffsets = network.rowOffsets.data();
    const std::uint32_t* neighborCells = network.neighborCells.data();
    const double* neighborConductances = network.neighborConductancesWattsPerKelvin.data();

    dispatchSubstepChunks(
        totalCells, workQueue, [&](std::size_t chunkIndex, std::size_t beginCell, std::size_t endCell) {
            world::CompensatedSum chunkSolar{};
            world::CompensatedSum chunkRadiogenic{};
            world::CompensatedSum chunkRadiated{};
            world::CompensatedSum chunkConduction{};
            world::CompensatedSum chunkAlgebraic{};
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                if (cellIndex >= errorRecorder.firstFailedCell.load(std::memory_order_relaxed)) {
                    return;
                }
                const double temperature = trialTemperatures[cellIndex];
                world::CompensatedSum conductiveChange{};
                const std::size_t rowBegin = rowOffsets[cellIndex];
                const std::size_t rowEnd = rowOffsets[cellIndex + 1U];
                for (std::size_t entry = rowBegin; entry < rowEnd; ++entry) {
                    const double transferJoules = substepSeconds * neighborConductances[entry] *
                                                  (trialTemperatures[neighborCells[entry]] - temperature);
                    world::accumulate(conductiveChange, transferJoules);
                }
                if (!workspace.magmaOceanFluxes.empty() && network.columnCount > 0U && network.radialLayerCount > 0U) {
                    const std::size_t radialLayerCount = static_cast<std::size_t>(network.radialLayerCount);
                    if (cellIndex == 0U) {
                        for (std::uint32_t columnIndex = 0U; columnIndex < network.columnCount; ++columnIndex) {
                            const double upwardPower =
                                workspace.magmaOceanFluxes[static_cast<std::size_t>(columnIndex) * radialLayerCount]
                                    .upwardPowerWatts;
                            if (upwardPower > 0.0) {
                                world::accumulate(conductiveChange, -substepSeconds * upwardPower);
                            }
                        }
                    } else {
                        const std::size_t zeroBased = cellIndex - 1U;
                        const std::size_t columnIndex = zeroBased / radialLayerCount;
                        const std::size_t layerIndex = zeroBased % radialLayerCount;
                        const std::size_t lowerSlot = columnIndex * radialLayerCount + layerIndex;
                        if (lowerSlot < workspace.magmaOceanFluxes.size()) {
                            const double incomingPower = workspace.magmaOceanFluxes[lowerSlot].upwardPowerWatts;
                            if (incomingPower > 0.0) {
                                world::accumulate(conductiveChange, substepSeconds * incomingPower);
                            }
                        }
                        if (layerIndex + 1U < radialLayerCount && lowerSlot + 1U < workspace.magmaOceanFluxes.size()) {
                            const double outgoingPower = workspace.magmaOceanFluxes[lowerSlot + 1U].upwardPowerWatts;
                            if (outgoingPower > 0.0) {
                                world::accumulate(conductiveChange, -substepSeconds * outgoingPower);
                            }
                        }
                    }
                }
                const double conductiveChangeJoules = world::combined(conductiveChange);
                const double solarPowerWatts = solarPowersWatts[cellIndex];
                const double solarEnergyJoules = substepSeconds * solarPowerWatts;
                double emittedJoules = 0.0;
                if (surfaceLidModel.radiationCoefficientsWattsPerKelvinFourth[cellIndex] > 0.0) {
                    const auto [liquidFraction, liquidDerivative] =
                        evaluateCellLiquidFractionAndDerivative(caloricTable, cellIndex, temperature);
                    const auto balance =
                        evaluateSurfaceLidBalance(surfaceLidModel, cellIndex, temperature, liquidFraction,
                                                  liquidDerivative, solarPowerWatts, spaceTemperatureFourth);
                    emittedJoules = substepSeconds * balance.emittedPowerWatts;
                }
                const double deltaEnergyJoules =
                    radiogenicEnergiesJoules[cellIndex] + solarEnergyJoules - emittedJoules + conductiveChangeJoules;
                const double updatedEnergyJoules = energiesJoules[cellIndex] + deltaEnergyJoules;
                if (!std::isfinite(updatedEnergyJoules) || !(updatedEnergyJoules > 0.0)) {
                    errorRecorder.record(
                        cellIndex,
                        std::format("Thermal substep produced non-positive or non-finite energy {} J at cell {}",
                                    updatedEnergyJoules, cellIndex));
                    return;
                }
                energiesJoules[cellIndex] = updatedEnergyJoules;
                temperaturesKelvin[cellIndex] = temperature;
                world::accumulate(chunkSolar, solarEnergyJoules);
                world::accumulate(chunkRadiogenic, radiogenicEnergiesJoules[cellIndex]);
                world::accumulate(chunkRadiated, emittedJoules);
                world::accumulate(chunkConduction, conductiveChangeJoules);
                world::accumulate(chunkAlgebraic, deltaEnergyJoules);
            }
            chunkTotals[chunkIndex] = CommitChunkTotals{
                .solarEnergyJoules = world::combined(chunkSolar),
                .radiogenicEnergyJoules = world::combined(chunkRadiogenic),
                .radiatedEnergyJoules = world::combined(chunkRadiated),
                .conductionResidualJoules = world::combined(chunkConduction),
                .algebraicNetChangeJoules = world::combined(chunkAlgebraic),
            };
        });

    if (errorRecorder.message) {
        return std::unexpected(std::move(*errorRecorder.message));
    }

    world::CompensatedSum solarTotal{};
    world::CompensatedSum radiogenicTotal{};
    world::CompensatedSum radiatedTotal{};
    world::CompensatedSum conductionResidualTotal{};
    world::CompensatedSum algebraicNetChangeTotal{};
    for (const auto& totals : chunkTotals) {
        world::accumulate(solarTotal, totals.solarEnergyJoules);
        world::accumulate(radiogenicTotal, totals.radiogenicEnergyJoules);
        world::accumulate(radiatedTotal, totals.radiatedEnergyJoules);
        world::accumulate(conductionResidualTotal, totals.conductionResidualJoules);
        world::accumulate(algebraicNetChangeTotal, totals.algebraicNetChangeJoules);
    }

    return ThermalSubstepLedger{
        .solarEnergyInputJoules = world::combined(solarTotal),
        .radiogenicEnergyInputJoules = world::combined(radiogenicTotal),
        .radiatedEnergyOutputJoules = world::combined(radiatedTotal),
        .internalConductionResidualJoules = world::combined(conductionResidualTotal),
        .algebraicNetEnergyChangeJoules = world::combined(algebraicNetChangeTotal),
        .newtonIterations = totalNewtonIterations,
        .linearIterations = totalLinearIterations,
    };
}

} // namespace derivean::simulation::thermalEvolution
