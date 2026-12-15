#include "thermal-evolution/fn/SolveThermalSubstep.hpp"

#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "thermal-evolution/fn/EvaluateThermalResidual.hpp"
#include "thermodynamics/fn/Mixture.hpp"

#include <algorithm>
#include <cmath>
#include <format>

namespace derivean::simulation::thermalEvolution {
namespace {

bool refreshMeltingBandPressures(const world::MaterialFields& fields,
                                 std::span<const thermodynamics::ComponentLaw> laws,
                                 std::span<const double> previousTemperaturesKelvin,
                                 std::span<const double> solvedTemperaturesKelvin, CellCaloricTable& caloricTable,
                                 std::vector<double>& pressuresPascals) {
    bool updatedAnyPressure = false;
    const std::size_t totalCells = world::cellCount(fields);
    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        const double solvedTemperature = solvedTemperaturesKelvin[cellIndex];
        if (std::abs(solvedTemperature - previousTemperaturesKelvin[cellIndex]) <= 1.0 ||
            !isCellNearMeltingBand(caloricTable, cellIndex, solvedTemperature)) {
            continue;
        }
        const auto [trialEnergy, unusedCapacity] =
            evaluateCellEnergyAndHeatCapacity(caloricTable, cellIndex, solvedTemperature);
        const auto recovered = thermodynamics::recoverFromVolumeAndEnergy(
            world::componentsAt(fields, cellIndex), laws, fields.volumeCubicMeters[cellIndex], trialEnergy);
        if (!recovered) {
            continue;
        }
        if (std::abs(recovered->pressurePascals - pressuresPascals[cellIndex]) > 1.0e6) {
            pressuresPascals[cellIndex] = recovered->pressurePascals;
            updateCellCaloricBandsForPressure(caloricTable, cellIndex, fields, recovered->pressurePascals, laws);
            updatedAnyPressure = true;
        }
    }
    return updatedAnyPressure;
}

} // namespace

std::expected<ThermalSubstepLedger, std::string> solveThermalSubstep(
    const world::MaterialFields& fields, std::span<const thermodynamics::ComponentLaw> laws,
    const ConductanceNetwork& network, std::span<const double> surfaceRadiationCoefficientsWattsPerKelvinFourth,
    std::span<const double> radiogenicEnergiesJoules, std::span<const double> solarEnergiesJoules,
    double substepSeconds, const ThermalStepConfiguration& configuration, CellCaloricTable& caloricTable,
    std::vector<double>& pressuresPascals, std::vector<double>& temperaturesKelvin, std::vector<double>& energiesJoules,
    ThermalSubstepWorkspace& workspace) {
    const std::size_t totalCells = network.cellCount;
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
    workspace.cellConductionChanges.resize(totalCells);

    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        const double heatScale =
            caloricTable.baseHeatCapacityJoulesPerKelvin[cellIndex] * std::max(temperaturesKelvin[cellIndex], 1.0);
        const double sourceScale =
            std::abs(radiogenicEnergiesJoules[cellIndex]) + std::abs(solarEnergiesJoules[cellIndex]);
        workspace.cellEnergyScalesJoules[cellIndex] =
            std::max({std::abs(energiesJoules[cellIndex]), heatScale, sourceScale, 1.0});
    }

    std::uint32_t totalNewtonIterations = 0U;
    std::uint32_t totalLinearIterations = 0U;

    for (int pressureConsistencyPass = 0; pressureConsistencyPass < 2; ++pressureConsistencyPass) {
        bool converged = false;
        ResidualEvaluation currentEvaluation = evaluateBackwardEulerResidual(
            network, caloricTable, energiesJoules, surfaceRadiationCoefficientsWattsPerKelvinFourth,
            radiogenicEnergiesJoules, solarEnergiesJoules, workspace.cellEnergyScalesJoules,
            workspace.trialTemperaturesKelvin, substepSeconds, spaceTemperatureFourth, workspace.residualJoules,
            &workspace.diagonalBaseJoulesPerKelvin);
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

            for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
                workspace.rightHandSideJoules[cellIndex] = -workspace.residualJoules[cellIndex];
            }
            std::uint32_t linearIterations = 0U;
            if (auto solved = solveLinearThermalSystem(
                    network, workspace.diagonalBaseJoulesPerKelvin, substepSeconds, workspace.rightHandSideJoules,
                    configuration.conjugateGradientRelativeTolerance, configuration.maximumConjugateGradientIterations,
                    workspace.linear, workspace.temperatureDeltaKelvin, linearIterations);
                !solved) {
                return std::unexpected(std::move(solved.error()));
            }
            totalLinearIterations += linearIterations;
            ++totalNewtonIterations;

            double dampingFactor = 1.0;
            bool stepAccepted = false;
            ResidualEvaluation acceptedEvaluation{};
            double maximumRelativeTemperatureStep = 0.0;

            for (int backtrack = 0; backtrack < 16; ++backtrack) {
                maximumRelativeTemperatureStep = 0.0;
                for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
                    const double currentTemperature = workspace.trialTemperaturesKelvin[cellIndex];
                    const double lowerBound = std::max(0.25 * currentTemperature, minimumTemperatureFloor);
                    const double upperBound = std::min(caloricTable.maximumSupportedTemperatureKelvin[cellIndex],
                                                       std::max(4.0 * currentTemperature, currentTemperature + 2000.0));
                    const double rawCandidate =
                        currentTemperature + dampingFactor * workspace.temperatureDeltaKelvin[cellIndex];
                    const double clampedCandidate = std::clamp(rawCandidate, lowerBound, upperBound);
                    workspace.candidateTemperaturesKelvin[cellIndex] = clampedCandidate;
                    maximumRelativeTemperatureStep =
                        std::max(maximumRelativeTemperatureStep,
                                 std::abs(clampedCandidate - currentTemperature) / std::max(currentTemperature, 1.0));
                }

                acceptedEvaluation = evaluateBackwardEulerResidual(
                    network, caloricTable, energiesJoules, surfaceRadiationCoefficientsWattsPerKelvinFourth,
                    radiogenicEnergiesJoules, solarEnergiesJoules, workspace.cellEnergyScalesJoules,
                    workspace.candidateTemperaturesKelvin, substepSeconds, spaceTemperatureFourth,
                    workspace.candidateResidualJoules, &workspace.candidateDiagonalBaseJoulesPerKelvin);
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

            if (!stepAccepted) {
                return std::unexpected(std::format(
                    "Thermal Newton line search stalled (maximum scaled residual {:.3e})", lastMaximumScaledResidual));
            }
            workspace.trialTemperaturesKelvin.swap(workspace.candidateTemperaturesKelvin);
            workspace.residualJoules.swap(workspace.candidateResidualJoules);
            workspace.diagonalBaseJoulesPerKelvin.swap(workspace.candidateDiagonalBaseJoulesPerKelvin);
            currentEvaluation = acceptedEvaluation;
            lastMaximumScaledResidual = acceptedEvaluation.maximumScaledResidual;
            if (lastMaximumScaledResidual <= configuration.newtonRelativeTolerance ||
                (dampingFactor == 1.0 &&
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
                                         caloricTable, pressuresPascals)) {
            break;
        }
    }

    // Commit exact antisymmetric paired conductive transfers so internal conduction sums to 0 J.
    std::fill(workspace.cellConductionChanges.begin(), workspace.cellConductionChanges.end(), world::CompensatedSum{});
    for (const auto& edge : network.edges) {
        const double transferJoules = substepSeconds * edge.conductanceWattsPerKelvin *
                                      (workspace.trialTemperaturesKelvin[edge.firstCellIndex] -
                                       workspace.trialTemperaturesKelvin[edge.secondCellIndex]);
        world::accumulate(workspace.cellConductionChanges[edge.firstCellIndex], -transferJoules);
        world::accumulate(workspace.cellConductionChanges[edge.secondCellIndex], transferJoules);
    }

    world::CompensatedSum solarTotal{};
    world::CompensatedSum radiogenicTotal{};
    world::CompensatedSum radiatedTotal{};
    world::CompensatedSum conductionResidualTotal{};
    world::CompensatedSum algebraicNetChangeTotal{};

    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        const double temperature = workspace.trialTemperaturesKelvin[cellIndex];
        const double radiationCoefficient = surfaceRadiationCoefficientsWattsPerKelvinFourth[cellIndex];
        const double emittedJoules =
            radiationCoefficient > 0.0
                ? (substepSeconds * radiationCoefficient * (fourthPower(temperature) - spaceTemperatureFourth))
                : 0.0;
        const double conductiveChangeJoules = world::combined(workspace.cellConductionChanges[cellIndex]);
        const double deltaEnergyJoules = radiogenicEnergiesJoules[cellIndex] + solarEnergiesJoules[cellIndex] -
                                         emittedJoules + conductiveChangeJoules;
        const double updatedEnergyJoules = energiesJoules[cellIndex] + deltaEnergyJoules;
        if (!std::isfinite(updatedEnergyJoules) || !(updatedEnergyJoules > 0.0)) {
            return std::unexpected(
                std::format("Thermal substep produced non-positive or non-finite energy {} J at cell {}",
                            updatedEnergyJoules, cellIndex));
        }

        energiesJoules[cellIndex] = updatedEnergyJoules;
        temperaturesKelvin[cellIndex] = temperature;
        world::accumulate(solarTotal, solarEnergiesJoules[cellIndex]);
        world::accumulate(radiogenicTotal, radiogenicEnergiesJoules[cellIndex]);
        world::accumulate(radiatedTotal, emittedJoules);
        world::accumulate(conductionResidualTotal, conductiveChangeJoules);
        world::accumulate(algebraicNetChangeTotal, deltaEnergyJoules);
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
