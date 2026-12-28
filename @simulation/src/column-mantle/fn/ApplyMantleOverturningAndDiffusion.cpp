#include "column-mantle/fn/MantleEnergyTransportSteps.hpp"

#include "column-mantle/constant/ColumnMantleConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "spherical-multigrid/fn/ScreenedHelmholtzSolver.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnMantle::detail {
namespace {

void assemblePotentialEdgeEnergyFluxes(const planetColumns::PlanetColumns& columns,
                                       const MantleAdvectionContext& context,
                                       double signedEdgeConductanceScaleKilograms,
                                       std::span<const double> cellPotentialSpecificEnthalpy,
                                       std::vector<double>& edgeEnergyFluxJoules, core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const std::size_t edgeCount = columns.edgeCount();
    planetColumns::dispatchDeterministicChunks(
        edgeCount, context.edgeChunkSize, workQueue,
        [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const auto& edge = grid.edges[edgeIndex];
                if (!(columns.mantleMassKilograms[edge.firstCellIndex] > 0.0) ||
                    !(columns.mantleMassKilograms[edge.secondCellIndex] > 0.0)) {
                    edgeEnergyFluxJoules[edgeIndex] = 0.0;
                    continue;
                }
                const double geometricFactor = edge.edgeLengthMeters / std::max(edge.centerDistanceMeters, 1.0);
                edgeEnergyFluxJoules[edgeIndex] = (signedEdgeConductanceScaleKilograms * geometricFactor) *
                                                  (cellPotentialSpecificEnthalpy[edge.firstCellIndex] -
                                                   cellPotentialSpecificEnthalpy[edge.secondCellIndex]);
            }
        });
}

} // namespace

bool applyLocalBoundaryLayerConservativeExchange(planetColumns::PlanetColumns& columns,
                                                 const MantleAdvectionContext& context, double convectionDepthMeters,
                                                 double durationSeconds, MantleTransportWorkspace& workspace,
                                                 core::WorkQueue* workQueue) {
    if (!(context.effectiveConvectionExcessKelvin > 0.0 && context.meanMantleMassPerSquareMeter > 0.0 &&
          durationSeconds > 0.0)) {
        return false;
    }

    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();

    workspace.cellMassWeightsSquareMeters.resize(cellCount);
    workspace.cellBoundaryLayerSourceSpecificEnthalpy.resize(cellCount);
    workspace.cellBoundaryLayerPotentialSpecificEnthalpy.resize(cellCount);
    workspace.chunkMaximumAbsoluteBoundarySource.resize(context.cellChunkCount);

    const double inverseMeanMassPerSquareMeter = 1.0 / context.meanMantleMassPerSquareMeter;
    const double blanketingTargetTemperature =
        context.enthalpyMeanMantleTemperatureKelvin +
        continentalThermalBlanketingExcessMultiplier * context.effectiveConvectionExcessKelvin;
    const double blanketingTargetEnthalpy =
        planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(blanketingTargetTemperature);
    const double downwellingTargetEnthalpy = context.downwellingTargetSpecificEnthalpyJoulesPerKilogram;

    // Local upper-mantle convective boundary-layer sources committed strictly via screened-Helmholtz antisymmetric
    // edge fluxes (zero global Robin-Hood teleportation):
    //   1. Continental convective-margin thermal blanketing (Gurnis 1988; Coltice et al. 2007; 1D conductive lid
    //      insulation is owned locally by column-thermal).
    //   2. Killing-invariant convergent subducting-slab cooling strictly gated on cellPlateConvergencePerSecond > 0
    //      (exact 0.0 on rigid-body rotations, passive margins, and divergent ridges; avoids telescoping cancellation
    //      across multi-cell convergent zones by returning displaced heat smoothly into the surrounding mantle wedge).
    planetColumns::dispatchDeterministicChunks(
        cellCount, context.cellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localMaximumAbsoluteSource = 0.0;
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double mantleMass = columns.mantleMassKilograms[cellIndex];
                workspace.cellMassWeightsSquareMeters[cellIndex] = mantleMass * inverseMeanMassPerSquareMeter;
                if (!(mantleMass > 0.0)) {
                    workspace.cellBoundaryLayerSourceSpecificEnthalpy[cellIndex] = 0.0;
                    workspace.cellBoundaryLayerPotentialSpecificEnthalpy[cellIndex] = 0.0;
                    continue;
                }

                const double currentEnthalpy = workspace.specificEnthalpyJoulesPerKilogram[cellIndex];
                const double blanketingFactor =
                    workspace.cellInsulatingLidBlanketingFactor.size() == cellCount
                        ? workspace.cellInsulatingLidBlanketingFactor[cellIndex]
                        : computeContinentalLidBlanketingFactor(columns.felsicThicknessMeters[cellIndex]);

                double rawSourceSpecificEnthalpy = 0.0;
                if (blanketingFactor > 1.0e-6 && blanketingTargetEnthalpy > currentEnthalpy) {
                    const double blanketingRate = blanketingFactor / continentalThermalBlanketingTimescaleSeconds;
                    const double relaxationFraction = -std::expm1(-blanketingRate * durationSeconds);
                    rawSourceSpecificEnthalpy += relaxationFraction * (blanketingTargetEnthalpy - currentEnthalpy);
                }

                const double plateConvergenceRate = workspace.cellPlateConvergencePerSecond[cellIndex];
                const double slabLoad = columns.slabPullLoadKilogramsPerSquareMeter[cellIndex];
                if (plateConvergenceRate > 0.0 && slabLoad > 0.0 && currentEnthalpy > downwellingTargetEnthalpy) {
                    const double lithosphereChannelRatio = std::clamp(columns.lithosphereThicknessMeters[cellIndex] /
                                                                          std::max(convectionDepthMeters, 1000.0),
                                                                      0.01, 0.5);
                    const double slabSubductionWeight = slabLoad / (slabLoad + 1.0e6);
                    const double slabMeanDeficitKelvin =
                        0.5 * std::max(0.0, columns.mantleTemperatureKelvin[cellIndex] -
                                                columns.surfaceTemperatureKelvin[cellIndex]);
                    const double thermalContrastRatio = std::clamp(
                        slabMeanDeficitKelvin / std::max(context.effectiveConvectionExcessKelvin, 10.0), 0.5, 6.0);
                    // Screened-Helmholtz return exchange at 2.0 * D_conv redistributes ~40% of the local cold slab
                    // anomaly back onto the convergent zone as return potential psi; scaling by 1.65 restores true
                    // net slab enthalpy extraction (H_L / D_mantle * DeltaT_slab) without over-cooling late mantles.
                    constexpr double screenedReturnSelfCancellationCompensation = 1.65;
                    const double slabCoolingRate = screenedReturnSelfCancellationCompensation *
                                                   context.upperChannelEnergyFraction * plateConvergenceRate *
                                                   lithosphereChannelRatio * slabSubductionWeight *
                                                   thermalContrastRatio * (1.0 - blanketingFactor);
                    const double coolingFraction = -std::expm1(-slabCoolingRate * durationSeconds);
                    rawSourceSpecificEnthalpy -= coolingFraction * (currentEnthalpy - downwellingTargetEnthalpy);
                }

                workspace.cellBoundaryLayerSourceSpecificEnthalpy[cellIndex] = rawSourceSpecificEnthalpy;
                workspace.cellBoundaryLayerPotentialSpecificEnthalpy[cellIndex] = rawSourceSpecificEnthalpy;
                localMaximumAbsoluteSource = std::max(localMaximumAbsoluteSource, std::abs(rawSourceSpecificEnthalpy));
            }
            workspace.chunkMaximumAbsoluteBoundarySource[chunkIndex] = localMaximumAbsoluteSource;
        });

    double maximumAbsoluteSource = 0.0;
    for (const double value : workspace.chunkMaximumAbsoluteBoundarySource) {
        maximumAbsoluteSource = std::max(maximumAbsoluteSource, value);
    }
    if (!(maximumAbsoluteSource > 1.0e-12 * std::max(context.meanSpecificEnthalpyJoulesPerKilogram, 1.0))) {
        return false;
    }

    // Solve mass-weighted screened Helmholtz (M - l_exch^2 * L) psi = M * q over the local upper-mantle convective
    // boundary-layer exchange length l_exch = continentalBlanketingExchangeDepthMultiplier * D_conv (~2,400 km on
    // Earth): committing
    //   Delta E_i = rho_A * l_exch^2 * sum_{j~i} (L_e / d_e) * (psi_i - psi_j) = m_i * (q_i - psi_i)
    // via exact antisymmetric edge fluxes balances continental warming against local peri-continental margin cooling
    // with exponential antipodal decay, exact mesh-resolution invariance, and zero global Robin-Hood teleportation.
    const double exchangeLengthMeters =
        std::max(1000.0, continentalBlanketingExchangeDepthMultiplier * convectionDepthMeters);
    static_cast<void>(sphericalMultigrid::solveMassWeightedScreenedHelmholtzScalar(
        grid, workspace.cellMassWeightsSquareMeters, exchangeLengthMeters,
        workspace.cellBoundaryLayerSourceSpecificEnthalpy, workspace.cellBoundaryLayerPotentialSpecificEnthalpy, true,
        workQueue, conservativeDiffusionRelativeTolerance));

    const double edgeConductanceScaleKilograms =
        context.meanMantleMassPerSquareMeter * exchangeLengthMeters * exchangeLengthMeters;
    // Negative sign gives Delta E_first = -F_e = +scale * (psi_first - psi_second) = m_first * (q - psi).
    assemblePotentialEdgeEnergyFluxes(columns, context, -edgeConductanceScaleKilograms,
                                      workspace.cellBoundaryLayerPotentialSpecificEnthalpy,
                                      workspace.edgeEnergyFluxJoules, workQueue);

    commitPositivityLimitedAntisymmetricEdgeEnergyFluxes(columns, context, workspace, workQueue);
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
    assemblePotentialEdgeEnergyFluxes(columns, context, edgeConductanceScaleKilograms,
                                      workspace.diffusedEnthalpyAnomalyJoulesPerKilogram,
                                      workspace.edgeEnergyFluxJoules, workQueue);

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
