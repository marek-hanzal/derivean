#include "crust-evolution/fn/ApplyCrustSubcycleTransport.hpp"

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/fn/ApplyCrustLocalProcesses.hpp"
#include "crust-evolution/fn/ApplyGravitationalEdgeSpreading.hpp"
#include "crust-evolution/fn/ApplySubductionEdgeExchange.hpp"
#include "crust-evolution/fn/EvaluateCrustBuoyancyAndMelting.hpp"
#include "crust-evolution/fn/EvaluateCrustThermalProperties.hpp"
#include "crust-evolution/fn/PlanCrustEdgeTransport.hpp"
#include "crust-evolution/fn/PrepareCrustSubcycleWorkspace.hpp"
#include "crust-evolution/fn/RecordHorizontalCrustThermalExchange.hpp"
#include "crust-evolution/fn/RecordIgneousCrustExtraction.hpp"
#include "crust-evolution/schema/CrustThermalExchangeBuffers.hpp"
#include "gravity/constant/StandardGravity.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::crustEvolution {
namespace {

// Per-cell subcycle continental erosion budget (0.15) and per-edge spreading fraction cap (0.06 * <= 6 edges = 0.36)
// sum with the advection/subduction cap (0.45) to <= 0.96 < 1.0, guaranteeing non-negative columns without clamping.
constexpr double maximumCellTectonicErosionMassFraction = 0.15;
constexpr double maximumEdgeLateralSpreadingExcessFraction = 0.06;

} // namespace

bool applyCrustEvolutionSubcycle(
    const sphere::VoronoiSphereGrid& grid, std::span<const secularThermal::SecularThermalCellState> thermalCells,
    const tectonicPlates::TectonicPlatePlanetState& plateState, double meanMantlePotentialTemperatureKelvin,
    double surfaceGravityMetersPerSecondSquared, double subcycleDeltaSeconds, double elapsedEndSeconds,
    double& availableMantleMassKilograms, CrustPlanetState& crustState, MantleCrustThermalCoupling* thermalCoupling,
    CrustSubcycleWorkspace& workspace, CrustSubcycleRates& subcycleRates, CrustStepRateAccumulators& stepAccumulators) {
    if (!std::isfinite(subcycleDeltaSeconds) || subcycleDeltaSeconds <= 0.0 ||
        !std::isfinite(surfaceGravityMetersPerSecondSquared) || surfaceGravityMetersPerSecondSquared < 0.0) {
        return false;
    }
    const std::size_t cellCount = grid.totalCellCount;
    const std::size_t edgeCount = grid.edges.size();
    const bool coupled = thermalCoupling != nullptr;
    subcycleRates = {};

    prepareCrustSubcycleWorkspace(workspace, cellCount);
    planCrustEdgeTransport(grid, plateState, crustState, workspace.edgeFirstStokesFluxRate,
                           workspace.edgeSecondStokesFluxRate, subcycleDeltaSeconds, workspace.edgePlans,
                           workspace.cellTotalOutflowArea, workspace.donorScales);

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double area = grid.cellAreasSquareMeters[cellIndex];
        const auto& cell = crustState.cells[cellIndex];
        workspace.remainingErosionBudgetKilograms[cellIndex] =
            maximumCellTectonicErosionMassFraction * cell.continentalFelsicMassPerSquareMeter * area;
        if (coupled) {
            const double upperMass = thermalCoupling->upperMantleColumnMassesKilogramsPerSquareMeter[cellIndex];
            if (upperMass <= 0.0) {
                return false;
            }
            workspace.upperSpecificEnthalpy[cellIndex] =
                thermalCoupling->upperMantleEnthalpiesJoulesPerSquareMeter[cellIndex] / upperMass;
            workspace.upperSpecificRadiogenic[cellIndex] =
                thermalCoupling->upperMantleRadiogenicMassesPerSquareMeter[cellIndex] / upperMass;
            workspace.remainingUpperRadiogenicBudgetKilograms[cellIndex] =
                maximumCellRadiogenicExtractionFractionPerSubcycle *
                thermalCoupling->upperMantleRadiogenicMassesPerSquareMeter[cellIndex] * area;
            const double crustMass = computeCrustColumnMassKilogramsPerSquareMeter(cell);
            workspace.crustSpecificEnthalpy[cellIndex] =
                crustMass > 0.0 ? (cell.crustColumnEnthalpyJoulesPerSquareMeter / crustMass) : 0.0;
            workspace.basaltSpecificRadiogenic[cellIndex] =
                cell.oceanicBasaltMassPerSquareMeter > 0.0
                    ? (cell.oceanicBasaltRadiogenicMassPerSquareMeter / cell.oceanicBasaltMassPerSquareMeter)
                    : 0.0;
            workspace.continentalSpecificRadiogenic[cellIndex] =
                cell.continentalFelsicMassPerSquareMeter > 0.0
                    ? (cell.continentalFelsicRadiogenicMassPerSquareMeter / cell.continentalFelsicMassPerSquareMeter)
                    : 0.0;
            workspace.sedimentSpecificRadiogenic[cellIndex] =
                cell.sedimentMassPerSquareMeter > 0.0
                    ? (cell.sedimentRadiogenicMassPerSquareMeter / cell.sedimentMassPerSquareMeter)
                    : 0.0;
        } else {
            workspace.upperSpecificEnthalpy[cellIndex] = 0.0;
            workspace.upperSpecificRadiogenic[cellIndex] = 0.0;
            workspace.remainingUpperRadiogenicBudgetKilograms[cellIndex] = 0.0;
            workspace.crustSpecificEnthalpy[cellIndex] = 0.0;
            workspace.basaltSpecificRadiogenic[cellIndex] = 0.0;
            workspace.continentalSpecificRadiogenic[cellIndex] = 0.0;
            workspace.sedimentSpecificRadiogenic[cellIndex] = 0.0;
        }
    }

    CrustThermalExchangeBuffers thermalBuffers{
        .enabled = coupled,
        .upperSpecificEnthalpy = workspace.upperSpecificEnthalpy,
        .upperSpecificRadiogenic = workspace.upperSpecificRadiogenic,
        .crustSpecificEnthalpy = workspace.crustSpecificEnthalpy,
        .basaltSpecificRadiogenic = workspace.basaltSpecificRadiogenic,
        .continentalSpecificRadiogenic = workspace.continentalSpecificRadiogenic,
        .sedimentSpecificRadiogenic = workspace.sedimentSpecificRadiogenic,
        .remainingUpperRadiogenicBudgetKilograms = workspace.remainingUpperRadiogenicBudgetKilograms,
        .crustEnthalpyDeltaJoules = workspace.crustEnthalpyDeltaJoules,
        .basaltRadiogenicDeltaKilograms = workspace.basaltRadiogenicDeltaKilograms,
        .continentalRadiogenicDeltaKilograms = workspace.continentalRadiogenicDeltaKilograms,
        .sedimentRadiogenicDeltaKilograms = workspace.sedimentRadiogenicDeltaKilograms,
        .upperMantleMassDeltaKilograms = workspace.upperMantleMassDeltaKilograms,
        .upperMantleEnthalpyDeltaJoules = workspace.upperMantleEnthalpyDeltaJoules,
        .upperMantleRadiogenicDeltaKilograms = workspace.upperMantleRadiogenicDeltaKilograms,
        .slabCoolingDeltaJoules = workspace.slabCoolingDeltaJoules,
    };

    const auto applyTransfer = [&](std::uint32_t donor, std::uint32_t receiver, double area) {
        if (area <= 0.0) {
            return;
        }
        const auto& donorCell = crustState.cells[donor];
        const double basaltMass = donorCell.oceanicBasaltMassPerSquareMeter * area;
        const double continentalMass = donorCell.continentalFelsicMassPerSquareMeter * area;
        const double sedimentMass = donorCell.sedimentMassPerSquareMeter * area;
        const double totalMovedMass = basaltMass + continentalMass + sedimentMass;
        const double ageMass = totalMovedMass * donorCell.lithosphereAgeSeconds;
        workspace.basaltDeltaKilograms[donor] -= basaltMass;
        workspace.basaltDeltaKilograms[receiver] += basaltMass;
        workspace.continentalDeltaKilograms[donor] -= continentalMass;
        workspace.continentalDeltaKilograms[receiver] += continentalMass;
        workspace.orogenicContinentalDeltaKilograms[donor] -= continentalMass;
        workspace.orogenicContinentalDeltaKilograms[receiver] += continentalMass;
        workspace.sedimentDeltaKilograms[donor] -= sedimentMass;
        workspace.sedimentDeltaKilograms[receiver] += sedimentMass;
        workspace.ageMassDeltaKilogramsSeconds[donor] -= ageMass;
        workspace.ageMassDeltaKilogramsSeconds[receiver] += ageMass;
        const double thermalAgeArea = donorCell.plateThermalAgeSeconds * area;
        workspace.plateThermalAgeAreaDeltaSquareMetersSeconds[donor] -= thermalAgeArea;
        workspace.plateThermalAgeAreaDeltaSquareMetersSeconds[receiver] += thermalAgeArea;
        workspace.plateThermalAreaDeltaSquareMeters[donor] -= area;
        workspace.plateThermalAreaDeltaSquareMeters[receiver] += area;
        recordHorizontalCrustAndReturnFlowExchange(donor, receiver, basaltMass, continentalMass, sedimentMass,
                                                   thermalBuffers);
    };

    const double gravityScale = surfaceGravityMetersPerSecondSquared / gravity::standardGravityMetersPerSecondSquared;
    const auto extractRidgeBasalt = [&](std::uint32_t cellIndex, double newBasaltArea, double ridgeColumnMass) {
        if (newBasaltArea <= 0.0 || ridgeColumnMass <= 0.0) {
            return;
        }
        const double createdMass =
            std::min(std::max(0.0, availableMantleMassKilograms), ridgeColumnMass * newBasaltArea);
        workspace.basaltDeltaKilograms[cellIndex] += createdMass;
        subcycleRates.mantleToBasaltDeltaKilograms += createdMass;
        availableMantleMassKilograms -= createdMass;
        workspace.plateThermalAreaDeltaSquareMeters[cellIndex] += newBasaltArea;
        recordUpperMantleToCrustExtraction(cellIndex, createdMass, basaltMeltingRadiogenicEnrichmentFactor,
                                           workspace.upperSpecificRadiogenic[cellIndex],
                                           thermalBuffers.basaltRadiogenicDeltaKilograms, thermalBuffers);
    };

    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const std::uint32_t firstCell = edge.firstCellIndex;
        const std::uint32_t secondCell = edge.secondCellIndex;
        const CrustEdgeTransportPlan& plan = workspace.edgePlans[edgeIndex];
        if (plan.firstToSecondArea > 0.0) {
            applyTransfer(firstCell, secondCell, plan.firstToSecondArea * workspace.donorScales[firstCell]);
        }
        if (plan.secondToFirstArea > 0.0) {
            applyTransfer(secondCell, firstCell, plan.secondToFirstArea * workspace.donorScales[secondCell]);
        }
        if (plan.subductFirstArea > 0.0) {
            applySubductionEdgeExchange(grid, crustState, edgeIndex, -1, firstCell, secondCell,
                                        plan.subductFirstArea * workspace.donorScales[firstCell],
                                        availableMantleMassKilograms, workspace, thermalBuffers, subcycleRates,
                                        stepAccumulators);
        }
        if (plan.subductSecondArea > 0.0) {
            applySubductionEdgeExchange(grid, crustState, edgeIndex, 1, secondCell, firstCell,
                                        plan.subductSecondArea * workspace.donorScales[secondCell],
                                        availableMantleMassKilograms, workspace, thermalBuffers, subcycleRates,
                                        stepAccumulators);
        }
        if (plan.newBasaltFirstArea > 0.0 || plan.newBasaltSecondArea > 0.0) {
            const double ridgeColumnMass =
                oceanicBasaltDensityKilogramsPerCubicMeter * crustState.edges[edgeIndex].ridgeCrustProductionMeters;
            if (plan.newBasaltFirstArea > 0.0) {
                extractRidgeBasalt(firstCell, plan.newBasaltFirstArea, ridgeColumnMass);
            }
            if (plan.newBasaltSecondArea > 0.0) {
                extractRidgeBasalt(secondCell, plan.newBasaltSecondArea, ridgeColumnMass);
            }
        }
        constexpr double minimumSpreadingColumnMass =
            maficPlateauLateralSpreadingThresholdMeters * continentalFelsicDensityKilogramsPerCubicMeter;
        const double firstSpreadableMass = crustState.cells[firstCell].oceanicBasaltMassPerSquareMeter +
                                           crustState.cells[firstCell].continentalFelsicMassPerSquareMeter;
        const double secondSpreadableMass = crustState.cells[secondCell].oceanicBasaltMassPerSquareMeter +
                                            crustState.cells[secondCell].continentalFelsicMassPerSquareMeter;
        if (gravityScale > 0.0 &&
            (firstSpreadableMass > minimumSpreadingColumnMass || secondSpreadableMass > minimumSpreadingColumnMass)) {
            applyGravitationalEdgeSpreading(
                grid, edge, crustState, computeContinentalThicknessMeters(crustState.cells[firstCell]),
                computeContinentalThicknessMeters(crustState.cells[secondCell]),
                orogenicLateralSpreadingThresholdMeters, continentalFelsicDensityKilogramsPerCubicMeter, gravityScale,
                maximumEdgeLateralSpreadingExcessFraction, subcycleDeltaSeconds, true,
                workspace.continentalDeltaKilograms, &workspace.orogenicContinentalDeltaKilograms,
                workspace.ageMassDeltaKilogramsSeconds, thermalBuffers);
            applyGravitationalEdgeSpreading(
                grid, edge, crustState, computeBasaltThicknessMeters(crustState.cells[firstCell]),
                computeBasaltThicknessMeters(crustState.cells[secondCell]), maficPlateauLateralSpreadingThresholdMeters,
                oceanicBasaltDensityKilogramsPerCubicMeter, gravityScale, maximumEdgeLateralSpreadingExcessFraction,
                subcycleDeltaSeconds, false, workspace.basaltDeltaKilograms, nullptr,
                workspace.ageMassDeltaKilogramsSeconds, thermalBuffers);
        }
    }

    return applyCrustLocalProcessesAndFinalize(
        grid, thermalCells, plateState,
        CrustTransportDeltas{
            .basaltDeltaKilograms = workspace.basaltDeltaKilograms,
            .continentalDeltaKilograms = workspace.continentalDeltaKilograms,
            .sedimentDeltaKilograms = workspace.sedimentDeltaKilograms,
            .ageMassDeltaKilogramsSeconds = workspace.ageMassDeltaKilogramsSeconds,
            .plateThermalAgeAreaDeltaSquareMetersSeconds = workspace.plateThermalAgeAreaDeltaSquareMetersSeconds,
            .plateThermalAreaDeltaSquareMeters = workspace.plateThermalAreaDeltaSquareMeters,
            .arcAddedKilograms = workspace.arcAddedKilograms,
            .orogenicContinentalDeltaKilograms = workspace.orogenicContinentalDeltaKilograms,
            .crustEnthalpyDeltaJoules = workspace.crustEnthalpyDeltaJoules,
            .basaltRadiogenicDeltaKilograms = workspace.basaltRadiogenicDeltaKilograms,
            .continentalRadiogenicDeltaKilograms = workspace.continentalRadiogenicDeltaKilograms,
            .sedimentRadiogenicDeltaKilograms = workspace.sedimentRadiogenicDeltaKilograms,
            .upperMantleMassDeltaKilograms = workspace.upperMantleMassDeltaKilograms,
            .upperMantleEnthalpyDeltaJoules = workspace.upperMantleEnthalpyDeltaJoules,
            .upperMantleRadiogenicDeltaKilograms = workspace.upperMantleRadiogenicDeltaKilograms,
            .upperSpecificEnthalpyJoulesPerKilogram = workspace.upperSpecificEnthalpy,
            .upperSpecificRadiogenicRatio = workspace.upperSpecificRadiogenic,
            .remainingUpperRadiogenicBudgetKilograms = workspace.remainingUpperRadiogenicBudgetKilograms,
            .slabCoolingDeltaJoules = workspace.slabCoolingDeltaJoules,
        },
        meanMantlePotentialTemperatureKelvin, surfaceGravityMetersPerSecondSquared, subcycleDeltaSeconds,
        elapsedEndSeconds, availableMantleMassKilograms, crustState, thermalCoupling, subcycleRates, stepAccumulators);
}

} // namespace derivean::simulation::crustEvolution
