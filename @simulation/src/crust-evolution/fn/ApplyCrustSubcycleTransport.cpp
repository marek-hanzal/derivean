#include "crust-evolution/fn/ApplyCrustSubcycleTransport.hpp"

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/fn/ApplyCrustLocalProcesses.hpp"
#include "crust-evolution/fn/ApplyGravitationalEdgeSpreading.hpp"
#include "crust-evolution/fn/EvaluateCrustBuoyancyAndMelting.hpp"
#include "crust-evolution/fn/PlanCrustEdgeTransport.hpp"
#include "gravity/constant/StandardGravity.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::crustEvolution {
namespace {

// Per-cell subcycle continental erosion budget (0.15) and per-edge spreading fraction cap (0.06 * <= 6 edges = 0.36)
// sum with the advection/subduction cap (0.45) to <= 0.96 < 1.0, guaranteeing non-negative columns without clamping.
constexpr double maximumCellTectonicErosionMassFraction = 0.15;
constexpr double maximumEdgeLateralSpreadingExcessFraction = 0.06;

} // namespace

bool applyCrustEvolutionSubcycle(
    const sphere::VoronoiSphereGrid& grid, std::span<const secularThermal::SecularThermalCellState> thermalCells,
    const tectonicPlates::TectonicPlatePlanetState& plateState,
    std::span<const math::Vector3Double> cellAngularVelocities, std::span<const double> edgeRidgeThicknessMeters,
    double meanMantlePotentialTemperatureKelvin, double surfaceGravityMetersPerSecondSquared,
    double subcycleDeltaSeconds, double elapsedEndSeconds, double& availableMantleMassKilograms,
    CrustPlanetState& crustState, CrustSubcycleRates& subcycleRates, CrustStepRateAccumulators& stepAccumulators) {
    if (!std::isfinite(subcycleDeltaSeconds) || subcycleDeltaSeconds <= 0.0 ||
        !std::isfinite(surfaceGravityMetersPerSecondSquared) || surfaceGravityMetersPerSecondSquared < 0.0) {
        return false;
    }
    const std::size_t cellCount = grid.totalCellCount;
    const std::size_t edgeCount = grid.edges.size();
    subcycleRates = {};

    std::vector<CrustEdgeTransportPlan> edgePlans;
    std::vector<double> donorScales;
    planCrustEdgeTransport(grid, plateState, crustState, cellAngularVelocities, subcycleDeltaSeconds, edgePlans,
                           donorScales);

    std::vector<double> basaltDeltaKilograms(cellCount, 0.0);
    std::vector<double> continentalDeltaKilograms(cellCount, 0.0);
    std::vector<double> sedimentDeltaKilograms(cellCount, 0.0);
    std::vector<double> ageMassDeltaKilogramsSeconds(cellCount, 0.0);
    std::vector<double> plateThermalAgeAreaDeltaSquareMetersSeconds(cellCount, 0.0);
    std::vector<double> plateThermalAreaDeltaSquareMeters(cellCount, 0.0);
    std::vector<double> arcAddedKilograms(cellCount, 0.0);
    std::vector<double> orogenicContinentalDeltaKilograms(cellCount, 0.0);
    std::vector<double> remainingErosionBudgetKilograms(cellCount, 0.0);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        remainingErosionBudgetKilograms[cellIndex] = maximumCellTectonicErosionMassFraction *
                                                     crustState.cells[cellIndex].continentalFelsicMassPerSquareMeter *
                                                     grid.cellAreasSquareMeters[cellIndex];
    }

    const auto applyTransfer = [&](std::uint32_t donor, std::uint32_t receiver, double area) {
        if (area <= 0.0) {
            return;
        }
        const auto& donorCell = crustState.cells[donor];
        const double basaltMass = donorCell.oceanicBasaltMassPerSquareMeter * area;
        const double continentalMass = donorCell.continentalFelsicMassPerSquareMeter * area;
        const double sedimentMass = donorCell.sedimentMassPerSquareMeter * area;
        const double ageMass = (basaltMass + continentalMass + sedimentMass) * donorCell.lithosphereAgeSeconds;
        basaltDeltaKilograms[donor] -= basaltMass;
        basaltDeltaKilograms[receiver] += basaltMass;
        continentalDeltaKilograms[donor] -= continentalMass;
        continentalDeltaKilograms[receiver] += continentalMass;
        // All conservative tectonic continental advection sums identically to zero on uniform rigid-plate interiors
        // (exact spherical Stokes divergence) and captures exact convergent stacking on collision sutures.
        orogenicContinentalDeltaKilograms[donor] -= continentalMass;
        orogenicContinentalDeltaKilograms[receiver] += continentalMass;
        sedimentDeltaKilograms[donor] -= sedimentMass;
        sedimentDeltaKilograms[receiver] += sedimentMass;
        ageMassDeltaKilogramsSeconds[donor] -= ageMass;
        ageMassDeltaKilogramsSeconds[receiver] += ageMass;
        const double thermalAgeArea = donorCell.plateThermalAgeSeconds * area;
        plateThermalAgeAreaDeltaSquareMetersSeconds[donor] -= thermalAgeArea;
        plateThermalAgeAreaDeltaSquareMetersSeconds[receiver] += thermalAgeArea;
        plateThermalAreaDeltaSquareMeters[donor] -= area;
        plateThermalAreaDeltaSquareMeters[receiver] += area;
    };

    const auto applySubduction = [&](std::size_t edgeIndex, std::int8_t sideSign, std::uint32_t subductingCell,
                                     std::uint32_t overridingCell, double subductArea) {
        if (subductArea <= 0.0) {
            return;
        }
        const auto& subductingCellState = crustState.cells[subductingCell];
        const auto& overridingCellState = crustState.cells[overridingCell];
        const double basaltMass = subductingCellState.oceanicBasaltMassPerSquareMeter * subductArea;
        const double continentalMass = subductingCellState.continentalFelsicMassPerSquareMeter * subductArea;
        const double sedimentMass = subductingCellState.sedimentMassPerSquareMeter * subductArea;
        const double totalSubductedMass = basaltMass + continentalMass + sedimentMass;

        basaltDeltaKilograms[subductingCell] -= basaltMass;
        continentalDeltaKilograms[subductingCell] -= continentalMass;
        sedimentDeltaKilograms[subductingCell] -= sedimentMass;
        ageMassDeltaKilogramsSeconds[subductingCell] -= totalSubductedMass * subductingCellState.lithosphereAgeSeconds;
        plateThermalAgeAreaDeltaSquareMetersSeconds[subductingCell] -=
            subductingCellState.plateThermalAgeSeconds * subductArea;
        plateThermalAreaDeltaSquareMeters[subductingCell] -= subductArea;

        continentalDeltaKilograms[overridingCell] += continentalMass;
        ageMassDeltaKilogramsSeconds[overridingCell] += continentalMass * subductingCellState.lithosphereAgeSeconds;

        const double arcFelsicMass = subductionArcFelsicConversionFraction * basaltMass;
        continentalDeltaKilograms[overridingCell] += arcFelsicMass;
        arcAddedKilograms[overridingCell] += arcFelsicMass;
        subcycleRates.basaltToMantleRecycledDeltaKilograms += basaltMass;
        subcycleRates.mantleToContinentalDeltaKilograms += arcFelsicMass;
        availableMantleMassKilograms += basaltMass - arcFelsicMass;

        const double accretedSediment = subductionSedimentAccretionFraction * sedimentMass;
        const double recycledSediment = sedimentMass - accretedSediment;
        sedimentDeltaKilograms[overridingCell] += accretedSediment;
        ageMassDeltaKilogramsSeconds[overridingCell] += accretedSediment * subductingCellState.lithosphereAgeSeconds;
        subcycleRates.sedimentToMantleRecycledDeltaKilograms += recycledSediment;
        availableMantleMassKilograms += recycledSediment;

        const double overridingContinentalThickness = computeContinentalThicknessMeters(overridingCellState);
        if (overridingContinentalThickness > 0.0 && remainingErosionBudgetKilograms[overridingCell] > 0.0) {
            const double overridingArea = grid.cellAreasSquareMeters[overridingCell];
            const double requestedFraction =
                subductionTectonicErosionCoefficient *
                std::min(overridingContinentalThickness / continentalReferenceThicknessMeters, 2.0) *
                (subductArea / overridingArea);
            const double requestedErosion =
                overridingCellState.continentalFelsicMassPerSquareMeter * overridingArea * requestedFraction;
            const double erodedContinentalMass =
                std::min(remainingErosionBudgetKilograms[overridingCell], std::max(0.0, requestedErosion));
            remainingErosionBudgetKilograms[overridingCell] -= erodedContinentalMass;
            continentalDeltaKilograms[overridingCell] -= erodedContinentalMass;
            ageMassDeltaKilogramsSeconds[overridingCell] -=
                erodedContinentalMass * overridingCellState.lithosphereAgeSeconds;
            subcycleRates.continentalToMantleRecycledDeltaKilograms += erodedContinentalMass;
            availableMantleMassKilograms += erodedContinentalMass;
        }

        stepAccumulators.edgeSubductedBasaltKilograms[edgeIndex] += basaltMass;
        stepAccumulators.edgeArcFelsicKilograms[edgeIndex] += arcFelsicMass;
        if (stepAccumulators.edgeFluxPolarityMixed[edgeIndex] == 0U) {
            if (stepAccumulators.edgeFluxSubductingSide[edgeIndex] == 0) {
                stepAccumulators.edgeFluxSubductingSide[edgeIndex] = sideSign;
            } else if (stepAccumulators.edgeFluxSubductingSide[edgeIndex] != sideSign) {
                stepAccumulators.edgeFluxSubductingSide[edgeIndex] = 0;
                stepAccumulators.edgeFluxPolarityMixed[edgeIndex] = 1U;
            }
        }
    };

    const double gravityScale = surfaceGravityMetersPerSecondSquared / gravity::standardGravityMetersPerSecondSquared;

    // 1. Apply conservative advection, ridge decompression basalt creation, subduction, and lateral spreading.
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const std::uint32_t firstCell = edge.firstCellIndex;
        const std::uint32_t secondCell = edge.secondCellIndex;
        const CrustEdgeTransportPlan& plan = edgePlans[edgeIndex];

        applyTransfer(firstCell, secondCell, plan.firstToSecondArea * donorScales[firstCell]);
        applyTransfer(secondCell, firstCell, plan.secondToFirstArea * donorScales[secondCell]);
        applySubduction(edgeIndex, -1, firstCell, secondCell, plan.subductFirstArea * donorScales[firstCell]);
        applySubduction(edgeIndex, 1, secondCell, firstCell, plan.subductSecondArea * donorScales[secondCell]);

        const double ridgeColumnMass = oceanicBasaltDensityKilogramsPerCubicMeter * edgeRidgeThicknessMeters[edgeIndex];
        if (plan.newBasaltFirstArea > 0.0 && ridgeColumnMass > 0.0) {
            const double createdMass =
                std::min(std::max(0.0, availableMantleMassKilograms), ridgeColumnMass * plan.newBasaltFirstArea);
            basaltDeltaKilograms[firstCell] += createdMass;
            subcycleRates.mantleToBasaltDeltaKilograms += createdMass;
            availableMantleMassKilograms -= createdMass;
            plateThermalAreaDeltaSquareMeters[firstCell] += plan.newBasaltFirstArea;
        }
        if (plan.newBasaltSecondArea > 0.0 && ridgeColumnMass > 0.0) {
            const double createdMass =
                std::min(std::max(0.0, availableMantleMassKilograms), ridgeColumnMass * plan.newBasaltSecondArea);
            basaltDeltaKilograms[secondCell] += createdMass;
            subcycleRates.mantleToBasaltDeltaKilograms += createdMass;
            availableMantleMassKilograms -= createdMass;
            plateThermalAreaDeltaSquareMeters[secondCell] += plan.newBasaltSecondArea;
        }

        applyGravitationalEdgeSpreading(
            grid, edge, crustState, computeContinentalThicknessMeters(crustState.cells[firstCell]),
            computeContinentalThicknessMeters(crustState.cells[secondCell]), orogenicLateralSpreadingThresholdMeters,
            continentalFelsicDensityKilogramsPerCubicMeter, gravityScale, maximumEdgeLateralSpreadingExcessFraction,
            subcycleDeltaSeconds, continentalDeltaKilograms, &orogenicContinentalDeltaKilograms,
            ageMassDeltaKilogramsSeconds);
        applyGravitationalEdgeSpreading(
            grid, edge, crustState, computeBasaltThicknessMeters(crustState.cells[firstCell]),
            computeBasaltThicknessMeters(crustState.cells[secondCell]), maficPlateauLateralSpreadingThresholdMeters,
            oceanicBasaltDensityKilogramsPerCubicMeter, gravityScale, maximumEdgeLateralSpreadingExcessFraction,
            subcycleDeltaSeconds, basaltDeltaKilograms, nullptr, ageMassDeltaKilogramsSeconds);
    }

    // 2. Apply local per-cell volcanism, pressure-gated eclogite delamination, age integration, and derived metrics.
    return applyCrustLocalProcessesAndFinalize(
        grid, thermalCells, plateState,
        CrustTransportDeltas{
            .basaltDeltaKilograms = basaltDeltaKilograms,
            .continentalDeltaKilograms = continentalDeltaKilograms,
            .sedimentDeltaKilograms = sedimentDeltaKilograms,
            .ageMassDeltaKilogramsSeconds = ageMassDeltaKilogramsSeconds,
            .plateThermalAgeAreaDeltaSquareMetersSeconds = plateThermalAgeAreaDeltaSquareMetersSeconds,
            .plateThermalAreaDeltaSquareMeters = plateThermalAreaDeltaSquareMeters,
            .arcAddedKilograms = arcAddedKilograms,
            .orogenicContinentalDeltaKilograms = orogenicContinentalDeltaKilograms,
        },
        meanMantlePotentialTemperatureKelvin, surfaceGravityMetersPerSecondSquared, subcycleDeltaSeconds,
        elapsedEndSeconds, availableMantleMassKilograms, crustState, subcycleRates, stepAccumulators);
}

} // namespace derivean::simulation::crustEvolution
