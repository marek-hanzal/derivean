#include "crust-evolution/fn/EvaluateCrustBoundaries.hpp"

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/fn/EvaluateCrustBuoyancyAndMelting.hpp"
#include "crust-evolution/fn/EvaluateCrustGravitationalPotential.hpp"
#include "crust-evolution/fn/EvaluateCrustThermalProperties.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::crustEvolution {

void fillPlateEdgeCrustForcings(const sphere::VoronoiSphereGrid& grid,
                                const tectonicPlates::TectonicPlatePlanetState& plateState,
                                const CrustPlanetState& crustState, bool enableCrustEvolution,
                                std::vector<tectonicPlates::PlateEdgeCrustForcing>& edgeForcings) {
    if (!enableCrustEvolution || crustState.edges.empty() || crustState.edges.size() != grid.edges.size() ||
        crustState.cells.size() != grid.totalCellCount || plateState.cells.size() != grid.totalCellCount) {
        edgeForcings.clear();
        return;
    }
    edgeForcings.resize(crustState.edges.size());
    for (std::size_t edgeIndex = 0U; edgeIndex < crustState.edges.size(); ++edgeIndex) {
        const auto& gridEdge = grid.edges[edgeIndex];
        const auto& edgeState = crustState.edges[edgeIndex];
        double resistanceMultiplier = 1.0;
        if (edgeState.boundaryRole == CrustBoundaryRole::ContinentalCollision) {
            const double maximumThickness = std::max(crustState.cells[gridEdge.firstCellIndex].crustThicknessMeters,
                                                     crustState.cells[gridEdge.secondCellIndex].crustThicknessMeters);
            const double excessAboveBraking =
                std::max(0.0, maximumThickness - overthickenedCollisionResistanceThicknessMeters);
            resistanceMultiplier =
                std::clamp(continentalCollisionResistanceMultiplier *
                               (1.0 + excessAboveBraking / overthickenedCollisionResistanceScaleMeters),
                           continentalCollisionResistanceMultiplier, maximumContinentalCollisionResistanceMultiplier);
        }
        edgeForcings[edgeIndex] = tectonicPlates::PlateEdgeCrustForcing{
            .expectedFirstPlateIdentifier = plateState.cells[gridEdge.firstCellIndex].plateIdentifier,
            .expectedSecondPlateIdentifier = plateState.cells[gridEdge.secondCellIndex].plateIdentifier,
            .subductingSide = edgeState.subductingSide,
            .slabPullForcePerMeterNewtons = edgeState.slabPullForcePerMeterNewtons,
            .marginResistanceMultiplier = resistanceMultiplier,
        };
    }
}

void fillPlateCrustGravitationalPotentials(const sphere::VoronoiSphereGrid& grid,
                                           std::span<const secularThermal::SecularThermalCellState> thermalCells,
                                           const CrustPlanetState& crustState,
                                           double surfaceGravityMetersPerSecondSquared, bool enableCrustEvolution,
                                           std::vector<double>& cellGravitationalPotentialsOut) {
    const std::size_t cellCount = grid.totalCellCount;
    if (!enableCrustEvolution || cellCount == 0U || thermalCells.size() != cellCount ||
        crustState.cells.size() != cellCount || !std::isfinite(surfaceGravityMetersPerSecondSquared) ||
        surfaceGravityMetersPerSecondSquared < 0.0) {
        cellGravitationalPotentialsOut.clear();
        return;
    }
    cellGravitationalPotentialsOut.resize(cellCount);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& thermal = thermalCells[cellIndex];
        cellGravitationalPotentialsOut[cellIndex] = computeAiryCompensatedGravitationalPotentialNewtonsPerMeter(
            crustState.cells[cellIndex], thermal.mantlePotentialTemperatureKelvin, thermal.surfaceTemperatureKelvin,
            thermal.thermalLithosphereThicknessMeters, surfaceGravityMetersPerSecondSquared);
    }
}

void evaluateCrustBoundaryRolesAndSlabPull(const sphere::VoronoiSphereGrid& grid,
                                           std::span<const secularThermal::SecularThermalCellState> thermalCells,
                                           const tectonicPlates::TectonicPlatePlanetState& plateState,
                                           double surfaceGravityMetersPerSecondSquared, bool enableCrustEvolution,
                                           CrustPlanetState& crustState,
                                           const std::vector<std::uint32_t>* activeBoundaryEdgeIndices) noexcept {
    crustState.totalOceanicRidgeLengthMeters = 0.0;
    crustState.totalContinentalRiftLengthMeters = 0.0;
    crustState.totalSubductionLengthMeters = 0.0;
    crustState.totalCollisionLengthMeters = 0.0;
    crustState.meanSlabPullForcePerMeterNewtons = 0.0;

    if (crustState.cells.size() != grid.totalCellCount || crustState.edges.size() != grid.edges.size() ||
        thermalCells.size() != grid.totalCellCount || plateState.edges.size() != grid.edges.size()) {
        return;
    }
    if (!enableCrustEvolution) {
        for (auto& edgeState : crustState.edges) {
            edgeState = {};
        }
        return;
    }

    double slabPullWeightedSum = 0.0;
    const std::size_t iterationCount =
        activeBoundaryEdgeIndices != nullptr ? activeBoundaryEdgeIndices->size() : grid.edges.size();
    for (std::size_t iterationIndex = 0U; iterationIndex < iterationCount; ++iterationIndex) {
        const std::size_t edgeIndex =
            activeBoundaryEdgeIndices != nullptr ? (*activeBoundaryEdgeIndices)[iterationIndex] : iterationIndex;
        const auto& gridEdge = grid.edges[edgeIndex];
        const auto& plateEdge = plateState.edges[edgeIndex];
        auto& crustEdge = crustState.edges[edgeIndex];
        if (plateEdge.boundaryKind == tectonicPlates::PlateBoundaryKind::Interior) {
            crustEdge.boundaryRole = CrustBoundaryRole::Interior;
            crustEdge.subductingSide = 0;
            crustEdge.ridgeCrustProductionMeters = 0.0;
            crustEdge.slabPullForcePerMeterNewtons = 0.0;
            continue;
        }

        const std::uint32_t firstCell = gridEdge.firstCellIndex;
        const std::uint32_t secondCell = gridEdge.secondCellIndex;
        const double firstIncomingBuoyancy = computeIncomingColumnSubductionBuoyancyKilogramsPerSquareMeter(
            crustState.cells[firstCell], thermalCells[firstCell].mantlePotentialTemperatureKelvin,
            thermalCells[firstCell].surfaceTemperatureKelvin, surfaceGravityMetersPerSecondSquared);
        const double secondIncomingBuoyancy = computeIncomingColumnSubductionBuoyancyKilogramsPerSquareMeter(
            crustState.cells[secondCell], thermalCells[secondCell].mantlePotentialTemperatureKelvin,
            thermalCells[secondCell].surfaceTemperatureKelvin, surfaceGravityMetersPerSecondSquared);

        const auto classified = classifyCrustBoundary(
            plateEdge.boundaryKind, crustState.cells[firstCell], crustState.cells[secondCell], firstIncomingBuoyancy,
            secondIncomingBuoyancy, surfaceGravityMetersPerSecondSquared, firstCell, secondCell);
        crustEdge.boundaryRole = classified.role;
        crustEdge.subductingSide = classified.subductingSide;
        crustEdge.ridgeCrustProductionMeters = 0.0;
        crustEdge.slabPullForcePerMeterNewtons = 0.0;

        if (classified.role == CrustBoundaryRole::DivergentRidge) {
            crustState.totalOceanicRidgeLengthMeters += gridEdge.edgeLengthMeters;
            const double edgePotentialTemperature = 0.5 * (thermalCells[firstCell].mantlePotentialTemperatureKelvin +
                                                           thermalCells[secondCell].mantlePotentialTemperatureKelvin);
            crustEdge.ridgeCrustProductionMeters =
                computeRidgeDecompressionCrustThicknessMeters(edgePotentialTemperature);
        } else if (classified.role == CrustBoundaryRole::ContinentalRift) {
            crustState.totalContinentalRiftLengthMeters += gridEdge.edgeLengthMeters;
            const double edgePotentialTemperature = 0.5 * (thermalCells[firstCell].mantlePotentialTemperatureKelvin +
                                                           thermalCells[secondCell].mantlePotentialTemperatureKelvin);
            crustEdge.ridgeCrustProductionMeters =
                computeRidgeDecompressionCrustThicknessMeters(edgePotentialTemperature);
        } else if (classified.role == CrustBoundaryRole::TransformFault) {
            // Transtensional leaky transform segments can open pull-apart basaltic basins from ambient mantle.
            const double edgePotentialTemperature = 0.5 * (thermalCells[firstCell].mantlePotentialTemperatureKelvin +
                                                           thermalCells[secondCell].mantlePotentialTemperatureKelvin);
            crustEdge.ridgeCrustProductionMeters =
                computeRidgeDecompressionCrustThicknessMeters(edgePotentialTemperature);
        } else if (classified.role == CrustBoundaryRole::OceanicSubduction) {
            crustState.totalSubductionLengthMeters += gridEdge.edgeLengthMeters;
            const std::uint32_t subductingCell = classified.subductingSide < 0 ? firstCell : secondCell;
            const double subductedSlabBuoyancy = computeSubductedSlabBuoyancyKilogramsPerSquareMeter(
                crustState.cells[subductingCell], thermalCells[subductingCell].mantlePotentialTemperatureKelvin,
                thermalCells[subductingCell].surfaceTemperatureKelvin);
            crustEdge.slabPullForcePerMeterNewtons =
                computeSlabPullForcePerMeterNewtons(subductedSlabBuoyancy, surfaceGravityMetersPerSecondSquared);
            slabPullWeightedSum += crustEdge.slabPullForcePerMeterNewtons * gridEdge.edgeLengthMeters;
        } else if (classified.role == CrustBoundaryRole::ContinentalCollision) {
            crustState.totalCollisionLengthMeters += gridEdge.edgeLengthMeters;
        }
    }

    if (crustState.totalSubductionLengthMeters > 0.0) {
        crustState.meanSlabPullForcePerMeterNewtons = slabPullWeightedSum / crustState.totalSubductionLengthMeters;
    }
}

void summarizeCrustPlanetState(const sphere::VoronoiSphereGrid& grid, double elapsedEndSeconds,
                               CrustPlanetState& crustState) noexcept {
    if (grid.totalCellCount == 0U || !std::isfinite(grid.totalSurfaceAreaSquareMeters) ||
        grid.totalSurfaceAreaSquareMeters <= 0.0 || crustState.cells.size() != grid.totalCellCount) {
        crustState.massLedger.totalOceanicBasaltMassKilograms = 0.0;
        crustState.massLedger.totalContinentalFelsicMassKilograms = 0.0;
        crustState.massLedger.totalSedimentMassKilograms = 0.0;
        crustState.continentalAreaFraction = 0.0;
        crustState.meanCrustThicknessMeters = 0.0;
        crustState.meanOceanicCrustThicknessMeters = 0.0;
        crustState.meanContinentalCrustThicknessMeters = 0.0;
        crustState.maximumCrustThicknessMeters = 0.0;
        crustState.meanOceanicCrustAgeYears = 0.0;
        crustState.maximumOceanicCrustAgeYears = 0.0;
        crustState.meanContinentalCrustAgeYears = 0.0;
        return;
    }
    const std::size_t cellCount = grid.totalCellCount;
    const double inverseTotalArea = 1.0 / grid.totalSurfaceAreaSquareMeters;

    double totalBasaltMass = 0.0;
    double totalContinentalMass = 0.0;
    double totalSedimentMass = 0.0;
    double weightedThicknessSum = 0.0;
    double oceanicArea = 0.0;
    double oceanicThicknessAreaSum = 0.0;
    double oceanicAgeAreaSum = 0.0;
    double maximumOceanicAgeSeconds = 0.0;
    double continentalArea = 0.0;
    double continentalThicknessAreaSum = 0.0;
    double continentalAgeAreaSum = 0.0;
    double maximumThickness = 0.0;

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& cell = crustState.cells[cellIndex];
        const double area = grid.cellAreasSquareMeters[cellIndex];
        totalBasaltMass += cell.oceanicBasaltMassPerSquareMeter * area;
        totalContinentalMass += cell.continentalFelsicMassPerSquareMeter * area;
        totalSedimentMass += cell.sedimentMassPerSquareMeter * area;
        weightedThicknessSum += cell.crustThicknessMeters * area;
        maximumThickness = std::max(maximumThickness, cell.crustThicknessMeters);

        if (isContinentalCrustCell(cell)) {
            continentalArea += area;
            continentalThicknessAreaSum += cell.crustThicknessMeters * area;
            continentalAgeAreaSum += cell.lithosphereAgeSeconds * area;
        } else if (std::isfinite(cell.crustThicknessMeters) && cell.crustThicknessMeters >= 1.0) {
            oceanicArea += area;
            oceanicThicknessAreaSum += cell.crustThicknessMeters * area;
            oceanicAgeAreaSum += cell.lithosphereAgeSeconds * area;
            maximumOceanicAgeSeconds = std::max(maximumOceanicAgeSeconds, cell.lithosphereAgeSeconds);
        }
    }

    crustState.massLedger.totalOceanicBasaltMassKilograms = totalBasaltMass;
    crustState.massLedger.totalContinentalFelsicMassKilograms = totalContinentalMass;
    crustState.massLedger.totalSedimentMassKilograms = totalSedimentMass;

    crustState.continentalAreaFraction = continentalArea * inverseTotalArea;
    crustState.meanCrustThicknessMeters = weightedThicknessSum * inverseTotalArea;
    crustState.meanOceanicCrustThicknessMeters = oceanicArea > 0.0 ? (oceanicThicknessAreaSum / oceanicArea) : 0.0;
    crustState.meanContinentalCrustThicknessMeters =
        continentalArea > 0.0 ? (continentalThicknessAreaSum / continentalArea) : 0.0;
    crustState.maximumCrustThicknessMeters = maximumThickness;
    crustState.meanOceanicCrustAgeYears =
        oceanicArea > 0.0 ? (oceanicAgeAreaSum / oceanicArea) / chronology::secondsPerJulianYear : 0.0;
    crustState.maximumOceanicCrustAgeYears = maximumOceanicAgeSeconds / chronology::secondsPerJulianYear;
    crustState.meanContinentalCrustAgeYears =
        continentalArea > 0.0 ? (continentalAgeAreaSum / continentalArea) / chronology::secondsPerJulianYear : 0.0;

    if (crustState.continentalAreaFraction >= continentalOnsetMinimumAreaFraction &&
        !crustState.continentalCrustOnsetAgeYears.has_value() && std::isfinite(elapsedEndSeconds)) {
        crustState.continentalCrustOnsetAgeYears = elapsedEndSeconds / chronology::secondsPerJulianYear;
    }
}

} // namespace derivean::simulation::crustEvolution
