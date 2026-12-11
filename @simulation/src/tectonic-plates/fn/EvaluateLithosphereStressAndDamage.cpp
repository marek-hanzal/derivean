#include "tectonic-plates/fn/EvaluateLithosphereStressAndDamage.hpp"

#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "tectonic-plates/constant/TectonicPlateConstants.hpp"
#include "tectonic-plates/fn/EvaluateCovariantStrainRate.hpp"
#include "tectonic-plates/fn/EvaluateLithosphereStrength.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::tectonicPlates {

bool evaluateLithosphereStressAndDamage(const sphere::VoronoiSphereGrid& grid,
                                        std::span<const secularThermal::SecularThermalCellState> thermalCells,
                                        double meanMantlePotentialTemperatureKelvin,
                                        double surfaceGravityMetersPerSecondSquared, bool enableTectonicPlates,
                                        double stepDeltaSeconds, TectonicPlatePlanetState& plateState) {
    const std::size_t cellCount = grid.totalCellCount;
    const std::size_t edgeCount = grid.edges.size();
    if (cellCount == 0U || thermalCells.size() != cellCount || !std::isfinite(meanMantlePotentialTemperatureKelvin) ||
        !std::isfinite(surfaceGravityMetersPerSecondSquared) || surfaceGravityMetersPerSecondSquared < 0.0 ||
        !std::isfinite(stepDeltaSeconds) || stepDeltaSeconds < 0.0 || !std::isfinite(grid.planetRadiusMeters) ||
        grid.planetRadiusMeters <= 0.0 || !std::isfinite(grid.totalSurfaceAreaSquareMeters) ||
        grid.totalSurfaceAreaSquareMeters <= 0.0) {
        return false;
    }

    for (const auto& thermal : thermalCells) {
        if (!std::isfinite(thermal.surfaceTemperatureKelvin) ||
            !std::isfinite(thermal.mantlePotentialTemperatureKelvin) || !std::isfinite(thermal.mantleMeltFraction) ||
            !std::isfinite(thermal.thermalLithosphereThicknessMeters) ||
            thermal.thermalLithosphereThicknessMeters < 0.0 ||
            !std::isfinite(thermal.mantleDynamicViscosityPascalSeconds) ||
            thermal.mantleDynamicViscosityPascalSeconds < 0.0 ||
            !std::isfinite(thermal.mantleHorizontalVelocityMetersPerSecond.coordinateX) ||
            !std::isfinite(thermal.mantleHorizontalVelocityMetersPerSecond.coordinateY) ||
            !std::isfinite(thermal.mantleHorizontalVelocityMetersPerSecond.coordinateZ) ||
            !std::isfinite(thermal.mantleUpwellingVelocityMetersPerSecond)) {
            return false;
        }
    }

    plateState.cells.resize(cellCount);
    plateState.edges.resize(edgeCount);

    if (!enableTectonicPlates) {
        for (auto& edgeState : plateState.edges) {
            edgeState = TectonicPlateEdgeState{};
        }
        for (auto& cellState : plateState.cells) {
            cellState = TectonicPlateCellState{};
        }
        plateState.meanLithosphereStressPascals = 0.0;
        plateState.maximumLithosphereStressPascals = 0.0;
        plateState.meanLithosphereDamage = 0.0;
        plateState.rupturedEdgeFraction = 0.0;
        return true;
    }

    const std::vector<double> cellSymmetricStrainRates =
        evaluateCellCovariantSymmetricStrainRatesPerSecond(grid, thermalCells);

    double activeSolidEdgeLengthMeters = 0.0;
    double rupturedEdgeLengthMeters = 0.0;

    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const auto& firstThermal = thermalCells[edge.firstCellIndex];
        const auto& secondThermal = thermalCells[edge.secondCellIndex];
        auto& edgeState = plateState.edges[edgeIndex];

        const double edgeLithosphereThicknessMeters =
            0.5 * (firstThermal.thermalLithosphereThicknessMeters + secondThermal.thermalLithosphereThicknessMeters);
        const double edgeSurfaceTemperatureKelvin =
            0.5 * (firstThermal.surfaceTemperatureKelvin + secondThermal.surfaceTemperatureKelvin);
        const double edgeMantleTemperatureKelvin =
            0.5 * (firstThermal.mantlePotentialTemperatureKelvin + secondThermal.mantlePotentialTemperatureKelvin);

        // Local mechanical coherence check (single-owner predicate shared with SegmentTectonicPlates):
        // columns with load-bearing solid thickness < 5 km carry zero integrated yield strength, membrane stress, or
        // brittle fault memory (liquefaction/melt-through physically erases cracks) and never inflate
        // rupturedEdgeFraction.
        if (!isLocallySolidLithosphereCell(firstThermal) || !isLocallySolidLithosphereCell(secondThermal)) {
            edgeState.stressPascals = 0.0;
            edgeState.yieldStrengthPascals = 0.0;
            edgeState.damage = 0.0;
            continue;
        }

        activeSolidEdgeLengthMeters += edge.edgeLengthMeters;

        // Covariant symmetric membrane strain rate vanishes identically under rigid-body rotation omega x r,
        // while capturing pure shear, stretching, and sharp normal convergence/divergence on the shared edge.
        const double cellAverageSymmetricStrainRate =
            0.5 * (cellSymmetricStrainRates[edge.firstCellIndex] + cellSymmetricStrainRates[edge.secondCellIndex]);
        const double edgeNormalChordStrainRate = computeEdgeChordNormalStrainRatePerSecond(
            grid, edgeIndex, firstThermal.mantleHorizontalVelocityMetersPerSecond,
            secondThermal.mantleHorizontalVelocityMetersPerSecond);
        const double horizontalSymmetricStrainRate =
            std::max(cellAverageSymmetricStrainRate, std::abs(edgeNormalChordStrainRate));
        const double meanUpwellingMetersPerSecond = 0.5 * (firstThermal.mantleUpwellingVelocityMetersPerSecond +
                                                           secondThermal.mantleUpwellingVelocityMetersPerSecond);
        const double verticalStrainRatePerSecond =
            meanUpwellingMetersPerSecond / secularThermal::upperMantleThicknessMeters;
        const double effectiveStrainRatePerSecond =
            std::hypot(horizontalSymmetricStrainRate, verticalStrainRatePerSecond);

        // Harmonic-mean viscosity (series-resistance averaging) ensures the softer asthenosphere controls shear stress.
        const double firstViscosity = firstThermal.mantleDynamicViscosityPascalSeconds;
        const double secondViscosity = secondThermal.mantleDynamicViscosityPascalSeconds;
        const double viscositySum = firstViscosity + secondViscosity;
        const double edgeMantleViscosityPascalSeconds =
            viscositySum > 0.0 ? (2.0 * firstViscosity * secondViscosity) / viscositySum : 0.0;
        const double effectiveShearThicknessMeters =
            std::max(edgeLithosphereThicknessMeters, minimumLithosphereShearCouplingThicknessMeters);
        const double viscousMembraneStressPascals =
            2.0 * edgeMantleViscosityPascalSeconds *
            (secularThermal::upperMantleThicknessMeters / effectiveShearThicknessMeters) * effectiveStrainRatePerSecond;

        const double thermalBuoyancyContrastKelvin =
            std::abs(edgeMantleTemperatureKelvin - meanMantlePotentialTemperatureKelvin);
        const double buoyancyStressPascals = 0.5 * lithosphereReferenceDensityKilogramsPerCubicMeter *
                                             surfaceGravityMetersPerSecondSquared *
                                             secularThermal::mantleThermalExpansivityPerKelvin *
                                             thermalBuoyancyContrastKelvin * edgeLithosphereThicknessMeters;

        const double totalStressPascals = viscousMembraneStressPascals + buoyancyStressPascals;
        if (!std::isfinite(totalStressPascals) || !std::isfinite(edgeState.damage)) {
            return false;
        }
        const double currentYieldStrengthPascals = computeIntegratedLithosphereYieldStrengthPascals(
            edgeSurfaceTemperatureKelvin, edgeMantleTemperatureKelvin, edgeLithosphereThicknessMeters,
            surfaceGravityMetersPerSecondSquared, edgeState.damage);
        const double nextDamage =
            advanceLithosphereEdgeDamage(edgeState.damage, totalStressPascals, currentYieldStrengthPascals,
                                         edgeMantleTemperatureKelvin, stepDeltaSeconds);
        const double nextYieldStrengthPascals = computeIntegratedLithosphereYieldStrengthPascals(
            edgeSurfaceTemperatureKelvin, edgeMantleTemperatureKelvin, edgeLithosphereThicknessMeters,
            surfaceGravityMetersPerSecondSquared, nextDamage);
        if (!std::isfinite(currentYieldStrengthPascals) || !std::isfinite(nextDamage) ||
            !std::isfinite(nextYieldStrengthPascals)) {
            return false;
        }

        edgeState.stressPascals = totalStressPascals;
        edgeState.damage = nextDamage;
        edgeState.yieldStrengthPascals = nextYieldStrengthPascals;
        if (nextDamage >= lithosphereRuptureDamageThreshold) {
            rupturedEdgeLengthMeters += edge.edgeLengthMeters;
        }
    }

    double stressAreaSum = 0.0;
    double damageAreaSum = 0.0;
    double maximumCellStressPascals = 0.0;

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const std::uint8_t sideCount = grid.cellPolygonVertexCounts[cellIndex];
        double incidentStressWeightedSum = 0.0;
        double incidentYieldWeightedSum = 0.0;
        double incidentDamageWeightedSum = 0.0;
        double incidentEdgeLengthSum = 0.0;
        for (std::uint8_t slot = 0U; slot < sideCount; ++slot) {
            const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
            const double edgeLength = grid.edges[edgeIndex].edgeLengthMeters;
            const auto& edgeState = plateState.edges[edgeIndex];
            incidentStressWeightedSum += edgeState.stressPascals * edgeLength;
            incidentYieldWeightedSum += edgeState.yieldStrengthPascals * edgeLength;
            incidentDamageWeightedSum += edgeState.damage * edgeLength;
            incidentEdgeLengthSum += edgeLength;
        }
        auto& cellState = plateState.cells[cellIndex];
        const double inversePerimeter = incidentEdgeLengthSum > 0.0 ? 1.0 / incidentEdgeLengthSum : 0.0;
        cellState.lithosphereStressPascals = incidentStressWeightedSum * inversePerimeter;
        cellState.lithosphereYieldStrengthPascals = incidentYieldWeightedSum * inversePerimeter;
        const double rawCellDamage = incidentDamageWeightedSum * inversePerimeter;
        if (!std::isfinite(cellState.lithosphereStressPascals) ||
            !std::isfinite(cellState.lithosphereYieldStrengthPascals) || !std::isfinite(rawCellDamage)) {
            return false;
        }
        cellState.lithosphereDamage = std::clamp(rawCellDamage, 0.0, 1.0);

        const double area = grid.cellAreasSquareMeters[cellIndex];
        stressAreaSum += cellState.lithosphereStressPascals * area;
        damageAreaSum += cellState.lithosphereDamage * area;
        maximumCellStressPascals = std::max(maximumCellStressPascals, cellState.lithosphereStressPascals);
    }

    const double inverseTotalArea = 1.0 / grid.totalSurfaceAreaSquareMeters;
    plateState.meanLithosphereStressPascals = stressAreaSum * inverseTotalArea;
    plateState.maximumLithosphereStressPascals = maximumCellStressPascals;
    plateState.meanLithosphereDamage = damageAreaSum * inverseTotalArea;
    plateState.rupturedEdgeFraction =
        activeSolidEdgeLengthMeters > 0.0 ? rupturedEdgeLengthMeters / activeSolidEdgeLengthMeters : 0.0;
    return std::isfinite(plateState.meanLithosphereStressPascals) &&
           std::isfinite(plateState.maximumLithosphereStressPascals) &&
           std::isfinite(plateState.meanLithosphereDamage) && std::isfinite(plateState.rupturedEdgeFraction);
}

} // namespace derivean::simulation::tectonicPlates
