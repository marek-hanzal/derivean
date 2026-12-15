#include "crustal-tectonics/fn/BuildCrustalEdgeTransport.hpp"

#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialTotals.hpp"

#include <algorithm>
#include <cstddef>

namespace derivean::simulation::crustalTectonics {

CrustalTransportNetwork buildCrustalTransportNetwork(const world::MaterialFields& fields,
                                                     std::span<const thermodynamics::ThermodynamicState> states,
                                                     std::span<const double> upperMantleEdgeVelocitiesMetersPerSecond,
                                                     std::span<const double> cellCreepingViscositiesPascalSeconds,
                                                     const LithosphericStressField& stressField,
                                                     const CrustalTectonicsConfiguration& configuration) {
    const auto& grid = *fields.grid;
    const std::uint32_t radialLayerCount = fields.radialLayerCount;
    const std::uint32_t upperMantleLayer = radialLayerCount >= 2U ? (radialLayerCount - 2U) : 0U;
    const double totalPlanetMass = world::componentMassKilograms(fields.components);
    constexpr double gravitationalConstant = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;

    CrustalTransportNetwork network{};
    network.edges.reserve(grid.edges.size());

    for (std::size_t edgeIndex = 0U; edgeIndex < grid.edges.size(); ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const std::uint32_t firstColumn = edge.firstCellIndex;
        const std::uint32_t secondColumn = edge.secondCellIndex;
        const std::uint32_t firstSurfaceCell = world::surfaceCellIndex(firstColumn, radialLayerCount);
        const std::uint32_t secondSurfaceCell = world::surfaceCellIndex(secondColumn, radialLayerCount);

        const double lateralArea = world::lateralFaceAreaSquareMeters(
            edge.edgeArcRadians, fields.innerRadiusMeters[firstSurfaceCell], fields.outerRadiusMeters[firstSurfaceCell],
            fields.innerRadiusMeters[secondSurfaceCell], fields.outerRadiusMeters[secondSurfaceCell]);
        if (!(lateralArea > 0.0)) {
            continue;
        }
        const double meanRadius =
            0.5 * (fields.surfaceRadiusMeters[firstColumn] + fields.surfaceRadiusMeters[secondColumn]);
        const double centerDistance = meanRadius * edge.centerArcRadians;
        if (!(centerDistance > 0.0)) {
            continue;
        }

        const double solidFactor = 1.0 - 0.5 * (stressField.surfaceFluidMobilityFactors[firstColumn] +
                                                stressField.surfaceFluidMobilityFactors[secondColumn]);
        const double meanUnconstrainedStress = 0.5 * (stressField.unconstrainedViscousStressPascals[firstColumn] +
                                                      stressField.unconstrainedViscousStressPascals[secondColumn]);
        const double meanYieldStress = 0.5 * (stressField.columns[firstColumn].yieldStressPascals +
                                              stressField.columns[secondColumn].yieldStressPascals);
        const double yieldCoupling = (meanUnconstrainedStress + meanYieldStress > 0.0)
                                         ? (meanUnconstrainedStress / (meanUnconstrainedStress + meanYieldStress))
                                         : 0.0;
        const double firstThickness =
            fields.outerRadiusMeters[firstSurfaceCell] - fields.innerRadiusMeters[firstSurfaceCell];
        const double secondThickness =
            fields.outerRadiusMeters[secondSurfaceCell] - fields.innerRadiusMeters[secondSurfaceCell];
        const double meanThickness = 0.5 * (firstThickness + secondThickness);
        const double deformableThickness = std::min(meanThickness, defaultDeformableCrustThicknessMeters);
        const double effectiveCrustArea =
            meanThickness > 0.0 ? (lateralArea * (deformableThickness / meanThickness)) : 0.0;
        const double tectonicVelocity = configuration.basalCrustalCouplingEfficiency * solidFactor * yieldCoupling *
                                        upperMantleEdgeVelocitiesMetersPerSecond[edgeIndex];
        const double basalFlux = effectiveCrustArea * tectonicVelocity;
        const double meanDensity = 0.5 * (states[firstSurfaceCell].densityKilogramsPerCubicMeter +
                                          states[secondSurfaceCell].densityKilogramsPerCubicMeter);
        const double surfaceGravity = gravitationalConstant * totalPlanetMass / std::max(meanRadius * meanRadius, 1.0);

        const std::uint32_t firstMantleCell = world::columnCellIndex(firstColumn, upperMantleLayer, radialLayerCount);
        const std::uint32_t secondMantleCell = world::columnCellIndex(secondColumn, upperMantleLayer, radialLayerCount);
        const double firstViscosity = cellCreepingViscositiesPascalSeconds[firstMantleCell];
        const double secondViscosity = cellCreepingViscositiesPascalSeconds[secondMantleCell];
        const double flexuralViscosity =
            (firstViscosity + secondViscosity > 0.0)
                ? ((2.0 * firstViscosity * secondViscosity) / (firstViscosity + secondViscosity))
                : configuration.convectionConfiguration.maximumCreepingViscosityPascalSeconds;
        // Poiseuille crustal channel gravitational spreading: q = -(rho * g * H_crust^3 / (12 * eta)) * grad(h).
        const double flexuralVelocityPerSlope =
            solidFactor * (meanDensity * surfaceGravity * deformableThickness * deformableThickness) /
            std::max(configuration.flexuralSpreadingLubricationFactor * flexuralViscosity, 1.0);
        const double flexuralConductance = effectiveCrustArea * (flexuralVelocityPerSlope / centerDistance);

        if (basalFlux != 0.0 || (flexuralConductance > 0.0 &&
                                 fields.surfaceRadiusMeters[firstColumn] != fields.surfaceRadiusMeters[secondColumn])) {
            network.hasAnyDrivingFlux = true;
        }

        network.edges.push_back(CrustalTransportEdge{
            .firstColumn = firstColumn,
            .secondColumn = secondColumn,
            .basalAdvectionFluxCubicMetersPerSecond = basalFlux,
            .flexuralConductanceSquareMetersPerSecond = flexuralConductance,
        });
    }

    return network;
}

} // namespace derivean::simulation::crustalTectonics
