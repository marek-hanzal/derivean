#include "crustal-tectonics/fn/BuildCrustalEdgeTransport.hpp"

#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialTotals.hpp"

#include <algorithm>
#include <cmath>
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
        const double edgeVelocity = upperMantleEdgeVelocitiesMetersPerSecond[edgeIndex];
        const double unloadedBasalFlux = solidFactor * lateralArea * edgeVelocity;

        const double firstThickness =
            fields.outerRadiusMeters[firstSurfaceCell] - fields.innerRadiusMeters[firstSurfaceCell];
        const double secondThickness =
            fields.outerRadiusMeters[secondSurfaceCell] - fields.innerRadiusMeters[secondSurfaceCell];
        const double meanThickness = 0.5 * (firstThickness + secondThickness);
        const double meanDensity = 0.5 * (states[firstSurfaceCell].densityKilogramsPerCubicMeter +
                                          states[secondSurfaceCell].densityKilogramsPerCubicMeter);
        const double surfaceGravity = gravitationalConstant * totalPlanetMass / std::max(meanRadius * meanRadius, 1.0);

        // Grid-independent gravitational potential energy yield threshold (Artyushkov 1973; Rey, Vanderhaeghe &
        // Teyssier 2001): internal horizontal deviatoric stress is sigma_topo = rho * g * |delta_h|.
        // - Below yield (sigma_topo <= sigma_y): rigid mountain or rift with exact 0.0 spreading at all resolutions.
        // - Above yield (sigma_topo > sigma_y): excess horizontal pressure gradient (sigma_topo - sigma_y) / L drives
        //   Poiseuille lower-crustal channel collapse (Bird 1991) at the lesser of surface lithospheric creep
        //   viscosity and active visco-plastic yield viscosity sigma_y / (2 * collapseStrainRate).
        const double firstSurfaceViscosity = cellCreepingViscositiesPascalSeconds[firstSurfaceCell];
        const double secondSurfaceViscosity = cellCreepingViscositiesPascalSeconds[secondSurfaceCell];
        const double lithosphericCreepViscosity =
            (firstSurfaceViscosity + secondSurfaceViscosity > 0.0)
                ? ((2.0 * firstSurfaceViscosity * secondSurfaceViscosity) /
                   (firstSurfaceViscosity + secondSurfaceViscosity))
                : configuration.convectionConfiguration.maximumCreepingViscosityPascalSeconds;
        const double edgeConvergenceStrainRate = std::abs(edgeVelocity) / centerDistance;
        const double collapseStrainRate = std::max(1.0e-14, edgeConvergenceStrainRate);
        const double yieldedChannelViscosity =
            meanYieldStress > 0.0 ? (meanYieldStress / (2.0 * collapseStrainRate)) : lithosphericCreepViscosity;
        const double collapseViscosity = std::min(lithosphericCreepViscosity, yieldedChannelViscosity);
        const double gravityStressFactor = meanDensity * surfaceGravity;
        const double spreadingMobility =
            solidFactor * lateralArea * (meanThickness * meanThickness) /
            std::max(configuration.flexuralSpreadingLubricationFactor * collapseViscosity * centerDistance, 1.0);

        const double radiusDifference =
            fields.surfaceRadiusMeters[firstColumn] - fields.surfaceRadiusMeters[secondColumn];
        const double initialTopographicStress = gravityStressFactor * std::abs(radiusDifference);
        const bool pushingUphill =
            (unloadedBasalFlux > 0.0 && radiusDifference < 0.0) || (unloadedBasalFlux < 0.0 && radiusDifference > 0.0);
        const double initialBasalResistance =
            pushingUphill ? (meanYieldStress + initialTopographicStress) : meanYieldStress;
        if ((unloadedBasalFlux != 0.0 && meanUnconstrainedStress > initialBasalResistance) ||
            (spreadingMobility > 0.0 && initialTopographicStress > meanYieldStress)) {
            network.hasAnyDrivingFlux = true;
        }

        network.edges.push_back(CrustalTransportEdge{
            .firstColumn = firstColumn,
            .secondColumn = secondColumn,
            .unloadedBasalFluxCubicMetersPerSecond = unloadedBasalFlux,
            .edgeDrivingStressPascals = meanUnconstrainedStress,
            .surfaceGravityStressFactorPascalsPerMeter = gravityStressFactor,
            .edgeYieldStressPascals = meanYieldStress,
            .spreadingMobilityCubicMetersPerPascalSecond = spreadingMobility,
        });
    }

    return network;
}

double computeNetCrustalEdgeFluxCubicMetersPerSecond(const CrustalTransportEdge& edge,
                                                     double radiusDifferenceMeters) noexcept {
    const double topographicStress = edge.surfaceGravityStressFactorPascalsPerMeter * std::abs(radiusDifferenceMeters);
    const bool pushingUphill = (edge.unloadedBasalFluxCubicMetersPerSecond > 0.0 && radiusDifferenceMeters < 0.0) ||
                               (edge.unloadedBasalFluxCubicMetersPerSecond < 0.0 && radiusDifferenceMeters > 0.0);
    const double basalResistance =
        pushingUphill ? (edge.edgeYieldStressPascals + topographicStress) : edge.edgeYieldStressPascals;
    const double basalPlasticFactor =
        (edge.edgeDrivingStressPascals > basalResistance && edge.edgeDrivingStressPascals > 0.0)
            ? (1.0 - basalResistance / edge.edgeDrivingStressPascals)
            : 0.0;
    const double basalFlux = basalPlasticFactor * edge.unloadedBasalFluxCubicMetersPerSecond;

    const double excessTopographicStress = std::max(0.0, topographicStress - edge.edgeYieldStressPascals);
    double spreadingFlux = 0.0;
    if (excessTopographicStress > 0.0 && edge.spreadingMobilityCubicMetersPerPascalSecond > 0.0) {
        const double directionSign = radiusDifferenceMeters >= 0.0 ? 1.0 : -1.0;
        spreadingFlux = directionSign * edge.spreadingMobilityCubicMetersPerPascalSecond * excessTopographicStress;
    }
    return basalFlux + spreadingFlux;
}

void transferSurfaceSpeciesPair(world::MaterialFields& workingFields, std::span<const double> snapshotMasses,
                                std::uint32_t donorCell, std::uint32_t receiverCell, double donorFraction,
                                double& donorTotalMassOut, double& transferredMassOut) noexcept {
    const std::size_t donorBegin = workingFields.componentOffsets[donorCell];
    const std::size_t donorEnd = workingFields.componentOffsets[donorCell + 1U];
    const std::size_t receiverBegin = workingFields.componentOffsets[receiverCell];
    const std::size_t receiverEnd = workingFields.componentOffsets[receiverCell + 1U];
    donorTotalMassOut = 0.0;
    transferredMassOut = 0.0;
    for (std::size_t donorSlot = donorBegin; donorSlot < donorEnd; ++donorSlot) {
        const double sourceMass = snapshotMasses[donorSlot];
        donorTotalMassOut += sourceMass;
        const double deltaMass = donorFraction * sourceMass;
        if (!(deltaMass > 0.0)) {
            continue;
        }
        const std::uint32_t componentKey = workingFields.components[donorSlot].component;
        for (std::size_t receiverSlot = receiverBegin; receiverSlot < receiverEnd; ++receiverSlot) {
            if (workingFields.components[receiverSlot].component == componentKey) {
                workingFields.components[donorSlot].kilograms -= deltaMass;
                workingFields.components[receiverSlot].kilograms += deltaMass;
                transferredMassOut += deltaMass;
                break;
            }
        }
    }
}

} // namespace derivean::simulation::crustalTectonics
