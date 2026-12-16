#include "mantle-convection/fn/AdvectConvectionField.hpp"

#include "mantle-convection/fn/ConvectionSpeciesInventory.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <format>
#include <vector>

namespace derivean::simulation::mantleConvection {
namespace {

[[nodiscard]] std::vector<double> computeShellMeanSpecificEnergies(std::span<const double> cellMassesKilograms,
                                                                   std::span<const double> cellEnergiesJoules,
                                                                   std::uint32_t columnCount,
                                                                   std::uint32_t radialLayerCount) {
    std::vector<double> shellMeans(radialLayerCount, 0.0);
    for (std::uint32_t layerIndex = 0U; layerIndex < radialLayerCount; ++layerIndex) {
        world::CompensatedSum energySum{};
        world::CompensatedSum massSum{};
        for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
            const std::uint32_t cellIndex = world::columnCellIndex(columnIndex, layerIndex, radialLayerCount);
            world::accumulate(energySum, cellEnergiesJoules[cellIndex]);
            world::accumulate(massSum, cellMassesKilograms[cellIndex]);
        }
        const double totalMass = world::combined(massSum);
        shellMeans[layerIndex] = totalMass > 0.0 ? (world::combined(energySum) / totalMass) : 0.0;
    }
    return shellMeans;
}

} // namespace

std::expected<ConvectionAdvectionSummary, std::string> advectConvectionField(
    world::MaterialFields& fields, const ConvectionNetwork& network, double durationSeconds,
    const MantleConvectionConfiguration& configuration, std::stop_token cancellation) {
    const std::size_t totalCells = world::cellCount(fields);
    const std::uint32_t columnCount = fields.grid->totalCellCount;
    const std::uint32_t radialLayerCount = fields.radialLayerCount;

    std::vector<double> cellOutflowMassRate(totalCells, 0.0);
    for (const auto& face : network.faces) {
        const double massFlux = face.projectedMassFluxKilogramsPerSecond;
        if (massFlux > 0.0) {
            cellOutflowMassRate[face.firstCellIndex] += massFlux;
        } else if (massFlux < 0.0) {
            cellOutflowMassRate[face.secondCellIndex] += -massFlux;
        }
    }

    ConvectionSpeciesInventory inventory = unpackConvectionSpeciesInventory(fields, totalCells);
    const std::size_t speciesCount = inventory.componentKeys.size();
    double maximumCellOutflowRate = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        double cellMass = 0.0;
        const std::size_t offset = cellIndex * speciesCount;
        for (std::size_t speciesIndex = 0U; speciesIndex < speciesCount; ++speciesIndex) {
            cellMass += inventory.cellSpeciesMassesKilograms[offset + speciesIndex];
        }
        if (cellMass > 0.0) {
            maximumCellOutflowRate = std::max(maximumCellOutflowRate, cellOutflowMassRate[cellIndex] / cellMass);
        }
    }
    if (!(maximumCellOutflowRate > 0.0) || !std::isfinite(maximumCellOutflowRate)) {
        return ConvectionAdvectionSummary{
            .columnConvectiveHeatFluxWattsPerSquareMeter = std::vector<double>(columnCount, 0.0),
        };
    }

    const double rawSubsteps =
        std::ceil((maximumCellOutflowRate * durationSeconds) / configuration.targetAdvectionCourantNumber);
    const std::uint32_t substepCount = static_cast<std::uint32_t>(std::clamp(
        rawSubsteps, 1.0, static_cast<double>(std::max<std::uint32_t>(1U, configuration.maximumAdvectionSubsteps))));
    const double substepDurationSeconds = durationSeconds / static_cast<double>(substepCount);
    const double courantCap = configuration.maximumAdvectionCourantNumber;

    // Apply one global divergence-preserving Courant scale factor so div(gamma * rho * v) == 0 holds identically
    // across all cells, keeping every cell's total mass strictly invariant during stratified mantle overturn.
    const double maximumSubstepCourant = maximumCellOutflowRate * substepDurationSeconds;
    const double globalCourantScale = (maximumSubstepCourant > courantCap) ? (courantCap / maximumSubstepCourant) : 1.0;

    // Over coarse outer steps exceeding one convective overturn (totalCourant >> 1), a frozen t=0 buoyancy field
    // would otherwise pump perpetual-motion viscous heating across hundreds of overturns; weight per-substep
    // dissipation by the exact exponential overturn-decay factor (1 - exp(-2 * C_total)) / (2 * C_total), which
    // reduces identically to 1.0 for normal resolved steps (C_total << 1).
    const double totalOverturnCourant = maximumCellOutflowRate * durationSeconds;
    const double viscousOverturnDecayFactor =
        totalOverturnCourant > 1.0e-6 ? (-std::expm1(-2.0 * totalOverturnCourant) / (2.0 * totalOverturnCourant)) : 1.0;

    std::vector<double> workingEnergiesJoules = fields.internalEnergyJoules;
    std::vector<world::CompensatedSum> cellEnergyDeltas(totalCells);
    std::vector<double> previousSpeciesMasses(inventory.cellSpeciesMassesKilograms.size(), 0.0);
    std::vector<double> previousEnergies(totalCells, 0.0);
    std::vector<double> previousCellMasses(totalCells, 0.0);

    world::CompensatedSum totalViscousDissipationSum{};
    world::CompensatedSum clippedMassTransferSum{};
    std::vector<world::CompensatedSum> columnUpwardHeatEnergySums(columnCount);
    std::vector<std::uint32_t> columnRadialFaceCounts(columnCount, 0U);
    bool anyMassTransferred = false;

    for (std::uint32_t substep = 0U; substep < substepCount; ++substep) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Mantle convection advection cancelled");
        }
        previousSpeciesMasses = inventory.cellSpeciesMassesKilograms;
        previousEnergies = workingEnergiesJoules;
        for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
            double totalMass = 0.0;
            const std::size_t offset = cellIndex * speciesCount;
            for (std::size_t speciesIndex = 0U; speciesIndex < speciesCount; ++speciesIndex) {
                totalMass += previousSpeciesMasses[offset + speciesIndex];
            }
            previousCellMasses[cellIndex] = totalMass;
        }
        const auto shellMeanSpecificEnergies =
            computeShellMeanSpecificEnergies(previousCellMasses, previousEnergies, columnCount, radialLayerCount);

        for (const auto& face : network.faces) {
            const double massFlux = face.projectedMassFluxKilogramsPerSecond;
            if (massFlux == 0.0) {
                continue;
            }
            const bool outwardPositive = massFlux > 0.0;
            const std::uint32_t donorCell = outwardPositive ? face.firstCellIndex : face.secondCellIndex;
            const std::uint32_t receiverCell = outwardPositive ? face.secondCellIndex : face.firstCellIndex;
            const double donorMass = previousCellMasses[donorCell];
            if (!(donorMass > 0.0)) {
                continue;
            }

            const double requestedMass = std::abs(massFlux) * substepDurationSeconds;
            const double realizedMass = globalCourantScale * requestedMass;
            const double rawDonorFraction = realizedMass / donorMass;
            const double donorFraction = std::clamp(rawDonorFraction, 0.0, courantCap);
            if (globalCourantScale < 1.0 || rawDonorFraction > courantCap) {
                const double appliedMass = donorFraction * donorMass;
                if (requestedMass > appliedMass) {
                    world::accumulate(clippedMassTransferSum, requestedMass - appliedMass);
                }
            }
            if (!(donorFraction > 0.0)) {
                continue;
            }
            anyMassTransferred = true;

            const std::size_t donorOffset = static_cast<std::size_t>(donorCell) * speciesCount;
            const std::size_t receiverOffset = static_cast<std::size_t>(receiverCell) * speciesCount;
            double movedMassKilograms = 0.0;
            for (std::size_t speciesIndex = 0U; speciesIndex < speciesCount; ++speciesIndex) {
                const double deltaMass = donorFraction * previousSpeciesMasses[donorOffset + speciesIndex];
                if (deltaMass > 0.0) {
                    inventory.cellSpeciesMassesKilograms[donorOffset + speciesIndex] -= deltaMass;
                    inventory.cellSpeciesMassesKilograms[receiverOffset + speciesIndex] += deltaMass;
                    movedMassKilograms += deltaMass;
                }
            }

            const double deltaEnergy = donorFraction * previousEnergies[donorCell];
            world::accumulate(cellEnergyDeltas[donorCell], -deltaEnergy);
            world::accumulate(cellEnergyDeltas[receiverCell], deltaEnergy);

            if (face.isRadialFace && face.firstCellIndex > 0U && movedMassKilograms > 0.0 &&
                previousCellMasses[donorCell] > 0.0) {
                const std::uint32_t columnIndex = fields.columnIndexByCell[face.secondCellIndex];
                const std::uint32_t lowerLayer = fields.layerIndexByCell[face.firstCellIndex];
                const std::uint32_t upperLayer = fields.layerIndexByCell[face.secondCellIndex];
                const double donorSpecificEnergy = previousEnergies[donorCell] / previousCellMasses[donorCell];
                const double referenceSpecificEnergy =
                    0.5 * (shellMeanSpecificEnergies[lowerLayer] + shellMeanSpecificEnergies[upperLayer]);
                const double signedUpwardEnthalpy = (outwardPositive ? 1.0 : -1.0) * movedMassKilograms *
                                                    (donorSpecificEnergy - referenceSpecificEnergy);
                if (columnIndex < columnCount) {
                    world::accumulate(columnUpwardHeatEnergySums[columnIndex], signedUpwardEnthalpy);
                    if (substep == 0U) {
                        ++columnRadialFaceCounts[columnIndex];
                    }
                }
            }

            const double massAreaFactor = face.referenceDensityKilogramsPerCubicMeter * face.faceAreaSquareMeters;
            if (configuration.enableViscousDissipationHeating && massAreaFactor > 0.0 &&
                face.centerDistanceMeters > 0.0 && face.faceViscosityPascalSeconds > 0.0) {
                const double realizedVelocity = (realizedMass / substepDurationSeconds) / massAreaFactor;
                const double strainRate = realizedVelocity / face.centerDistanceMeters;
                const double dualFaceVolume = (1.0 / 3.0) * face.faceAreaSquareMeters * face.centerDistanceMeters;
                const double viscousEnergy = viscousOverturnDecayFactor * face.faceViscosityPascalSeconds * strainRate *
                                             strainRate * dualFaceVolume * substepDurationSeconds;
                if (std::isfinite(viscousEnergy) && viscousEnergy > 0.0) {
                    world::accumulate(cellEnergyDeltas[face.firstCellIndex], 0.5 * viscousEnergy);
                    world::accumulate(cellEnergyDeltas[face.secondCellIndex], 0.5 * viscousEnergy);
                    world::accumulate(totalViscousDissipationSum, viscousEnergy);
                }
            }
        }
        for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
            workingEnergiesJoules[cellIndex] =
                fields.internalEnergyJoules[cellIndex] + world::combined(cellEnergyDeltas[cellIndex]);
        }
    }

    world::CompensatedSum netEnergyChangeSum{};
    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        if (!std::isfinite(workingEnergiesJoules[cellIndex]) || !(workingEnergiesJoules[cellIndex] > 0.0)) {
            return std::unexpected(
                std::format("Mantle convection produced invalid internal energy at cell {}", cellIndex));
        }
        world::accumulate(netEnergyChangeSum, world::combined(cellEnergyDeltas[cellIndex]));
    }

    if (auto repacked = repackConvectionSpeciesInventory(inventory, totalCells, fields); !repacked) {
        return std::unexpected(std::move(repacked.error()));
    }
    fields.internalEnergyJoules = std::move(workingEnergiesJoules);

    std::vector<double> columnHeatFluxes(columnCount, 0.0);
    world::CompensatedSum totalConvectivePowerSum{};
    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const std::uint32_t radialFaceCount = std::max<std::uint32_t>(columnRadialFaceCounts[columnIndex], 1U);
        const double columnPowerWatts = world::combined(columnUpwardHeatEnergySums[columnIndex]) /
                                        (durationSeconds * static_cast<double>(radialFaceCount));
        world::accumulate(totalConvectivePowerSum, columnPowerWatts);
        const double surfaceArea = world::radialFaceAreaSquareMeters(
            fields.grid->cellSolidAnglesSteradians[columnIndex], fields.surfaceRadiusMeters[columnIndex]);
        columnHeatFluxes[columnIndex] = surfaceArea > 0.0 ? (columnPowerWatts / surfaceArea) : 0.0;
    }

    const double viscousJoules = world::combined(totalViscousDissipationSum);
    return ConvectionAdvectionSummary{
        .viscousDissipationEnergyJoules = viscousJoules,
        .advectionEnergyResidualJoules = world::combined(netEnergyChangeSum) - viscousJoules,
        .convectiveHeatTransportWatts = world::combined(totalConvectivePowerSum),
        .realizedVelocityScaleFactor = globalCourantScale,
        .clippedMassTransferKilograms = world::combined(clippedMassTransferSum),
        .columnConvectiveHeatFluxWattsPerSquareMeter = std::move(columnHeatFluxes),
        .substepCount = substepCount,
        .massTransferred = anyMassTransferred,
    };
}

} // namespace derivean::simulation::mantleConvection
