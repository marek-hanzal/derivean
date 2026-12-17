#include "mantle-convection/fn/EvolveMantleConvection.hpp"

#include "mantle-convection/fn/AdvectConvectionField.hpp"
#include "mantle-convection/fn/BuildConvectionNetwork.hpp"
#include "mantle-convection/fn/ConvectionSpeciesInventory.hpp"
#include "mantle-convection/fn/SolveConvectionPressure.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"

#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

namespace derivean::simulation::mantleConvection {
namespace {

[[nodiscard]] std::expected<void, std::string> validateConvectionConfiguration(
    const MantleConvectionConfiguration& configuration) {
    if (!std::isfinite(configuration.stokesDragCoefficient) || !(configuration.stokesDragCoefficient > 0.0) ||
        !std::isfinite(configuration.convectiveLengthFraction) || !(configuration.convectiveLengthFraction > 0.0)) {
        return std::unexpected("Mantle convection drag coefficient and length fraction must be positive");
    }
    if (!std::isfinite(configuration.minimumCreepingViscosityPascalSeconds) ||
        !(configuration.minimumCreepingViscosityPascalSeconds > 0.0) ||
        !std::isfinite(configuration.maximumCreepingViscosityPascalSeconds) ||
        configuration.maximumCreepingViscosityPascalSeconds < configuration.minimumCreepingViscosityPascalSeconds) {
        return std::unexpected("Mantle convection creeping viscosity bounds must be finite and ordered");
    }
    if (!std::isfinite(configuration.targetAdvectionCourantNumber) ||
        !(configuration.targetAdvectionCourantNumber > 0.0) ||
        !std::isfinite(configuration.maximumAdvectionCourantNumber) ||
        !(configuration.maximumAdvectionCourantNumber < 0.5) ||
        configuration.targetAdvectionCourantNumber > configuration.maximumAdvectionCourantNumber ||
        configuration.maximumAdvectionSubsteps == 0U) {
        return std::unexpected("Mantle convection Courant limits must satisfy 0 < target <= max < 0.5");
    }
    if (!std::isfinite(configuration.pressureRelativeTolerance) || !(configuration.pressureRelativeTolerance > 0.0) ||
        !std::isfinite(configuration.speciesMassConservationRelativeTolerance) ||
        !(configuration.speciesMassConservationRelativeTolerance > 0.0) ||
        !std::isfinite(configuration.energyBalanceRelativeTolerance) ||
        !(configuration.energyBalanceRelativeTolerance > 0.0)) {
        return std::unexpected("Mantle convection tolerances must be finite and positive");
    }
    return {};
}

} // namespace

std::expected<MantleConvectionResult, std::string> evolveMantleConvection(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> initialStates,
    const time::PhysicalInterval& interval, std::span<const thermodynamics::ComponentLaw> laws,
    const MantleConvectionConfiguration& configuration, std::stop_token cancellation, core::WorkQueue* workQueue) {
    if (cancellation.stop_requested()) {
        return std::unexpected("Mantle convection cancelled");
    }
    if (auto valid = validateConvectionConfiguration(configuration); !valid) {
        return std::unexpected(std::move(valid.error()));
    }
    const std::size_t totalCells = world::cellCount(fields);
    if (!fields.grid || fields.radialLayerCount == 0U || totalCells == 0U || initialStates.size() != totalCells) {
        return std::unexpected("Mantle convection requires consistent material fields and thermodynamic states");
    }
    const double durationSeconds = interval.durationSeconds.toDouble();
    if (!std::isfinite(durationSeconds) || !(durationSeconds > 0.0)) {
        return std::unexpected("Mantle convection requires a positive finite physical interval");
    }

    auto networkResult = buildConvectionNetwork(fields, initialStates, laws, configuration, workQueue);
    if (!networkResult) {
        return std::unexpected(std::move(networkResult.error()));
    }
    ConvectionNetwork& network = *networkResult;

    auto projectionResult = solveConvectionPressureProjection(network, configuration, cancellation, workQueue);
    if (!projectionResult) {
        return std::unexpected(std::move(projectionResult.error()));
    }

    const auto& grid = *fields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    std::vector<double> upperMantleEdgeVelocities(grid.edges.size(), 0.0);
    for (std::size_t edgeIndex = 0U; edgeIndex < grid.edges.size(); ++edgeIndex) {
        const std::uint32_t faceIndex = network.upperMantleLateralFaceByVoronoiEdge[edgeIndex];
        if (faceIndex != invalidVoronoiEdgeIndex && faceIndex < network.faces.size()) {
            const auto& face = network.faces[faceIndex];
            const double massAreaFactor = face.referenceDensityKilogramsPerCubicMeter * face.faceAreaSquareMeters;
            if (massAreaFactor > 0.0) {
                upperMantleEdgeVelocities[edgeIndex] = face.projectedMassFluxKilogramsPerSecond / massAreaFactor;
            }
        }
    }

    std::vector<double> upperMantleRadialVelocities(columnCount, 0.0);
    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const std::uint32_t faceIndex = network.upperMantleBottomRadialFaceByColumn[columnIndex];
        if (faceIndex != invalidVoronoiEdgeIndex && faceIndex < network.faces.size()) {
            const auto& face = network.faces[faceIndex];
            const double massAreaFactor = face.referenceDensityKilogramsPerCubicMeter * face.faceAreaSquareMeters;
            if (massAreaFactor > 0.0) {
                upperMantleRadialVelocities[columnIndex] = face.projectedMassFluxKilogramsPerSecond / massAreaFactor;
            }
        }
    }

    if (!projectionResult->hasNonZeroFlow) {
        return MantleConvectionResult{
            .fields = fields,
            .upperMantleEdgeVelocitiesMetersPerSecond = std::move(upperMantleEdgeVelocities),
            .upperMantleRadialVelocitiesMetersPerSecond = std::move(upperMantleRadialVelocities),
            .upperMantleDynamicPressurePascals = std::move(network.upperMantleDynamicPressurePascals),
            .columnConvectiveHeatFluxWattsPerSquareMeter = std::vector<double>(columnCount, 0.0),
            .cellCreepingViscositiesPascalSeconds = std::move(network.cellCreepingViscositiesPascalSeconds),
            .ledger =
                MantleConvectionLedger{
                    .maximumDivergenceRelativeResidual = projectionResult->relativeDivergenceResidual,
                    .viscosityBelowFloorCellCount = network.viscosityBelowFloorCellCount,
                    .viscosityInteriorCellCount = network.viscosityInteriorCellCount,
                    .viscosityAboveCeilingCellCount = network.viscosityAboveCeilingCellCount,
                    .pressureSolverIterations = projectionResult->solverIterations,
                },
        };
    }

    world::MaterialFields workingFields = fields;
    auto advectionResult =
        advectConvectionField(workingFields, network, durationSeconds, configuration, cancellation, workQueue);
    if (!advectionResult) {
        return std::unexpected(std::move(advectionResult.error()));
    }

    const double expectedEnergyInputJoules =
        advectionResult->viscousDissipationEnergyJoules + advectionResult->adiabaticAdvectionWorkJoules;
    auto balanceAudit = verifyConvectionBalance(fields, workingFields, expectedEnergyInputJoules,
                                                configuration.speciesMassConservationRelativeTolerance,
                                                configuration.energyBalanceRelativeTolerance);
    if (!balanceAudit) {
        return std::unexpected(std::move(balanceAudit.error()));
    }

    return MantleConvectionResult{
        .fields = std::move(workingFields),
        .upperMantleEdgeVelocitiesMetersPerSecond = std::move(upperMantleEdgeVelocities),
        .upperMantleRadialVelocitiesMetersPerSecond = std::move(upperMantleRadialVelocities),
        .upperMantleDynamicPressurePascals = std::move(network.upperMantleDynamicPressurePascals),
        .columnConvectiveHeatFluxWattsPerSquareMeter =
            std::move(advectionResult->columnConvectiveHeatFluxWattsPerSquareMeter),
        .cellCreepingViscositiesPascalSeconds = std::move(network.cellCreepingViscositiesPascalSeconds),
        .ledger =
            MantleConvectionLedger{
                .viscousDissipationEnergyJoules = advectionResult->viscousDissipationEnergyJoules,
                .adiabaticAdvectionWorkJoules = advectionResult->adiabaticAdvectionWorkJoules,
                .advectionEnergyResidualJoules = advectionResult->advectionEnergyResidualJoules,
                .netInternalEnergyChangeJoules = balanceAudit->netInternalEnergyChangeJoules,
                .balanceResidualJoules = balanceAudit->energyBalanceResidualJoules,
                .convectiveHeatTransportWatts = advectionResult->convectiveHeatTransportWatts,
                .maximumConvectiveVelocityMetersPerSecond = projectionResult->maximumFaceVelocityMetersPerSecond,
                .meanUpperMantleVelocityMetersPerSecond = projectionResult->meanUpperMantleVelocityMetersPerSecond,
                .maximumDivergenceRelativeResidual = projectionResult->relativeDivergenceResidual,
                .maximumSpeciesMassRelativeError = balanceAudit->maximumSpeciesMassRelativeError,
                .realizedVelocityScaleFactor = advectionResult->realizedVelocityScaleFactor,
                .clippedMassTransferKilograms = advectionResult->clippedMassTransferKilograms,
                .viscosityBelowFloorCellCount = network.viscosityBelowFloorCellCount,
                .viscosityInteriorCellCount = network.viscosityInteriorCellCount,
                .viscosityAboveCeilingCellCount = network.viscosityAboveCeilingCellCount,
                .advectionSubstepCount = advectionResult->substepCount,
                .pressureSolverIterations = projectionResult->solverIterations,
                .massTransferred = advectionResult->massTransferred,
            },
    };
}

std::expected<MantleConvectionResult, std::string> evolveMantleConvection(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> initialStates,
    const time::PhysicalInterval& interval, std::stop_token cancellation, core::WorkQueue* workQueue) {
    return evolveMantleConvection(fields, initialStates, interval, thermodynamics::defaultComponentLaws(),
                                  MantleConvectionConfiguration{}, std::move(cancellation), workQueue);
}

} // namespace derivean::simulation::mantleConvection
