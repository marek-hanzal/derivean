#include "radial-mechanics/fn/EvaluateColumnSettling.hpp"

#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "radial-mechanics/fn/ComputeCellMobility.hpp"
#include "radial-mechanics/fn/EvaluateSettlingInterface.hpp"
#include "radial-mechanics/fn/SolveCellTemperature.hpp"

#include <algorithm>
#include <array>
#include <vector>

namespace derivean::simulation::radialMechanics {
namespace {

constexpr std::size_t inlineColumnSpeciesCapacity = 16U;
constexpr std::size_t inlineColumnLayerCapacity = 32U;

[[nodiscard]] RadialInterfaceInputs makeInterfaceInputs(
    const ColumnSettlingContext& context, std::span<const double> innerMasses, std::span<const double> outerMasses,
    std::span<const double> cellTemperaturesKelvin, std::span<const double> cellViscositiesPascalSeconds,
    std::size_t innerCell, std::size_t outerCell, double innerThicknessMeters, double radialLeverArmMeters,
    double faceRadiusMeters, double enclosedMassKilograms, double solidAngleSteradians) noexcept {
    const auto& fields = *context.fields;
    constexpr double gravitationalConstant = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;
    const double gravityMetersPerSecondSquared =
        faceRadiusMeters > 0.0 ? (gravitationalConstant * enclosedMassKilograms / (faceRadiusMeters * faceRadiusMeters))
                               : 0.0;
    return RadialInterfaceInputs{
        .innerSpeciesMassesKilograms = innerMasses,
        .outerSpeciesMassesKilograms = outerMasses,
        .speciesEquations = context.speciesEquations,
        .innerPressurePascals = context.cellPressuresPascals[innerCell],
        .outerPressurePascals = context.cellPressuresPascals[outerCell],
        .innerTemperatureKelvin = cellTemperaturesKelvin[innerCell],
        .outerTemperatureKelvin = cellTemperaturesKelvin[outerCell],
        .innerViscosityPascalSeconds = cellViscositiesPascalSeconds[innerCell],
        .outerViscosityPascalSeconds = cellViscositiesPascalSeconds[outerCell],
        .innerThicknessMeters = innerThicknessMeters,
        .outerThicknessMeters = fields.outerRadiusMeters[outerCell] - fields.innerRadiusMeters[outerCell],
        .radialLeverArmMeters = radialLeverArmMeters,
        .interfaceAreaSquareMeters = world::radialFaceAreaSquareMeters(solidAngleSteradians, faceRadiusMeters),
        .interfaceGravityMetersPerSecondSquared = gravityMetersPerSecondSquared,
        .substepDurationSeconds = context.stepDurationSeconds,
        .maximumFractionPerSubstep = context.maximumFractionPerSubstep,
    };
}

} // namespace

double probeColumnMaximumDrainageRate(const ColumnSettlingContext& context,
                                      std::span<const double> speciesMassesKilograms,
                                      std::span<const double> cellTemperaturesKelvin,
                                      std::span<const double> cellViscositiesPascalSeconds, std::uint32_t columnIndex) {
    const auto& fields = *context.fields;
    const std::size_t speciesCount = context.speciesEquations.size();
    const std::uint32_t radialLayerCount = fields.radialLayerCount;
    const double solidAngle = fields.grid->cellSolidAnglesSteradians[columnIndex];
    const double wedgeShare =
        context.totalSolidAngleSteradians > 0.0 ? (solidAngle / context.totalSolidAngleSteradians) : 0.0;
    const double centralRadius = fields.coreInnerRadiusMeters;

    std::array<double, inlineColumnSpeciesCapacity> inlineCentralWedge{};
    std::array<double, inlineColumnSpeciesCapacity> inlineScratchDeltas{};
    std::vector<double> overflowBuffer;
    std::span<double> centralWedge;
    std::span<double> scratchDeltas;
    if (speciesCount <= inlineColumnSpeciesCapacity) {
        centralWedge = std::span{inlineCentralWedge.data(), speciesCount};
        scratchDeltas = std::span{inlineScratchDeltas.data(), speciesCount};
    } else {
        overflowBuffer.assign(speciesCount * 2U, 0.0);
        centralWedge = std::span{overflowBuffer.data(), speciesCount};
        scratchDeltas = std::span{overflowBuffer.data() + speciesCount, speciesCount};
    }
    for (std::size_t index = 0U; index < speciesCount; ++index) {
        centralWedge[index] = context.centralMassSnapshotKilograms[index] * wedgeShare;
    }

    const std::size_t bottomCell = world::columnCellIndex(columnIndex, 0U, radialLayerCount);
    const double bottomCentroid = world::columnCellCentroidRadiusMeters(fields.innerRadiusMeters[bottomCell],
                                                                        fields.outerRadiusMeters[bottomCell]);
    double maximumRate =
        evaluateRadialInterfaceExchange(
            makeInterfaceInputs(context, centralWedge,
                                speciesMassesKilograms.subspan(bottomCell * speciesCount, speciesCount),
                                cellTemperaturesKelvin, cellViscositiesPascalSeconds, 0U, bottomCell,
                                0.8 * centralRadius, std::max(0.0, bottomCentroid - 0.8 * centralRadius), centralRadius,
                                context.enclosedShellMassesKilograms[0], solidAngle),
            scratchDeltas)
            .maximumDrainageRatePerSecond;

    for (std::uint32_t layerIndex = 0U; layerIndex + 1U < radialLayerCount; ++layerIndex) {
        const std::size_t innerCell = world::columnCellIndex(columnIndex, layerIndex, radialLayerCount);
        const std::size_t outerCell = world::columnCellIndex(columnIndex, layerIndex + 1U, radialLayerCount);
        const double innerCentroid = world::columnCellCentroidRadiusMeters(fields.innerRadiusMeters[innerCell],
                                                                           fields.outerRadiusMeters[innerCell]);
        const double outerCentroid = world::columnCellCentroidRadiusMeters(fields.innerRadiusMeters[outerCell],
                                                                           fields.outerRadiusMeters[outerCell]);
        const double rate =
            evaluateRadialInterfaceExchange(
                makeInterfaceInputs(context, speciesMassesKilograms.subspan(innerCell * speciesCount, speciesCount),
                                    speciesMassesKilograms.subspan(outerCell * speciesCount, speciesCount),
                                    cellTemperaturesKelvin, cellViscositiesPascalSeconds, innerCell, outerCell,
                                    fields.outerRadiusMeters[innerCell] - fields.innerRadiusMeters[innerCell],
                                    std::max(0.0, outerCentroid - innerCentroid), fields.outerRadiusMeters[innerCell],
                                    context.enclosedShellMassesKilograms[static_cast<std::size_t>(layerIndex) + 1U],
                                    solidAngle),
                scratchDeltas)
                .maximumDrainageRatePerSecond;
        maximumRate = std::max(maximumRate, rate);
    }
    return maximumRate;
}

ColumnSettlingOutcome advanceColumnSettlingSubstep(const ColumnSettlingContext& context,
                                                   std::span<double> speciesMassesKilograms,
                                                   std::span<double> cellEnergiesJoules,
                                                   std::span<double> cellTemperaturesKelvin,
                                                   std::span<double> cellViscositiesPascalSeconds,
                                                   std::span<double> centralMassDeltaOutKilograms,
                                                   std::uint32_t columnIndex, bool updateMobilityAfterSubstep) {
    const auto& fields = *context.fields;
    const std::size_t speciesCount = context.speciesEquations.size();
    const std::uint32_t radialLayerCount = fields.radialLayerCount;
    const double solidAngle = fields.grid->cellSolidAnglesSteradians[columnIndex];
    const double wedgeShare =
        context.totalSolidAngleSteradians > 0.0 ? (solidAngle / context.totalSolidAngleSteradians) : 0.0;
    const double centralRadius = fields.coreInnerRadiusMeters;

    const std::size_t layerMassCount = static_cast<std::size_t>(radialLayerCount) * speciesCount;
    std::array<double, inlineColumnSpeciesCapacity> inlineCentralWedge{};
    std::array<double, inlineColumnSpeciesCapacity> inlineInterfaceDelta{};
    std::array<double, inlineColumnLayerCapacity * inlineColumnSpeciesCapacity> inlineLayerMassDeltas{};
    std::array<double, inlineColumnLayerCapacity> inlineLayerEnergyDeltas{};
    std::vector<double> overflowBuffer;

    std::span<double> centralWedge;
    std::span<double> interfaceDelta;
    std::span<double> layerMassDeltas;
    std::span<double> layerEnergyDeltas;
    if (speciesCount <= inlineColumnSpeciesCapacity && radialLayerCount <= inlineColumnLayerCapacity) {
        centralWedge = std::span{inlineCentralWedge.data(), speciesCount};
        interfaceDelta = std::span{inlineInterfaceDelta.data(), speciesCount};
        layerMassDeltas = std::span{inlineLayerMassDeltas.data(), layerMassCount};
        layerEnergyDeltas = std::span{inlineLayerEnergyDeltas.data(), radialLayerCount};
    } else {
        overflowBuffer.assign(speciesCount * 2U + layerMassCount + radialLayerCount, 0.0);
        centralWedge = std::span{overflowBuffer.data(), speciesCount};
        interfaceDelta = std::span{overflowBuffer.data() + speciesCount, speciesCount};
        layerMassDeltas = std::span{overflowBuffer.data() + speciesCount * 2U, layerMassCount};
        layerEnergyDeltas = std::span{overflowBuffer.data() + speciesCount * 2U + layerMassCount, radialLayerCount};
    }

    for (std::size_t index = 0U; index < speciesCount; ++index) {
        centralWedge[index] = context.centralMassSnapshotKilograms[index] * wedgeShare;
    }

    const std::size_t bottomCell = world::columnCellIndex(columnIndex, 0U, radialLayerCount);
    const double bottomCentroid = world::columnCellCentroidRadiusMeters(fields.innerRadiusMeters[bottomCell],
                                                                        fields.outerRadiusMeters[bottomCell]);
    const auto centralExchange = evaluateRadialInterfaceExchange(
        makeInterfaceInputs(
            context, centralWedge,
            std::span<const double>{speciesMassesKilograms}.subspan(bottomCell * speciesCount, speciesCount),
            cellTemperaturesKelvin, cellViscositiesPascalSeconds, 0U, bottomCell, 0.8 * centralRadius,
            std::max(0.0, bottomCentroid - 0.8 * centralRadius), centralRadius, context.enclosedShellMassesKilograms[0],
            solidAngle),
        interfaceDelta);

    for (std::size_t index = 0U; index < speciesCount; ++index) {
        centralMassDeltaOutKilograms[index] = interfaceDelta[index];
        layerMassDeltas[index] -= interfaceDelta[index];
    }
    ColumnSettlingOutcome outcome{
        .gravitationalHeatingJoules = centralExchange.gravitationalHeatingJoules,
        .settledDenseMassKilograms = centralExchange.settledDenseMassKilograms,
        .centralEnergyDeltaJoules =
            centralExchange.advectedEnergyIntoInnerJoules + 0.5 * centralExchange.gravitationalHeatingJoules,
        .maximumDrainageRatePerSecond = centralExchange.maximumDrainageRatePerSecond,
    };
    layerEnergyDeltas[0] +=
        -centralExchange.advectedEnergyIntoInnerJoules + 0.5 * centralExchange.gravitationalHeatingJoules;

    for (std::uint32_t layerIndex = 0U; layerIndex + 1U < radialLayerCount; ++layerIndex) {
        const std::size_t innerCell = world::columnCellIndex(columnIndex, layerIndex, radialLayerCount);
        const std::size_t outerCell = world::columnCellIndex(columnIndex, layerIndex + 1U, radialLayerCount);
        const double innerCentroid = world::columnCellCentroidRadiusMeters(fields.innerRadiusMeters[innerCell],
                                                                           fields.outerRadiusMeters[innerCell]);
        const double outerCentroid = world::columnCellCentroidRadiusMeters(fields.innerRadiusMeters[outerCell],
                                                                           fields.outerRadiusMeters[outerCell]);
        const auto exchange = evaluateRadialInterfaceExchange(
            makeInterfaceInputs(
                context,
                std::span<const double>{speciesMassesKilograms}.subspan(innerCell * speciesCount, speciesCount),
                std::span<const double>{speciesMassesKilograms}.subspan(outerCell * speciesCount, speciesCount),
                cellTemperaturesKelvin, cellViscositiesPascalSeconds, innerCell, outerCell,
                fields.outerRadiusMeters[innerCell] - fields.innerRadiusMeters[innerCell],
                std::max(0.0, outerCentroid - innerCentroid), fields.outerRadiusMeters[innerCell],
                context.enclosedShellMassesKilograms[static_cast<std::size_t>(layerIndex) + 1U], solidAngle),
            interfaceDelta);
        for (std::size_t index = 0U; index < speciesCount; ++index) {
            layerMassDeltas[static_cast<std::size_t>(layerIndex) * speciesCount + index] += interfaceDelta[index];
            layerMassDeltas[static_cast<std::size_t>(layerIndex + 1U) * speciesCount + index] -= interfaceDelta[index];
        }
        layerEnergyDeltas[layerIndex] +=
            exchange.advectedEnergyIntoInnerJoules + 0.5 * exchange.gravitationalHeatingJoules;
        layerEnergyDeltas[static_cast<std::size_t>(layerIndex) + 1U] +=
            -exchange.advectedEnergyIntoInnerJoules + 0.5 * exchange.gravitationalHeatingJoules;
        outcome.gravitationalHeatingJoules += exchange.gravitationalHeatingJoules;
        outcome.settledDenseMassKilograms += exchange.settledDenseMassKilograms;
        outcome.maximumDrainageRatePerSecond =
            std::max(outcome.maximumDrainageRatePerSecond, exchange.maximumDrainageRatePerSecond);
    }

    for (std::uint32_t layerIndex = 0U; layerIndex < radialLayerCount; ++layerIndex) {
        const std::size_t cellIndex = world::columnCellIndex(columnIndex, layerIndex, radialLayerCount);
        bool cellChanged = layerEnergyDeltas[layerIndex] != 0.0;
        for (std::size_t index = 0U; index < speciesCount; ++index) {
            const double delta = layerMassDeltas[static_cast<std::size_t>(layerIndex) * speciesCount + index];
            if (delta != 0.0) {
                speciesMassesKilograms[cellIndex * speciesCount + index] += delta;
                cellChanged = true;
            }
        }
        cellEnergiesJoules[cellIndex] += layerEnergyDeltas[layerIndex];
        if (updateMobilityAfterSubstep && cellChanged) {
            const auto cellSlice =
                std::span<const double>{speciesMassesKilograms}.subspan(cellIndex * speciesCount, speciesCount);
            const double updatedTemperature = solveCellTemperatureFromSpeciesEnergy(
                cellSlice, context.speciesEquations, context.cellPressuresPascals[cellIndex],
                cellEnergiesJoules[cellIndex]);
            cellTemperaturesKelvin[cellIndex] = updatedTemperature;
            cellViscositiesPascalSeconds[cellIndex] =
                evaluateCellMobilityFromSpecies(cellSlice, context.speciesEquations,
                                                context.cellPressuresPascals[cellIndex], updatedTemperature)
                    .effectiveViscosityPascalSeconds;
        }
    }
    return outcome;
}

} // namespace derivean::simulation::radialMechanics
