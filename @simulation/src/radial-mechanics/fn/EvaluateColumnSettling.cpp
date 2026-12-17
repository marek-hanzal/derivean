// Cohesive single-column buoyancy settling probe and substep integrator (277 lines): couples the central
// core wedge with stacked radial shell interfaces and updates cell temperature/viscosity deterministically.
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
    std::size_t innerCell, std::size_t outerCell, std::size_t interfaceIndex, double innerThicknessMeters,
    double radialLeverArmMeters, double faceRadiusMeters, double enclosedMassKilograms,
    double solidAngleSteradians) noexcept {
    const auto& fields = *context.fields;
    const std::size_t speciesCount = context.speciesEquations.size();
    constexpr double gravitationalConstant = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;
    const double gravityMetersPerSecondSquared =
        faceRadiusMeters > 0.0 ? (gravitationalConstant * enclosedMassKilograms / (faceRadiusMeters * faceRadiusMeters))
                               : 0.0;
    std::span<const PrecomputedSpeciesPressure> interfacePrecomputed{};
    if ((interfaceIndex + 1U) * speciesCount <= context.interfaceSpeciesPressures.size()) {
        interfacePrecomputed = context.interfaceSpeciesPressures.subspan(interfaceIndex * speciesCount, speciesCount);
    }
    std::span<const PrecomputedSpeciesPressure> innerPrecomputed{};
    if ((innerCell + 1U) * speciesCount <= context.cellSpeciesPressures.size()) {
        innerPrecomputed = context.cellSpeciesPressures.subspan(innerCell * speciesCount, speciesCount);
    }
    std::span<const PrecomputedSpeciesPressure> outerPrecomputed{};
    if ((outerCell + 1U) * speciesCount <= context.cellSpeciesPressures.size()) {
        outerPrecomputed = context.cellSpeciesPressures.subspan(outerCell * speciesCount, speciesCount);
    }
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
        .precomputedSaturationArgument = context.precomputedSaturationArgument,
        .interfaceSpeciesPressures = interfacePrecomputed,
        .innerCellSpeciesPressures = innerPrecomputed,
        .outerCellSpeciesPressures = outerPrecomputed,
    };
}

[[nodiscard]] RadialInterfaceInputs makeCentralInterfaceInputs(const ColumnSettlingContext& context,
                                                               std::span<double> centralWedge,
                                                               std::span<const double> speciesMassesKilograms,
                                                               std::span<const double> cellTemperaturesKelvin,
                                                               std::span<const double> cellViscositiesPascalSeconds,
                                                               std::uint32_t columnIndex,
                                                               double solidAngleSteradians) noexcept {
    const auto& fields = *context.fields;
    const std::size_t speciesCount = context.speciesEquations.size();
    const std::uint32_t radialLayerCount = fields.radialLayerCount;
    const double wedgeShare =
        context.totalSolidAngleSteradians > 0.0 ? (solidAngleSteradians / context.totalSolidAngleSteradians) : 0.0;
    for (std::size_t index = 0U; index < speciesCount; ++index) {
        centralWedge[index] = context.centralMassSnapshotKilograms[index] * wedgeShare;
    }
    const double centralRadius = fields.coreInnerRadiusMeters;
    const double centralCentroid = world::columnCellCentroidRadiusMeters(0.0, centralRadius);
    const std::size_t columnInterfaceBase = static_cast<std::size_t>(columnIndex) * radialLayerCount;
    const std::size_t bottomCell = world::columnCellIndex(columnIndex, 0U, radialLayerCount);
    const double bottomCentroid = bottomCell < context.cellCentroidRadiiMeters.size()
                                      ? context.cellCentroidRadiiMeters[bottomCell]
                                      : world::columnCellCentroidRadiusMeters(fields.innerRadiusMeters[bottomCell],
                                                                              fields.outerRadiusMeters[bottomCell]);
    return makeInterfaceInputs(context, centralWedge,
                               speciesMassesKilograms.subspan(bottomCell * speciesCount, speciesCount),
                               cellTemperaturesKelvin, cellViscositiesPascalSeconds, 0U, bottomCell,
                               columnInterfaceBase, centralCentroid, std::max(0.0, bottomCentroid - centralCentroid),
                               centralRadius, context.enclosedShellMassesKilograms[0], solidAngleSteradians);
}

[[nodiscard]] RadialInterfaceInputs makeLayerPairInterfaceInputs(const ColumnSettlingContext& context,
                                                                 std::span<const double> speciesMassesKilograms,
                                                                 std::span<const double> cellTemperaturesKelvin,
                                                                 std::span<const double> cellViscositiesPascalSeconds,
                                                                 std::uint32_t columnIndex, std::uint32_t layerIndex,
                                                                 double solidAngleSteradians) noexcept {
    const auto& fields = *context.fields;
    const std::size_t speciesCount = context.speciesEquations.size();
    const std::uint32_t radialLayerCount = fields.radialLayerCount;
    const std::size_t columnInterfaceBase = static_cast<std::size_t>(columnIndex) * radialLayerCount;
    const std::size_t innerCell = world::columnCellIndex(columnIndex, layerIndex, radialLayerCount);
    const std::size_t outerCell = world::columnCellIndex(columnIndex, layerIndex + 1U, radialLayerCount);
    const double innerCentroid = innerCell < context.cellCentroidRadiiMeters.size()
                                     ? context.cellCentroidRadiiMeters[innerCell]
                                     : world::columnCellCentroidRadiusMeters(fields.innerRadiusMeters[innerCell],
                                                                             fields.outerRadiusMeters[innerCell]);
    const double outerCentroid = outerCell < context.cellCentroidRadiiMeters.size()
                                     ? context.cellCentroidRadiiMeters[outerCell]
                                     : world::columnCellCentroidRadiusMeters(fields.innerRadiusMeters[outerCell],
                                                                             fields.outerRadiusMeters[outerCell]);
    return makeInterfaceInputs(context, speciesMassesKilograms.subspan(innerCell * speciesCount, speciesCount),
                               speciesMassesKilograms.subspan(outerCell * speciesCount, speciesCount),
                               cellTemperaturesKelvin, cellViscositiesPascalSeconds, innerCell, outerCell,
                               columnInterfaceBase + static_cast<std::size_t>(layerIndex) + 1U,
                               fields.outerRadiusMeters[innerCell] - fields.innerRadiusMeters[innerCell],
                               std::max(0.0, outerCentroid - innerCentroid), fields.outerRadiusMeters[innerCell],
                               context.enclosedShellMassesKilograms[static_cast<std::size_t>(layerIndex) + 1U],
                               solidAngleSteradians);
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

    double maximumRate =
        evaluateRadialInterfaceExchange(makeCentralInterfaceInputs(context, centralWedge, speciesMassesKilograms,
                                                                   cellTemperaturesKelvin, cellViscositiesPascalSeconds,
                                                                   columnIndex, solidAngle),
                                        scratchDeltas)
            .maximumDrainageRatePerSecond;

    for (std::uint32_t layerIndex = 0U; layerIndex + 1U < radialLayerCount; ++layerIndex) {
        const double rate =
            evaluateRadialInterfaceExchange(
                makeLayerPairInterfaceInputs(context, speciesMassesKilograms, cellTemperaturesKelvin,
                                             cellViscositiesPascalSeconds, columnIndex, layerIndex, solidAngle),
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

    const auto centralExchange = evaluateRadialInterfaceExchange(
        makeCentralInterfaceInputs(context, centralWedge, speciesMassesKilograms, cellTemperaturesKelvin,
                                   cellViscositiesPascalSeconds, columnIndex, solidAngle),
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
        const auto exchange = evaluateRadialInterfaceExchange(
            makeLayerPairInterfaceInputs(context, speciesMassesKilograms, cellTemperaturesKelvin,
                                         cellViscositiesPascalSeconds, columnIndex, layerIndex, solidAngle),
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
            std::span<const PrecomputedSpeciesPressure> cellPrecomputed{};
            if ((cellIndex + 1U) * speciesCount <= context.cellSpeciesPressures.size()) {
                cellPrecomputed = context.cellSpeciesPressures.subspan(cellIndex * speciesCount, speciesCount);
            }
            const double updatedTemperature = solveCellTemperatureFromSpeciesEnergy(
                cellSlice, context.speciesEquations, context.cellPressuresPascals[cellIndex],
                cellEnergiesJoules[cellIndex], cellPrecomputed);
            cellTemperaturesKelvin[cellIndex] = updatedTemperature;
            cellViscositiesPascalSeconds[cellIndex] = evaluateCellEffectiveViscosityFromSpecies(
                cellSlice, context.speciesEquations, context.speciesLogLiquidViscosities,
                context.speciesLogSolidReferenceViscosities, context.cellPressuresPascals[cellIndex],
                updatedTemperature, cellPrecomputed, context.speciesMeltingExpansionFactors);
        }
    }
    return outcome;
}

} // namespace derivean::simulation::radialMechanics
