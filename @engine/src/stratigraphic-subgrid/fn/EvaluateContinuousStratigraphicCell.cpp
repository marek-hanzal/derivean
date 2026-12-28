#include "stratigraphic-subgrid/fn/EvaluateContinuousStratigraphicCell.hpp"

#include "stratigraphic-subgrid/fn/ComputeParentColumnNormalization.hpp"
#include "stratigraphic-subgrid/fn/DisaggregateColumnStratigraphyWeights.hpp"

#include <algorithm>
#include <cstddef>

namespace derivean::engine::stratigraphicSubgrid {

namespace {

[[nodiscard]] double computeSolidMassSum(const StratigraphicSubgridHorizonUnit& unit) noexcept {
    return unit.maficSilicateMassPerAreaKilogramsPerSquareMeter +
           unit.felsicSilicateMassPerAreaKilogramsPerSquareMeter +
           unit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter +
           unit.evaporiteMassPerAreaKilogramsPerSquareMeter + unit.surfaceIronMassPerAreaKilogramsPerSquareMeter;
}

} // namespace

StratigraphicSubgridHorizonUnit assembleParentColumnHorizonFromWeights(
    const ParentColumnNormalizationScaleTable& scaleTable, std::uint32_t unitIndex,
    const DisaggregationSpatialWeights& evaluatedWeights, bool* outSubpartitionViolation) noexcept {
    if (unitIndex >= scaleTable.activeHorizonCount || unitIndex >= maximumSubgridHorizonsPerCell) {
        return {};
    }
    const auto& parentUnit = scaleTable.clampedParentUnits[unitIndex];
    const auto& channelScales = scaleTable.channelScaleFactors[unitIndex];
    const auto& weights = evaluatedWeights.channelWeights;

    const double crystallineMass = std::max(0.0, channelScales[0U] * weights[0U]);
    const double coarseMass = std::max(0.0, channelScales[1U] * weights[1U]);
    const double fineMass = std::max(0.0, channelScales[2U] * weights[2U]);
    const double totalSilicateMass = crystallineMass + coarseMass + fineMass;
    const double maficMass = totalSilicateMass * scaleTable.maficSilicateShares[unitIndex];
    const double felsicMass = std::max(0.0, totalSilicateMass - maficMass);
    if (outSubpartitionViolation != nullptr &&
        coarseMass + fineMass > maficMass + felsicMass + 1.0e-12 * std::max(1.0, totalSilicateMass)) {
        *outSubpartitionViolation = true;
    }

    const double depthFraction =
        scaleTable.activeHorizonCount > 1U
            ? (1.0 - static_cast<double>(unitIndex) / static_cast<double>(scaleTable.activeHorizonCount - 1U))
            : 0.0;
    const float horizonTemperatureKelvin =
        static_cast<float>(scaleTable.surfaceTemperatureKelvin +
                           depthFraction * (scaleTable.crustTemperatureKelvin - scaleTable.surfaceTemperatureKelvin));

    return StratigraphicSubgridHorizonUnit{
        .maficSilicateMassPerAreaKilogramsPerSquareMeter = maficMass,
        .felsicSilicateMassPerAreaKilogramsPerSquareMeter = felsicMass,
        .coarseClasticMassPerAreaKilogramsPerSquareMeter = coarseMass,
        .fineClasticMassPerAreaKilogramsPerSquareMeter = fineMass,
        .carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter = std::max(0.0, channelScales[3U] * weights[3U]),
        .evaporiteMassPerAreaKilogramsPerSquareMeter = std::max(0.0, channelScales[4U] * weights[4U]),
        .surfaceIronMassPerAreaKilogramsPerSquareMeter = std::max(0.0, channelScales[5U] * weights[5U]),
        .poreFluid =
            StratigraphicSubgridPoreFluid{
                .carrierFluidMassPerAreaKilogramsPerSquareMeter = std::max(0.0, channelScales[6U] * weights[6U]),
                .dissolvedCarbonateSoluteFraction = parentUnit.dissolvedCarbonateSoluteFraction,
                .dissolvedSilicaAndIronSoluteFraction = parentUnit.dissolvedSilicaAndIronSoluteFraction,
                .dissolvedHaliteSaltsSoluteFraction = parentUnit.dissolvedHaliteSaltsSoluteFraction,
                .dissolvedTraceReactiveSoluteFraction = 0.0F,
            },
        .porosityFraction = parentUnit.porosityFraction,
        .cementationFraction = parentUnit.cementationFraction,
        .brittleDamageFraction = parentUnit.brittleDamageFraction,
        .fabricCoherenceFraction = parentUnit.fabricCoherenceFraction,
        .fabricStrikeRadians = parentUnit.fabricStrikeRadians,
        .depositionLocalizationFraction = parentUnit.depositionLocalizationFraction,
        .transportSourceAzimuthRadians = parentUnit.transportSourceAzimuthRadians,
        .basalUnconformitySharpness = parentUnit.basalUnconformitySharpness,
        .depositionTimeGigayears = parentUnit.depositionTimeGigayears,
        .temperatureKelvin = horizonTemperatureKelvin,
        .causalHistoryEventIdentifier = parentUnit.causalHistoryEventIdentifier,
    };
}

StratigraphicSubgridHorizonUnit evaluateParentColumnHorizonAtPointWithBasis(
    const ParentColumnNormalizationScaleTable& scaleTable, std::uint32_t unitIndex,
    const PreparedHorizonDisaggregationBasis& basis, const glm::dvec3& lagrangianSubcellDirection,
    double localElevationOffsetMeters, bool* outSubpartitionViolation) noexcept {
    if (unitIndex >= scaleTable.activeHorizonCount || unitIndex >= maximumSubgridHorizonsPerCell) {
        return {};
    }
    const DisaggregationSpatialWeights evaluatedWeights =
        evaluateDisaggregatedHorizonWeightsWithBasis(basis, lagrangianSubcellDirection, localElevationOffsetMeters);
    return assembleParentColumnHorizonFromWeights(scaleTable, unitIndex, evaluatedWeights, outSubpartitionViolation);
}

StratigraphicSubgridHorizonUnit evaluateParentColumnHorizonAtPoint(
    const ParentColumnNormalizationScaleTable& scaleTable, std::uint32_t unitIndex,
    const glm::dvec3& lagrangianSubcellDirection, double localElevationOffsetMeters, double planetRadiusMeters,
    std::uint64_t worldSeed, bool* outSubpartitionViolation) noexcept {
    if (unitIndex >= scaleTable.activeHorizonCount || unitIndex >= maximumSubgridHorizonsPerCell) {
        return {};
    }
    return assembleParentColumnHorizonFromWeights(
        scaleTable, unitIndex,
        evaluateDisaggregatedHorizonWeights(scaleTable.clampedParentUnits[unitIndex], lagrangianSubcellDirection,
                                            scaleTable.lagrangianColumnOriginDirection,
                                            scaleTable.parentCharacteristicRadiusMeters, planetRadiusMeters,
                                            localElevationOffsetMeters, unitIndex, worldSeed),
        outSubpartitionViolation);
}

namespace {

[[nodiscard]] StratigraphicSubgridCell evaluateContinuousStratigraphicSubgridCellImpl(
    const simulation::planetColumns::PlanetColumns& columns,
    const std::array<const ParentColumnNormalizationScaleTable*, 3U>& vertexScaleTables,
    const std::array<const PreparedParentColumnDisaggregationBases*, 3U>* vertexPreparedBases,
    const std::array<std::uint32_t, 3U>& vertexCellIndices, const std::array<double, 3U>& barycentricWeights,
    const glm::dvec3& worldUnitDirection, const glm::dvec3& continuousLagrangianDirection,
    double referenceElevationMeters, double planetRadiusMeters, std::uint64_t worldSeed) noexcept {
    StratigraphicSubgridCell blended{};
    blended.worldUnitDirection = worldUnitDirection;
    blended.lagrangianMaterialOriginDirection = continuousLagrangianDirection;
    blended.referenceElevationMeters = referenceElevationMeters;

    std::uint32_t maximumActiveHorizons = 0U;
    double bestWeight = -1.0;
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        if (vertexScaleTables[corner] != nullptr && barycentricWeights[corner] > 0.0) {
            maximumActiveHorizons = std::max(maximumActiveHorizons, vertexScaleTables[corner]->activeHorizonCount);
            if (barycentricWeights[corner] > bestWeight) {
                bestWeight = barycentricWeights[corner];
                blended.parentColumnIndex = vertexCellIndices[corner];
            }
        }
    }
    blended.activeHorizonCount = std::min(maximumActiveHorizons, maximumSubgridHorizonsPerCell);
    const std::uint64_t effectiveSeed = worldSeed != 0U ? worldSeed : columns.parameters.seed;

    for (std::uint32_t unitIndex = 0U; unitIndex < blended.activeHorizonCount; ++unitIndex) {
        StratigraphicSubgridHorizonUnit accumulator{};
        double intensiveWeightSum = 0.0;
        double porositySum = 0.0;
        double cementationSum = 0.0;
        double brittleDamageSum = 0.0;
        double fabricCoherenceSum = 0.0;
        double temperatureSum = 0.0;
        double fluidMassWeightSum = 0.0;
        double dissolvedCarbonateSum = 0.0;
        double dissolvedSilicaIronSum = 0.0;
        double dissolvedHaliteSum = 0.0;
        double dominantCornerMass = -1.0;
        for (std::size_t corner = 0U; corner < 3U; ++corner) {
            const double weight = std::max(0.0, barycentricWeights[corner]);
            const ParentColumnNormalizationScaleTable* table = vertexScaleTables[corner];
            if (!(weight > 0.0) || table == nullptr || unitIndex >= table->activeHorizonCount) {
                continue;
            }
            const PreparedParentColumnDisaggregationBases* preparedBases =
                vertexPreparedBases != nullptr ? (*vertexPreparedBases)[corner] : nullptr;
            const StratigraphicSubgridHorizonUnit cornerUnit =
                (preparedBases != nullptr && unitIndex < preparedBases->activeHorizonCount)
                    ? evaluateParentColumnHorizonAtPointWithBasis(
                          *table, unitIndex, preparedBases->horizonBases[unitIndex], continuousLagrangianDirection,
                          referenceElevationMeters - table->parentElevationMeters)
                    : evaluateParentColumnHorizonAtPoint(*table, unitIndex, continuousLagrangianDirection,
                                                         referenceElevationMeters - table->parentElevationMeters,
                                                         planetRadiusMeters, effectiveSeed);
            accumulator.maficSilicateMassPerAreaKilogramsPerSquareMeter +=
                weight * cornerUnit.maficSilicateMassPerAreaKilogramsPerSquareMeter;
            accumulator.felsicSilicateMassPerAreaKilogramsPerSquareMeter +=
                weight * cornerUnit.felsicSilicateMassPerAreaKilogramsPerSquareMeter;
            accumulator.coarseClasticMassPerAreaKilogramsPerSquareMeter +=
                weight * cornerUnit.coarseClasticMassPerAreaKilogramsPerSquareMeter;
            accumulator.fineClasticMassPerAreaKilogramsPerSquareMeter +=
                weight * cornerUnit.fineClasticMassPerAreaKilogramsPerSquareMeter;
            accumulator.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter +=
                weight * cornerUnit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter;
            accumulator.evaporiteMassPerAreaKilogramsPerSquareMeter +=
                weight * cornerUnit.evaporiteMassPerAreaKilogramsPerSquareMeter;
            accumulator.surfaceIronMassPerAreaKilogramsPerSquareMeter +=
                weight * cornerUnit.surfaceIronMassPerAreaKilogramsPerSquareMeter;
            const double weightedFluid = weight * cornerUnit.poreFluid.carrierFluidMassPerAreaKilogramsPerSquareMeter;
            accumulator.poreFluid.carrierFluidMassPerAreaKilogramsPerSquareMeter += weightedFluid;
            if (weightedFluid > 0.0) {
                fluidMassWeightSum += weightedFluid;
                dissolvedCarbonateSum += weightedFluid * cornerUnit.poreFluid.dissolvedCarbonateSoluteFraction;
                dissolvedSilicaIronSum += weightedFluid * cornerUnit.poreFluid.dissolvedSilicaAndIronSoluteFraction;
                dissolvedHaliteSum += weightedFluid * cornerUnit.poreFluid.dissolvedHaliteSaltsSoluteFraction;
            }
            const double weightedSolid = weight * std::max(computeSolidMassSum(cornerUnit), 1.0);
            intensiveWeightSum += weightedSolid;
            porositySum += weightedSolid * cornerUnit.porosityFraction;
            cementationSum += weightedSolid * cornerUnit.cementationFraction;
            brittleDamageSum += weightedSolid * cornerUnit.brittleDamageFraction;
            fabricCoherenceSum += weightedSolid * cornerUnit.fabricCoherenceFraction;
            temperatureSum += weightedSolid * cornerUnit.temperatureKelvin;
            if (weightedSolid > dominantCornerMass) {
                dominantCornerMass = weightedSolid;
                accumulator.fabricStrikeRadians = cornerUnit.fabricStrikeRadians;
                accumulator.depositionLocalizationFraction = cornerUnit.depositionLocalizationFraction;
                accumulator.transportSourceAzimuthRadians = cornerUnit.transportSourceAzimuthRadians;
                accumulator.basalUnconformitySharpness = cornerUnit.basalUnconformitySharpness;
                accumulator.depositionTimeGigayears = cornerUnit.depositionTimeGigayears;
                accumulator.causalHistoryEventIdentifier = cornerUnit.causalHistoryEventIdentifier;
            }
        }
        if (intensiveWeightSum > 0.0) {
            const double inverseSolid = 1.0 / intensiveWeightSum;
            accumulator.porosityFraction = static_cast<float>(porositySum * inverseSolid);
            accumulator.cementationFraction = static_cast<float>(cementationSum * inverseSolid);
            accumulator.brittleDamageFraction = static_cast<float>(brittleDamageSum * inverseSolid);
            accumulator.fabricCoherenceFraction = static_cast<float>(fabricCoherenceSum * inverseSolid);
            accumulator.temperatureKelvin = static_cast<float>(temperatureSum * inverseSolid);
        }
        if (fluidMassWeightSum > 0.0) {
            const double inverseFluid = 1.0 / fluidMassWeightSum;
            auto& poreFluid = accumulator.poreFluid;
            poreFluid.dissolvedCarbonateSoluteFraction = static_cast<float>(dissolvedCarbonateSum * inverseFluid);
            poreFluid.dissolvedSilicaAndIronSoluteFraction = static_cast<float>(dissolvedSilicaIronSum * inverseFluid);
            poreFluid.dissolvedHaliteSaltsSoluteFraction = static_cast<float>(dissolvedHaliteSum * inverseFluid);
        }
        blended.horizons[unitIndex] = accumulator;
    }
    return blended;
}

} // namespace

StratigraphicSubgridCell evaluateContinuousStratigraphicSubgridCell(
    const simulation::planetColumns::PlanetColumns& columns,
    const std::array<const ParentColumnNormalizationScaleTable*, 3U>& vertexScaleTables,
    const std::array<std::uint32_t, 3U>& vertexCellIndices, const std::array<double, 3U>& barycentricWeights,
    const glm::dvec3& worldUnitDirection, const glm::dvec3& continuousLagrangianDirection,
    double referenceElevationMeters, double planetRadiusMeters, std::uint64_t worldSeed) noexcept {
    return evaluateContinuousStratigraphicSubgridCellImpl(
        columns, vertexScaleTables, nullptr, vertexCellIndices, barycentricWeights, worldUnitDirection,
        continuousLagrangianDirection, referenceElevationMeters, planetRadiusMeters, worldSeed);
}

StratigraphicSubgridCell evaluateContinuousStratigraphicSubgridCellWithBases(
    const simulation::planetColumns::PlanetColumns& columns,
    const std::array<const ParentColumnNormalizationScaleTable*, 3U>& vertexScaleTables,
    const std::array<const PreparedParentColumnDisaggregationBases*, 3U>& vertexPreparedBases,
    const std::array<std::uint32_t, 3U>& vertexCellIndices, const std::array<double, 3U>& barycentricWeights,
    const glm::dvec3& worldUnitDirection, const glm::dvec3& continuousLagrangianDirection,
    double referenceElevationMeters, double planetRadiusMeters, std::uint64_t worldSeed) noexcept {
    return evaluateContinuousStratigraphicSubgridCellImpl(
        columns, vertexScaleTables, &vertexPreparedBases, vertexCellIndices, barycentricWeights, worldUnitDirection,
        continuousLagrangianDirection, referenceElevationMeters, planetRadiusMeters, worldSeed);
}

} // namespace derivean::engine::stratigraphicSubgrid
