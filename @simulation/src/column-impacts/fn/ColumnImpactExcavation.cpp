#include "column-impacts/fn/ColumnImpactExcavation.hpp"

#include "column-impacts/fn/ColumnImpactExcavationInternal.hpp"
#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyExcavation.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/fn/SurfaceSoluteExchangeHelpers.hpp"
#include "planet-columns/fn/SyncBiogenicCarbonateSubpartition.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnImpacts {
namespace detail {

struct ImpactExcavatedEjectaTotals {
    double felsicMassKilograms = 0.0;
    double basaltMassKilograms = 0.0;
    double ironMassKilograms = 0.0;
    double energyJoules = 0.0;
    double coarseMassKilograms = 0.0;
    double fineMassKilograms = 0.0;
    double carbonateMassKilograms = 0.0;
    double evaporiteMassKilograms = 0.0;
};

void depositExcavatedImpactEjectaAndProjectile(planetColumns::PlanetColumns& columns, std::uint32_t hostCell,
                                               const ProjectileMaterialComposition& projectileMaterial,
                                               double solidAccretedMassKilograms, double solidIncomingEnthalpyJoules,
                                               const ImpactExcavatedEjectaTotals& excavatedTotals,
                                               double positiveDepositWeightSum, std::size_t lastPositiveIndex,
                                               double accretionWeightSum,
                                               const ColumnImpactApplicationWorkspace& workspace);

} // namespace detail

bool excavateResolvedColumnImpactBasin(
    planetColumns::PlanetColumns& columns, std::uint32_t hostCell,
    const crustalImpacts::ImpactCraterRecord& freshCrater, const crustalImpacts::BolideImpactSurfaceResponse& response,
    const ProjectileMaterialComposition& projectileMaterial, double solidAccretedMassKilograms,
    double solidIncomingEnthalpyJoules, double surfaceGravityMetersPerSecondSquared,
    double characteristicCellSpacingMeters, ColumnImpactApplicationWorkspace& workspace,
    ColumnImpactStepSummary& summaryInOut, double& meltWeightSumOut, double& accretionWeightSumOut) {
    const BasinQuadratureSummary quadrature = detail::sampleResolvedBasinFootprintQuadrature(
        columns, hostCell, freshCrater, surfaceGravityMetersPerSecondSquared, characteristicCellSpacingMeters,
        workspace);
    if (!(quadrature.negativeVolumeCubicMeters > 0.0 && quadrature.positiveVolumeCubicMeters > 0.0)) {
        return false;
    }

    const double penetrationKeelFactor = std::clamp((response.lithosphericPenetrationRatio - 0.5) / 1.0, 0.0, 1.0) *
                                         maximumBasinCratonicKeelDisruptionFraction;
    world::CompensatedSum excavatedFelsicSum{};
    world::CompensatedSum excavatedBasaltSum{};
    world::CompensatedSum excavatedIronSum{};
    world::CompensatedSum excavatedEnergySum{};
    world::CompensatedSum excavatedCoarseSum{};
    world::CompensatedSum excavatedFineSum{};
    world::CompensatedSum excavatedCarbonateSum{};
    world::CompensatedSum excavatedEvaporiteSum{};
    planetColumns::CompensatedSurfaceFluidAndSoluteExchange excavationSurfaceExchange{};
    double positiveDepositWeightSum = 0.0;
    std::size_t lastPositiveIndex = workspace.quadratureCells.size();

    for (std::size_t entry = 0U; entry < workspace.quadratureCells.size(); ++entry) {
        const double deltaMeters = workspace.quadratureElevationDeltasMeters[entry];
        if (deltaMeters > 0.0) {
            positiveDepositWeightSum += deltaMeters * workspace.quadratureCellAreasSquareMeters[entry];
            lastPositiveIndex = entry;
        }
    }
    if (!(positiveDepositWeightSum > 0.0) || lastPositiveIndex >= workspace.quadratureCells.size()) {
        return false;
    }

    constexpr double mantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    constexpr double ironDensity = planetColumns::referenceIronDensityKilogramsPerCubicMeter;
    constexpr double felsicAiryBuoyancyFactor = (mantleDensity - felsicDensity) / mantleDensity;
    constexpr double basaltAiryBuoyancyFactor = (mantleDensity - basaltDensity) / mantleDensity;

    for (std::size_t entry = 0U; entry < workspace.quadratureCells.size(); ++entry) {
        const double deltaMeters = workspace.quadratureElevationDeltasMeters[entry];
        if (!(deltaMeters < 0.0)) {
            continue;
        }
        const std::uint32_t cellIndex = workspace.quadratureCells[entry];
        const double area = workspace.quadratureCellAreasSquareMeters[entry];
        const double availableFelsic = columns.felsicMassKilograms[cellIndex];
        const double availableBasalt = columns.basaltMassKilograms[cellIndex];
        const double availableIron = columns.surfaceIronMassKilograms[cellIndex];
        const double totalCrustMass = availableFelsic + availableBasalt + availableIron;
        if (!(totalCrustMass > 0.0)) {
            continue;
        }
        const double felsicThickness = availableFelsic / (felsicDensity * area);
        const double basaltThickness = availableBasalt / (basaltDensity * area);
        const double ironThickness = availableIron / (ironDensity * area);
        const double maximumExcavatedThicknessMeters =
            maximumColumnExcavationCrustFraction * (felsicThickness + basaltThickness + ironThickness);
        if (!(maximumExcavatedThicknessMeters > 0.0)) {
            continue;
        }

        double remainingElevationDropMeters = -deltaMeters;
        double remainingThicknessBudgetMeters = maximumExcavatedThicknessMeters;
        const double felsicDepth = std::min(
            {remainingElevationDropMeters / felsicAiryBuoyancyFactor, felsicThickness, remainingThicknessBudgetMeters});
        remainingElevationDropMeters =
            std::max(0.0, remainingElevationDropMeters - felsicDepth * felsicAiryBuoyancyFactor);
        remainingThicknessBudgetMeters = std::max(0.0, remainingThicknessBudgetMeters - felsicDepth);
        const double basaltDepth = std::min(
            {remainingElevationDropMeters / basaltAiryBuoyancyFactor, basaltThickness, remainingThicknessBudgetMeters});
        remainingElevationDropMeters =
            std::max(0.0, remainingElevationDropMeters - basaltDepth * basaltAiryBuoyancyFactor);
        remainingThicknessBudgetMeters = std::max(0.0, remainingThicknessBudgetMeters - basaltDepth);
        const double ironDepth =
            std::min({remainingElevationDropMeters, ironThickness, remainingThicknessBudgetMeters});
        const double requestedFelsic = std::min(availableFelsic, felsicDepth * area * felsicDensity);
        const double requestedBasalt = std::min(availableBasalt, basaltDepth * area * basaltDensity);
        const double requestedIron = std::min(availableIron, ironDepth * area * ironDensity);
        const double requestedMass = requestedFelsic + requestedBasalt + requestedIron;
        if (!(requestedMass > 0.0)) {
            continue;
        }
        const double removedFraction = std::clamp(requestedMass / totalCrustMass, 0.0, 1.0);
        const double removedEnergy = std::min(columns.crustInternalEnergyJoules[cellIndex],
                                              columns.crustInternalEnergyJoules[cellIndex] * removedFraction);
        const double availableSilicate = availableFelsic + availableBasalt;
        const double requestedSilicate = requestedFelsic + requestedBasalt;
        const double silicateRemovedFraction =
            availableSilicate > 0.0 ? std::clamp(requestedSilicate / availableSilicate, 0.0, 1.0) : 0.0;
        const auto detachment = planetColumns::evaluateTopDownSiliciclasticDetachment(
            availableBasalt, availableFelsic, columns.coarseSiliciclasticMassKilograms[cellIndex],
            columns.fineSiliciclasticMassKilograms[cellIndex], requestedSilicate, 0.65, 0.0);
        const double requestedCarbonate =
            std::min(columns.crustCarbonateCarbonDioxideMassKilograms[cellIndex],
                     columns.crustCarbonateCarbonDioxideMassKilograms[cellIndex] * silicateRemovedFraction);

        const double priorFlexuralMassPerArea =
            planetColumns::computeColumnFlexuralCrustMassPerAreaKilogramsPerSquareMeter(columns, cellIndex, 1.0 / area);
        const double previousCarbonate = columns.crustCarbonateCarbonDioxideMassKilograms[cellIndex];
        const double requestedEvaporitePerArea = std::max(0.0, columns.evaporiteThicknessMeters[cellIndex]) *
                                                 removedFraction *
                                                 columnStratigraphy::evaporiteGrainDensityKilogramsPerCubicMeter;
        const double inverseArea = 1.0 / area;
        const auto removal = columnStratigraphy::removeExplicitConstituentsTopDownFromColumnStratigraphy(
            columns.stratigraphy, cellIndex, requestedBasalt * inverseArea, requestedFelsic * inverseArea,
            detachment.donorRemovedCoarseKilograms * inverseArea, detachment.donorRemovedFineKilograms * inverseArea,
            requestedCarbonate * inverseArea, requestedEvaporitePerArea, requestedIron * inverseArea, true);
        const double actualBasalt = removal.removedMaficSilicateMassPerAreaKilogramsPerSquareMeter * area;
        const double actualFelsic = removal.removedFelsicSilicateMassPerAreaKilogramsPerSquareMeter * area;
        const double actualIron = removal.removedSurfaceIronMassPerAreaKilogramsPerSquareMeter * area;
        const double actualCarbonate = removal.removedCarbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter * area;
        const double actualEvaporite = removal.removedEvaporiteMassPerAreaKilogramsPerSquareMeter * area;
        const double runoff =
            removal.liberatedPoreFluidMassPerAreaKilogramsPerSquareMeter > 0.0
                ? planetColumns::returnLiberatedPoreFluidToColumnOrAtmosphereRunoff(
                      columns, cellIndex, removal.liberatedPoreFluidMassPerAreaKilogramsPerSquareMeter * area)
                : 0.0;
        excavationSurfaceExchange.accumulate(planetColumns::SurfaceFluidAndSoluteExchange{
            .surfaceRunoffWaterMassKilograms = runoff,
            .dissolvedCarbonateSoluteMassKilograms =
                removal.liberatedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter * area,
            .dissolvedSilicaSoluteMassKilograms =
                removal.liberatedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter * area,
            .dissolvedHaliteSaltMassKilograms =
                removal.liberatedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter * area,
        });
        columns.crustInternalEnergyJoules[cellIndex] -= removedEnergy;
        columns.soilRegolithMassKilograms[cellIndex] = 0.0;
        static_cast<void>(detail::oxidizeOrBuryColumnDestroyedVegetationCarbon(columns, cellIndex, true));
        planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(columns, cellIndex);
        planetColumns::scaleBiogenicCarbonateProportionally(columns, cellIndex, previousCarbonate);
        const double updatedFlexuralMassPerArea =
            planetColumns::computeColumnFlexuralCrustMassPerAreaKilogramsPerSquareMeter(columns, cellIndex,
                                                                                        inverseArea);
        columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[cellIndex] =
            std::max(0.0, columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[cellIndex] -
                              std::max(0.0, priorFlexuralMassPerArea - updatedFlexuralMassPerArea));
        const double surfaceRetention = std::clamp(1.0 - removedFraction, 0.0, 1.0);
        columns.maficVolcanicEdificeThicknessMeters[cellIndex] *= surfaceRetention;
        columns.felsicVolcanicEdificeThicknessMeters[cellIndex] *= surfaceRetention;
        columns.glacialErosionDepthMeters[cellIndex] *= surfaceRetention;
        if (penetrationKeelFactor > 0.0 && columns.cratonicKeelThicknessMeters[cellIndex] > 0.0) {
            columns.cratonicKeelThicknessMeters[cellIndex] *=
                std::max(0.0, 1.0 - penetrationKeelFactor * removedFraction);
        }

        world::accumulate(excavatedFelsicSum, actualFelsic);
        world::accumulate(excavatedBasaltSum, actualBasalt);
        world::accumulate(excavatedIronSum, actualIron);
        world::accumulate(excavatedEnergySum, removedEnergy);
        const double actualSilicateRatio =
            requestedSilicate > 0.0 ? std::clamp((actualBasalt + actualFelsic) / requestedSilicate, 0.0, 1.0) : 0.0;
        world::accumulate(excavatedCoarseSum, detachment.transportedCoarseKilograms * actualSilicateRatio);
        world::accumulate(excavatedFineSum, detachment.transportedFineKilograms * actualSilicateRatio);
        world::accumulate(excavatedCarbonateSum, actualCarbonate);
        world::accumulate(excavatedEvaporiteSum, actualEvaporite);
        refreshColumnThermalStateAfterImpact(columns, cellIndex, 0.0, 0.0);
    }
    planetColumns::commitSurfaceFluidAndSoluteExchangeToAtmosphere(columns, excavationSurfaceExchange.combined());

    const detail::ImpactExcavatedEjectaTotals excavatedTotals{
        .felsicMassKilograms = world::combined(excavatedFelsicSum),
        .basaltMassKilograms = world::combined(excavatedBasaltSum),
        .ironMassKilograms = world::combined(excavatedIronSum),
        .energyJoules = world::combined(excavatedEnergySum),
        .coarseMassKilograms = world::combined(excavatedCoarseSum),
        .fineMassKilograms = world::combined(excavatedFineSum),
        .carbonateMassKilograms = world::combined(excavatedCarbonateSum),
        .evaporiteMassKilograms = world::combined(excavatedEvaporiteSum),
    };
    const double totalExcavatedMass =
        excavatedTotals.felsicMassKilograms + excavatedTotals.basaltMassKilograms + excavatedTotals.ironMassKilograms;
    if (!(totalExcavatedMass > 0.0)) {
        return false;
    }
    summaryInOut.excavatedCrustMassKilograms += totalExcavatedMass;

    detail::depositExcavatedImpactEjectaAndProjectile(
        columns, hostCell, projectileMaterial, solidAccretedMassKilograms, solidIncomingEnthalpyJoules, excavatedTotals,
        positiveDepositWeightSum, lastPositiveIndex, quadrature.accretionWeightSum, workspace);
    meltWeightSumOut = quadrature.meltWeightSum;
    accretionWeightSumOut = quadrature.accretionWeightSum;
    return true;
}

} // namespace derivean::simulation::columnImpacts
