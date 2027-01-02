#include "column-impacts/fn/ApplyColumnImpactBasin.hpp"

#include "column-impacts/fn/ApplyColumnImpactBasinInternal.hpp"
#include "column-impacts/fn/SampleColumnImpactProperties.hpp"
#include "column-impacts/fn/SegregateImpactMetallicCore.hpp"
#include "crustal-impacts/fn/EvaluateAftermathHarmonics.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "crustal-impacts/schema/ImpactCraterRecord.hpp"
#include "planet-columns/fn/ColumnMechanicalEnergy.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <cstdint>

namespace derivean::simulation::columnImpacts {
namespace {

[[nodiscard]] crustalImpacts::ImpactCraterRecord createImpactCraterRecordForDiameter(
    const crustalImpacts::PhysicalBolideImpactEvent& bolide, std::uint32_t hostCell, double rimDiameterMeters,
    double surfaceGravityMetersPerSecondSquared,
    crustalImpacts::VolumeConservingCraterDimensions& dimensionsOut) noexcept {
    dimensionsOut = crustalImpacts::computeVolumeConservingCraterDimensions(rimDiameterMeters,
                                                                            surfaceGravityMetersPerSecondSquared);
    return crustalImpacts::ImpactCraterRecord{
        .centerDirectionX = static_cast<float>(bolide.impactDirectionUnit.coordinateX),
        .centerDirectionY = static_cast<float>(bolide.impactDirectionUnit.coordinateY),
        .centerDirectionZ = static_cast<float>(bolide.impactDirectionUnit.coordinateZ),
        .rimRadiusMeters = static_cast<float>(dimensionsOut.rimRadiusMeters),
        .excavationDepthMeters = static_cast<float>(dimensionsOut.excavationDepthMeters),
        .rimHeightMeters = static_cast<float>(dimensionsOut.rimHeightMeters),
        .centralUpliftHeightMeters = static_cast<float>(dimensionsOut.centralUpliftHeightMeters),
        .burialFillMeters = 0.0F,
        .degradationFraction = 0.0F,
        .complexityBlend = static_cast<float>(dimensionsOut.complexityBlend),
        .impactAngleRadians = static_cast<float>(bolide.impactAngleRadians),
        .impactAzimuthRadians = static_cast<float>(bolide.impactAzimuthRadians),
        .hostCellIndex = hostCell,
        .morphologySeed = crustalImpacts::computeImmutableBirthMorphologySeed(
            bolide.impactDirectionUnit, dimensionsOut.rimRadiusMeters, bolide.impactAngleRadians,
            bolide.impactAzimuthRadians),
    };
}

} // namespace

std::expected<void, std::string> applyBolideImpactToColumns(
    planetColumns::PlanetColumns& columns, const crustalImpacts::PhysicalBolideImpactEvent& bolide,
    const crustalImpacts::BolideSpeciesCatalog& speciesCatalog, double escapeVelocityMetersPerSecond,
    double characteristicCellSpacingMeters, ColumnImpactApplicationWorkspace& workspace,
    ColumnImpactStepSummary& summaryInOut, std::vector<double>* newMacroCraterArrivalTimesOut,
    double globalMeanSurfaceTemperatureKelvin, bool deferAtmosphereRadiativeRefresh, bool* atmosphereMutatedOut) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = grid.totalCellCount;
    if (cellCount == 0U || !(bolide.projectileMassKilograms > 0.0)) {
        return {};
    }
    const std::uint32_t hostCell = world::voronoiSphere::locateVoronoiCell(grid, bolide.impactDirectionUnit);
    if (hostCell >= cellCount) {
        return {};
    }

    const auto target = sampleColumnImpactTargetProperties(columns, hostCell, escapeVelocityMetersPerSecond);
    const auto response = crustalImpacts::computeBolideImpactResponse(bolide, target);
    if (!(response.deliveredKineticEnergyJoules > 0.0) && !(response.accretedMassKilograms > 0.0)) {
        return {};
    }
    planetColumns::ColumnMechanicalEnergyCapture mechanicalCapture(columns);

    const double planetRadiusMeters = columns.parameters.referenceRadiusMeters;
    const double initialCarbonDioxideMassKilograms = columns.atmosphere.atmosphericCarbonDioxideMassKilograms;
    const double initialOxygenMassKilograms = columns.atmosphere.atmosphericOxygenMassKilograms;
    const auto markAtmosphereMutatedIfRedoxChanged = [&]() noexcept {
        if (atmosphereMutatedOut != nullptr && columns.parameters.enableAtmosphere &&
            (columns.atmosphere.atmosphericCarbonDioxideMassKilograms != initialCarbonDioxideMassKilograms ||
             columns.atmosphere.atmosphericOxygenMassKilograms != initialOxygenMassKilograms)) {
            *atmosphereMutatedOut = true;
        }
    };
    const BolideAccretionPartition accretion =
        detail::computeBolideAccretionPartition(columns, bolide, speciesCatalog, response);
    const double grossGroundThermalizableEnergyJoules = response.shockThermalEnergyJoules +
                                                        response.seismicRadiatedEnergyJoules +
                                                        response.ejectaAndExcavationEnergyJoules;

    const auto applyAtmosphereExchange = [&]() noexcept -> columnAtmosphere::ImpactAtmosphericErosionResult {
        return detail::depositBolideVolatilesAndErodeAtmosphere(
            columns, hostCell, bolide, response, accretion, escapeVelocityMetersPerSecond, planetRadiusMeters,
            grossGroundThermalizableEnergyJoules, globalMeanSurfaceTemperatureKelvin, deferAtmosphereRadiativeRefresh,
            atmosphereMutatedOut);
    };

    // 0. Atmospheric airburst (Chyba, Thomas & Zahnle 1993; Collins, Melosh & Marcus 2005): 100% of kinetic energy and
    // volatile constituents enter the atmospheric reservoir with zero ground crater or brittle plate cracking, while
    // pulverized refractory dust settles conservatively onto the underlying column (or iron to core if molten).
    if (response.airburstOccurred) {
        const auto erosion = applyAtmosphereExchange();
        detail::recordBolideLedgerSummary(bolide, response, accretion, erosion, GroundThermalizedEnergyPartition{},
                                          planetRadiusMeters, summaryInOut);
        ++summaryInOut.airburstBolideCount;
        if (!(response.solidCrustCompetenceFactor > 0.0)) {
            detail::depositRefractoryIntoMoltenColumn(columns, hostCell, accretion, summaryInOut);
        } else {
            depositAccretedProjectileMassOnCell(columns, hostCell, accretion.solidProjectileMaterial,
                                                accretion.solidAccretedMassKilograms,
                                                accretion.solidIncomingEnthalpyJoules);
        }
        planetColumns::reconcileColumnMechanicalEnergy(columns, mechanicalCapture);
        return {};
    }

    // 1. Molten target splash: zero solid topography; metallic iron constituent rains diapirically into the core
    // (Rubie et al. 2003), silicate constituent accretes into molten basalt crust, and all non-escaping surface kinetic
    // energy thermalizes conservatively into the column.
    if (!response.hitSolidCrust) {
        const auto erosion = applyAtmosphereExchange();
        const auto groundPartition =
            detail::computeGroundThermalizedEnergyPartition(response, grossGroundThermalizableEnergyJoules, erosion);
        detail::recordBolideLedgerSummary(bolide, response, accretion, erosion, groundPartition, planetRadiusMeters,
                                          summaryInOut);
        ++summaryInOut.moltenTargetImpactCount;
        detail::depositRefractoryIntoMoltenColumn(columns, hostCell, accretion, summaryInOut);
        depositShockHeatConservativelyOnCell(columns, hostCell, groundPartition.totalGroundThermalizedJoules,
                                             response.projectileDiameterMeters * 4.0);
        markAtmosphereMutatedIfRedoxChanged();
        planetColumns::reconcileColumnMechanicalEnergy(columns, mechanicalCapture);
        return {};
    }

    // 1b. Atmospherically braked sub-hypervelocity meteorite fall onto solid crust: settles conservatively onto the
    // solid host column without hypervelocity crater excavation or molten core iron segregation.
    if (!(response.finalRimDiameterMeters > 0.0)) {
        const auto erosion = applyAtmosphereExchange();
        const auto groundPartition =
            detail::computeGroundThermalizedEnergyPartition(response, grossGroundThermalizableEnergyJoules, erosion);
        detail::recordBolideLedgerSummary(bolide, response, accretion, erosion, groundPartition, planetRadiusMeters,
                                          summaryInOut);
        ++summaryInOut.solidCrustImpactCount;
        depositAccretedProjectileMassOnCell(columns, hostCell, accretion.solidProjectileMaterial,
                                            accretion.solidAccretedMassKilograms,
                                            accretion.solidIncomingEnthalpyJoules);
        depositShockHeatConservativelyOnCell(columns, hostCell, groundPartition.totalGroundThermalizedJoules,
                                             response.projectileDiameterMeters * 4.0);
        markAtmosphereMutatedIfRedoxChanged();
        planetColumns::reconcileColumnMechanicalEnergy(columns, mechanicalCapture);
        return {};
    }

    // Use uncapped physical rawFinalRimDiameterMeters (bounded only by planetary 0.45 * R_planet geometry) for
    // resolved basin excavation so giant L5/L6 basins (D >= 2*h) excavate directly on PlanetColumns.
    const double resolvedBasinDiameterMeters =
        std::clamp(response.rawFinalRimDiameterMeters, 0.0,
                   crustalImpacts::maximumPlanetaryBasinDiameterRadiusFraction * planetRadiusMeters);
    const bool isResolvedOnGrid =
        resolvedBasinDiameterMeters >= resolvedBasinGridSpacingMultiple * characteristicCellSpacingMeters;
    bool excavatedOnGrid = false;
    double resolvedMeltWeightSum = 0.0;
    double resolvedAccretionWeightSum = 0.0;
    crustalImpacts::VolumeConservingCraterDimensions resolvedDimensions{};
    crustalImpacts::ImpactCraterRecord resolvedBasinCrater{};
    const PromptImpactIronCorePartition promptCorePartition =
        partitionPromptSolidImpactRefractoryAccretion(response, accretion);
    if (isResolvedOnGrid) {
        resolvedBasinCrater =
            createImpactCraterRecordForDiameter(bolide, hostCell, resolvedBasinDiameterMeters,
                                                target.surfaceGravityMetersPerSecondSquared, resolvedDimensions);
        excavatedOnGrid = excavateResolvedColumnImpactBasin(
            columns, hostCell, resolvedBasinCrater, response, promptCorePartition.crustRetainedProjectileMaterial,
            promptCorePartition.crustRetainedMassKilograms, promptCorePartition.crustRetainedEnthalpyJoules,
            target.surfaceGravityMetersPerSecondSquared, characteristicCellSpacingMeters, workspace, summaryInOut,
            resolvedMeltWeightSum, resolvedAccretionWeightSum);
    }

    if (excavatedOnGrid) {
        commitPromptImpactIronCoreSegregation(columns, promptCorePartition, summaryInOut);
        overprintPriorCratersUnderResolvedBasin(columns, resolvedBasinCrater,
                                                target.surfaceGravityMetersPerSecondSquared, workspace,
                                                newMacroCraterArrivalTimesOut == nullptr);
        const auto erosion = applyAtmosphereExchange();
        const auto groundPartition =
            detail::computeGroundThermalizedEnergyPartition(response, grossGroundThermalizableEnergyJoules, erosion);
        detail::recordBolideLedgerSummary(bolide, response, accretion, erosion, groundPartition, planetRadiusMeters,
                                          summaryInOut);
        depositResolvedBasinCombinedThermalEnergy(
            columns, hostCell, response, groundPartition.netShockThermalEnergyJoules,
            groundPartition.netSeismicRadiatedEnergyJoules + groundPartition.netEjectaAndExcavationEnergyJoules,
            workspace, resolvedMeltWeightSum, resolvedAccretionWeightSum);
        ++summaryInOut.solidCrustImpactCount;
        ++summaryInOut.resolvedBasinCount;
        summaryInOut.maximumCraterDiameterMeters =
            std::max(summaryInOut.maximumCraterDiameterMeters, resolvedBasinDiameterMeters);
        summaryInOut.maximumCraterExcavationDepthMeters =
            std::max(summaryInOut.maximumCraterExcavationDepthMeters, resolvedDimensions.excavationDepthMeters);
    } else {
        // Bound sub-resolution macro-crater catalog diameters cleanly at physical/grid bounds so a single
        // sub-resolution record on a coarse grid never swallows the globe.
        const double maximumSubResolutionCatalogDiameterMeters =
            std::min(resolvedBasinGridSpacingMultiple * characteristicCellSpacingMeters,
                     crustalImpacts::maximumSubResolutionMacroCraterDiameterRadiusFraction * planetRadiusMeters);
        const double catalogCraterDiameterMeters =
            std::min(response.finalRimDiameterMeters, std::max(maximumSubResolutionCatalogDiameterMeters, 1.0));
        crustalImpacts::VolumeConservingCraterDimensions catalogDimensions{};
        const crustalImpacts::ImpactCraterRecord freshCrater =
            createImpactCraterRecordForDiameter(bolide, hostCell, catalogCraterDiameterMeters,
                                                target.surfaceGravityMetersPerSecondSquared, catalogDimensions);

        // Attempt fallible macro-crater insertion BEFORE mutating column mass, heat, or ledgers so direct mutator calls
        // remain strictly atomic on catalog capacity failure.
        const double freshReliefMeters =
            static_cast<double>(freshCrater.excavationDepthMeters) + static_cast<double>(freshCrater.rimHeightMeters);
        if (freshReliefMeters >= crustalImpacts::minimumSurvivingCraterReliefMeters) {
            if (auto appended = columns.impactCraters.macroCraters.append(freshCrater); !appended) {
                return std::unexpected("Column impacts macro crater catalog insertion failed: " + appended.error());
            }
            if (newMacroCraterArrivalTimesOut != nullptr) {
                newMacroCraterArrivalTimesOut->push_back(bolide.impactTimeSeconds);
            }
        }
        commitPromptImpactIronCoreSegregation(columns, promptCorePartition, summaryInOut);
        const auto erosion = applyAtmosphereExchange();
        const auto groundPartition =
            detail::computeGroundThermalizedEnergyPartition(response, grossGroundThermalizableEnergyJoules, erosion);
        detail::recordBolideLedgerSummary(bolide, response, accretion, erosion, groundPartition, planetRadiusMeters,
                                          summaryInOut);
        ++summaryInOut.solidCrustImpactCount;
        ++summaryInOut.subResolutionCraterCount;
        summaryInOut.maximumCraterDiameterMeters =
            std::max(summaryInOut.maximumCraterDiameterMeters, catalogCraterDiameterMeters);
        summaryInOut.maximumCraterExcavationDepthMeters =
            std::max(summaryInOut.maximumCraterExcavationDepthMeters, catalogDimensions.excavationDepthMeters);
        depositAccretedProjectileMassOnCell(columns, hostCell, promptCorePartition.crustRetainedProjectileMaterial,
                                            promptCorePartition.crustRetainedMassKilograms,
                                            promptCorePartition.crustRetainedEnthalpyJoules);
        depositShockHeatConservativelyOnCell(columns, hostCell, groundPartition.totalGroundThermalizedJoules,
                                             response.transientCraterDiameterMeters);
    }

    applyGiantImpactPlateCracking(columns, hostCell, bolide, response, characteristicCellSpacingMeters, workspace,
                                  summaryInOut);
    markAtmosphereMutatedIfRedoxChanged();
    planetColumns::reconcileColumnMechanicalEnergy(columns, mechanicalCapture);
    return {};
}

} // namespace derivean::simulation::columnImpacts
