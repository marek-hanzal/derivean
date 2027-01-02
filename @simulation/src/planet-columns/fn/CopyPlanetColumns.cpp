// Cohesive chunk-parallel PlanetColumns state copier preserving SoA buffers, stratigraphy, and ledgers (255 lines).
#include "planet-columns/fn/CopyPlanetColumns.hpp"

#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <cstddef>
#include <cstring>
#include <type_traits>
#include <vector>

namespace derivean::simulation::planetColumns {
namespace {

template <typename Visitor>
void visitPlanetColumnPrimaryVectors(PlanetColumns& destination, const PlanetColumns& source, Visitor&& visitor) {
    visitor(destination.mantleMassKilograms, source.mantleMassKilograms);
    visitor(destination.mantleTemperatureKelvin, source.mantleTemperatureKelvin);
    visitor(destination.mantleInternalEnergyJoules, source.mantleInternalEnergyJoules);
    visitor(destination.surfaceTemperatureKelvin, source.surfaceTemperatureKelvin);
    visitor(destination.surfaceHeatFluxWattsPerSquareMeter, source.surfaceHeatFluxWattsPerSquareMeter);
    visitor(destination.basalHeatFluxWattsPerSquareMeter, source.basalHeatFluxWattsPerSquareMeter);
    visitor(destination.lithosphereThicknessMeters, source.lithosphereThicknessMeters);
    visitor(destination.surfaceLiquidFraction, source.surfaceLiquidFraction);
    visitor(destination.basaltMassKilograms, source.basaltMassKilograms);
    visitor(destination.felsicMassKilograms, source.felsicMassKilograms);
    visitor(destination.surfaceIronMassKilograms, source.surfaceIronMassKilograms);
    visitor(destination.crustalPoreFluidMassKilograms, source.crustalPoreFluidMassKilograms);
    visitor(destination.cratonicKeelThicknessMeters, source.cratonicKeelThicknessMeters);
    visitor(destination.crustTemperatureKelvin, source.crustTemperatureKelvin);
    visitor(destination.crustInternalEnergyJoules, source.crustInternalEnergyJoules);
    visitor(destination.crustAgeSeconds, source.crustAgeSeconds);
    visitor(destination.relaxedCrustalMassPerAreaKilogramsPerSquareMeter,
            source.relaxedCrustalMassPerAreaKilogramsPerSquareMeter);
    visitor(destination.waterMassKilograms, source.waterMassKilograms);
    visitor(destination.surfaceIceMassKilograms, source.surfaceIceMassKilograms);
    visitor(destination.surfaceIceFraction, source.surfaceIceFraction);
    visitor(destination.coarseSiliciclasticMassKilograms, source.coarseSiliciclasticMassKilograms);
    visitor(destination.fineSiliciclasticMassKilograms, source.fineSiliciclasticMassKilograms);
    visitor(destination.crustCarbonateCarbonDioxideMassKilograms, source.crustCarbonateCarbonDioxideMassKilograms);
    visitor(destination.evaporiteThicknessMeters, source.evaporiteThicknessMeters);
    visitor(destination.sedimentLithificationFraction, source.sedimentLithificationFraction);
    visitor(destination.maficVolcanicEdificeThicknessMeters, source.maficVolcanicEdificeThicknessMeters);
    visitor(destination.felsicVolcanicEdificeThicknessMeters, source.felsicVolcanicEdificeThicknessMeters);
    visitor(destination.glacialErosionDepthMeters, source.glacialErosionDepthMeters);
    visitor(destination.soilRegolithMassKilograms, source.soilRegolithMassKilograms);
    visitor(destination.vegetationCarbonMassKilograms, source.vegetationCarbonMassKilograms);
    visitor(destination.biogenicCarbonateCarbonDioxideMassKilograms,
            source.biogenicCarbonateCarbonDioxideMassKilograms);
    visitor(destination.basaltThicknessMeters, source.basaltThicknessMeters);
    visitor(destination.felsicThicknessMeters, source.felsicThicknessMeters);
    visitor(destination.crustalTotalThicknessMeters, source.crustalTotalThicknessMeters);
    visitor(destination.crustalTotalMassPerAreaKilogramsPerSquareMeter,
            source.crustalTotalMassPerAreaKilogramsPerSquareMeter);
    visitor(destination.crustalAiryElevationMeters, source.crustalAiryElevationMeters);
    visitor(destination.crustalHydrostaticMomentKilogramsPerMeter, source.crustalHydrostaticMomentKilogramsPerMeter);
    visitor(destination.crustalThermalResistanceSquareMeterKelvinPerWatt,
            source.crustalThermalResistanceSquareMeterKelvinPerWatt);
    visitor(destination.crustalUpperHalfThermalResistanceSquareMeterKelvinPerWatt,
            source.crustalUpperHalfThermalResistanceSquareMeterKelvinPerWatt);
    visitor(destination.flexuralDeflectionMeters, source.flexuralDeflectionMeters);
    visitor(destination.elevationMeters, source.elevationMeters);
    visitor(destination.mantleBuoyancyPotentialKelvin, source.mantleBuoyancyPotentialKelvin);
    visitor(destination.mantleVelocityEastMetersPerSecond, source.mantleVelocityEastMetersPerSecond);
    visitor(destination.mantleVelocityNorthMetersPerSecond, source.mantleVelocityNorthMetersPerSecond);
    visitor(destination.climatePotentialTemperatureWarmStartKelvin, source.climatePotentialTemperatureWarmStartKelvin);
    visitor(destination.oceanStreamfunctionWarmStartCubicMetersPerSecond,
            source.oceanStreamfunctionWarmStartCubicMetersPerSecond);
    visitor(destination.moisturePrecipitableWaterWarmStartKilogramsPerSquareMeter,
            source.moisturePrecipitableWaterWarmStartKilogramsPerSquareMeter);
    visitor(destination.plateVelocityEastMetersPerSecond, source.plateVelocityEastMetersPerSecond);
    visitor(destination.plateVelocityNorthMetersPerSecond, source.plateVelocityNorthMetersPerSecond);
    visitor(destination.strainRatePerSecond, source.strainRatePerSecond);
    visitor(destination.brittleDamage, source.brittleDamage);
    visitor(destination.lithosphereFabric, source.lithosphereFabric);
    visitor(destination.slabPullLoadKilogramsPerSquareMeter, source.slabPullLoadKilogramsPerSquareMeter);
    visitor(destination.slabPullForceNewtonsPerMeter, source.slabPullForceNewtonsPerMeter);
    visitor(destination.slabPullDirectionEast, source.slabPullDirectionEast);
    visitor(destination.slabPullDirectionNorth, source.slabPullDirectionNorth);
}

template <typename Visitor>
void visitStratigraphicLayerVectors(columnStratigraphy::StratigraphicHorizonLayer& destination,
                                    const columnStratigraphy::StratigraphicHorizonLayer& source, Visitor&& visitor) {
    visitor(destination.maficSilicateMassPerAreaKilogramsPerSquareMeter,
            source.maficSilicateMassPerAreaKilogramsPerSquareMeter);
    visitor(destination.felsicSilicateMassPerAreaKilogramsPerSquareMeter,
            source.felsicSilicateMassPerAreaKilogramsPerSquareMeter);
    visitor(destination.coarseClasticMassPerAreaKilogramsPerSquareMeter,
            source.coarseClasticMassPerAreaKilogramsPerSquareMeter);
    visitor(destination.fineClasticMassPerAreaKilogramsPerSquareMeter,
            source.fineClasticMassPerAreaKilogramsPerSquareMeter);
    visitor(destination.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter,
            source.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter);
    visitor(destination.evaporiteMassPerAreaKilogramsPerSquareMeter,
            source.evaporiteMassPerAreaKilogramsPerSquareMeter);
    visitor(destination.surfaceIronMassPerAreaKilogramsPerSquareMeter,
            source.surfaceIronMassPerAreaKilogramsPerSquareMeter);
    visitor(destination.poreFluidMassPerAreaKilogramsPerSquareMeter,
            source.poreFluidMassPerAreaKilogramsPerSquareMeter);
    visitor(destination.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter,
            source.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter);
    visitor(destination.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter,
            source.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter);
    visitor(destination.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter,
            source.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter);
    visitor(destination.porosityFraction, source.porosityFraction);
    visitor(destination.cementationFraction, source.cementationFraction);
    visitor(destination.brittleDamageFraction, source.brittleDamageFraction);
    visitor(destination.fabricCoherenceFraction, source.fabricCoherenceFraction);
    visitor(destination.fabricStrikeRadians, source.fabricStrikeRadians);
    visitor(destination.depositionLocalizationFraction, source.depositionLocalizationFraction);
    visitor(destination.transportSourceAzimuthRadians, source.transportSourceAzimuthRadians);
    visitor(destination.basalUnconformitySharpness, source.basalUnconformitySharpness);
    visitor(destination.depositionTimeGigayears, source.depositionTimeGigayears);
    visitor(destination.causalHistoryEventIdentifier, source.causalHistoryEventIdentifier);
}

template <typename Visitor>
void visitStratigraphyAndImpactVectors(PlanetColumns& destination, const PlanetColumns& source, Visitor&& visitor) {
    auto& destinationStratigraphy = destination.stratigraphy;
    const auto& sourceStratigraphy = source.stratigraphy;
    visitor(destinationStratigraphy.activeUnitCount, sourceStratigraphy.activeUnitCount);
    visitor(destinationStratigraphy.erosionHiatusPending, sourceStratigraphy.erosionHiatusPending);
    auto& destinationExposed = destinationStratigraphy.exposedSurface;
    const auto& sourceExposed = sourceStratigraphy.exposedSurface;
    visitor(destinationExposed.exposedThicknessMeters, sourceExposed.exposedThicknessMeters);
    visitor(destinationExposed.exposedCrystallineMaficFraction, sourceExposed.exposedCrystallineMaficFraction);
    visitor(destinationExposed.exposedCrystallineFelsicFraction, sourceExposed.exposedCrystallineFelsicFraction);
    visitor(destinationExposed.exposedCoarseClasticFraction, sourceExposed.exposedCoarseClasticFraction);
    visitor(destinationExposed.exposedFineClasticFraction, sourceExposed.exposedFineClasticFraction);
    visitor(destinationExposed.exposedCarbonateFraction, sourceExposed.exposedCarbonateFraction);
    visitor(destinationExposed.exposedEvaporiteFraction, sourceExposed.exposedEvaporiteFraction);
    visitor(destinationExposed.exposedCementationFraction, sourceExposed.exposedCementationFraction);
    auto& destinationTotals = destinationStratigraphy.evaporiteAndSoluteTotals;
    const auto& sourceTotals = sourceStratigraphy.evaporiteAndSoluteTotals;
    visitor(destinationTotals.evaporiteMassPerAreaKilogramsPerSquareMeter,
            sourceTotals.evaporiteMassPerAreaKilogramsPerSquareMeter);
    visitor(destinationTotals.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter,
            sourceTotals.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter);
    visitor(destinationTotals.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter,
            sourceTotals.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter);
    visitor(destinationTotals.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter,
            sourceTotals.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter);
    for (std::size_t layerIndex = 0U; layerIndex < sourceStratigraphy.layers.size(); ++layerIndex) {
        visitStratigraphicLayerVectors(destinationStratigraphy.layers[layerIndex],
                                       sourceStratigraphy.layers[layerIndex], visitor);
    }

    auto& destinationImpacts = destination.impactCraters;
    const auto& sourceImpacts = source.impactCraters;
    visitor(destinationImpacts.cellImpactFluencePerSquareKilometer, sourceImpacts.cellImpactFluencePerSquareKilometer);
    visitor(destinationImpacts.cellImpactBurialDepthMeters, sourceImpacts.cellImpactBurialDepthMeters);
    visitor(destinationImpacts.cellImpactDegradation, sourceImpacts.cellImpactDegradation);
    visitor(destinationImpacts.cellImpactHistoryTracks, sourceImpacts.cellImpactHistoryTracks);
    visitor(destinationImpacts.cellMesoscaleBandFluencePerSquareKilometer,
            sourceImpacts.cellMesoscaleBandFluencePerSquareKilometer);
    visitor(destinationImpacts.cellMesoscaleBandReferenceFluencePerSquareKilometer,
            sourceImpacts.cellMesoscaleBandReferenceFluencePerSquareKilometer);
    visitor(destinationImpacts.cellMesoscaleBandHistoryTracks, sourceImpacts.cellMesoscaleBandHistoryTracks);
    visitor(destinationImpacts.cellSurfaceGenerationId, sourceImpacts.cellSurfaceGenerationId);
    visitor(destinationImpacts.cellMaterialOriginX, sourceImpacts.cellMaterialOriginX);
    visitor(destinationImpacts.cellMaterialOriginY, sourceImpacts.cellMaterialOriginY);
    visitor(destinationImpacts.cellMaterialOriginZ, sourceImpacts.cellMaterialOriginZ);
}

} // namespace

void copyPlanetColumnsInto(const PlanetColumns& source, PlanetColumns& destination, core::WorkQueue* workQueue) {
    if (&source == &destination) {
        return;
    }

    destination.revision = source.revision;
    destination.grid = source.grid;
    destination.parameters = source.parameters;
    destination.core = source.core;
    destination.atmosphere = source.atmosphere;
    destination.elapsedSeconds = source.elapsedSeconds;
    destination.mantleMechanicalDissipationRemainderJoules = source.mantleMechanicalDissipationRemainderJoules;
    destination.cumulativeRadiatedEnergyJoules = source.cumulativeRadiatedEnergyJoules;
    destination.cumulativeRadiatedEnergyCompensationJoules = source.cumulativeRadiatedEnergyCompensationJoules;
    destination.cumulativeSolarInputEnergyJoules = source.cumulativeSolarInputEnergyJoules;
    destination.cumulativeSolarInputEnergyCompensationJoules = source.cumulativeSolarInputEnergyCompensationJoules;
    destination.cumulativeRadiogenicHeatJoules = source.cumulativeRadiogenicHeatJoules;
    destination.cumulativeRadiogenicHeatCompensationJoules = source.cumulativeRadiogenicHeatCompensationJoules;
    destination.cumulativeMechanicalToInternalWorkJoules = source.cumulativeMechanicalToInternalWorkJoules;
    destination.cumulativeMechanicalToInternalWorkCompensationJoules =
        source.cumulativeMechanicalToInternalWorkCompensationJoules;
    destination.cumulativeViscousMechanicalDissipationJoules = source.cumulativeViscousMechanicalDissipationJoules;
    destination.cumulativeViscousMechanicalDissipationCompensationJoules =
        source.cumulativeViscousMechanicalDissipationCompensationJoules;
    destination.cumulativeBuoyancyMechanicalWorkJoules = source.cumulativeBuoyancyMechanicalWorkJoules;
    destination.cumulativeBuoyancyMechanicalWorkCompensationJoules =
        source.cumulativeBuoyancyMechanicalWorkCompensationJoules;
    destination.cumulativeSegregatedCoreIronMassKilograms = source.cumulativeSegregatedCoreIronMassKilograms;
    destination.cumulativeSegregatedCoreIronMassCompensationKilograms =
        source.cumulativeSegregatedCoreIronMassCompensationKilograms;
    destination.bolideLedger = source.bolideLedger;

    destination.stratigraphy.columnCount = source.stratigraphy.columnCount;
    destination.stratigraphy.deferExposedSurfaceRefresh = source.stratigraphy.deferExposedSurfaceRefresh;
    destination.stratigraphy.layers.resize(source.stratigraphy.layers.size());

    auto& destinationImpacts = destination.impactCraters;
    const auto& sourceImpacts = source.impactCraters;
    destinationImpacts.bombardmentSeed = sourceImpacts.bombardmentSeed;
    destinationImpacts.elapsedBombardmentSeconds = sourceImpacts.elapsedBombardmentSeconds;
    destinationImpacts.elapsedBombardmentWholeSeconds = sourceImpacts.elapsedBombardmentWholeSeconds;
    destinationImpacts.elapsedBombardmentFractionalSeconds = sourceImpacts.elapsedBombardmentFractionalSeconds;
    destinationImpacts.referenceGravityMetersPerSecondSquared = sourceImpacts.referenceGravityMetersPerSecondSquared;
    destinationImpacts.cumulativeImpactorAccretedMassKilograms = sourceImpacts.cumulativeImpactorAccretedMassKilograms;
    destinationImpacts.cumulativeImpactorDeliveredKineticEnergyJoules =
        sourceImpacts.cumulativeImpactorDeliveredKineticEnergyJoules;
    destinationImpacts.cumulativeImpactMeltVolumeCubicMeters = sourceImpacts.cumulativeImpactMeltVolumeCubicMeters;
    destinationImpacts.macroCraters = sourceImpacts.macroCraters;

    const std::size_t cellCount = source.columnCount();
    const auto prepareDestinationVector =
        [cellCount]<typename ElementType>(std::vector<ElementType>& destinationVector,
                                          const std::vector<ElementType>& sourceVector) {
            if (sourceVector.size() == cellCount) {
                if (destinationVector.size() != cellCount) {
                    destinationVector.resize(cellCount);
                }
            } else {
                destinationVector.assign(sourceVector.begin(), sourceVector.end());
            }
        };
    visitPlanetColumnPrimaryVectors(destination, source, prepareDestinationVector);
    visitStratigraphyAndImpactVectors(destination, source, prepareDestinationVector);

    if (cellCount == 0U) {
        return;
    }

    const std::size_t chunkSize = chooseDeterministicColumnChunkSize(cellCount);
    core::WorkQueue* activeQueue = (cellCount >= 4096U) ? workQueue : nullptr;
    dispatchDeterministicChunks(
        cellCount, chunkSize, activeQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            const std::size_t elementCount = endIndex - beginIndex;
            const auto copyChunk = [cellCount, beginIndex, elementCount]<typename ElementType>(
                                       std::vector<ElementType>& destinationVector,
                                       const std::vector<ElementType>& sourceVector) noexcept {
                static_assert(std::is_trivially_copyable_v<ElementType>);
                if (sourceVector.size() == cellCount) {
                    std::memcpy(destinationVector.data() + beginIndex, sourceVector.data() + beginIndex,
                                elementCount * sizeof(ElementType));
                }
            };
            visitPlanetColumnPrimaryVectors(destination, source, copyChunk);
            visitStratigraphyAndImpactVectors(destination, source, copyChunk);
        });
}

} // namespace derivean::simulation::planetColumns
