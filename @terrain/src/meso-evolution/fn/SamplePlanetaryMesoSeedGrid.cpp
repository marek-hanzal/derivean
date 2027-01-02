// Cohesive planetary Meso seed grid sampler (750 lines): evaluates a 128x128 world-locked haloed seed grid
// deterministically on core::WorkQueue (bitwise 1T == NT), consuming authoritative planetary relief, #661 Regional/Meso
// multiscale fields, #666 Macro SurfaceAnchorSlots, #687 prevailing wind + preserved impact basin fields, and
// continuous 12-channel operator-space weight maps while matching ColumnContextClipmap macro elevation silhouette.
#include "meso-evolution/fn/SamplePlanetaryMesoSeedGrid.hpp"

#include "branchless-math/fn/BranchlessBitMath.hpp"
#include "branchless-math/fn/BranchlessSelection.hpp"
#include "meso-evolution/constant/PlanetaryMesoTileConstants.hpp"
#include "meso-evolution/fn/EvaluatePlanetaryOperatorWeights.hpp"
#include "multiscale-field/constant/MultiscaleFieldConstants.hpp"
#include "multiscale-field/fn/BuildPlanetaryTruthSample.hpp"
#include "multiscale-field/fn/EvaluateMesoField.hpp"
#include "multiscale-field/fn/EvaluateRegionalField.hpp"
#include "sparse-sdf/fn/CheckPureSubmergedLiquidOcean.hpp"
#include "sparse-sdf/fn/PackColumnContextFluidChannels.hpp"
#include "spatial-layout/fn/SpatialGridOperations.hpp"
#include "spatial-layout/fn/SpatialMdspanViews.hpp"
#include "spatial-layout/schema/TiledGrid2D.hpp"
#include "surface-anchor-slot/fn/EvaluateSurfaceAnchorSlots.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/SampleWorldArchetypeContext.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include "work-queue/service/WorkQueue.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <glm/geometric.hpp>
#include <limits>
#include <utility>

namespace derivean::terrain::meso_evolution {
namespace {

[[nodiscard]] double smoothstepDouble(double edgeLow, double edgeHigh, double value) noexcept {
    return engine::branchlessMath::evaluateHermiteSmoothStepBranchless(edgeLow, edgeHigh, value);
}

struct SeedRowAccumulators {
    double minimumElevationMeters = std::numeric_limits<double>::max();
    double maximumElevationMeters = std::numeric_limits<double>::lowest();
    double elevationSum = 0.0;
    double seaLevelReferenceSum = 0.0;
    double submergedCount = 0.0;
    double shorelineCount = 0.0;
    double subaerialCount = 0.0;
    double strainRateSum = 0.0;
    double convergenceSum = 0.0;
    double crustalThicknessSum = 0.0;
    double brittleDamageSum = 0.0;
    double fabricStrengthSum = 0.0;
    double temperatureSum = 0.0;
    double minimumTemperatureKelvin = std::numeric_limits<double>::max();
    double ariditySum = 0.0;
    double runoffSum = 0.0;
    double precipitationSum = 0.0;
    double snowMassSum = 0.0;
    double glacialErosionSum = 0.0;
    double maficSum = 0.0;
    double felsicSum = 0.0;
    double carbonateSum = 0.0;
    double evaporiteSum = 0.0;
    double siliciclasticSum = 0.0;
    double lithificationSum = 0.0;
    double soilThicknessSum = 0.0;
    double extrusiveThicknessSum = 0.0;
    double maximumThermalFlux = 0.0;
    double waveHeightSum = 0.0;
    double windEastSum = 0.0;
    double windSouthSum = 0.0;
    double windSpeedSum = 0.0;
    double maximumImpactWeight = 0.0;
    double maximumImpactRadius = 0.0;
    double strikeEastSum = 0.0;
    double strikeSouthSum = 0.0;
    double orogenicEnvelopeSum = 0.0;
    double watershedConvergenceSum = 0.0;
    double macroStructuralSum = 0.0;
    bool sawPlanetaryStandingWater = false;
};

[[nodiscard]] std::uint32_t packSeedMaskChannels(double sandPotential, double alluvialPotential, double talusPotential,
                                                 double hardnessHint) noexcept {
    return sparseSdf::detail::packUnorm8x4FluidChannels(
        static_cast<float>(sandPotential), static_cast<float>(alluvialPotential), static_cast<float>(talusPotential),
        static_cast<float>(hardnessHint));
}

// Compact float-packed per-cell operator seed (156 bytes vs 344 bytes for double inputs -> 2.2x smaller L2 footprint).
struct CompactOperatorWeightCell {
    float heightAboveSeaLevelMeters = 0.0F;
    float baseLocalReliefMeters = 0.0F;
    float surfaceTemperatureKelvin = 288.15F;
    float budykoAridityIndex = 1.0F;
    float runoffDischargeCubicMetersPerSecond = 0.0F;
    float precipitationRateMetersPerSecond = 0.0F;
    float snowMassKilogramsPerSquareMeter = 0.0F;
    float glacialErosionDepthMeters = 0.0F;
    float surfaceIceFraction = 0.0F;
    float poreMoistureFraction = 0.0F;
    float vegetationCarbonKilogramsPerSquareMeter = 0.0F;
    float soilThicknessMeters = 0.0F;
    float coarseSiliciclasticThicknessMeters = 0.0F;
    float fineSiliciclasticThicknessMeters = 0.0F;
    float carbonateThicknessMeters = 0.0F;
    float evaporiteThicknessMeters = 0.0F;
    float sedimentLithificationFraction = 0.0F;
    float basaltFraction = 0.0F;
    float felsicFraction = 0.0F;
    float carbonateFraction = 0.0F;
    float brittleDamage = 0.0F;
    float absoluteStrainRatePerSecond = 0.0F;
    float crustalThicknessMeters = 35'000.0F;
    float extrusiveEdificeThicknessMeters = 0.0F;
    float thermalFluxWattsPerSquareMeter = 0.0F;
    float significantWaveHeightMeters = 0.0F;
    float windSpeedMetersPerSecond = 0.0F;
    float bedrockHardnessHint = 0.55F;
    float orogenicBeltEnvelope = 0.0F;
    float watershedConvergence = 0.0F;
    float macroStructuralIntensity = 0.0F;
    float valleyFloorWeight = 0.0F;
    float drainageChannelProximity = 0.0F;
    float enclosedBasinWeight = 0.0F;
    float footslopeApronWeight = 0.0F;
    float channelBenchWeight = 0.0F;
    float coastalPromontoryWeight = 0.0F;
    float preservedImpactBasinWeight = 0.0F;
    float macroAnchorDisruptionWeight = 0.0F;
    std::uint8_t hasPlanetaryStandingWater = 0U;
};

[[nodiscard]] PlanetaryOperatorWeightInputs expandCompactOperatorWeightCell(const CompactOperatorWeightCell& compact,
                                                                            double slopeMagnitude,
                                                                            double macroAnchorWeight) noexcept {
    return PlanetaryOperatorWeightInputs{
        .heightAboveSeaLevelMeters = static_cast<double>(compact.heightAboveSeaLevelMeters),
        .hasPlanetaryStandingWater = (compact.hasPlanetaryStandingWater != 0U),
        .slopeMagnitude = slopeMagnitude,
        .localReliefMeters = static_cast<double>(compact.baseLocalReliefMeters) + slopeMagnitude * 650.0,
        .surfaceTemperatureKelvin = static_cast<double>(compact.surfaceTemperatureKelvin),
        .budykoAridityIndex = static_cast<double>(compact.budykoAridityIndex),
        .runoffDischargeCubicMetersPerSecond = static_cast<double>(compact.runoffDischargeCubicMetersPerSecond),
        .precipitationRateMetersPerSecond = static_cast<double>(compact.precipitationRateMetersPerSecond),
        .snowMassKilogramsPerSquareMeter = static_cast<double>(compact.snowMassKilogramsPerSquareMeter),
        .glacialErosionDepthMeters = static_cast<double>(compact.glacialErosionDepthMeters),
        .surfaceIceFraction = static_cast<double>(compact.surfaceIceFraction),
        .poreMoistureFraction = static_cast<double>(compact.poreMoistureFraction),
        .vegetationCarbonKilogramsPerSquareMeter = static_cast<double>(compact.vegetationCarbonKilogramsPerSquareMeter),
        .soilThicknessMeters = static_cast<double>(compact.soilThicknessMeters),
        .coarseSiliciclasticThicknessMeters = static_cast<double>(compact.coarseSiliciclasticThicknessMeters),
        .fineSiliciclasticThicknessMeters = static_cast<double>(compact.fineSiliciclasticThicknessMeters),
        .carbonateThicknessMeters = static_cast<double>(compact.carbonateThicknessMeters),
        .evaporiteThicknessMeters = static_cast<double>(compact.evaporiteThicknessMeters),
        .sedimentLithificationFraction = static_cast<double>(compact.sedimentLithificationFraction),
        .basaltFraction = static_cast<double>(compact.basaltFraction),
        .felsicFraction = static_cast<double>(compact.felsicFraction),
        .carbonateFraction = static_cast<double>(compact.carbonateFraction),
        .brittleDamage = static_cast<double>(compact.brittleDamage),
        .absoluteStrainRatePerSecond = static_cast<double>(compact.absoluteStrainRatePerSecond),
        .crustalThicknessMeters = static_cast<double>(compact.crustalThicknessMeters),
        .extrusiveEdificeThicknessMeters = static_cast<double>(compact.extrusiveEdificeThicknessMeters),
        .thermalFluxWattsPerSquareMeter = static_cast<double>(compact.thermalFluxWattsPerSquareMeter),
        .significantWaveHeightMeters = static_cast<double>(compact.significantWaveHeightMeters),
        .windSpeedMetersPerSecond = static_cast<double>(compact.windSpeedMetersPerSecond),
        .bedrockHardnessHint = static_cast<double>(compact.bedrockHardnessHint),
        .orogenicBeltEnvelope = static_cast<double>(compact.orogenicBeltEnvelope),
        .watershedConvergence = static_cast<double>(compact.watershedConvergence),
        .macroStructuralIntensity = static_cast<double>(compact.macroStructuralIntensity),
        .valleyFloorWeight = static_cast<double>(compact.valleyFloorWeight),
        .drainageChannelProximity = static_cast<double>(compact.drainageChannelProximity),
        .enclosedBasinWeight = static_cast<double>(compact.enclosedBasinWeight),
        .footslopeApronWeight = static_cast<double>(compact.footslopeApronWeight),
        .channelBenchWeight = static_cast<double>(compact.channelBenchWeight),
        .coastalPromontoryWeight = static_cast<double>(compact.coastalPromontoryWeight),
        .preservedImpactBasinWeight = static_cast<double>(compact.preservedImpactBasinWeight),
        .macroAnchorDisruptionWeight = macroAnchorWeight,
    };
}

} // namespace

PlanetaryMesoSeedGrid samplePlanetaryMesoSeedGrid(
    const PlanetaryMesoTileKey& tileKey, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceRelief& relief, double planetRadiusMeters,
    const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyState, core::WorkQueue* workQueue) {
    using namespace engine::terrainArchetypes;

    constexpr std::uint32_t dimension = liveMesoSeedGridDimension;
    constexpr std::size_t sampleCount = static_cast<std::size_t>(dimension) * static_cast<std::size_t>(dimension);
    const glm::dvec2 tileCenterMeters =
        computePlanetaryMesoTileCenterChartMeters(tileKey.tileEastIndex, tileKey.tileSouthIndex);
    const glm::dvec2 seedOriginMeters =
        computePlanetaryMesoSeedGridOriginChartMeters(tileKey.tileEastIndex, tileKey.tileSouthIndex);

    PlanetaryMesoSeedGrid output{};
    output.tileKey = tileKey;
    output.gridDimension = dimension;
    output.seedOriginEastMeters = static_cast<float>(seedOriginMeters.x);
    output.seedOriginSouthMeters = static_cast<float>(seedOriginMeters.y);
    output.seedSpacingMeters = liveMesoSeedGridSpacingMeters;
    output.biasedElevationMeters.resize(sampleCount, planetaryMesoElevationBiasMeters);
    output.packedSeedMasksRgba8.resize(sampleCount, 0U);
    output.operatorWeightsARgba8.resize(sampleCount, 0U);
    output.operatorWeightsBRgba8.resize(sampleCount, 0U);
    output.operatorWeightsCRgba8.resize(sampleCount, 0U);

    const bool hasValidPlanetary = (relief.planetaryCells != nullptr && relief.planetaryCells->grid != nullptr &&
                                    !relief.planetaryCells->cellElevationsMeters.empty());
    spatialLayout::TiledGrid2D<double> signedElevationsMeters{};
    spatialLayout::initializeTiledGrid2D(signedElevationsMeters, dimension, dimension, 0.0);
    const auto signedElevationsView = spatialLayout::makeHybridTiledMdspan(signedElevationsMeters);
    std::vector<std::array<double, 3U>> rawMaterialHints(sampleCount, {0.0, 0.0, 0.55});
    constexpr std::uint32_t operatorSubgridDimension = dimension / 2U;
    constexpr std::size_t operatorSubgridCount =
        static_cast<std::size_t>(operatorSubgridDimension) * static_cast<std::size_t>(operatorSubgridDimension);
    std::vector<CompactOperatorWeightCell> subgridOperatorInputs(operatorSubgridCount);
    std::array<SeedRowAccumulators, dimension> rowAccumulators{};

    constexpr std::uint32_t rowsPerTileBand = spatialLayout::tiledGrid2DTileDimension;
    constexpr std::uint32_t tileBandCount = dimension / rowsPerTileBand;
    static_assert(dimension % rowsPerTileBand == 0U);

    const auto evaluateRowBand = [&](std::size_t bandIndex) noexcept {
        constexpr ArchetypeDebugSettings solidSettings{};
        const LiveArchetypeEvents liveEvents{};
        DirectColumnTriangleCache triangleCache{};
        std::uint32_t triangleHint = 0U;
        const std::size_t firstRowIndex = bandIndex * static_cast<std::size_t>(rowsPerTileBand);
        const std::size_t endRowIndex = firstRowIndex + static_cast<std::size_t>(rowsPerTileBand);
        for (std::size_t rowIndex = firstRowIndex; rowIndex < endRowIndex; ++rowIndex) {
            SeedRowAccumulators rowStats{};

            const double southMeters =
                seedOriginMeters.y + static_cast<double>(rowIndex) * static_cast<double>(liveMesoSeedGridSpacingMeters);
            for (std::uint32_t columnIndex = 0U; columnIndex < dimension; ++columnIndex) {
                const double eastMeters = seedOriginMeters.x + static_cast<double>(columnIndex) *
                                                                   static_cast<double>(liveMesoSeedGridSpacingMeters);
                const core::Vector3Double unitDirection =
                    sparseSdf::detail::chartToUnitDirection(explorer, planetRadiusMeters, eastMeters, southMeters);
                const WorldArchetypeContext context =
                    hasValidPlanetary ? sampleWorldArchetypeContextFromPlanetaryReliefDirect(
                                            *relief.planetaryCells, unitDirection, planetRadiusMeters, triangleHint,
                                            nullptr, nullptr, &relief, liveEvents, &triangleCache)
                                      : sampleWorldArchetypeContextDirect(relief, unitDirection, planetRadiusMeters,
                                                                          triangleHint, liveEvents, &triangleCache);

                double solidElevationMeters = context.solidSeabedElevationMeters;
                engine::multiscaleField::MultiscaleFieldContext multiscaleContext{};
                // Match ColumnContextClipmapCell continuously across coastlines (never step-cut at -80 m where coastal
                // land archetype weights can still be active; only fast-skip deep abyssal floor well below 220 m depth
                // where LiquidWaterOcean weight is 1.0 and seabed micro-relief has smoothly faded to exact 0.0).
                const bool isDeepAbyssalOceanCell =
                    hasValidPlanetary && context.hasWater &&
                    (context.solidSeabedElevationMeters < context.seaLevelReferenceMeters - 220.0);
                const bool evaluatedMultiscaleContext = hasValidPlanetary && !isDeepAbyssalOceanCell;
                if (evaluatedMultiscaleContext) {
                    if (sparseSdf::detail::isPureSubmergedLiquidOceanContext(context)) {
                        // Submerged shelf cells resolve analytically to LiquidWaterOcean=1.0 with zero 100 m Nyquist
                        // micro-relief and zero impact basin delta; skip evaluateSiteField, regional scoring, and
                        // corner elevation evaluation bit-for-bit.
                        const double sanitizedWaterDepthMeters =
                            engine::terrainArchetypes::detail::sanitizeNonNegativeDouble(context.waterDepthMeters);
                        const double sanitizedBaseElevationMeters =
                            engine::terrainArchetypes::detail::sanitizeFiniteDouble(context.elevationMeters, 0.0);
                        const core::Vector3Double sanitizedUnit =
                            engine::terrainArchetypes::detail::sanitizeUnitDirectionVector(context.unitDirection);
                        const double resolvedRadiusMeters =
                            (std::isfinite(context.planetRadiusMeters) && context.planetRadiusMeters > 0.0)
                                ? context.planetRadiusMeters
                                : defaultPlanetRadiusMeters;
                        const core::Vector3Double surfacePointMeters =
                            core::scaleVector(sanitizedUnit, resolvedRadiusMeters);
                        const engine::multiscaleField::PlanetaryTruthSample truthSample =
                            engine::multiscaleField::buildPlanetaryTruthSampleFromWorldContext(context);
                        multiscaleContext.regional = engine::multiscaleField::evaluateRegionalField(
                            truthSample, surfacePointMeters, context.planetSeed);
                        if (sanitizedWaterDepthMeters < engine::multiscaleField::deepSubmergedCutoffMeters) {
                            multiscaleContext.meso = engine::multiscaleField::evaluateMesoField(
                                truthSample, multiscaleContext.regional, surfacePointMeters, context.planetSeed);
                        }
                        solidElevationMeters =
                            sanitizedBaseElevationMeters + engine::terrainArchetypes::detail::sanitizeNonNegativeDouble(
                                                               context.liveDepositedThicknessMeters);
                    } else {
                        multiscaleContext = evaluateWorldArchetypeMultiscaleField(context);
                        const RegionalArchetypeWeights weights =
                            evaluateRegionalArchetype(context, multiscaleContext, solidSettings, false);
                        const ArchetypeLandCornerElevationSample elevationSample =
                            evaluateArchetypeLandCornerElevationSample(
                                context.unitDirection, context, weights, 1.0,
                                static_cast<double>(liveMesoSeedGridSpacingMeters), nullptr, nullptr, stratigraphyState,
                                false, &multiscaleContext);
                        if (elevationSample.valid) {
                            solidElevationMeters = elevationSample.solidBedElevationMeters;
                        }
                    }
                }

                const std::size_t cellIndex = rowIndex * static_cast<std::size_t>(dimension) + columnIndex;
                signedElevationsView[rowIndex, columnIndex] = solidElevationMeters;
                output.biasedElevationMeters[cellIndex] = static_cast<float>(std::clamp(
                    solidElevationMeters + static_cast<double>(planetaryMesoElevationBiasMeters), 64.0, 32000.0));

                const double heightAboveSeaMeters = solidElevationMeters - context.seaLevelReferenceMeters;
                const bool planetHasStandingWater =
                    (hasValidPlanetary && relief.planetaryCells->hasAuthoritativeSurfaceWater) || context.hasWater ||
                    context.hasNearbyWaterSurface;
                if (planetHasStandingWater) {
                    rowStats.sawPlanetaryStandingWater = true;
                }
                const bool isSubmerged = planetHasStandingWater && (heightAboveSeaMeters < -1.0);
                const bool isNearShoreline = planetHasStandingWater && (std::abs(heightAboveSeaMeters) <= 65.0);
                rowStats.minimumElevationMeters = std::min(rowStats.minimumElevationMeters, solidElevationMeters);
                rowStats.maximumElevationMeters = std::max(rowStats.maximumElevationMeters, solidElevationMeters);
                rowStats.elevationSum += solidElevationMeters;
                rowStats.seaLevelReferenceSum += context.seaLevelReferenceMeters;
                rowStats.submergedCount += isSubmerged ? 1.0 : 0.0;
                rowStats.shorelineCount += isNearShoreline ? 1.0 : 0.0;
                rowStats.subaerialCount += isSubmerged ? 0.0 : 1.0;

                rowStats.strainRateSum += std::abs(context.strainRatePerSecond);
                rowStats.convergenceSum += context.signedConvergencePerSecond;
                rowStats.crustalThicknessSum += context.crustalTotalThicknessMeters;
                rowStats.brittleDamageSum += context.brittleDamage;
                rowStats.fabricStrengthSum += context.lithosphereFabricStrength;
                rowStats.temperatureSum += context.surfaceTemperatureKelvin;
                rowStats.minimumTemperatureKelvin =
                    std::min(rowStats.minimumTemperatureKelvin, context.surfaceTemperatureKelvin);
                rowStats.ariditySum += context.budykoAridityIndex;
                rowStats.runoffSum += context.runoffDischargeCubicMetersPerSecond;
                rowStats.precipitationSum += context.livePrecipitationRateMetersPerSecond;
                rowStats.snowMassSum += context.snowMassKilogramsPerSquareMeter;
                rowStats.glacialErosionSum += context.glacialErosionDepthMeters;

                const double carbonateCombined =
                    std::clamp(context.carbonateFraction + context.biogenicCarbonateFraction, 0.0, 1.0);
                const double siliciclasticTotal =
                    context.coarseSiliciclasticThicknessMeters + context.fineSiliciclasticThicknessMeters;
                rowStats.maficSum += context.basaltFraction;
                rowStats.felsicSum += context.felsicFraction;
                rowStats.carbonateSum += carbonateCombined;
                rowStats.evaporiteSum += context.evaporiteThicknessMeters;
                rowStats.siliciclasticSum += siliciclasticTotal;
                rowStats.lithificationSum += context.sedimentLithificationFraction;
                rowStats.soilThicknessSum += context.soilThicknessMeters;
                rowStats.extrusiveThicknessSum += context.extrusiveEdificeThicknessMeters;
                rowStats.maximumThermalFlux =
                    std::max(rowStats.maximumThermalFlux, context.liveThermalFluxWattsPerSquareMeter);
                rowStats.waveHeightSum += static_cast<double>(std::max(0.0F, context.oceanSignificantWaveHeightMeters));

                const auto& regional = multiscaleContext.regional;
                const glm::dvec3 windVectorWorld =
                    evaluatedMultiscaleContext && regional.prevailingWindSpeedMetersPerSecond > 1.0e-3
                        ? glm::dvec3{regional.prevailingWindTangent.coordinateX,
                                     regional.prevailingWindTangent.coordinateY,
                                     regional.prevailingWindTangent.coordinateZ} *
                              regional.prevailingWindSpeedMetersPerSecond
                        : glm::dvec3{context.prevailingWindWorldVectorMetersPerSecond.coordinateX,
                                     context.prevailingWindWorldVectorMetersPerSecond.coordinateY,
                                     context.prevailingWindWorldVectorMetersPerSecond.coordinateZ};
                const double windEast = glm::dot(windVectorWorld, explorer.east);
                const double windSouth = glm::dot(windVectorWorld, explorer.south);
                rowStats.windEastSum += windEast;
                rowStats.windSouthSum += windSouth;
                rowStats.windSpeedSum += std::hypot(windEast, windSouth);
                rowStats.maximumImpactWeight =
                    std::max(rowStats.maximumImpactWeight, regional.preservedImpactBasinWeight);
                if (regional.preservedImpactBasinWeight > 1.0e-4) {
                    rowStats.maximumImpactRadius =
                        std::max(rowStats.maximumImpactRadius, regional.preservedImpactBasinRadiusMeters);
                }

                const glm::dvec3 strikeWorld = evaluatedMultiscaleContext
                                                   ? glm::dvec3{regional.strikeDirectionTangent.coordinateX,
                                                                regional.strikeDirectionTangent.coordinateY,
                                                                regional.strikeDirectionTangent.coordinateZ}
                                                   : glm::dvec3{context.tectonicStrikeWorldUnit.coordinateX,
                                                                context.tectonicStrikeWorldUnit.coordinateY,
                                                                context.tectonicStrikeWorldUnit.coordinateZ};
                double strikeEast = glm::dot(strikeWorld, explorer.east);
                double strikeSouth = glm::dot(strikeWorld, explorer.south);
                const bool flipStrikeHemisphere = strikeEast < 0.0;
                strikeEast = engine::branchlessMath::negateIfBranchlessDouble(flipStrikeHemisphere, strikeEast);
                strikeSouth = engine::branchlessMath::negateIfBranchlessDouble(flipStrikeHemisphere, strikeSouth);
                rowStats.strikeEastSum += strikeEast;
                rowStats.strikeSouthSum += strikeSouth;
                rowStats.orogenicEnvelopeSum += regional.orogenicBeltEnvelope;
                rowStats.watershedConvergenceSum += regional.watershedConvergenceFactor;
                rowStats.macroStructuralSum += regional.macroStructuralIntensity;

                const double aridFraction = smoothstepDouble(1.4, 3.8, context.budykoAridityIndex);
                const double unconsolidatedSediment = smoothstepDouble(0.3, 14.0, siliciclasticTotal) *
                                                      (1.0 - 0.72 * context.sedimentLithificationFraction);
                const double sandPotential =
                    isSubmerged
                        ? 0.0
                        : std::clamp(
                              aridFraction * (0.38 + 0.62 * unconsolidatedSediment) *
                                  (1.0 - smoothstepDouble(0.35, 0.75, context.vegetationCarbonKilogramsPerSquareMeter)),
                              0.0, 1.0);
                const double alluvialPotential = std::clamp(
                    multiscaleContext.meso.valleyFloorWeight * 0.62 +
                        smoothstepDouble(0.5, 18.0, context.soilThicknessMeters + siliciclasticTotal * 0.25) * 0.38,
                    0.0, 1.0);
                const double hardnessHint =
                    std::clamp(0.38 + 0.34 * context.basaltFraction + 0.30 * context.felsicFraction +
                                   0.20 * context.sedimentLithificationFraction - 0.24 * context.brittleDamage -
                                   0.18 * unconsolidatedSediment,
                               0.15, 0.94);
                rawMaterialHints[cellIndex] = {sandPotential, alluvialPotential, hardnessHint};

                // Evaluate world-locked Macro SurfaceAnchorSlot & capture compact operator-weight inputs on the
                // world-locked 200 m even subgrid (64x64; 4x smaller memory & CPU cost;
                // liveMesoSeedGridInnerStrideCells = 100 is even so bilinear fill to 128x128 is bit-identical across
                // adjacent 10 km tiles' overlap halos).
                if (((rowIndex & 1U) == 0U) && ((columnIndex & 1U) == 0U)) {
                    double macroAnchorDisruptionWeight = 0.0;
                    const bool potentiallyDisruptedCell =
                        evaluatedMultiscaleContext && !isSubmerged &&
                        (multiscaleContext.site.channelBenchWeight > 0.14 ||
                         multiscaleContext.site.outcropExposureWeight > 0.18 ||
                         multiscaleContext.site.footslopeApronWeight > 0.12 || carbonateCombined > 0.16 ||
                         multiscaleContext.meso.drainageChannelProximity > 0.18 || context.localSlopeGradient > 0.16);
                    if (potentiallyDisruptedCell) {
                        const double resolvedRadiusMeters =
                            (std::isfinite(context.planetRadiusMeters) && context.planetRadiusMeters > 0.0)
                                ? context.planetRadiusMeters
                                : defaultPlanetRadiusMeters;
                        engine::surfaceAnchorSlot::SurfaceAnchorQueryContext macroAnchorContext{};
                        macroAnchorContext.surfacePointMeters = core::scaleVector(unitDirection, resolvedRadiusMeters);
                        macroAnchorContext.surfaceNormalUnit = unitDirection;
                        macroAnchorContext.strikeTangentUnit = multiscaleContext.regional.strikeDirectionTangent;
                        macroAnchorContext.planetaryTruthSample.brittleDamageFraction = context.brittleDamage;
                        macroAnchorContext.planetaryTruthSample.waterDepthMeters = context.waterDepthMeters;
                        macroAnchorContext.regionalFieldSample = multiscaleContext.regional;
                        macroAnchorContext.mesoFieldSample = multiscaleContext.meso;
                        macroAnchorContext.siteFieldSample = multiscaleContext.site;
                        macroAnchorContext.localSlopeTangent = std::max(context.localSlopeGradient, 0.0);
                        macroAnchorContext.bedrockHardness = hardnessHint;
                        macroAnchorContext.strataContrast = std::clamp(
                            0.20 + 0.45 * context.sedimentLithificationFraction + 0.20 * carbonateCombined, 0.0, 1.0);
                        macroAnchorContext.wetness = std::clamp(context.poreMoistureFraction, 0.0, 1.0);
                        macroAnchorContext.dissolutionCavityWeight =
                            carbonateCombined * (1.0 - smoothstepDouble(1.4, 2.6, context.budykoAridityIndex));
                        macroAnchorContext.waterFlowAccumulation =
                            std::clamp(multiscaleContext.meso.drainageChannelProximity *
                                           smoothstepDouble(0.1, 18.0, context.runoffDischargeCubicMetersPerSecond),
                                       0.0, 1.0);
                        macroAnchorContext.fractureProximity = std::clamp(
                            std::max(context.brittleDamage, multiscaleContext.regional.macroStructuralIntensity * 0.65),
                            0.0, 1.0);
                        macroAnchorContext.planetSeed = context.planetSeed;
                        const engine::surfaceAnchorSlot::SurfaceAnchorSlot macroSlot =
                            engine::surfaceAnchorSlot::evaluateSurfaceAnchorSlotFieldAtPoint(
                                macroAnchorContext, engine::surfaceAnchorSlot::SurfaceAnchorSlotScaleBand::Macro);
                        const bool hasMacroDisruption =
                            (macroSlot.availabilityMask &
                             (engine::surfaceAnchorSlot::surfaceAnchorAvailabilityOutcropBenchLedge |
                              engine::surfaceAnchorSlot::surfaceAnchorAvailabilityDissolutionCavityEntrance |
                              engine::surfaceAnchorSlot::surfaceAnchorAvailabilityCascadeDropLip |
                              engine::surfaceAnchorSlot::surfaceAnchorAvailabilityTalusApronDeposit)) != 0U;
                        if (hasMacroDisruption) {
                            const double restSuppression =
                                1.0 - smoothstepDouble(0.45, 0.84, static_cast<double>(macroSlot.naturalRestWeight));
                            const double amplitudeFactor =
                                smoothstepDouble(0.25, 4.5, static_cast<double>(macroSlot.featureAmplitudeMeters));
                            macroAnchorDisruptionWeight = std::clamp(restSuppression * amplitudeFactor, 0.0, 1.0);
                        }
                    }
                    const std::size_t subgridIndex =
                        (rowIndex >> 1U) * static_cast<std::size_t>(operatorSubgridDimension) + (columnIndex >> 1U);
                    subgridOperatorInputs[subgridIndex] = CompactOperatorWeightCell{
                        .heightAboveSeaLevelMeters = static_cast<float>(heightAboveSeaMeters),
                        .baseLocalReliefMeters =
                            static_cast<float>(std::abs(multiscaleContext.meso.signedMesoReliefMeters) * 2.0),
                        .surfaceTemperatureKelvin = static_cast<float>(context.surfaceTemperatureKelvin),
                        .budykoAridityIndex = static_cast<float>(context.budykoAridityIndex),
                        .runoffDischargeCubicMetersPerSecond =
                            static_cast<float>(context.runoffDischargeCubicMetersPerSecond),
                        .precipitationRateMetersPerSecond =
                            static_cast<float>(context.livePrecipitationRateMetersPerSecond),
                        .snowMassKilogramsPerSquareMeter = static_cast<float>(context.snowMassKilogramsPerSquareMeter),
                        .glacialErosionDepthMeters = static_cast<float>(context.glacialErosionDepthMeters),
                        .surfaceIceFraction = static_cast<float>(context.surfaceIceFraction),
                        .poreMoistureFraction = static_cast<float>(context.poreMoistureFraction),
                        .vegetationCarbonKilogramsPerSquareMeter =
                            static_cast<float>(context.vegetationCarbonKilogramsPerSquareMeter),
                        .soilThicknessMeters = static_cast<float>(context.soilThicknessMeters),
                        .coarseSiliciclasticThicknessMeters =
                            static_cast<float>(context.coarseSiliciclasticThicknessMeters),
                        .fineSiliciclasticThicknessMeters =
                            static_cast<float>(context.fineSiliciclasticThicknessMeters),
                        .carbonateThicknessMeters = static_cast<float>(context.carbonateThicknessMeters),
                        .evaporiteThicknessMeters = static_cast<float>(context.evaporiteThicknessMeters),
                        .sedimentLithificationFraction = static_cast<float>(context.sedimentLithificationFraction),
                        .basaltFraction = static_cast<float>(context.basaltFraction),
                        .felsicFraction = static_cast<float>(context.felsicFraction),
                        .carbonateFraction = static_cast<float>(carbonateCombined),
                        .brittleDamage = static_cast<float>(context.brittleDamage),
                        .absoluteStrainRatePerSecond = static_cast<float>(std::abs(context.strainRatePerSecond)),
                        .crustalThicknessMeters = static_cast<float>(context.crustalTotalThicknessMeters),
                        .extrusiveEdificeThicknessMeters = static_cast<float>(context.extrusiveEdificeThicknessMeters),
                        .thermalFluxWattsPerSquareMeter =
                            static_cast<float>(context.liveThermalFluxWattsPerSquareMeter),
                        .significantWaveHeightMeters = std::max(0.0F, context.oceanSignificantWaveHeightMeters),
                        .windSpeedMetersPerSecond = static_cast<float>(std::hypot(windEast, windSouth)),
                        .bedrockHardnessHint = static_cast<float>(hardnessHint),
                        .orogenicBeltEnvelope = static_cast<float>(regional.orogenicBeltEnvelope),
                        .watershedConvergence = static_cast<float>(regional.watershedConvergenceFactor),
                        .macroStructuralIntensity = static_cast<float>(regional.macroStructuralIntensity),
                        .valleyFloorWeight = static_cast<float>(multiscaleContext.meso.valleyFloorWeight),
                        .drainageChannelProximity = static_cast<float>(multiscaleContext.meso.drainageChannelProximity),
                        .enclosedBasinWeight = static_cast<float>(multiscaleContext.meso.enclosedBasinWeight),
                        .footslopeApronWeight = static_cast<float>(multiscaleContext.site.footslopeApronWeight),
                        .channelBenchWeight = static_cast<float>(multiscaleContext.site.channelBenchWeight),
                        .coastalPromontoryWeight = static_cast<float>(multiscaleContext.site.coastalPromontoryWeight),
                        .preservedImpactBasinWeight = static_cast<float>(regional.preservedImpactBasinWeight),
                        .macroAnchorDisruptionWeight = static_cast<float>(macroAnchorDisruptionWeight),
                        .hasPlanetaryStandingWater = static_cast<std::uint8_t>(planetHasStandingWater ? 1U : 0U),
                    };
                }
            }
            rowAccumulators[rowIndex] = rowStats;
        }
    };

    if (workQueue != nullptr && workQueue->threadCount() > 1U) {
        workQueue->runBatch(tileBandCount, evaluateRowBand);
    } else {
        for (std::size_t bandIndex = 0U; bandIndex < tileBandCount; ++bandIndex) {
            evaluateRowBand(bandIndex);
        }
    }

    // Deterministic serial reduction across rows 0..127 plus finite-difference macro slope calculation.
    SeedRowAccumulators totals{};
    for (std::uint32_t rowIndex = 0U; rowIndex < dimension; ++rowIndex) {
        const SeedRowAccumulators& row = rowAccumulators[rowIndex];
        totals.minimumElevationMeters = std::min(totals.minimumElevationMeters, row.minimumElevationMeters);
        totals.maximumElevationMeters = std::max(totals.maximumElevationMeters, row.maximumElevationMeters);
        totals.elevationSum += row.elevationSum;
        totals.seaLevelReferenceSum += row.seaLevelReferenceSum;
        totals.submergedCount += row.submergedCount;
        totals.shorelineCount += row.shorelineCount;
        totals.subaerialCount += row.subaerialCount;
        totals.strainRateSum += row.strainRateSum;
        totals.convergenceSum += row.convergenceSum;
        totals.crustalThicknessSum += row.crustalThicknessSum;
        totals.brittleDamageSum += row.brittleDamageSum;
        totals.fabricStrengthSum += row.fabricStrengthSum;
        totals.temperatureSum += row.temperatureSum;
        totals.minimumTemperatureKelvin = std::min(totals.minimumTemperatureKelvin, row.minimumTemperatureKelvin);
        totals.ariditySum += row.ariditySum;
        totals.runoffSum += row.runoffSum;
        totals.precipitationSum += row.precipitationSum;
        totals.snowMassSum += row.snowMassSum;
        totals.glacialErosionSum += row.glacialErosionSum;
        totals.maficSum += row.maficSum;
        totals.felsicSum += row.felsicSum;
        totals.carbonateSum += row.carbonateSum;
        totals.evaporiteSum += row.evaporiteSum;
        totals.siliciclasticSum += row.siliciclasticSum;
        totals.lithificationSum += row.lithificationSum;
        totals.soilThicknessSum += row.soilThicknessSum;
        totals.extrusiveThicknessSum += row.extrusiveThicknessSum;
        totals.maximumThermalFlux = std::max(totals.maximumThermalFlux, row.maximumThermalFlux);
        totals.waveHeightSum += row.waveHeightSum;
        totals.windEastSum += row.windEastSum;
        totals.windSouthSum += row.windSouthSum;
        totals.windSpeedSum += row.windSpeedSum;
        totals.maximumImpactWeight = std::max(totals.maximumImpactWeight, row.maximumImpactWeight);
        totals.maximumImpactRadius = std::max(totals.maximumImpactRadius, row.maximumImpactRadius);
        totals.strikeEastSum += row.strikeEastSum;
        totals.strikeSouthSum += row.strikeSouthSum;
        totals.orogenicEnvelopeSum += row.orogenicEnvelopeSum;
        totals.watershedConvergenceSum += row.watershedConvergenceSum;
        totals.macroStructuralSum += row.macroStructuralSum;
        totals.sawPlanetaryStandingWater = totals.sawPlanetaryStandingWater || row.sawPlanetaryStandingWater;
    }

    double slopeSum = 0.0;
    double steepCount = 0.0;
    double maximumSlope = 0.0;
    PlanetaryOperatorWeightsSample maximumOperatorWeights{};
    std::vector<PlanetaryOperatorWeightsSample> subgridOperatorWeights(operatorSubgridCount);
    const double inverseDoubleSpacing = 1.0 / (2.0 * static_cast<double>(liveMesoSeedGridSpacingMeters));
    const auto readOnlyElevationsView = spatialLayout::makeHybridTiledMdspan(std::as_const(signedElevationsMeters));
    for (std::uint32_t rowIndex = 0U; rowIndex < dimension; ++rowIndex) {
        const std::uint32_t northRow = (rowIndex > 0U) ? (rowIndex - 1U) : 0U;
        const std::uint32_t southRow = (rowIndex + 1U < dimension) ? (rowIndex + 1U) : (dimension - 1U);
        for (std::uint32_t columnIndex = 0U; columnIndex < dimension; ++columnIndex) {
            const std::uint32_t westColumn = (columnIndex > 0U) ? (columnIndex - 1U) : 0U;
            const std::uint32_t eastColumn = (columnIndex + 1U < dimension) ? (columnIndex + 1U) : (dimension - 1U);
            const double eastElevation = readOnlyElevationsView[rowIndex, eastColumn];
            const double westElevation = readOnlyElevationsView[rowIndex, westColumn];
            const double southElevation = readOnlyElevationsView[southRow, columnIndex];
            const double northElevation = readOnlyElevationsView[northRow, columnIndex];
            const double gradientEast = (eastElevation - westElevation) * inverseDoubleSpacing;
            const double gradientSouth = (southElevation - northElevation) * inverseDoubleSpacing;
            const double slopeMagnitude = std::hypot(gradientEast, gradientSouth);
            slopeSum += slopeMagnitude;
            steepCount += engine::branchlessMath::stepThresholdBranchless(0.24, slopeMagnitude);
            maximumSlope = engine::branchlessMath::maximumBranchlessDouble(maximumSlope, slopeMagnitude);

            const std::size_t cellIndex =
                static_cast<std::size_t>(rowIndex) * static_cast<std::size_t>(dimension) + columnIndex;
            const auto& hints = rawMaterialHints[cellIndex];
            const double talusPotential = smoothstepDouble(0.22, 0.65, slopeMagnitude) * (1.0 - 0.5 * hints[0]);
            output.packedSeedMasksRgba8[cellIndex] = packSeedMaskChannels(hints[0], hints[1], talusPotential, hints[2]);

            if (((rowIndex & 1U) == 0U) && ((columnIndex & 1U) == 0U)) {
                const std::size_t subgridIndex =
                    static_cast<std::size_t>(rowIndex >> 1U) * operatorSubgridDimension + (columnIndex >> 1U);
                const CompactOperatorWeightCell& compactCell = subgridOperatorInputs[subgridIndex];
                const PlanetaryOperatorWeightInputs operatorInputs = expandCompactOperatorWeightCell(
                    compactCell, slopeMagnitude, static_cast<double>(compactCell.macroAnchorDisruptionWeight));
                const PlanetaryOperatorWeightsSample subgridSample = evaluatePlanetaryOperatorWeights(operatorInputs);
                subgridOperatorWeights[subgridIndex] = subgridSample;
                accumulateMaximumOperatorWeights(maximumOperatorWeights, subgridSample);
            }
        }
    }

    const auto blendFourSamples =
        [](const PlanetaryOperatorWeightsSample& sample00, const PlanetaryOperatorWeightsSample& sample10,
           const PlanetaryOperatorWeightsSample& sample01, const PlanetaryOperatorWeightsSample& sample11,
           float eastFraction, float southFraction) noexcept -> PlanetaryOperatorWeightsSample {
        const auto mix = [=](float value00, float value10, float value01, float value11) noexcept {
            const float north = value00 + (value10 - value00) * eastFraction;
            const float south = value01 + (value11 - value01) * eastFraction;
            return north + (south - north) * southFraction;
        };
        return PlanetaryOperatorWeightsSample{
            .hydraulicWeight = mix(sample00.hydraulicWeight, sample10.hydraulicWeight, sample01.hydraulicWeight,
                                   sample11.hydraulicWeight),
            .talusWeight = mix(sample00.talusWeight, sample10.talusWeight, sample01.talusWeight, sample11.talusWeight),
            .glacialWeight =
                mix(sample00.glacialWeight, sample10.glacialWeight, sample01.glacialWeight, sample11.glacialWeight),
            .aeolianWeight =
                mix(sample00.aeolianWeight, sample10.aeolianWeight, sample01.aeolianWeight, sample11.aeolianWeight),
            .coastalWeight =
                mix(sample00.coastalWeight, sample10.coastalWeight, sample01.coastalWeight, sample11.coastalWeight),
            .effusiveWeight =
                mix(sample00.effusiveWeight, sample10.effusiveWeight, sample01.effusiveWeight, sample11.effusiveWeight),
            .solubleDissolutionWeight = mix(sample00.solubleDissolutionWeight, sample10.solubleDissolutionWeight,
                                            sample01.solubleDissolutionWeight, sample11.solubleDissolutionWeight),
            .massWastingWeight = mix(sample00.massWastingWeight, sample10.massWastingWeight, sample01.massWastingWeight,
                                     sample11.massWastingWeight),
            .exfoliationWeight = mix(sample00.exfoliationWeight, sample10.exfoliationWeight, sample01.exfoliationWeight,
                                     sample11.exfoliationWeight),
            .cryogenicOrMoraineWeight = mix(sample00.cryogenicOrMoraineWeight, sample10.cryogenicOrMoraineWeight,
                                            sample01.cryogenicOrMoraineWeight, sample11.cryogenicOrMoraineWeight),
            .piedmontFanAndTerraceWeight =
                mix(sample00.piedmontFanAndTerraceWeight, sample10.piedmontFanAndTerraceWeight,
                    sample01.piedmontFanAndTerraceWeight, sample11.piedmontFanAndTerraceWeight),
            .structuralDipOrAnchorWeight =
                mix(sample00.structuralDipOrAnchorWeight, sample10.structuralDipOrAnchorWeight,
                    sample01.structuralDipOrAnchorWeight, sample11.structuralDipOrAnchorWeight),
        };
    };
    for (std::uint32_t rowIndex = 0U; rowIndex < dimension; ++rowIndex) {
        const std::uint32_t subgridRowLow = rowIndex >> 1U;
        const std::uint32_t subgridRowHigh = std::min(subgridRowLow + 1U, operatorSubgridDimension - 1U);
        const float southFraction = ((rowIndex & 1U) != 0U && rowIndex + 1U < dimension) ? 0.5F : 0.0F;
        for (std::uint32_t columnIndex = 0U; columnIndex < dimension; ++columnIndex) {
            const std::uint32_t subgridColumnLow = columnIndex >> 1U;
            const std::uint32_t subgridColumnHigh = std::min(subgridColumnLow + 1U, operatorSubgridDimension - 1U);
            const float eastFraction = ((columnIndex & 1U) != 0U && columnIndex + 1U < dimension) ? 0.5F : 0.0F;
            const PlanetaryOperatorWeightsSample interpolated = blendFourSamples(
                subgridOperatorWeights[static_cast<std::size_t>(subgridRowLow) * operatorSubgridDimension +
                                       subgridColumnLow],
                subgridOperatorWeights[static_cast<std::size_t>(subgridRowLow) * operatorSubgridDimension +
                                       subgridColumnHigh],
                subgridOperatorWeights[static_cast<std::size_t>(subgridRowHigh) * operatorSubgridDimension +
                                       subgridColumnLow],
                subgridOperatorWeights[static_cast<std::size_t>(subgridRowHigh) * operatorSubgridDimension +
                                       subgridColumnHigh],
                eastFraction, southFraction);
            const std::size_t cellIndex =
                static_cast<std::size_t>(rowIndex) * static_cast<std::size_t>(dimension) + columnIndex;
            packOperatorWeightsToRgba8(interpolated, output.operatorWeightsARgba8[cellIndex],
                                       output.operatorWeightsBRgba8[cellIndex],
                                       output.operatorWeightsCRgba8[cellIndex]);
        }
    }

    const double inverseCount = 1.0 / static_cast<double>(sampleCount);
    const double strikeLength = std::hypot(totals.strikeEastSum, totals.strikeSouthSum);
    output.summary = PlanetaryTilePhysicalSummary{
        .tileCenterEastMeters = static_cast<float>(tileCenterMeters.x),
        .tileCenterSouthMeters = static_cast<float>(tileCenterMeters.y),
        .minimumElevationMeters = static_cast<float>(totals.minimumElevationMeters),
        .meanElevationMeters = static_cast<float>(totals.elevationSum * inverseCount),
        .maximumElevationMeters = static_cast<float>(totals.maximumElevationMeters),
        .elevationReliefMeters =
            static_cast<float>(std::max(0.0, totals.maximumElevationMeters - totals.minimumElevationMeters)),
        .seaLevelReferenceMeters = static_cast<float>(totals.seaLevelReferenceSum * inverseCount),
        .hasPlanetaryStandingWater = totals.sawPlanetaryStandingWater,
        .submergedAreaFraction = static_cast<float>(totals.submergedCount * inverseCount),
        .shorelineCrossingFraction = static_cast<float>(totals.shorelineCount * inverseCount),
        .subaerialAreaFraction = static_cast<float>(totals.subaerialCount * inverseCount),
        .meanSlopeGradient = static_cast<float>(slopeSum * inverseCount),
        .steepSlopeAreaFraction = static_cast<float>(steepCount * inverseCount),
        .maximumSlopeGradient = static_cast<float>(maximumSlope),
        .meanTectonicStrainRatePerSecond = static_cast<float>(totals.strainRateSum * inverseCount),
        .meanSignedConvergencePerSecond = static_cast<float>(totals.convergenceSum * inverseCount),
        .meanCrustalThicknessMeters = static_cast<float>(totals.crustalThicknessSum * inverseCount),
        .meanBrittleDamage = static_cast<float>(totals.brittleDamageSum * inverseCount),
        .meanLithosphereFabricStrength = static_cast<float>(totals.fabricStrengthSum * inverseCount),
        .meanSurfaceTemperatureKelvin = static_cast<float>(totals.temperatureSum * inverseCount),
        .minimumSurfaceTemperatureKelvin = static_cast<float>(totals.minimumTemperatureKelvin),
        .meanBudykoAridityIndex = static_cast<float>(totals.ariditySum * inverseCount),
        .meanRunoffDischargeCubicMetersPerSecond = static_cast<float>(totals.runoffSum * inverseCount),
        .meanPrecipitationRateMetersPerSecond = static_cast<float>(totals.precipitationSum * inverseCount),
        .meanSnowMassKilogramsPerSquareMeter = static_cast<float>(totals.snowMassSum * inverseCount),
        .meanGlacialErosionDepthMeters = static_cast<float>(totals.glacialErosionSum * inverseCount),
        .meanMaficFraction = static_cast<float>(totals.maficSum * inverseCount),
        .meanFelsicFraction = static_cast<float>(totals.felsicSum * inverseCount),
        .meanCarbonateFraction = static_cast<float>(totals.carbonateSum * inverseCount),
        .meanEvaporiteThicknessMeters = static_cast<float>(totals.evaporiteSum * inverseCount),
        .meanSiliciclasticThicknessMeters = static_cast<float>(totals.siliciclasticSum * inverseCount),
        .meanSedimentLithificationFraction = static_cast<float>(totals.lithificationSum * inverseCount),
        .meanSoilThicknessMeters = static_cast<float>(totals.soilThicknessSum * inverseCount),
        .meanExtrusiveEdificeThicknessMeters = static_cast<float>(totals.extrusiveThicknessSum * inverseCount),
        .maximumThermalFluxWattsPerSquareMeter = static_cast<float>(totals.maximumThermalFlux),
        .meanWaveHeightMeters = static_cast<float>(totals.waveHeightSum * inverseCount),
        .prevailingWindEastMetersPerSecond = static_cast<float>(totals.windEastSum * inverseCount),
        .prevailingWindSouthMetersPerSecond = static_cast<float>(totals.windSouthSum * inverseCount),
        .meanPrevailingWindSpeedMetersPerSecond = static_cast<float>(totals.windSpeedSum * inverseCount),
        .maximumPreservedImpactBasinWeight = static_cast<float>(totals.maximumImpactWeight),
        .maximumPreservedImpactBasinRadiusMeters = static_cast<float>(totals.maximumImpactRadius),
        .regionalStrikeAxisEast =
            (strikeLength > 1.0e-6) ? static_cast<float>(totals.strikeEastSum / strikeLength) : 1.0F,
        .regionalStrikeAxisSouth =
            (strikeLength > 1.0e-6) ? static_cast<float>(totals.strikeSouthSum / strikeLength) : 0.0F,
        .meanOrogenicBeltEnvelope = static_cast<float>(totals.orogenicEnvelopeSum * inverseCount),
        .meanWatershedConvergence = static_cast<float>(totals.watershedConvergenceSum * inverseCount),
        .meanMacroStructuralIntensity = static_cast<float>(totals.macroStructuralSum * inverseCount),
        .hasPerCellOperatorWeightMaps = true,
        .maximumOperatorWeights = maximumOperatorWeights,
    };
    return output;
}

} // namespace derivean::terrain::meso_evolution
