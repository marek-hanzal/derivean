// Cohesive planetary Meso seed grid sampler (472 lines): evaluates a 128x128 world-locked haloed seed grid
// deterministically on core::WorkQueue (bitwise 1T == NT), consuming authoritative planetary relief, #661 Regional/Meso
// multiscale fields, and #687 prevailing wind + preserved impact basin fields while matching ColumnContextClipmap
// macro elevation silhouette.
#include "meso-evolution/fn/SamplePlanetaryMesoSeedGrid.hpp"

#include "branchless-math/fn/BranchlessBitMath.hpp"
#include "branchless-math/fn/BranchlessSelection.hpp"
#include "meso-evolution/constant/PlanetaryMesoTileConstants.hpp"
#include "multiscale-field/constant/MultiscaleFieldConstants.hpp"
#include "multiscale-field/fn/BuildPlanetaryTruthSample.hpp"
#include "multiscale-field/fn/EvaluateMesoField.hpp"
#include "multiscale-field/fn/EvaluateRegionalField.hpp"
#include "sparse-sdf/fn/CheckPureSubmergedLiquidOcean.hpp"
#include "sparse-sdf/fn/PackColumnContextFluidChannels.hpp"
#include "spatial-layout/fn/SpatialGridOperations.hpp"
#include "spatial-layout/fn/TiledLayout2D.hpp"
#include "spatial-layout/schema/TiledGrid2D.hpp"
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

    const bool hasValidPlanetary = (relief.planetaryCells != nullptr && relief.planetaryCells->grid != nullptr &&
                                    !relief.planetaryCells->cellElevationsMeters.empty());
    spatialLayout::TiledGrid2D<double> signedElevationsMeters{};
    spatialLayout::initializeTiledGrid2D(signedElevationsMeters, dimension, dimension, 0.0);
    std::vector<std::array<double, 3U>> rawMaterialHints(sampleCount, {0.0, 0.0, 0.55});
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
            const std::uint32_t tiledRowBase = spatialLayout::encodeTiledRowBase2D(static_cast<std::uint32_t>(rowIndex),
                                                                                   signedElevationsMeters.tileStrideX);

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
                signedElevationsMeters.cells[spatialLayout::combineTiledRowBaseAndColumn2D(tiledRowBase, columnIndex)] =
                    solidElevationMeters;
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
    const double inverseDoubleSpacing = 1.0 / (2.0 * static_cast<double>(liveMesoSeedGridSpacingMeters));
    const std::uint32_t tiledElevationStride = signedElevationsMeters.tileStrideX;
    for (std::uint32_t rowIndex = 0U; rowIndex < dimension; ++rowIndex) {
        const std::uint32_t northRow = (rowIndex > 0U) ? (rowIndex - 1U) : 0U;
        const std::uint32_t southRow = (rowIndex + 1U < dimension) ? (rowIndex + 1U) : (dimension - 1U);
        const std::uint32_t centerTiledRowBase = spatialLayout::encodeTiledRowBase2D(rowIndex, tiledElevationStride);
        const std::uint32_t northTiledRowBase = spatialLayout::encodeTiledRowBase2D(northRow, tiledElevationStride);
        const std::uint32_t southTiledRowBase = spatialLayout::encodeTiledRowBase2D(southRow, tiledElevationStride);
        for (std::uint32_t columnIndex = 0U; columnIndex < dimension; ++columnIndex) {
            const std::uint32_t westColumn = (columnIndex > 0U) ? (columnIndex - 1U) : 0U;
            const std::uint32_t eastColumn = (columnIndex + 1U < dimension) ? (columnIndex + 1U) : (dimension - 1U);
            const double eastElevation =
                signedElevationsMeters
                    .cells[spatialLayout::combineTiledRowBaseAndColumn2D(centerTiledRowBase, eastColumn)];
            const double westElevation =
                signedElevationsMeters
                    .cells[spatialLayout::combineTiledRowBaseAndColumn2D(centerTiledRowBase, westColumn)];
            const double southElevation =
                signedElevationsMeters
                    .cells[spatialLayout::combineTiledRowBaseAndColumn2D(southTiledRowBase, columnIndex)];
            const double northElevation =
                signedElevationsMeters
                    .cells[spatialLayout::combineTiledRowBaseAndColumn2D(northTiledRowBase, columnIndex)];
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
    };
    return output;
}

} // namespace derivean::terrain::meso_evolution
