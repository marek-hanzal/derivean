// Cohesive single-owner causal surface attribution builder combining macro PlanetColumns, regional + 16 m mesoscale
// stratified landforms, geological optics, impact craters, ocean/lake hydrosphere, and biosphere readings (262 lines).
#include "planet-view/fn/BuildSurfaceCausalAttribution.hpp"

#include "column-biosphere/fn/EvaluateColumnVegetationTraits.hpp"
#include "planet-view/fn/InternalSurfaceAttributionInterpolation.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "surface-relief/fn/EvaluateGeologicalSurfaceOptics.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "surface-relief/fn/InternalAuthoritativeElevationOverlays.hpp"
#include "surface-relief/fn/InterpolateSurfaceProcessFields.hpp"
#include "surface-relief/fn/ResolveHydrosphereWetBasin.hpp"
#include "surface-relief/fn/SurfaceOpticalPropertiesHelpers.hpp"
#include "surface-relief/schema/ImpactCraterOpticalState.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>
#include <limits>
#include <span>

namespace derivean::engine::planetView {

std::optional<SurfaceCausalAttribution> buildSurfaceCausalAttribution(const planetRun::Snapshot& snapshot,
                                                                      const core::Vector3Double& unitDirection,
                                                                      core::WorkQueue* workQueue) noexcept {
    const auto* columns = snapshot.columns();
    if (columns == nullptr || !columns->grid || columns->columnCount() == 0U) {
        return std::nullopt;
    }

    const auto cachedRelief = surfaceExplorer::acquireAuthoritativeCrustalReliefData(snapshot, workQueue);
    if (!cachedRelief || !cachedRelief->relief.grid || cachedRelief->relief.grid->totalCellCount == 0U) {
        return std::nullopt;
    }

    const auto& relief = cachedRelief->relief;
    const auto& grid = *columns->grid;
    const double planetRadiusMeters =
        relief.referenceRadiusMeters > 0.0 ? relief.referenceRadiusMeters : columns->parameters.referenceRadiusMeters;
    const glm::dvec3 surfaceDirectionUnit{unitDirection.coordinateX, unitDirection.coordinateY,
                                          unitDirection.coordinateZ};
    std::uint32_t hintTriangleIndex = std::numeric_limits<std::uint32_t>::max();
    const auto location =
        world::voronoiSphere::locateDelaunayBarycentricWithHint(grid, unitDirection, hintTriangleIndex);
    const auto& vertices = location.vertexCellIndices;
    const auto& weights = location.barycentricWeights;

    const double macroElevationMeters =
        detail::interpolateBarycentricScalar(std::span<const double>(columns->elevationMeters), vertices, weights, 0.0);
    const double skinTemperatureKelvin = detail::interpolateBarycentricScalar(
        std::span<const double>(columns->surfaceTemperatureKelvin), vertices, weights, 0.0);
    glm::vec3 matteAlbedoRgb{0.0f};
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const std::uint32_t cellIndex = vertices[corner];
        if (cellIndex < relief.cellMatteAlbedoRgb.size()) {
            matteAlbedoRgb += static_cast<float>(weights[corner]) * relief.cellMatteAlbedoRgb[cellIndex];
        }
    }

    double localElevationMeters = macroElevationMeters;
    surfaceExplorer::SurfaceProcessPointSample processSample{};
    bool hasResolvedProcessSample = false;
    const surfaceExplorer::MultiscaleLandformEvaluation landformEvaluation =
        surfaceExplorer::detail::applyCachedAuthoritativeLandformRelief(
            *cachedRelief, vertices, weights, surfaceDirectionUnit, planetRadiusMeters, skinTemperatureKelvin,
            localElevationMeters, &processSample, &hasResolvedProcessSample);
    if (!hasResolvedProcessSample && relief.processFields.valid) {
        processSample = surfaceExplorer::interpolateSurfaceProcessPoint(
            relief.processFields, relief.cellPlasticDamages, vertices, weights, false,
            std::span<const core::Vector3Double>(grid.cellDirections), &surfaceDirectionUnit);
        hasResolvedProcessSample = true;
    }

    surfaceExplorer::SurfaceOpticalProperties opticalProperties{};
    if (relief.processFields.valid) {
        surfaceExplorer::applyGeologicalSurfaceOpticsOverlay(
            relief.processFields, relief.cellPlasticDamages, relief.cellLiquidMassFractions, &relief.hydrosphere,
            relief.hasAuthoritativeSurfaceWater, vertices, weights, surfaceDirectionUnit, planetRadiusMeters,
            relief.planetSeed, localElevationMeters, macroElevationMeters, skinTemperatureKelvin, 0.25, matteAlbedoRgb,
            &opticalProperties, hasResolvedProcessSample ? &processSample : nullptr,
            landformEvaluation.combinedSlopeMagnitude, landformEvaluation.applied ? &landformEvaluation : nullptr);
    } else if (!relief.cellOpticalProperties.empty()) {
        opticalProperties = surfaceExplorer::interpolateTriangleSurfaceOpticalProperties(relief.cellOpticalProperties,
                                                                                         vertices, weights);
    }
    opticalProperties =
        surfaceExplorer::sanitizeSurfaceOpticalProperties(opticalProperties, static_cast<float>(skinTemperatureKelvin));

    surfaceExplorer::ImpactCraterOpticalState craterOpticalState{};
    surfaceExplorer::detail::applyGuardedAuthoritativeBasaltAndCraters(
        *cachedRelief, grid, unitDirection, surfaceDirectionUnit, location.nearestCellIndex, vertices, weights,
        planetRadiusMeters, localElevationMeters, &matteAlbedoRgb, &opticalProperties, &craterOpticalState);

    surfaceExplorer::detail::ResolvedHydrosphereWetBasin wetBasin{};
    double waterDepthMeters = 0.0;
    double surfaceIceFraction = 0.0;
    if (relief.hasAuthoritativeSurfaceWater && relief.hydrosphere.cellWaterDepthMeters.size() == grid.totalCellCount &&
        relief.hydrosphere.cellWaterSurfaceElevationMeters.size() == grid.totalCellCount) {
        const bool hasIceData = relief.hasAuthoritativeSeaIce &&
                                relief.hydrosphere.cellSurfaceIceFraction.size() == grid.totalCellCount &&
                                relief.hydrosphere.cellSeaIceThicknessMeters.size() == grid.totalCellCount;
        wetBasin =
            surfaceExplorer::detail::resolveHydrosphereWetBasin(relief.hydrosphere, vertices, weights, hasIceData);
        if (wetBasin.valid) {
            waterDepthMeters = std::max(0.0, wetBasin.localWaterSurfaceElevationMeters - localElevationMeters);
            if (waterDepthMeters > 0.0) {
                surfaceIceFraction = std::clamp(wetBasin.wetCornerIceFraction, 0.0, 1.0);
            }
        }
    }
    if (!(waterDepthMeters > 0.0) && relief.hasAuthoritativeSurfaceWater && landformEvaluation.hasRegionalLakeSurface) {
        const double regionalLakeDepthMeters = surfaceExplorer::computeEffectiveRegionalPondedWaterDepthMeters(
            landformEvaluation.hasRegionalLakeSurface, landformEvaluation.regionalLakeSurfaceElevationMeters,
            localElevationMeters);
        if (regionalLakeDepthMeters > 0.0) {
            surfaceExplorer::OceanAndSeaIceSurfaceDecomposition lakeDecomposition{};
            if (wetBasin.valid) {
                lakeDecomposition.waterSurfaceReferenceElevationMeters = wetBasin.localWaterSurfaceElevationMeters;
                lakeDecomposition.nearbyWaterWeight = wetBasin.nearbyWaterWeight;
                lakeDecomposition.hasNearbyWaterSurface = true;
            }
            surfaceExplorer::applyRegionalPondedWaterSurfaceOverlay(regionalLakeDepthMeters, skinTemperatureKelvin,
                                                                    localElevationMeters, &matteAlbedoRgb,
                                                                    &lakeDecomposition, &opticalProperties);
            if (lakeDecomposition.hasWater) {
                waterDepthMeters = lakeDecomposition.effectiveWaterDepthMeters;
                surfaceIceFraction = static_cast<double>(lakeDecomposition.seaIceBlendWeight);
            }
        }
    }

    const auto sampleDouble = [&](std::span<const double> values) noexcept {
        return detail::interpolateBarycentricScalar(values, vertices, weights, 0.0);
    };
    const auto sampleFloat = [&](std::span<const float> values) noexcept {
        return detail::interpolateBarycentricScalar(values, vertices, weights, 0.0);
    };
    const auto plateVelocity = detail::interpolateSphericalTangentVector(
        columns->plateVelocityEastMetersPerSecond, columns->plateVelocityNorthMetersPerSecond, grid.cellDirections,
        vertices, weights, surfaceDirectionUnit);
    const auto oceanSample = detail::sampleSubmergedOceanAttribution(relief, wetBasin, grid.cellDirections, vertices,
                                                                     surfaceDirectionUnit, waterDepthMeters);

    using detail::sanitizeFiniteDouble;
    const double soilThicknessMeters =
        waterDepthMeters > 0.0 ? 0.0 : std::max(0.0, sanitizeFiniteDouble(processSample.soilThicknessMeters));
    const double vegetationBiomassKilogramsPerSquareMeter =
        waterDepthMeters > 0.0
            ? 0.0
            : std::max(0.0, sanitizeFiniteDouble(processSample.vegetationBiomassKilogramsPerSquareMeter));
    const auto vegetationTraits =
        simulation::columnBiosphere::evaluateColumnVegetationTraits(vegetationBiomassKilogramsPerSquareMeter);
    SurfaceCausalAttribution attribution{
        .macroElevationMeters = macroElevationMeters,
        .flexuralDeflectionMeters = sampleDouble(columns->flexuralDeflectionMeters),
        .multiscaleReliefDeltaMeters = sanitizeFiniteDouble(landformEvaluation.elevationDeltaMeters),
        .tectonicReliefDeltaMeters = sanitizeFiniteDouble(landformEvaluation.tectonicElevationDeltaMeters),
        .fluvialReliefDeltaMeters = sanitizeFiniteDouble(landformEvaluation.fluvialElevationDeltaMeters),
        .glacialVolcanicReliefDeltaMeters =
            sanitizeFiniteDouble(landformEvaluation.glacialVolcanicElevationDeltaMeters),
        .coastalAeolianReliefDeltaMeters = sanitizeFiniteDouble(landformEvaluation.coastalAeolianElevationDeltaMeters),
        .crustAgeSeconds = sampleDouble(columns->crustAgeSeconds),
        .lithosphereThicknessMeters = sampleDouble(columns->lithosphereThicknessMeters),
        .cratonicKeelThicknessMeters = sampleDouble(columns->cratonicKeelThicknessMeters),
        .brittleDamage = std::clamp(sampleDouble(columns->brittleDamage), 0.0, 1.0),
        .strainRatePerSecond = sampleDouble(columns->strainRatePerSecond),
        .signedConvergencePerSecond = sanitizeFiniteDouble(processSample.signedConvergencePerSecond),
        .plateSpeedMetersPerSecond = sanitizeFiniteDouble(std::hypot(plateVelocity.east, plateVelocity.north)),
        .slabPullLoadKilogramsPerSquareMeter = sampleDouble(columns->slabPullLoadKilogramsPerSquareMeter),
        .coarseSiliciclasticThicknessMeters = sanitizeFiniteDouble(processSample.coarseSiliciclasticThicknessMeters),
        .fineSiliciclasticThicknessMeters = sanitizeFiniteDouble(processSample.fineSiliciclasticThicknessMeters),
        .carbonateThicknessMeters = sanitizeFiniteDouble(processSample.carbonateThicknessMeters),
        .biogenicCarbonateThicknessMeters =
            std::max(0.0, sanitizeFiniteDouble(processSample.biogenicCarbonateThicknessMeters)),
        .evaporiteThicknessMeters = sanitizeFiniteDouble(processSample.evaporiteThicknessMeters),
        .sedimentLithificationFraction =
            std::clamp(sanitizeFiniteDouble(processSample.sedimentLithificationFraction), 0.0, 1.0),
        .maficVolcanicEdificeThicknessMeters = sanitizeFiniteDouble(processSample.maficVolcanicEdificeThicknessMeters),
        .felsicVolcanicEdificeThicknessMeters =
            sanitizeFiniteDouble(processSample.felsicVolcanicEdificeThicknessMeters),
        .glacialErosionDepthMeters = sanitizeFiniteDouble(processSample.glacialErosionDepthMeters),
        .impactFluencePerSquareKilometer = sampleFloat(columns->impactCraters.cellImpactFluencePerSquareKilometer),
        .impactBurialDepthMeters = sampleFloat(columns->impactCraters.cellImpactBurialDepthMeters),
        .waterDepthMeters = sanitizeFiniteDouble(waterDepthMeters),
        .surfaceIceFraction = sanitizeFiniteDouble(surfaceIceFraction),
        .grossPrecipitationMetersPerSecond = sanitizeFiniteDouble(processSample.grossPrecipitationMetersPerSecond),
        .potentialEvaporationMetersPerSecond =
            sampleFloat(relief.processFields.drainage.potentialEvaporationMetersPerSecond),
        .budykoAridityIndex = sanitizeFiniteDouble(processSample.budykoAridityIndex),
        .runoffDischargeCubicMetersPerSecond = sanitizeFiniteDouble(processSample.runoffDischargeCubicMetersPerSecond),
        .equilibriumSnowIceFraction =
            std::clamp(sanitizeFiniteDouble(processSample.equilibriumSnowIceFraction), 0.0, 1.0),
        .equilibriumGlacierFraction =
            std::clamp(sanitizeFiniteDouble(processSample.equilibriumGlacierFraction), 0.0, 1.0),
        .significantWaveHeightMeters = oceanSample.significantWaveHeightMeters,
        .windSpeedTenMetersPerSecond = sanitizeFiniteDouble(processSample.windSpeedTenMetersPerSecond),
        .windEastMetersPerSecond = sanitizeFiniteDouble(processSample.windEastMetersPerSecond),
        .windNorthMetersPerSecond = sanitizeFiniteDouble(processSample.windNorthMetersPerSecond),
        .oceanVelocityEastMetersPerSecond = oceanSample.oceanVelocity.east,
        .oceanVelocityNorthMetersPerSecond = oceanSample.oceanVelocity.north,
        .ekmanUpwellingVelocityMetersPerSecond = oceanSample.ekmanUpwellingVelocityMetersPerSecond,
        .oceanHeatConvergenceWattsPerSquareMeter = oceanSample.oceanHeatConvergenceWattsPerSquareMeter,
        .sandAccumulationPotential =
            std::clamp(sanitizeFiniteDouble(processSample.sandAccumulationPotential), 0.0, 1.0),
        .deflationLagPotential = std::clamp(sanitizeFiniteDouble(processSample.deflationLagPotential), 0.0, 1.0),
        .oxygenPartialPressurePascals = columns->parameters.enableAtmosphere
                                            ? sanitizeFiniteDouble(columns->atmosphere.oxygenPartialPressurePascals)
                                            : 0.0,
        .ozoneColumnDobsonUnits = columns->parameters.enableAtmosphere
                                      ? sanitizeFiniteDouble(columns->atmosphere.ozoneColumnDobsonUnits)
                                      : 0.0,
        .buriedOrganicCarbonMassKilograms = sanitizeFiniteDouble(columns->atmosphere.buriedOrganicCarbonMassKilograms),
        .crustalOxidizedOxygenMassKilograms =
            sanitizeFiniteDouble(columns->atmosphere.crustalOxidizedOxygenMassKilograms),
        .soilThicknessMeters = soilThicknessMeters,
        .vegetationBiomassKilogramsPerSquareMeter = vegetationBiomassKilogramsPerSquareMeter,
        .leafAreaIndex = sanitizeFiniteDouble(vegetationTraits.leafAreaIndex),
        .canopyCoverFraction = std::clamp(sanitizeFiniteDouble(vegetationTraits.canopyCoverFraction), 0.0, 1.0),
        .canyonWallExposure = sanitizeFiniteDouble(landformEvaluation.canyonWallExposure),
        .seaCliffExposureWeight = sanitizeFiniteDouble(landformEvaluation.seaCliffExposureWeight),
        .duneSandWeight = sanitizeFiniteDouble(landformEvaluation.duneSandWeight),
        .glacialCirqueWallWeight = sanitizeFiniteDouble(landformEvaluation.glacialCirqueWallWeight),
        .glacialMoraineWeight = sanitizeFiniteDouble(landformEvaluation.glacialMoraineWeight),
        .volcanicConeWeight = sanitizeFiniteDouble(landformEvaluation.volcanicConeWeight),
        .volcanicCalderaWeight = sanitizeFiniteDouble(landformEvaluation.volcanicCalderaWeight),
        .exposedBedrockBoost = sanitizeFiniteDouble(landformEvaluation.exposedBedrockBoost),
        .matteAlbedoRed = sanitizeFiniteDouble(matteAlbedoRgb.r),
        .matteAlbedoGreen = sanitizeFiniteDouble(matteAlbedoRgb.g),
        .matteAlbedoBlue = sanitizeFiniteDouble(matteAlbedoRgb.b),
        .surfaceRoughness = sanitizeFiniteDouble(opticalProperties.roughness),
        .surfaceWetness = sanitizeFiniteDouble(opticalProperties.wetness),
        .snowIceCover = sanitizeFiniteDouble(opticalProperties.snowIceCover),
        .exposedBedrockStrata = sanitizeFiniteDouble(opticalProperties.exposedBedrockStrata),
        .exposedStratigraphicHorizonIndex = landformEvaluation.mesoscaleStratified.exposedStratigraphicHorizonIndex,
        .exposedHorizonPorosityFraction =
            sanitizeFiniteDouble(landformEvaluation.mesoscaleStratified.exposedHorizonPorosityFraction),
        .exposedHorizonCementationFraction =
            sanitizeFiniteDouble(landformEvaluation.mesoscaleStratified.exposedHorizonCementationFraction),
        .exposedHorizonBrittleDamageFraction =
            sanitizeFiniteDouble(landformEvaluation.mesoscaleStratified.exposedHorizonBrittleDamageFraction),
        .subsurfaceFluidTableHeadMeters =
            sanitizeFiniteDouble(landformEvaluation.mesoscaleStratified.subsurfaceFluidTableHeadMeters),
        .subsurfaceSaturatedThicknessMeters =
            sanitizeFiniteDouble(landformEvaluation.mesoscaleStratified.subsurfaceSaturatedThicknessMeters),
        .seepageFaceDischargeCubicMetersPerSecond =
            sanitizeFiniteDouble(landformEvaluation.mesoscaleStratified.seepageFaceDischargeCubicMetersPerSecond),
        .seepageFaceWetnessWeight =
            sanitizeFiniteDouble(landformEvaluation.mesoscaleStratified.seepageFaceWetnessWeight),
        .breaklineSharpnessWeight =
            sanitizeFiniteDouble(landformEvaluation.mesoscaleStratified.breaklineSharpnessWeight),
        .hasActiveOutcropSeepage = landformEvaluation.mesoscaleStratified.hasActiveOutcropSeepage,
        .usedMesoscaleStratifiedSolver = landformEvaluation.mesoscaleStratified.applied,
    };
    return attribution;
}

} // namespace derivean::engine::planetView
