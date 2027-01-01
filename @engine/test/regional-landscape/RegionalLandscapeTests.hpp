// Cohesive Regional Physical Landscape Solver & Cache regression suite covering equiangular cubed-sphere projection
// & partition-of-unity Jacobian parity, single-core latency & 1T==8T bitwise determinism, zero tile/cube-face seam
// continuity, humid mountain vs calm plain vs airless dry morphology, and filter-width cutoff & weak-expiry safety.
#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"
#include "regional-landscape/constant/RegionalLandscapeConstants.hpp"
#include "regional-landscape/fn/RegionalCubeProjection.hpp"
#include "regional-landscape/fn/RegionalDrainageGraph.hpp"
#include "regional-landscape/fn/RegionalFastScapeStep.hpp"
#include "regional-landscape/fn/RegionalHillslopeDiffusion.hpp"
#include "regional-landscape/fn/RegionalPriorityFlood.hpp"
#include "regional-landscape/fn/RegionalShellSiteCache.hpp"
#include "regional-landscape/fn/RegionalStructuralFields.hpp"
#include "regional-landscape/fn/RegionalTileBlendSet.hpp"
#include "regional-landscape/fn/RegionalTileInitialization.hpp"
#include "regional-landscape/fn/SolveRegionalLandscapeTile.hpp"
#include "regional-landscape/schema/RegionalLandscapeQueryContext.hpp"
#include "regional-landscape/schema/RegionalLandscapeSample.hpp"
#include "regional-landscape/service/RegionalLandscapeCache.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "surface-relief/schema/SurfaceHydrosphereReliefFields.hpp"
#include "surface-relief/schema/SurfaceProcessReliefFields.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <memory>
#include <numbers>
#include <thread>
#include <utility>
#include <vector>

namespace derivean::engine::test {
namespace detail::regionalLandscapeTests {

[[nodiscard]] constexpr bool isRegionalSanitizerBuild() noexcept {
#if defined(__has_feature)
#if __has_feature(address_sanitizer) || __has_feature(thread_sanitizer) || __has_feature(undefined_behavior_sanitizer)
    return true;
#else
    return false;
#endif
#elif defined(__SANITIZE_ADDRESS__) || defined(__SANITIZE_THREAD__)
    return true;
#else
    return false;
#endif
}

[[nodiscard]] inline glm::dvec3 offsetDirectionEastNorth(const glm::dvec3& originUnit, double planetRadiusMeters,
                                                         double eastMeters, double northMeters) noexcept {
    glm::dvec3 eastUnit{1.0, 0.0, 0.0};
    glm::dvec3 northUnit{0.0, 1.0, 0.0};
    surfaceExplorer::detail::computeSphericalEastNorthAxes(originUnit, eastUnit, northUnit);
    return glm::normalize(originUnit + (eastMeters / planetRadiusMeters) * eastUnit +
                          (northMeters / planetRadiusMeters) * northUnit);
}

[[nodiscard]] inline bool areRegionalSamplesBitwiseEqual(
    const regionalLandscape::RegionalLandscapeSample& first,
    const regionalLandscape::RegionalLandscapeSample& second) noexcept {
    const auto bitsEqualDouble = [](double left, double right) noexcept {
        std::uint64_t leftBits = 0U;
        std::uint64_t rightBits = 0U;
        std::memcpy(&leftBits, &left, sizeof(double));
        std::memcpy(&rightBits, &right, sizeof(double));
        return leftBits == rightBits;
    };
    const auto bitsEqualFloat = [](float left, float right) noexcept {
        std::uint32_t leftBits = 0U;
        std::uint32_t rightBits = 0U;
        std::memcpy(&leftBits, &left, sizeof(float));
        std::memcpy(&rightBits, &right, sizeof(float));
        return leftBits == rightBits;
    };
    return first.applied == second.applied &&
           bitsEqualDouble(first.elevationDeltaMeters, second.elevationDeltaMeters) &&
           bitsEqualDouble(first.gradientEastNorth.x, second.gradientEastNorth.x) &&
           bitsEqualDouble(first.gradientEastNorth.y, second.gradientEastNorth.y) &&
           bitsEqualDouble(first.constructiveVolcanicDeltaMeters, second.constructiveVolcanicDeltaMeters) &&
           bitsEqualDouble(first.fluvialIncisionDeltaMeters, second.fluvialIncisionDeltaMeters) &&
           bitsEqualDouble(first.glacialReliefDeltaMeters, second.glacialReliefDeltaMeters) &&
           bitsEqualFloat(first.drainageAreaLog, second.drainageAreaLog) &&
           bitsEqualFloat(first.exposedBedrockResistance, second.exposedBedrockResistance) &&
           bitsEqualFloat(first.exposedBedrockWeight, second.exposedBedrockWeight) &&
           bitsEqualFloat(first.sedimentAlluviumDepthMeters, second.sedimentAlluviumDepthMeters) &&
           bitsEqualFloat(first.talusDepthMeters, second.talusDepthMeters) &&
           bitsEqualFloat(first.valleyChannelWeight, second.valleyChannelWeight) &&
           bitsEqualFloat(first.faultFractureWeight, second.faultFractureWeight) &&
           bitsEqualFloat(first.lakeWaterDepthMeters, second.lakeWaterDepthMeters) &&
           bitsEqualDouble(first.lakeSurfaceElevationMeters, second.lakeSurfaceElevationMeters) &&
           first.hasLakeSurface == second.hasLakeSurface &&
           bitsEqualFloat(first.glacialTroughWeight, second.glacialTroughWeight) &&
           bitsEqualFloat(first.volcanicConeWeight, second.volcanicConeWeight) &&
           bitsEqualFloat(first.volcanicCalderaWeight, second.volcanicCalderaWeight) &&
           first.mesoscaleStratified.exposedStratigraphicHorizonIndex ==
               second.mesoscaleStratified.exposedStratigraphicHorizonIndex &&
           bitsEqualFloat(first.mesoscaleStratified.exposedHorizonPorosityFraction,
                          second.mesoscaleStratified.exposedHorizonPorosityFraction) &&
           bitsEqualFloat(first.mesoscaleStratified.exposedHorizonCementationFraction,
                          second.mesoscaleStratified.exposedHorizonCementationFraction) &&
           bitsEqualFloat(first.mesoscaleStratified.exposedHorizonBrittleDamageFraction,
                          second.mesoscaleStratified.exposedHorizonBrittleDamageFraction) &&
           bitsEqualDouble(first.mesoscaleStratified.subsurfaceFluidTableHeadMeters,
                           second.mesoscaleStratified.subsurfaceFluidTableHeadMeters) &&
           bitsEqualFloat(first.mesoscaleStratified.subsurfaceSaturatedThicknessMeters,
                          second.mesoscaleStratified.subsurfaceSaturatedThicknessMeters) &&
           bitsEqualFloat(first.mesoscaleStratified.seepageFaceDischargeCubicMetersPerSecond,
                          second.mesoscaleStratified.seepageFaceDischargeCubicMetersPerSecond) &&
           bitsEqualFloat(first.mesoscaleStratified.seepageFaceWetnessWeight,
                          second.mesoscaleStratified.seepageFaceWetnessWeight) &&
           bitsEqualFloat(first.mesoscaleStratified.breaklineSharpnessWeight,
                          second.mesoscaleStratified.breaklineSharpnessWeight) &&
           first.mesoscaleStratified.hasActiveOutcropSeepage == second.mesoscaleStratified.hasActiveOutcropSeepage &&
           first.mesoscaleStratified.applied == second.mesoscaleStratified.applied &&
           first.hasMultiscaleField == second.hasMultiscaleField &&
           bitsEqualDouble(first.multiscaleField.regional.strikeDirectionTangent.coordinateX,
                           second.multiscaleField.regional.strikeDirectionTangent.coordinateX) &&
           bitsEqualDouble(first.multiscaleField.regional.strikeDirectionTangent.coordinateY,
                           second.multiscaleField.regional.strikeDirectionTangent.coordinateY) &&
           bitsEqualDouble(first.multiscaleField.regional.strikeDirectionTangent.coordinateZ,
                           second.multiscaleField.regional.strikeDirectionTangent.coordinateZ) &&
           bitsEqualDouble(first.multiscaleField.regional.orogenicBeltEnvelope,
                           second.multiscaleField.regional.orogenicBeltEnvelope) &&
           bitsEqualDouble(first.multiscaleField.regional.watershedConvergenceFactor,
                           second.multiscaleField.regional.watershedConvergenceFactor) &&
           bitsEqualDouble(first.multiscaleField.regional.macroStructuralIntensity,
                           second.multiscaleField.regional.macroStructuralIntensity) &&
           bitsEqualDouble(first.multiscaleField.regional.prevailingWindTangent.coordinateX,
                           second.multiscaleField.regional.prevailingWindTangent.coordinateX) &&
           bitsEqualDouble(first.multiscaleField.regional.prevailingWindTangent.coordinateY,
                           second.multiscaleField.regional.prevailingWindTangent.coordinateY) &&
           bitsEqualDouble(first.multiscaleField.regional.prevailingWindTangent.coordinateZ,
                           second.multiscaleField.regional.prevailingWindTangent.coordinateZ) &&
           bitsEqualDouble(first.multiscaleField.regional.prevailingWindEastComponent,
                           second.multiscaleField.regional.prevailingWindEastComponent) &&
           bitsEqualDouble(first.multiscaleField.regional.prevailingWindNorthComponent,
                           second.multiscaleField.regional.prevailingWindNorthComponent) &&
           bitsEqualDouble(first.multiscaleField.regional.prevailingWindSpeedMetersPerSecond,
                           second.multiscaleField.regional.prevailingWindSpeedMetersPerSecond) &&
           bitsEqualDouble(first.multiscaleField.regional.preservedImpactBasinWeight,
                           second.multiscaleField.regional.preservedImpactBasinWeight) &&
           bitsEqualDouble(first.multiscaleField.regional.preservedImpactBasinRadiusMeters,
                           second.multiscaleField.regional.preservedImpactBasinRadiusMeters) &&
           bitsEqualDouble(first.multiscaleField.regional.preservedImpactBasinRadialNormalized,
                           second.multiscaleField.regional.preservedImpactBasinRadialNormalized) &&
           bitsEqualDouble(first.multiscaleField.regional.preservedImpactBasinOffsetTangent.coordinateX,
                           second.multiscaleField.regional.preservedImpactBasinOffsetTangent.coordinateX) &&
           bitsEqualDouble(first.multiscaleField.regional.preservedImpactBasinOffsetTangent.coordinateY,
                           second.multiscaleField.regional.preservedImpactBasinOffsetTangent.coordinateY) &&
           bitsEqualDouble(first.multiscaleField.regional.preservedImpactBasinOffsetTangent.coordinateZ,
                           second.multiscaleField.regional.preservedImpactBasinOffsetTangent.coordinateZ) &&
           bitsEqualDouble(first.prevailingWindEastNorth.x, second.prevailingWindEastNorth.x) &&
           bitsEqualDouble(first.prevailingWindEastNorth.y, second.prevailingWindEastNorth.y) &&
           bitsEqualDouble(first.prevailingWindTangent.coordinateX, second.prevailingWindTangent.coordinateX) &&
           bitsEqualDouble(first.prevailingWindTangent.coordinateY, second.prevailingWindTangent.coordinateY) &&
           bitsEqualDouble(first.prevailingWindTangent.coordinateZ, second.prevailingWindTangent.coordinateZ) &&
           bitsEqualDouble(first.prevailingWindSpeedMetersPerSecond, second.prevailingWindSpeedMetersPerSecond) &&
           bitsEqualDouble(first.preservedImpactBasinWeight, second.preservedImpactBasinWeight) &&
           bitsEqualDouble(first.preservedImpactBasinRadiusMeters, second.preservedImpactBasinRadiusMeters) &&
           bitsEqualDouble(first.preservedImpactBasinRadialNormalized, second.preservedImpactBasinRadialNormalized) &&
           bitsEqualDouble(first.preservedImpactBasinOffsetTangent.coordinateX,
                           second.preservedImpactBasinOffsetTangent.coordinateX) &&
           bitsEqualDouble(first.preservedImpactBasinOffsetTangent.coordinateY,
                           second.preservedImpactBasinOffsetTangent.coordinateY) &&
           bitsEqualDouble(first.preservedImpactBasinOffsetTangent.coordinateZ,
                           second.preservedImpactBasinOffsetTangent.coordinateZ) &&
           bitsEqualDouble(first.multiscaleField.meso.ridgeSpineFactor, second.multiscaleField.meso.ridgeSpineFactor) &&
           bitsEqualDouble(first.multiscaleField.meso.midslopeGradientFactor,
                           second.multiscaleField.meso.midslopeGradientFactor) &&
           bitsEqualDouble(first.multiscaleField.meso.valleyFloorWeight,
                           second.multiscaleField.meso.valleyFloorWeight) &&
           bitsEqualDouble(first.multiscaleField.meso.plateauEscarpmentWeight,
                           second.multiscaleField.meso.plateauEscarpmentWeight) &&
           bitsEqualDouble(first.multiscaleField.meso.drainageChannelProximity,
                           second.multiscaleField.meso.drainageChannelProximity) &&
           bitsEqualDouble(first.multiscaleField.meso.enclosedBasinWeight,
                           second.multiscaleField.meso.enclosedBasinWeight) &&
           bitsEqualDouble(first.multiscaleField.meso.signedMesoReliefMeters,
                           second.multiscaleField.meso.signedMesoReliefMeters) &&
           bitsEqualDouble(first.multiscaleField.site.outcropExposureWeight,
                           second.multiscaleField.site.outcropExposureWeight) &&
           bitsEqualDouble(first.multiscaleField.site.escarpmentRimWeight,
                           second.multiscaleField.site.escarpmentRimWeight) &&
           bitsEqualDouble(first.multiscaleField.site.footslopeApronWeight,
                           second.multiscaleField.site.footslopeApronWeight) &&
           bitsEqualDouble(first.multiscaleField.site.channelBenchWeight,
                           second.multiscaleField.site.channelBenchWeight) &&
           bitsEqualDouble(first.multiscaleField.site.coastalPromontoryWeight,
                           second.multiscaleField.site.coastalPromontoryWeight);
}

struct SyntheticRegionalPlanetFixture {
    std::shared_ptr<const world::voronoiSphere::VoronoiSphereGrid> grid;
    std::shared_ptr<simulation::planetColumns::PlanetColumns> columns;
    surfaceExplorer::SurfaceProcessReliefFields processFields{};
    surfaceExplorer::SurfaceHydrosphereReliefFields hydrosphere{};
    std::vector<float> plasticDamages;
    std::vector<float> liquidMassFractions;
    bool hasSurfaceWater = true;

    [[nodiscard]] regionalLandscape::RegionalLandscapeQueryContext makeQueryContext(
        double filterWidthMeters = 0.0) const noexcept {
        return regionalLandscape::RegionalLandscapeQueryContext{
            .processFields = &processFields,
            .hydrosphere = hasSurfaceWater ? &hydrosphere : nullptr,
            .cellPlasticDamages = plasticDamages,
            .cellLiquidMassFractions = liquidMassFractions,
            .hasAuthoritativeSurfaceWater = hasSurfaceWater,
            .filterWidthMeters = filterWidthMeters,
        };
    }
};

[[nodiscard]] inline SyntheticRegionalPlanetFixture buildSyntheticRegionalPlanetFixture(bool airlessDryWorld) {
    constexpr double earthRadiusMeters = 6'371'000.0;
    SyntheticRegionalPlanetFixture fixture{};
    fixture.grid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(4U, earthRadiusMeters);
    const std::uint32_t cellCount = fixture.grid->totalCellCount;
    fixture.hasSurfaceWater = !airlessDryWorld;

    fixture.columns = std::make_shared<simulation::planetColumns::PlanetColumns>();
    fixture.columns->grid = fixture.grid;
    fixture.columns->parameters.seed = 42U;
    fixture.columns->parameters.subdivisionLevel = 4U;
    fixture.columns->parameters.referenceRadiusMeters = earthRadiusMeters;
    fixture.columns->parameters.surfaceGravityMetersPerSecondSquared = 9.80665;
    fixture.columns->elevationMeters.resize(cellCount, 0.0);
    fixture.columns->surfaceTemperatureKelvin.resize(cellCount, 286.0);
    fixture.columns->surfaceLiquidFraction.resize(cellCount, 0.0);
    fixture.columns->brittleDamage.resize(cellCount, 0.0);
    fixture.columns->waterMassKilograms.resize(cellCount, 0.0);

    fixture.plasticDamages.resize(cellCount, 0.0f);
    fixture.liquidMassFractions.resize(cellCount, 0.0f);

    fixture.hydrosphere.cellWaterDepthMeters.resize(cellCount, 0.0f);
    fixture.hydrosphere.cellWaterSurfaceElevationMeters.resize(cellCount, 0.0);
    fixture.hydrosphere.cellSurfaceIceFraction.resize(cellCount, 0.0f);
    fixture.hydrosphere.cellSeaIceThicknessMeters.resize(cellCount, 0.0f);

    auto& process = fixture.processFields;
    process.valid = true;
    process.hasActiveMultiscaleLandforms = true;
    process.hasAtmosphere = !airlessDryWorld;
    process.hasSurfaceHydrosphere = !airlessDryWorld;
    process.environmentalLapseRateKelvinPerMeter = 0.0065;
    process.deformation.signedConvergencePerSecond.resize(cellCount, 0.0f);
    process.deformation.deviatoricShearRatePerSecond.resize(cellCount, 0.0f);
    process.deformation.principalStrikeEast.resize(cellCount, 0.0f);
    process.deformation.principalStrikeNorth.resize(cellCount, 1.0f);
    process.deformation.topographicGradientEast.resize(cellCount, 0.0f);
    process.deformation.topographicGradientNorth.resize(cellCount, 0.0f);
    process.deformation.scarpPolarityCrossStrike.resize(cellCount, 0.0f);
    process.deformation.maximumIncidentEdgeDamage.resize(cellCount, 0.0f);
    process.deformation.crustalThicknessMeters.resize(cellCount, 35'000.0f);
    process.deformation.felsicSilicateFraction.resize(cellCount, 0.72f);

    process.drainage.grossPrecipitationMetersPerSecond.resize(cellCount, 0.0f);
    process.drainage.budykoAridityIndex.resize(cellCount, airlessDryWorld ? 100.0f : 0.72f);
    process.drainage.runoffDischargeCubicMetersPerSecond.resize(cellCount, 0.0f);
    process.drainage.downhillFlowEast.resize(cellCount, 0.0f);
    process.drainage.downhillFlowNorth.resize(cellCount, 0.0f);
    process.drainage.closedBasinEvaporiteIndex.resize(cellCount, 0.0f);
    process.drainage.equilibriumSnowIceFraction.resize(cellCount, 0.0f);
    process.drainage.equilibriumGlacierFraction.resize(cellCount, 0.0f);

    process.surfaceWind.windSpeedTenMetersPerSecond.resize(cellCount, airlessDryWorld ? 0.0f : 6.0f);
    process.surfaceWind.windEastMetersPerSecond.resize(cellCount, airlessDryWorld ? 0.0f : 5.0f);
    process.surfaceWind.windNorthMetersPerSecond.resize(cellCount, 0.0f);
    process.aeolian.sandAccumulationPotential.resize(cellCount, 0.0f);
    process.aeolian.deflationLagPotential.resize(cellCount, 0.0f);
    process.aeolian.aerodynamicDragLengthMeters.resize(cellCount, 0.5f);

    process.cellSurfaceIronMassFraction.resize(cellCount, 0.02f);
    process.cellBasaltFreshness.resize(cellCount, 0.25f);
    process.cellCoarseSiliciclasticThicknessMeters.resize(cellCount, 180.0f);
    process.cellFineSiliciclasticThicknessMeters.resize(cellCount, 160.0f);
    process.cellCarbonateThicknessMeters.resize(cellCount, 70.0f);
    process.cellBiogenicCarbonateThicknessMeters.resize(cellCount, 0.0f);
    process.cellEvaporiteThicknessMeters.resize(cellCount, 0.0f);
    process.cellSedimentLithificationFraction.resize(cellCount, 0.78f);
    process.cellMaficVolcanicEdificeThicknessMeters.resize(cellCount, 0.0f);
    process.cellFelsicVolcanicEdificeThicknessMeters.resize(cellCount, 0.0f);
    process.cellGlacialErosionDepthMeters.resize(cellCount, 0.0f);
    process.cellSoilThicknessMeters.resize(cellCount, airlessDryWorld ? 0.0f : 0.6f);
    process.cellVegetationBiomassKilogramsPerSquareMeter.resize(cellCount, airlessDryWorld ? 0.0f : 2.0f);
    process.cellTopographicReliefSlope.resize(cellCount, 0.002f);
    process.cellTopographicLaplacianPerMeter.resize(cellCount, 0.0f);
    process.cellDrainageAreaRatio.resize(cellCount, 1.0f);

    const glm::dvec3 mountainCenter = glm::normalize(glm::dvec3{1.0, 0.25, 0.0});
    const glm::dvec3 plainCenter = glm::dvec3{-1.0, 0.0, 0.0};
    const glm::dvec3 abyssalCenter = glm::dvec3{0.0, -1.0, 0.0};

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& cellDirection = fixture.grid->cellDirections[cellIndex];
        const glm::dvec3 direction{cellDirection.coordinateX, cellDirection.coordinateY, cellDirection.coordinateZ};
        const double mountainAngle = std::acos(std::clamp(glm::dot(direction, mountainCenter), -1.0, 1.0));
        const double plainAngle = std::acos(std::clamp(glm::dot(direction, plainCenter), -1.0, 1.0));
        const double abyssalAngle = std::acos(std::clamp(glm::dot(direction, abyssalCenter), -1.0, 1.0));

        const double mountainBell = std::exp(-(mountainAngle * mountainAngle) / (0.62 * 0.62));
        const double plainBell = std::exp(-(plainAngle * plainAngle) / (0.55 * 0.55));
        const double abyssalBell = std::exp(-(abyssalAngle * abyssalAngle) / (0.45 * 0.45));

        double elevationMeters = 180.0 * plainBell + 3'100.0 * mountainBell - 4'200.0 * abyssalBell;
        if (airlessDryWorld) {
            elevationMeters = std::max(elevationMeters, 200.0);
        }
        fixture.columns->elevationMeters[cellIndex] = elevationMeters;

        const bool inMountainBelt = mountainBell > 0.20;
        const bool inLowlandPlain = plainBell > 0.35 && !inMountainBelt;
        if (inMountainBelt) {
            const float convergence = static_cast<float>(9.0e-16 * mountainBell);
            const float damage = static_cast<float>(std::clamp(0.70 * mountainBell, 0.0, 1.0));
            process.deformation.signedConvergencePerSecond[cellIndex] = convergence;
            process.deformation.deviatoricShearRatePerSecond[cellIndex] = 0.5f * convergence;
            process.deformation.maximumIncidentEdgeDamage[cellIndex] = damage;
            process.deformation.crustalThicknessMeters[cellIndex] =
                static_cast<float>(38'000.0 + 18'000.0 * mountainBell);
            process.deformation.topographicGradientEast[cellIndex] = 0.012f;
            process.deformation.topographicGradientNorth[cellIndex] = -0.008f;
            process.cellTopographicReliefSlope[cellIndex] = static_cast<float>(0.018 * mountainBell);
            fixture.columns->brittleDamage[cellIndex] = static_cast<double>(damage);
            fixture.plasticDamages[cellIndex] = damage;
            if (airlessDryWorld) {
                process.cellFelsicVolcanicEdificeThicknessMeters[cellIndex] = 2'400.0f;
            } else {
                process.drainage.grossPrecipitationMetersPerSecond[cellIndex] = 4.6e-8f;
                process.drainage.budykoAridityIndex[cellIndex] = 0.62f;
                process.drainage.runoffDischargeCubicMetersPerSecond[cellIndex] = 320.0f;
                process.drainage.downhillFlowEast[cellIndex] = 0.8f;
                process.drainage.downhillFlowNorth[cellIndex] = -0.6f;
                process.cellSoilThicknessMeters[cellIndex] = 0.15f;
                process.cellVegetationBiomassKilogramsPerSquareMeter[cellIndex] = 0.9f;
            }
        } else if (inLowlandPlain) {
            fixture.columns->elevationMeters[cellIndex] = 140.0 + 8.0 * direction.y;
            process.deformation.signedConvergencePerSecond[cellIndex] = 0.0f;
            process.deformation.deviatoricShearRatePerSecond[cellIndex] = 0.0f;
            process.deformation.maximumIncidentEdgeDamage[cellIndex] = 0.02f;
            process.cellTopographicReliefSlope[cellIndex] = 0.0004f;
            process.cellCoarseSiliciclasticThicknessMeters[cellIndex] = 80.0f;
            process.cellFineSiliciclasticThicknessMeters[cellIndex] = 320.0f;
            process.cellSedimentLithificationFraction[cellIndex] = 0.20f;
            // Ancient Snowball-Earth glacial erosion memory must never trigger active U-troughs on a warm plain.
            process.cellGlacialErosionDepthMeters[cellIndex] = 420.0f;
            if (!airlessDryWorld) {
                process.drainage.grossPrecipitationMetersPerSecond[cellIndex] = 2.6e-8f;
                process.drainage.budykoAridityIndex[cellIndex] = 0.85f;
                process.cellSoilThicknessMeters[cellIndex] = 2.2f;
                process.cellVegetationBiomassKilogramsPerSquareMeter[cellIndex] = 5.5f;
            }
        }

        if (!airlessDryWorld && fixture.columns->elevationMeters[cellIndex] < 0.0) {
            const double depthMeters = -fixture.columns->elevationMeters[cellIndex];
            fixture.hydrosphere.cellWaterDepthMeters[cellIndex] = static_cast<float>(depthMeters);
            fixture.hydrosphere.cellWaterSurfaceElevationMeters[cellIndex] = 0.0;
        }
    }
    return fixture;
}

// 1. Equiangular cube-projection round-trip & partition-of-unity Jacobian parity across interior, tile seam, tile
// corner, cube-face edge, and cube corner.
[[nodiscard]] inline bool verifyCubeProjectionAndJacobianParity() {
    using namespace regionalLandscape;
    constexpr double earthRadiusMeters = 6'371'000.0;
    const std::uint32_t tilesPerFace = computeRegionalTilesPerCubeFace(earthRadiusMeters);
    if (tilesPerFace != referenceEarthTilesPerCubeFace) {
        std::fprintf(stderr, "[FAIL] RegionalLandscapeTests: expected %u Earth tiles/face, got %u\n",
                     referenceEarthTilesPerCubeFace, tilesPerFace);
        return false;
    }

    // Round-trip projection check on all 6 faces.
    for (std::uint32_t faceIndex = 0U; faceIndex < regionalCubeFaceCount; ++faceIndex) {
        const glm::dvec3 testDirection = regionalCubeFaceToUnitDirection(faceIndex, 0.37, -0.61);
        const RegionalCubeFaceProjection projected = projectUnitDirectionToRegionalCubeFace(testDirection, faceIndex);
        if (!projected.valid || std::abs(projected.faceCoordinateU - 0.37) > 1.0e-12 ||
            std::abs(projected.faceCoordinateV + 0.61) > 1.0e-12) {
            std::fprintf(stderr, "[FAIL] RegionalLandscapeTests: cube projection round-trip failed on face %u\n",
                         faceIndex);
            return false;
        }
    }

    // Interior point must return strictly 1 blend entry with weight = 1.0 and zero gradient.
    const std::uint32_t centerTile = tilesPerFace / 2U;
    const double tileCenterCoordinate =
        static_cast<double>(regionalTileApronCells) + 0.5 * static_cast<double>(regionalTileCoreCells);
    const glm::dvec3 interiorDirection = regionalTileGridNodeToUnitDirection(
        {0U, centerTile, centerTile}, tilesPerFace, tileCenterCoordinate, tileCenterCoordinate);
    const RegionalTileBlendSet interiorSet =
        evaluateRegionalTileBlendSet(interiorDirection, earthRadiusMeters, tilesPerFace);
    if (interiorSet.count != 1U || std::abs(interiorSet.entries[0U].weight - 1.0) > 1.0e-12 ||
        glm::length(interiorSet.entries[0U].weightGradientEastNorth) > 1.0e-15) {
        std::fprintf(stderr, "[FAIL] RegionalLandscapeTests: interior blend set expected 1 unit entry, got %u\n",
                     interiorSet.count);
        return false;
    }

    // Test smooth composite scalar field F(dir) = sum_k w_k(dir) * f_k(localGridU_k, localGridV_k) where each tile
    // carries a distinct deterministic smooth polynomial, verifying analytical vs central finite-difference gradient
    // error < 1e-5 at interior, tile seam, tile corner, cube-face edge, and cube corner!
    const auto evaluateSyntheticTileField = [](const RegionalLandscapeTileKey& tileKey, double gridU, double gridV,
                                               double& derivativeUOut, double& derivativeVOut) noexcept -> double {
        const double seedOffset =
            static_cast<double>((tileKey.cubeFaceIndex * 131U + tileKey.tileColumn * 17U + tileKey.tileRow * 31U) %
                                29U) *
            0.13;
        const double scaledU = (gridU - 128.0) * 0.015;
        const double scaledV = (gridV - 128.0) * 0.015;
        derivativeUOut = (14.0 * std::cos(scaledU + seedOffset) + 6.0 * scaledV) * 0.015;
        derivativeVOut = (-11.0 * std::sin(scaledV - 0.5 * seedOffset) + 6.0 * scaledU) * 0.015;
        return 14.0 * std::sin(scaledU + seedOffset) + 11.0 * std::cos(scaledV - 0.5 * seedOffset) +
               6.0 * scaledU * scaledV + 3.0 * seedOffset;
    };
    const auto evaluateCompositeField = [&](const glm::dvec3& direction, glm::dvec2& analyticalGradientOut) noexcept {
        const RegionalTileBlendSet blendSet = evaluateRegionalTileBlendSet(direction, earthRadiusMeters, tilesPerFace);
        double value = 0.0;
        glm::dvec2 gradient{0.0, 0.0};
        for (std::uint32_t entryIndex = 0U; entryIndex < blendSet.count; ++entryIndex) {
            const RegionalTileBlendWeight& entry = blendSet.entries[entryIndex];
            double derivativeU = 0.0;
            double derivativeV = 0.0;
            const double tileValue =
                evaluateSyntheticTileField(entry.tileKey, entry.localGridU, entry.localGridV, derivativeU, derivativeV);
            const glm::dvec2 tileGradient =
                derivativeU * entry.localGridUGradientEastNorth + derivativeV * entry.localGridVGradientEastNorth;
            value += entry.weight * tileValue;
            gradient += entry.weight * tileGradient + tileValue * entry.weightGradientEastNorth;
        }
        analyticalGradientOut = gradient;
        return value;
    };

    const double edgeProbeCoordinate = static_cast<double>(regionalTileApronCells) + 1.5;
    const std::array<std::pair<const char*, glm::dvec3>, 5U> probes{{
        {"interior", interiorDirection},
        {"tile-edge", regionalTileGridNodeToUnitDirection({0U, centerTile, centerTile}, tilesPerFace,
                                                          edgeProbeCoordinate, tileCenterCoordinate)},
        {"tile-corner", regionalTileGridNodeToUnitDirection({0U, centerTile, centerTile}, tilesPerFace,
                                                            edgeProbeCoordinate + 0.5, edgeProbeCoordinate + 1.5)},
        {"cube-face-edge", glm::normalize(glm::dvec3{1.0, 0.9994, 0.14})},
        {"cube-corner", glm::normalize(glm::dvec3{1.0, 0.9996, 0.9993})},
    }};
    constexpr double finiteDifferenceStepMeters = 0.05;
    for (const auto& [label, probeDirection] : probes) {
        const RegionalTileBlendSet set = evaluateRegionalTileBlendSet(probeDirection, earthRadiusMeters, tilesPerFace);
        double weightSum = 0.0;
        glm::dvec2 weightGradientSum{0.0, 0.0};
        for (std::uint32_t entryIndex = 0U; entryIndex < set.count; ++entryIndex) {
            weightSum += set.entries[entryIndex].weight;
            weightGradientSum += set.entries[entryIndex].weightGradientEastNorth;
        }
        if (std::abs(weightSum - 1.0) > 1.0e-12 || glm::length(weightGradientSum) > 1.0e-12) {
            std::fprintf(stderr,
                         "[FAIL] RegionalLandscapeTests (%s): partition-of-unity violated (sum=%.12f grad=%.3e)\n",
                         label, weightSum, glm::length(weightGradientSum));
            return false;
        }
        glm::dvec2 analyticalGradient{0.0, 0.0};
        static_cast<void>(evaluateCompositeField(probeDirection, analyticalGradient));
        glm::dvec2 unusedGradient{};
        const double eastFinite = (evaluateCompositeField(offsetDirectionEastNorth(probeDirection, earthRadiusMeters,
                                                                                   finiteDifferenceStepMeters, 0.0),
                                                          unusedGradient) -
                                   evaluateCompositeField(offsetDirectionEastNorth(probeDirection, earthRadiusMeters,
                                                                                   -finiteDifferenceStepMeters, 0.0),
                                                          unusedGradient)) /
                                  (2.0 * finiteDifferenceStepMeters);
        const double northFinite = (evaluateCompositeField(offsetDirectionEastNorth(probeDirection, earthRadiusMeters,
                                                                                    0.0, finiteDifferenceStepMeters),
                                                           unusedGradient) -
                                    evaluateCompositeField(offsetDirectionEastNorth(probeDirection, earthRadiusMeters,
                                                                                    0.0, -finiteDifferenceStepMeters),
                                                           unusedGradient)) /
                                   (2.0 * finiteDifferenceStepMeters);
        const glm::dvec2 finiteGradient{eastFinite, northFinite};
        const double relativeError =
            glm::length(analyticalGradient - finiteGradient) / std::max(glm::length(finiteGradient), 1.0e-6);
        if (!std::isfinite(relativeError) || !(relativeError < 1.0e-5)) {
            std::fprintf(stderr,
                         "[FAIL] RegionalLandscapeTests (%s): Jacobian gradient parity error=%.3e "
                         "analytical=(%.6e, %.6e) finite=(%.6e, %.6e)\n",
                         label, relativeError, analyticalGradient.x, analyticalGradient.y, finiteGradient.x,
                         finiteGradient.y);
            return false;
        }
    }
    return true;
}

// 2. Single-core active tile solve latency (< 100 ms), abyssal early-out, and 1T == 8T bitwise determinism.
[[nodiscard]] inline bool verifyLatencyAndConcurrentBitwiseDeterminism(const SyntheticRegionalPlanetFixture& fixture) {
    using namespace regionalLandscape;
    constexpr double earthRadiusMeters = 6'371'000.0;
    const auto queryContext = fixture.makeQueryContext(0.0);

    const auto makeCacheConfiguration = [&]() {
        return RegionalLandscapeCacheConfiguration{
            .grid = fixture.grid,
            .sourceColumns = fixture.columns,
            .planetRadiusMeters = earthRadiusMeters,
            .planetSeed = 42U,
            .maximumCachedActiveTiles = 64U,
        };
    };

    const RegionalLandscapeCache singleThreadCache(makeCacheConfiguration());
    const glm::dvec3 mountainProbe = glm::normalize(glm::dvec3{1.0, 0.16, 0.04});
    const RegionalLandscapeSample firstMountainSample = singleThreadCache.sample(mountainProbe, queryContext);
    const RegionalLandscapeCacheStatistics statisticsAfterFirst = singleThreadCache.statistics();
    const double maximumAllowedSolveMilliseconds = isRegionalSanitizerBuild() ? 600.0 : 100.0;
    if (!firstMountainSample.applied || statisticsAfterFirst.activeTilesSolved == 0U ||
        !(statisticsAfterFirst.lastActiveTileSolveMilliseconds < maximumAllowedSolveMilliseconds)) {
        std::fprintf(stderr,
                     "[FAIL] RegionalLandscapeTests: active tile solve latency failed (applied=%d active=%llu "
                     "solveMs=%.2f limitMs=%.1f)\n",
                     firstMountainSample.applied ? 1 : 0,
                     static_cast<unsigned long long>(statisticsAfterFirst.activeTilesSolved),
                     statisticsAfterFirst.lastActiveTileSolveMilliseconds, maximumAllowedSolveMilliseconds);
        return false;
    }

    // Abyssal ocean early-out check (> 600 m deep around -Y pole).
    const RegionalLandscapeSample abyssalSample = singleThreadCache.sample(glm::dvec3{0.0, -1.0, 0.0}, queryContext);
    const RegionalLandscapeCacheStatistics statisticsAfterAbyssal = singleThreadCache.statistics();
    if (abyssalSample.applied || statisticsAfterAbyssal.uniformZeroTilesSolved == 0U) {
        std::fprintf(stderr, "[FAIL] RegionalLandscapeTests: abyssal ocean tile failed to early-out as uniformZero\n");
        return false;
    }

    // 1T == 8T bitwise determinism across 96 overlapping queries spanning seams and active tiles.
    std::vector<glm::dvec3> probeDirections;
    probeDirections.reserve(96U);
    const std::uint32_t tilesPerFace = singleThreadCache.tilesPerCubeFace();
    const std::uint32_t seamTileIndex = tilesPerFace / 2U;
    const double seamCoordinate = static_cast<double>(regionalTileApronCells);
    const double midpointCoordinate = seamCoordinate + 0.5 * static_cast<double>(regionalTileCoreCells);
    for (std::uint32_t index = 0U; index < 96U; ++index) {
        const std::uint32_t probeColumn = index % 12U;
        const std::uint32_t probeRow = index / 12U;
        const double offsetU = (static_cast<double>(probeColumn) - 5.5) * 4.5;
        const double offsetV = (static_cast<double>(probeRow) - 3.5) * 7.0;
        const glm::dvec3 baseDirection =
            (index % 3U == 0U)
                ? regionalTileGridNodeToUnitDirection({0U, seamTileIndex, seamTileIndex}, tilesPerFace,
                                                      seamCoordinate + offsetU, midpointCoordinate + offsetV)
                : offsetDirectionEastNorth(mountainProbe, earthRadiusMeters, offsetU * 1'200.0, offsetV * 1'200.0);
        probeDirections.push_back(baseDirection);
    }

    const RegionalLandscapeCache baselineCache(makeCacheConfiguration());
    std::vector<RegionalLandscapeSample> singleThreadResults(probeDirections.size());
    for (std::size_t index = 0U; index < probeDirections.size(); ++index) {
        singleThreadResults[index] = baselineCache.sample(probeDirections[index], queryContext);
    }

    const RegionalLandscapeCache concurrentCache(makeCacheConfiguration());
    std::vector<RegionalLandscapeSample> multiThreadResults(probeDirections.size());
    constexpr std::size_t workerThreadCount = 8U;
    std::array<std::thread, workerThreadCount> workers{};
    for (std::size_t workerIndex = 0U; workerIndex < workerThreadCount; ++workerIndex) {
        workers[workerIndex] = std::thread([&, workerIndex]() {
            for (std::size_t index = workerIndex; index < probeDirections.size(); index += workerThreadCount) {
                multiThreadResults[index] = concurrentCache.sample(probeDirections[index], queryContext);
            }
        });
    }
    for (std::thread& worker : workers) {
        worker.join();
    }
    for (std::size_t index = 0U; index < probeDirections.size(); ++index) {
        const RegionalLandscapeSample& sample = singleThreadResults[index];
        if (!areRegionalSamplesBitwiseEqual(sample, multiThreadResults[index])) {
            std::fprintf(stderr, "[FAIL] RegionalLandscapeTests: 1T vs 8T bitwise mismatch at probe %zu\n", index);
            return false;
        }
        if (sample.applied) {
            const auto& regionalField = sample.multiscaleField.regional;
            const double windOrthogonality =
                std::abs(sample.prevailingWindTangent.coordinateX * probeDirections[index].x +
                         sample.prevailingWindTangent.coordinateY * probeDirections[index].y +
                         sample.prevailingWindTangent.coordinateZ * probeDirections[index].z);
            if (!sample.hasMultiscaleField ||
                sample.prevailingWindEastNorth.x != regionalField.prevailingWindEastComponent ||
                sample.prevailingWindEastNorth.y != regionalField.prevailingWindNorthComponent ||
                !(sample.prevailingWindTangent == regionalField.prevailingWindTangent) ||
                sample.prevailingWindSpeedMetersPerSecond != regionalField.prevailingWindSpeedMetersPerSecond ||
                sample.preservedImpactBasinWeight != regionalField.preservedImpactBasinWeight ||
                sample.preservedImpactBasinRadiusMeters != regionalField.preservedImpactBasinRadiusMeters ||
                sample.preservedImpactBasinRadialNormalized != regionalField.preservedImpactBasinRadialNormalized ||
                !(sample.preservedImpactBasinOffsetTangent == regionalField.preservedImpactBasinOffsetTangent) ||
                windOrthogonality > 1.0e-12) {
                std::fprintf(stderr, "[FAIL] RegionalLandscapeTests: wind/impact propagation failed at probe %zu\n",
                             index);
                return false;
            }
        }
    }
    std::printf("[regional-landscape] latency=%.2f ms (limit %.0f ms) | 1T==8T bitwise PASS (%zu probes)\n",
                statisticsAfterFirst.lastActiveTileSolveMilliseconds, maximumAllowedSolveMilliseconds,
                probeDirections.size());
    return true;
}

// 3. Zero seam continuity (0.000 m height jump + < 1e-4 analytical vs finite-difference gradient parity) across a
// fine 10 m transect crossing BOTH an internal tile seam AND a cube-face seam.
[[nodiscard]] inline bool verifyZeroSeamContinuityAndGradientParity(const SyntheticRegionalPlanetFixture& fixture) {
    using namespace regionalLandscape;
    constexpr double earthRadiusMeters = 6'371'000.0;
    const RegionalLandscapeCache cache(RegionalLandscapeCacheConfiguration{
        .grid = fixture.grid,
        .sourceColumns = fixture.columns,
        .planetRadiusMeters = earthRadiusMeters,
        .planetSeed = 42U,
        .maximumCachedActiveTiles = 64U,
    });
    const auto queryContext = fixture.makeQueryContext(0.0);
    const std::uint32_t tilesPerFace = cache.tilesPerCubeFace();
    const std::uint32_t seamTileIndex = tilesPerFace / 2U;
    const double seamCoordinate = static_cast<double>(regionalTileApronCells);
    const double midpointCoordinate = seamCoordinate + 0.5 * static_cast<double>(regionalTileCoreCells);

    const std::array<std::pair<const char*, glm::dvec3>, 2U> seamCenters{{
        {"tile-seam", regionalTileGridNodeToUnitDirection({0U, seamTileIndex, seamTileIndex}, tilesPerFace,
                                                          seamCoordinate, midpointCoordinate)},
        {"cube-face-seam", glm::normalize(glm::dvec3{1.0, 1.0, 0.08})},
    }};
    for (const auto& [seamLabel, centerDirection] : seamCenters) {
        // Fine 10 m transect spanning 600 m directly across the seam.
        constexpr int stepCount = 60;
        constexpr double stepMeters = 10.0;
        RegionalLandscapeSample previousSample{};
        bool hasPrevious = false;
        for (int stepIndex = -stepCount / 2; stepIndex <= stepCount / 2; ++stepIndex) {
            const double offsetMeters = static_cast<double>(stepIndex) * stepMeters;
            const glm::dvec3 pointDirection =
                offsetDirectionEastNorth(centerDirection, earthRadiusMeters, offsetMeters, offsetMeters * 0.5);
            const RegionalLandscapeSample currentSample = cache.sample(pointDirection, queryContext);
            if (!currentSample.applied || !std::isfinite(currentSample.elevationDeltaMeters)) {
                std::fprintf(stderr, "[FAIL] RegionalLandscapeTests (%s): inactive or non-finite sample at step %d\n",
                             seamLabel, stepIndex);
                return false;
            }
            if (hasPrevious) {
                const glm::dvec2 displacementEastNorth{stepMeters, stepMeters * 0.5};
                const glm::dvec2 midpointGradient =
                    0.5 * (previousSample.gradientEastNorth + currentSample.gradientEastNorth);
                const double expectedStepDelta = glm::dot(midpointGradient, displacementEastNorth);
                const double actualStepDelta = currentSample.elevationDeltaMeters - previousSample.elevationDeltaMeters;
                if (std::abs(actualStepDelta - expectedStepDelta) > 0.15) {
                    std::fprintf(stderr,
                                 "[FAIL] RegionalLandscapeTests (%s): discontinuity at step %d "
                                 "(actualDelta=%.4f expected=%.4f)\n",
                                 seamLabel, stepIndex, actualStepDelta, expectedStepDelta);
                    return false;
                }
            }
            previousSample = currentSample;
            hasPrevious = true;
        }

        // Exact micro-jump & analytical vs central finite-difference gradient parity (< 1e-4) right across the seam.
        for (const double offsetMeters : {-120.0, 0.0, 120.0}) {
            const glm::dvec3 probe = offsetDirectionEastNorth(centerDirection, earthRadiusMeters, offsetMeters, 0.0);
            const RegionalLandscapeSample centerSample = cache.sample(probe, queryContext);
            constexpr double finiteStepMeters = 0.01;
            const double eastPlusElevation =
                cache.sample(offsetDirectionEastNorth(probe, earthRadiusMeters, finiteStepMeters, 0.0), queryContext)
                    .elevationDeltaMeters;
            const double eastMinusElevation =
                cache.sample(offsetDirectionEastNorth(probe, earthRadiusMeters, -finiteStepMeters, 0.0), queryContext)
                    .elevationDeltaMeters;
            const double eastFinite = (eastPlusElevation - eastMinusElevation) / (2.0 * finiteStepMeters);
            const double northFinite =
                (cache.sample(offsetDirectionEastNorth(probe, earthRadiusMeters, 0.0, finiteStepMeters), queryContext)
                     .elevationDeltaMeters -
                 cache.sample(offsetDirectionEastNorth(probe, earthRadiusMeters, 0.0, -finiteStepMeters), queryContext)
                     .elevationDeltaMeters) /
                (2.0 * finiteStepMeters);
            const glm::dvec2 finiteGradient{eastFinite, northFinite};
            const double relativeError = glm::length(centerSample.gradientEastNorth - finiteGradient) /
                                         std::max(glm::length(finiteGradient), 1.0e-3);
            const double linearStepError = std::abs((eastPlusElevation - eastMinusElevation) -
                                                    2.0 * finiteStepMeters * centerSample.gradientEastNorth.x);
            if (!std::isfinite(relativeError) || !(relativeError < 1.0e-4) || !(linearStepError < 1.0e-5)) {
                std::fprintf(stderr,
                             "[FAIL] RegionalLandscapeTests (%s @ %.0f m): gradient parity error=%.3e jumpErr=%.3e "
                             "analytical=(%.6f, %.6f) finite=(%.6f, %.6f)\n",
                             seamLabel, offsetMeters, relativeError, linearStepError, centerSample.gradientEastNorth.x,
                             centerSample.gradientEastNorth.y, finiteGradient.x, finiteGradient.y);
                return false;
            }
        }
    }
    return true;
}

// 4. Physical morphology: humid mountain dendritic channels & bedrock walls vs calm alluvial plain vs airless dry
// gravitational mass wasting with zero spurious rivers.
[[nodiscard]] inline bool verifyPhysicalMorphologyAndRegimeContrast(const SyntheticRegionalPlanetFixture& wetFixture) {
    using namespace regionalLandscape;
    constexpr double earthRadiusMeters = 6'371'000.0;
    const auto wetContext = wetFixture.makeQueryContext(0.0);
    const std::uint32_t tilesPerFace = computeRegionalTilesPerCubeFace(earthRadiusMeters);

    // Inspect a solved humid mountain tile directly for connected dendritic drainage and zero square-pillow tile walls.
    const glm::dvec3 mountainCoreProbe = glm::normalize(glm::dvec3{1.0, 0.25, 0.0});
    const RegionalTileBlendSet mountainTileBlend =
        evaluateRegionalTileBlendSet(mountainCoreProbe, earthRadiusMeters, tilesPerFace);
    const RegionalLandscapeTileKey mountainTileKey = mountainTileBlend.entries[0U].tileKey;
    const RegionalLandscapeTileData mountainTile =
        solveRegionalLandscapeTile(mountainTileKey, RegionalTileSolveInputs{
                                                        .grid = wetFixture.grid.get(),
                                                        .sourceColumns = wetFixture.columns.get(),
                                                        .queryContext = &wetContext,
                                                        .planetRadiusMeters = earthRadiusMeters,
                                                        .planetSeed = 42U,
                                                        .tilesPerCubeFace = tilesPerFace,
                                                    });
    if (mountainTile.uniformZero || mountainTile.nodes.size() != regionalTileNodeCount) {
        std::fprintf(stderr, "[FAIL] RegionalLandscapeTests: humid mountain tile unexpectedly uniformZero\n");
        return false;
    }

    // Anti-square-pillow verification: core-boundary mean elevation delta must agree closely with interior mean
    // (no artificial tile-perimeter drop/wall) AND neighbor tile core must match along the shared seam.
    const RegionalLandscapeTileKey neighborTileKey{
        mountainTileKey.cubeFaceIndex,
        mountainTileKey.tileColumn + 1U < tilesPerFace ? (mountainTileKey.tileColumn + 1U)
                                                       : (mountainTileKey.tileColumn - 1U),
        mountainTileKey.tileRow,
    };
    const RegionalLandscapeTileData neighborMountainTile =
        solveRegionalLandscapeTile(neighborTileKey, RegionalTileSolveInputs{
                                                        .grid = wetFixture.grid.get(),
                                                        .sourceColumns = wetFixture.columns.get(),
                                                        .queryContext = &wetContext,
                                                        .planetRadiusMeters = earthRadiusMeters,
                                                        .planetSeed = 42U,
                                                        .tilesPerCubeFace = tilesPerFace,
                                                    });
    const bool neighborIsRight = neighborTileKey.tileColumn > mountainTileKey.tileColumn;
    const std::uint32_t leftSeamColumn =
        neighborIsRight ? (regionalTileApronCells + regionalTileCoreCells) : regionalTileApronCells;
    const std::uint32_t rightSeamColumn =
        neighborIsRight ? regionalTileApronCells : (regionalTileApronCells + regionalTileCoreCells);
    double seamAbsoluteDifferenceSum = 0.0;
    std::vector<double> seamAbsoluteDifferences;
    seamAbsoluteDifferences.reserve(regionalTileCoreCells);
    double boundaryDeltaSum = 0.0;
    double interiorDeltaSum = 0.0;
    for (std::uint32_t rowIndex = regionalTileApronCells; rowIndex < regionalTileApronCells + regionalTileCoreCells;
         ++rowIndex) {
        const float leftValue =
            mountainTile.nodes[rowIndex * regionalTileGridSide + leftSeamColumn].elevationDeltaMeters;
        const float rightValue =
            neighborMountainTile.nodes[rowIndex * regionalTileGridSide + rightSeamColumn].elevationDeltaMeters;
        const double absoluteDifference = std::abs(static_cast<double>(leftValue - rightValue));
        seamAbsoluteDifferenceSum += absoluteDifference;
        seamAbsoluteDifferences.push_back(absoluteDifference);
        boundaryDeltaSum += static_cast<double>(leftValue);
        interiorDeltaSum += static_cast<double>(
            mountainTile.nodes[rowIndex * regionalTileGridSide + (regionalTileApronCells + regionalTileCoreCells / 2U)]
                .elevationDeltaMeters);
    }
    std::sort(seamAbsoluteDifferences.begin(), seamAbsoluteDifferences.end());
    const double percentileNinetyFiveSeamDifferenceMeters =
        seamAbsoluteDifferences[(seamAbsoluteDifferences.size() * 95U) / 100U];

    double minimumMountainDelta = 1.0e9;
    double maximumMountainDelta = -1.0e9;
    double coreDeltaSum = 0.0;
    double minimumFluvialIncision = 0.0;
    float maximumBedrockWeight = 0.0f;
    float maximumDrainageLog = 0.0f;
    for (std::uint32_t rowIndex = regionalTileApronCells; rowIndex < regionalTileApronCells + regionalTileCoreCells;
         ++rowIndex) {
        for (std::uint32_t columnIndex = regionalTileApronCells;
             columnIndex < regionalTileApronCells + regionalTileCoreCells; ++columnIndex) {
            const std::uint32_t nodeIndex = rowIndex * regionalTileGridSide + columnIndex;
            const RegionalLandscapeNode& node = mountainTile.nodes[nodeIndex];
            minimumMountainDelta = std::min<double>(minimumMountainDelta, node.elevationDeltaMeters);
            maximumMountainDelta = std::max<double>(maximumMountainDelta, node.elevationDeltaMeters);
            coreDeltaSum += static_cast<double>(node.elevationDeltaMeters);
            minimumFluvialIncision = std::min<double>(minimumFluvialIncision, node.fluvialIncisionDeltaMeters);
            maximumBedrockWeight =
                std::max(maximumBedrockWeight, unpackRegionalUnitWeight(node.exposedBedrockWeightNormalized));
            maximumDrainageLog = std::max(maximumDrainageLog, node.drainageAreaLog);
        }
    }
    const double interiorReliefMeters = maximumMountainDelta - minimumMountainDelta;
    const double meanCoreDeltaMeters =
        coreDeltaSum / static_cast<double>(regionalTileCoreCells * regionalTileCoreCells);
    const double meanSeamDifferenceMeters = seamAbsoluteDifferenceSum / static_cast<double>(regionalTileCoreCells);
    const double meanBoundaryOffsetMeters =
        std::abs(boundaryDeltaSum - interiorDeltaSum) / static_cast<double>(regionalTileCoreCells);
    std::printf(
        "[regional-landscape] seamAgreement=%.1f m (p95=%.1f m) boundaryVsInterior=%.1f m relief=%.1f m coreMean=%.2f "
        "m\n",
        meanSeamDifferenceMeters, percentileNinetyFiveSeamDifferenceMeters, meanBoundaryOffsetMeters,
        interiorReliefMeters, meanCoreDeltaMeters);
    // Physically justified seam & pillow bounds: mean cross-seam mismatch strictly below 15% of interior relief
    // (< 45 m across the 9.8 km blend zone => < 0.26 deg slope), p95 tail mismatch strictly below 180 m and 60% of
    // interior relief (< 1.05 deg slope across the blend zone), and boundary offset strictly below 5% of relief.
    if (!(meanSeamDifferenceMeters < 45.0) || !(meanSeamDifferenceMeters < 0.15 * interiorReliefMeters) ||
        !(percentileNinetyFiveSeamDifferenceMeters < 180.0) ||
        !(percentileNinetyFiveSeamDifferenceMeters < 0.60 * interiorReliefMeters) ||
        !(meanBoundaryOffsetMeters < 20.0) || !(meanBoundaryOffsetMeters < 0.05 * interiorReliefMeters)) {
        std::fprintf(stderr,
                     "[FAIL] RegionalLandscapeTests: tile-boundary pillow/seam mismatch "
                     "(meanSeamDiff=%.1f m, p95SeamDiff=%.1f m, boundaryVsInterior=%.1f m, interiorRelief=%.1f m)\n",
                     meanSeamDifferenceMeters, percentileNinetyFiveSeamDifferenceMeters, meanBoundaryOffsetMeters,
                     interiorReliefMeters);
        return false;
    }
    // Column-mean mass consistency: causal local zero-mean redistribution keeps interior mean delta near 0 m while
    // raising interfluves above H_L6 and carving valleys below H_L6.
    if (std::abs(meanCoreDeltaMeters) > 15.0 || !(maximumMountainDelta > 30.0) || !(minimumMountainDelta < -30.0)) {
        std::fprintf(stderr,
                     "[FAIL] RegionalLandscapeTests: column-mean mass conservation failed "
                     "(coreMean=%.2f m, minDelta=%.1f m, maxDelta=%.1f m)\n",
                     meanCoreDeltaMeters, minimumMountainDelta, maximumMountainDelta);
        return false;
    }
    const double minimumTrunkLogArea =
        std::log10(25.0 * mountainTile.nodeSpacingMeters * mountainTile.nodeSpacingMeters);
    if (!(interiorReliefMeters > 100.0) || !(minimumFluvialIncision < -20.0) || !(maximumBedrockWeight > 0.45f) ||
        !(maximumDrainageLog > minimumTrunkLogArea)) {
        std::fprintf(stderr,
                     "[FAIL] RegionalLandscapeTests: mountain morphology weak (relief=%.1f incision=%.1f "
                     "bedrock=%.3f maxDrainageLog=%.2f target=%.2f)\n",
                     interiorReliefMeters, minimumFluvialIncision, maximumBedrockWeight, maximumDrainageLog,
                     minimumTrunkLogArea);
        return false;
    }

    // Trace downstream along strictly increasing drainageAreaLog from formed valley channels inside the core to verify
    // continuous connected dendritic drainage (>= 12 consecutive monotonic steps = ~6 km connected river).
    const float formedChannelLogThreshold =
        static_cast<float>(std::log10(30.0 * mountainTile.nodeSpacingMeters * mountainTile.nodeSpacingMeters));
    std::uint32_t longestMonotonicSteps = 0U;
    for (std::uint32_t seedRow = regionalTileApronCells + 4U;
         seedRow < regionalTileApronCells + regionalTileCoreCells - 4U; seedRow += 8U) {
        for (std::uint32_t seedColumn = regionalTileApronCells + 4U;
             seedColumn < regionalTileApronCells + regionalTileCoreCells - 4U; seedColumn += 8U) {
            std::uint32_t walkNode = seedRow * regionalTileGridSide + seedColumn;
            if (mountainTile.nodes[walkNode].drainageAreaLog < formedChannelLogThreshold) {
                continue;
            }
            std::uint32_t monotonicSteps = 0U;
            for (std::uint32_t step = 0U; step < 64U; ++step) {
                const std::uint32_t rowIndex = walkNode / regionalTileGridSide;
                const std::uint32_t columnIndex = walkNode % regionalTileGridSide;
                if (rowIndex == 0U || rowIndex + 1U == regionalTileGridSide || columnIndex == 0U ||
                    columnIndex + 1U == regionalTileGridSide) {
                    break;
                }
                const float currentDrainage = mountainTile.nodes[walkNode].drainageAreaLog;
                std::uint32_t nextNode = walkNode;
                float bestNextDrainage = currentDrainage;
                for (std::int32_t offsetRow = -1; offsetRow <= 1; ++offsetRow) {
                    for (std::int32_t offsetColumn = -1; offsetColumn <= 1; ++offsetColumn) {
                        if (offsetRow == 0 && offsetColumn == 0) {
                            continue;
                        }
                        const std::uint32_t candidate =
                            static_cast<std::uint32_t>(static_cast<std::int32_t>(rowIndex) + offsetRow) *
                                regionalTileGridSide +
                            static_cast<std::uint32_t>(static_cast<std::int32_t>(columnIndex) + offsetColumn);
                        if (mountainTile.nodes[candidate].drainageAreaLog > bestNextDrainage) {
                            bestNextDrainage = mountainTile.nodes[candidate].drainageAreaLog;
                            nextNode = candidate;
                        }
                    }
                }
                if (nextNode == walkNode) {
                    break;
                }
                walkNode = nextNode;
                ++monotonicSteps;
            }
            longestMonotonicSteps = std::max(longestMonotonicSteps, monotonicSteps);
        }
    }
    if (longestMonotonicSteps < 12U) {
        std::fprintf(stderr, "[FAIL] RegionalLandscapeTests: dendritic channel continuity failed (maxSteps=%u)\n",
                     longestMonotonicSteps);
        return false;
    }

    // Plain-vs-mountain contrast via RegionalLandscapeCache.
    const RegionalLandscapeCache wetCache(RegionalLandscapeCacheConfiguration{
        .grid = wetFixture.grid,
        .sourceColumns = wetFixture.columns,
        .planetRadiusMeters = earthRadiusMeters,
        .planetSeed = 42U,
        .maximumCachedActiveTiles = 64U,
    });
    const glm::dvec3 mountainCenter = glm::normalize(glm::dvec3{1.0, 0.22, 0.02});
    const glm::dvec3 plainCenter = glm::dvec3{-1.0, 0.0, 0.0};
    double mountainSlopeSquaredSum = 0.0;
    double plainSlopeSquaredSum = 0.0;
    double plainAlluviumSum = 0.0;
    double mountainBedrockSum = 0.0;
    double plainBedrockSum = 0.0;
    constexpr int gridSamples = 7;
    for (int sampleY = -3; sampleY <= 3; ++sampleY) {
        for (int sampleX = -3; sampleX <= 3; ++sampleX) {
            const double offsetEast = static_cast<double>(sampleX) * 2'400.0;
            const double offsetNorth = static_cast<double>(sampleY) * 2'400.0;
            const RegionalLandscapeSample mountainSample = wetCache.sample(
                offsetDirectionEastNorth(mountainCenter, earthRadiusMeters, offsetEast, offsetNorth), wetContext);
            const RegionalLandscapeSample plainSample = wetCache.sample(
                offsetDirectionEastNorth(plainCenter, earthRadiusMeters, offsetEast, offsetNorth), wetContext);
            mountainSlopeSquaredSum += glm::dot(mountainSample.gradientEastNorth, mountainSample.gradientEastNorth);
            plainSlopeSquaredSum += glm::dot(plainSample.gradientEastNorth, plainSample.gradientEastNorth);
            plainAlluviumSum += static_cast<double>(plainSample.sedimentAlluviumDepthMeters);
            mountainBedrockSum += static_cast<double>(mountainSample.exposedBedrockWeight);
            plainBedrockSum += static_cast<double>(plainSample.exposedBedrockWeight);
            if (plainSample.glacialTroughWeight > 1.0e-5f || plainSample.exposedBedrockWeight > 0.05f) {
                std::fprintf(stderr,
                             "[FAIL] RegionalLandscapeTests: warm plain leaked relic glacial bedrock "
                             "(trough=%.3f rock=%.3f)\n",
                             plainSample.glacialTroughWeight, plainSample.exposedBedrockWeight);
                return false;
            }
        }
    }
    const double sampleCountDouble = static_cast<double>(gridSamples * gridSamples);
    const double mountainSlopeRootMeanSquare = std::sqrt(mountainSlopeSquaredSum / sampleCountDouble);
    const double plainSlopeRootMeanSquare = std::sqrt(plainSlopeSquaredSum / sampleCountDouble);
    const double meanPlainAlluvium = plainAlluviumSum / sampleCountDouble;
    if (!(mountainSlopeRootMeanSquare > 3.0 * std::max(plainSlopeRootMeanSquare, 1.0e-5)) ||
        !(meanPlainAlluvium > 1.0) || !(mountainBedrockSum > plainBedrockSum)) {
        std::fprintf(stderr,
                     "[FAIL] RegionalLandscapeTests: plain-vs-mountain contrast failed "
                     "(mountainSlope=%.4f plainSlope=%.4f plainAlluvium=%.2f mountainRock=%.2f plainRock=%.2f)\n",
                     mountainSlopeRootMeanSquare, plainSlopeRootMeanSquare, meanPlainAlluvium,
                     mountainBedrockSum / sampleCountDouble, plainBedrockSum / sampleCountDouble);
        return false;
    }

    // Airless dry world: zero spurious rivers + conservative dry gravitational mass wasting with talus production.
    const SyntheticRegionalPlanetFixture dryFixture = buildSyntheticRegionalPlanetFixture(true);
    const auto dryContext = dryFixture.makeQueryContext(0.0);
    const RegionalLandscapeCache dryCache(RegionalLandscapeCacheConfiguration{
        .grid = dryFixture.grid,
        .sourceColumns = dryFixture.columns,
        .planetRadiusMeters = earthRadiusMeters,
        .planetSeed = 42U,
        .maximumCachedActiveTiles = 32U,
    });
    for (int sampleX = -2; sampleX <= 2; ++sampleX) {
        const RegionalLandscapeSample drySample = dryCache.sample(
            offsetDirectionEastNorth(mountainCenter, earthRadiusMeters, static_cast<double>(sampleX) * 3'000.0, 0.0),
            dryContext);
        if (!drySample.applied || drySample.fluvialIncisionDeltaMeters != 0.0 || drySample.drainageAreaLog != 0.0f ||
            drySample.valleyChannelWeight != 0.0f || drySample.lakeWaterDepthMeters != 0.0f) {
            std::fprintf(stderr,
                         "[FAIL] RegionalLandscapeTests: airless dry world fabricated fluvial activity "
                         "(applied=%d fluvial=%.3f drain=%.3f channel=%.3f lake=%.3f)\n",
                         drySample.applied ? 1 : 0, drySample.fluvialIncisionDeltaMeters, drySample.drainageAreaLog,
                         drySample.valleyChannelWeight, drySample.lakeWaterDepthMeters);
            return false;
        }
    }

    // Direct mass-conservation and talus verification of dry gravitational mass wasting on an oversteepened scarp.
    constexpr std::uint32_t scarpGridSide = 16U;
    constexpr std::uint32_t scarpNodeCount = scarpGridSide * scarpGridSide;
    RegionalSolverWorkspace scarpWorkspace{};
    scarpWorkspace.ensureAllocated(scarpNodeCount);
    double initialElevationSum = 0.0;
    for (std::uint32_t rowIndex = 0U; rowIndex < scarpGridSide; ++rowIndex) {
        for (std::uint32_t columnIndex = 0U; columnIndex < scarpGridSide; ++columnIndex) {
            const std::uint32_t nodeIndex = rowIndex * scarpGridSide + columnIndex;
            const bool isEdge = rowIndex == 0U || rowIndex + 1U == scarpGridSide || columnIndex == 0U ||
                                columnIndex + 1U == scarpGridSide;
            scarpWorkspace.physicalInputs[nodeIndex] = RegionalNodePhysicalInputs{
                .effectiveBaseLevelMeters = -1'000.0f,
                .solidCrustMask = 1.0f,
                .criticalSlopeGradient = static_cast<float>(bedrockCriticalHillslopeGradient),
                .hillslopeDiffusivitySquareMetersPerYear =
                    static_cast<float>(bedrockBaseDiffusivitySquareMetersPerYear),
                .dryMassWastingWeight = 1.0f,
                .isBoundaryOutlet = isEdge ? std::uint8_t{1U} : std::uint8_t{0U},
            };
            const float elevation = columnIndex >= 8U ? 500.0f : 0.0f; // 500 m / 325 m = 1.54 > 0.82 repose!
            scarpWorkspace.elevationMeters[nodeIndex] = elevation;
            scarpWorkspace.talusDepthMeters[nodeIndex] = 0.0f;
            initialElevationSum += static_cast<double>(elevation);
        }
    }
    applyNonlinearHillslopeDiffusionAndTalus(scarpGridSide, 325.0, evolutionStepDurationYears, scarpWorkspace);
    double finalElevationSum = 0.0;
    float maximumDryTalus = 0.0f;
    for (std::uint32_t nodeIndex = 0U; nodeIndex < scarpNodeCount; ++nodeIndex) {
        finalElevationSum += static_cast<double>(scarpWorkspace.elevationMeters[nodeIndex]);
        maximumDryTalus = std::max(maximumDryTalus, scarpWorkspace.talusDepthMeters[nodeIndex]);
    }
    if (std::abs(finalElevationSum - initialElevationSum) > 1.0e-2 || !(maximumDryTalus > 1.0f)) {
        std::fprintf(stderr,
                     "[FAIL] RegionalLandscapeTests: dry mass wasting failed conservation or talus "
                     "(massDrift=%.4e maxTalus=%.3f)\n",
                     finalElevationSum - initialElevationSum, maximumDryTalus);
        return false;
    }
    return true;
}

// 5. Filter-width cutoff (0 m == 1200 m bitwise; 10 km returns applied=false with zero tiles solved) & weak-expiry.
[[nodiscard]] inline bool verifyFilterWidthCutoffAndWeakExpirySafety(const SyntheticRegionalPlanetFixture& fixture) {
    using namespace regionalLandscape;
    constexpr double earthRadiusMeters = 6'371'000.0;
    const glm::dvec3 mountainProbe = glm::normalize(glm::dvec3{1.0, 0.18, 0.03});

    // Coarse whole-globe filter width (10 km >= 7.5 km) must return applied=false without solving ANY tile.
    {
        const RegionalLandscapeCache coarseCache(RegionalLandscapeCacheConfiguration{
            .grid = fixture.grid,
            .sourceColumns = fixture.columns,
            .planetRadiusMeters = earthRadiusMeters,
            .planetSeed = 42U,
            .maximumCachedActiveTiles = 32U,
        });
        const RegionalLandscapeSample coarseSample =
            coarseCache.sample(mountainProbe, fixture.makeQueryContext(10'000.0));
        const RegionalLandscapeCacheStatistics coarseStatistics = coarseCache.statistics();
        if (coarseSample.applied || coarseStatistics.activeTilesSolved != 0U ||
            coarseStatistics.uniformZeroTilesSolved != 0U) {
            std::fprintf(
                stderr, "[FAIL] RegionalLandscapeTests: 10 km filter width solved tiles (applied=%d active=%llu)\n",
                coarseSample.applied ? 1 : 0, static_cast<unsigned long long>(coarseStatistics.activeTilesSolved));
            return false;
        }
    }

    // 0.0 m vs 1,200.0 m must be bitwise identical (exact 1.0 attenuation); 5,500.0 m must attenuate by exact 0.5.
    {
        const RegionalLandscapeCache cache(RegionalLandscapeCacheConfiguration{
            .grid = fixture.grid,
            .sourceColumns = fixture.columns,
            .planetRadiusMeters = earthRadiusMeters,
            .planetSeed = 42U,
            .maximumCachedActiveTiles = 32U,
        });
        const RegionalLandscapeSample fullZeroSample = cache.sample(mountainProbe, fixture.makeQueryContext(0.0));
        const RegionalLandscapeSample fullFineSample = cache.sample(mountainProbe, fixture.makeQueryContext(1'200.0));
        const RegionalLandscapeSample midFadeSample = cache.sample(mountainProbe, fixture.makeQueryContext(5'500.0));
        if (!fullZeroSample.applied || !areRegionalSamplesBitwiseEqual(fullZeroSample, fullFineSample) ||
            !midFadeSample.applied ||
            std::abs(midFadeSample.elevationDeltaMeters - 0.5 * fullZeroSample.elevationDeltaMeters) > 1.0e-9) {
            std::fprintf(stderr,
                         "[FAIL] RegionalLandscapeTests: filter-width parity/attenuation failed "
                         "(full=%.4f mid=%.4f)\n",
                         fullZeroSample.elevationDeltaMeters, midFadeSample.elevationDeltaMeters);
            return false;
        }
    }

    // Weak-expiry safety: releasing RegionalLandscapeCache must leave zero retained strong references to PlanetColumns.
    std::weak_ptr<const simulation::planetColumns::PlanetColumns> weakColumns;
    {
        auto ownedColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*fixture.columns);
        weakColumns = ownedColumns;
        auto cache = std::make_shared<RegionalLandscapeCache>(RegionalLandscapeCacheConfiguration{
            .grid = fixture.grid,
            .sourceColumns = ownedColumns,
            .planetRadiusMeters = earthRadiusMeters,
            .planetSeed = 42U,
            .maximumCachedActiveTiles = 16U,
        });
        const RegionalLandscapeSample sample = cache->sample(mountainProbe, fixture.makeQueryContext(0.0));
        if (!sample.applied) {
            std::fprintf(stderr, "[FAIL] RegionalLandscapeTests: weak-expiry fixture sample was not applied\n");
            return false;
        }
        cache.reset();
        ownedColumns.reset();
    }
    if (!weakColumns.expired()) {
        std::fprintf(stderr, "[FAIL] RegionalLandscapeTests: PlanetColumns leaked strong reference after cache drop\n");
        return false;
    }
    return true;
}

// 6. Closed-basin / crater non-inflation guard: flooded depression cells routed uphill over a spill rim must never
// experience phantom upward bedrock lift during FastScape evolution when uplift is zero.
[[nodiscard]] inline bool verifyClosedBasinNonInflation() {
    using namespace regionalLandscape;
    constexpr std::uint32_t basinGridSide = 32U;
    constexpr std::uint32_t basinNodeCount = basinGridSide * basinGridSide;
    constexpr double nodeSpacingMeters = 488.6;
    RegionalSolverWorkspace basinWorkspace{};
    basinWorkspace.ensureAllocated(basinNodeCount);

    for (std::uint32_t rowIndex = 0U; rowIndex < basinGridSide; ++rowIndex) {
        for (std::uint32_t columnIndex = 0U; columnIndex < basinGridSide; ++columnIndex) {
            const std::uint32_t nodeIndex = rowIndex * basinGridSide + columnIndex;
            const bool isEdge = rowIndex == 0U || rowIndex + 1U == basinGridSide || columnIndex == 0U ||
                                columnIndex + 1U == basinGridSide;
            const double deltaRow = static_cast<double>(rowIndex) - 16.0;
            const double deltaColumn = static_cast<double>(columnIndex) - 16.0;
            const double radialDistanceCells = std::hypot(deltaRow, deltaColumn);
            const bool insideBowl = radialDistanceCells <= 6.0;
            const float initialElevationMeters =
                insideBowl ? static_cast<float>(100.0 + 20.0 * radialDistanceCells) : 240.0f;
            basinWorkspace.physicalInputs[nodeIndex] = RegionalNodePhysicalInputs{
                .macroElevationMeters = initialElevationMeters,
                .effectiveBaseLevelMeters = -1'000.0f,
                .solidCrustMask = 1.0f,
                .localRunoffWeight = 2.0f,
                .baseRockErodibilityPerYear = insideBowl ? 1.0e-4f : 0.0f,
                .baseBedrockResistance = 0.5f,
                .criticalSlopeGradient = static_cast<float>(bedrockCriticalHillslopeGradient),
                .hillslopeDiffusivitySquareMetersPerYear = 0.0f,
                .dryMassWastingWeight = 0.0f,
                .tectonicUpliftRateMetersPerYear = 0.0f,
                .isBoundaryOutlet = isEdge ? std::uint8_t{1U} : std::uint8_t{0U},
                .hasSurfaceHydrosphere = 1U,
            };
            basinWorkspace.elevationMeters[nodeIndex] = initialElevationMeters;
            basinWorkspace.sedimentAlluviumDepthMeters[nodeIndex] = 0.0f;
            basinWorkspace.talusDepthMeters[nodeIndex] = 0.0f;
            basinWorkspace.fluvialIncisionDeltaMeters[nodeIndex] = 0.0f;
            basinWorkspace.glacialReliefDeltaMeters[nodeIndex] = 0.0f;
            basinWorkspace.glacialTroughWeight[nodeIndex] = 0.0f;
            basinWorkspace.dynamicBedrockResistance[nodeIndex] = 0.5f;
        }
    }

    computePriorityFloodRouting(basinGridSide, basinWorkspace);
    buildEightDirectionReceiverGraphAndTopologicalStack(basinGridSide, nodeSpacingMeters, basinWorkspace);
    const std::vector<float> preStepElevations = basinWorkspace.elevationMeters;
    const std::vector<float> preStepLakeDepths = basinWorkspace.lakeWaterDepthMeters;
    std::uint32_t uphillFloodedNodeCount = 0U;
    for (std::uint32_t nodeIndex = 0U; nodeIndex < basinNodeCount; ++nodeIndex) {
        const std::uint32_t receiverIndex = basinWorkspace.receiverNodeIndices[nodeIndex];
        if (preStepLakeDepths[nodeIndex] > 0.0f && preStepElevations[receiverIndex] > preStepElevations[nodeIndex]) {
            ++uphillFloodedNodeCount;
        }
    }
    if (uphillFloodedNodeCount <= 20U) {
        std::fprintf(stderr,
                     "[FAIL] RegionalLandscapeTests: closed-basin fixture produced only %u uphill flooded cells\n",
                     uphillFloodedNodeCount);
        return false;
    }

    executeRegionalFastScapeEvolutionStep(basinGridSide, nodeSpacingMeters, evolutionStepDurationYears, 42U,
                                          basinWorkspace);
    for (std::uint32_t nodeIndex = 0U; nodeIndex < basinNodeCount; ++nodeIndex) {
        if (preStepLakeDepths[nodeIndex] > 0.0f &&
            (basinWorkspace.elevationMeters[nodeIndex] > preStepElevations[nodeIndex] ||
             basinWorkspace.fluvialIncisionDeltaMeters[nodeIndex] != 0.0f)) {
            std::fprintf(stderr,
                         "[FAIL] RegionalLandscapeTests: closed-basin flooded cell %u inflated "
                         "(pre=%.4f post=%.4f fluvialDelta=%.4f)\n",
                         nodeIndex, preStepElevations[nodeIndex], basinWorkspace.elevationMeters[nodeIndex],
                         basinWorkspace.fluvialIncisionDeltaMeters[nodeIndex]);
            return false;
        }
    }
    return true;
}

// 7. Exact 3x3x3 shell-lattice continuity along an oblique 45-degree spherical transect crossing world planes
// x = k * L, y = k * L, z = k * L for fault, fold, and igneous dike lattices.
[[nodiscard]] inline bool verifyShellLatticeBoundaryContinuity() {
    using namespace regionalLandscape;
    constexpr double earthRadiusMeters = referenceEarthRadiusMeters;
    constexpr double transectLengthMeters = 160'000.0;
    constexpr double coarseStepMeters = 100.0;
    constexpr double foldDipRadians = maximumFoldDipDegrees * (std::numbers::pi / 180.0);
    const double foldAmplitudeMeters =
        (foldStratigraphicWavelengthMeters / (2.0 * std::numbers::pi)) * std::tan(foldDipRadians);

    const glm::dvec3 originUnit = glm::normalize(glm::dvec3{1.0, 1.0, 1.0});
    const glm::dvec3 rawTangent{1.0, -0.7, -0.3};
    const glm::dvec3 tangentUnit = glm::normalize(rawTangent - glm::dot(rawTangent, originUnit) * originUnit);
    const auto worldPositionAtArc = [&](double arcMeters) noexcept -> glm::dvec3 {
        const double angleRadians = arcMeters / earthRadiusMeters;
        return earthRadiusMeters * (std::cos(angleRadians) * originUnit + std::sin(angleRadians) * tangentUnit);
    };

    glm::dvec3 minimumWorld{std::numeric_limits<double>::infinity()};
    glm::dvec3 maximumWorld{-std::numeric_limits<double>::infinity()};
    for (int sampleIndex = 0; sampleIndex <= 160; ++sampleIndex) {
        const glm::dvec3 samplePosition = worldPositionAtArc(static_cast<double>(sampleIndex) * 1'000.0);
        minimumWorld = glm::min(minimumWorld, samplePosition);
        maximumWorld = glm::max(maximumWorld, samplePosition);
    }
    const glm::dvec3 paddingMeters{2'000.0, 2'000.0, 2'000.0};
    minimumWorld -= paddingMeters;
    maximumWorld += paddingMeters;

    RegionalTileShellSiteCache faultCache{};
    RegionalTileShellSiteCache foldCache{};
    RegionalTileShellSiteCache dikeCache{};
    constexpr std::uint64_t testSeed = 42U;
    faultCache.build(minimumWorld, maximumWorld, faultLatticeSpacingMeters, earthRadiusMeters,
                     testSeed ^ faultLatticeSeedSalt);
    foldCache.build(minimumWorld, maximumWorld, foldHingeLatticeSpacingMeters, earthRadiusMeters,
                    testSeed ^ foldLatticeSeedSalt);
    dikeCache.build(minimumWorld, maximumWorld, igneousDikeLatticeSpacingMeters, earthRadiusMeters,
                    testSeed ^ dikeLatticeSeedSalt);

    const auto evaluateAtArc = [&](double arcMeters) noexcept -> RegionalStructuralEvaluation {
        const glm::dvec3 worldPosition = worldPositionAtArc(arcMeters);
        const glm::dvec3 unitDirection = glm::normalize(worldPosition);
        glm::dvec3 eastUnit{1.0, 0.0, 0.0};
        glm::dvec3 northUnit{0.0, 1.0, 0.0};
        surfaceExplorer::detail::computeSphericalEastNorthAxes(unitDirection, eastUnit, northUnit);
        return evaluateRegionalStructuralFields(worldPosition, northUnit, eastUnit, faultCache, foldCache, dikeCache,
                                                0.85, 0.90, foldDipRadians, 0.95);
    };

    const std::array<std::pair<const char*, double>, 3U> lattices{{
        {"fault", faultLatticeSpacingMeters},
        {"fold", foldHingeLatticeSpacingMeters},
        {"dike", igneousDikeLatticeSpacingMeters},
    }};
    for (const auto& [latticeLabel, spacingMeters] : lattices) {
        std::array<std::uint32_t, 3U> axisCrossingCounts{0U, 0U, 0U};
        glm::dvec3 previousWorld = worldPositionAtArc(0.0);
        const int coarseStepCount = static_cast<int>(transectLengthMeters / coarseStepMeters);
        for (int stepIndex = 1; stepIndex <= coarseStepCount; ++stepIndex) {
            const double currentArcMeters = static_cast<double>(stepIndex) * coarseStepMeters;
            const glm::dvec3 currentWorld = worldPositionAtArc(currentArcMeters);
            for (int axisIndex = 0; axisIndex < 3; ++axisIndex) {
                const auto previousCell =
                    static_cast<std::int64_t>(std::floor(previousWorld[axisIndex] / spacingMeters));
                const auto currentCell = static_cast<std::int64_t>(std::floor(currentWorld[axisIndex] / spacingMeters));
                if (previousCell == currentCell) {
                    continue;
                }
                double lowerArc = currentArcMeters - coarseStepMeters;
                double upperArc = currentArcMeters;
                for (int iteration = 0; iteration < 32; ++iteration) {
                    const double middleArc = 0.5 * (lowerArc + upperArc);
                    const auto middleCell =
                        static_cast<std::int64_t>(std::floor(worldPositionAtArc(middleArc)[axisIndex] / spacingMeters));
                    if (middleCell == previousCell) {
                        lowerArc = middleArc;
                    } else {
                        upperArc = middleArc;
                    }
                }
                const double crossingArc = 0.5 * (lowerArc + upperArc);
                const RegionalStructuralEvaluation minusEvaluation = evaluateAtArc(crossingArc - 1.0);
                const RegionalStructuralEvaluation centerEvaluation = evaluateAtArc(crossingArc);
                const RegionalStructuralEvaluation plusEvaluation = evaluateAtArc(crossingArc + 1.0);
                const RegionalStructuralEvaluation straddleMinus = evaluateAtArc(crossingArc - 1.0e-3);
                const RegionalStructuralEvaluation straddlePlus = evaluateAtArc(crossingArc + 1.0e-3);

                const double faultWeightJump =
                    std::abs(plusEvaluation.faultFractureWeight - minusEvaluation.faultFractureWeight);
                const double faultErodibilityJump =
                    std::abs(plusEvaluation.faultErodibilityMultiplier - minusEvaluation.faultErodibilityMultiplier);
                const double dikeJump =
                    std::abs(plusEvaluation.igneousDikeMultiplier - minusEvaluation.igneousDikeMultiplier);
                const double normalizedFoldJump = std::abs(plusEvaluation.stratigraphicTiltOffsetMeters -
                                                           minusEvaluation.stratigraphicTiltOffsetMeters) /
                                                  foldAmplitudeMeters;
                const double foldSecondDifferenceMeters =
                    std::abs(plusEvaluation.stratigraphicTiltOffsetMeters -
                             2.0 * centerEvaluation.stratigraphicTiltOffsetMeters +
                             minusEvaluation.stratigraphicTiltOffsetMeters);
                const double foldStraddleMeters =
                    std::abs(straddlePlus.stratigraphicTiltOffsetMeters - straddleMinus.stratigraphicTiltOffsetMeters);
                if (faultWeightJump > 1.0e-2 || faultErodibilityJump > 1.0e-2 || dikeJump > 1.0e-2 ||
                    normalizedFoldJump > 1.0e-2 || foldSecondDifferenceMeters > 1.0e-2 || foldStraddleMeters > 1.0e-2) {
                    std::fprintf(stderr,
                                 "[FAIL] RegionalLandscapeTests (%s axis %d @ %.1f m): lattice jump "
                                 "(faultW=%.4e faultK=%.4e dike=%.4e foldNorm=%.4e foldD2=%.4e foldStraddle=%.4e)\n",
                                 latticeLabel, axisIndex, crossingArc, faultWeightJump, faultErodibilityJump, dikeJump,
                                 normalizedFoldJump, foldSecondDifferenceMeters, foldStraddleMeters);
                    return false;
                }
                ++axisCrossingCounts[static_cast<std::size_t>(axisIndex)];
            }
            previousWorld = currentWorld;
        }
        if (axisCrossingCounts[0U] == 0U || axisCrossingCounts[1U] == 0U || axisCrossingCounts[2U] == 0U) {
            std::fprintf(stderr,
                         "[FAIL] RegionalLandscapeTests (%s): transect missed lattice plane crossings (%u,%u,%u)\n",
                         latticeLabel, axisCrossingCounts[0U], axisCrossingCounts[1U], axisCrossingCounts[2U]);
            return false;
        }
    }
    return true;
}

// 8. Planet-seed-only initial elevation sensitivity: keeping PlanetColumns identical and changing planetSeed must
// perturb initial elevation strictly within +-maximumInitialSymmetryBreakerMeters (<= 1.50 m peak-to-peak difference,
// proving zero seeded Ricker relief stamps remain).
[[nodiscard]] inline bool verifySeedOnlyInitialElevationSensitivity(const SyntheticRegionalPlanetFixture& wetFixture) {
    using namespace regionalLandscape;
    constexpr double earthRadiusMeters = referenceEarthRadiusMeters;
    const auto wetContext = wetFixture.makeQueryContext(0.0);
    const std::uint32_t tilesPerFace = computeRegionalTilesPerCubeFace(earthRadiusMeters);
    const glm::dvec3 mountainCoreProbe = glm::normalize(glm::dvec3{1.0, 0.25, 0.0});
    const RegionalTileBlendSet mountainTileBlend =
        evaluateRegionalTileBlendSet(mountainCoreProbe, earthRadiusMeters, tilesPerFace);
    const RegionalLandscapeTileKey mountainTileKey = mountainTileBlend.entries[0U].tileKey;
    const double nodeSpacingMeters =
        computeRegionalTileCenterNodeSpacingMeters(mountainTileKey, earthRadiusMeters, tilesPerFace);

    RegionalSolverWorkspace firstWorkspace{};
    RegionalSolverWorkspace secondWorkspace{};
    firstWorkspace.ensureAllocated(regionalTileNodeCount);
    secondWorkspace.ensureAllocated(regionalTileNodeCount);
    RegionalStructuralSiteCaches firstCaches{};
    RegionalStructuralSiteCaches secondCaches{};

    const bool firstActive = initializeRegionalLandscapeTile(mountainTileKey,
                                                             RegionalTileSolveInputs{
                                                                 .grid = wetFixture.grid.get(),
                                                                 .sourceColumns = wetFixture.columns.get(),
                                                                 .queryContext = &wetContext,
                                                                 .planetRadiusMeters = earthRadiusMeters,
                                                                 .planetSeed = 42U,
                                                                 .tilesPerCubeFace = tilesPerFace,
                                                             },
                                                             nodeSpacingMeters, firstWorkspace, firstCaches);
    const bool secondActive = initializeRegionalLandscapeTile(mountainTileKey,
                                                              RegionalTileSolveInputs{
                                                                  .grid = wetFixture.grid.get(),
                                                                  .sourceColumns = wetFixture.columns.get(),
                                                                  .queryContext = &wetContext,
                                                                  .planetRadiusMeters = earthRadiusMeters,
                                                                  .planetSeed = 1'337U,
                                                                  .tilesPerCubeFace = tilesPerFace,
                                                              },
                                                              nodeSpacingMeters, secondWorkspace, secondCaches);
    if (!firstActive || !secondActive) {
        std::fprintf(stderr, "[FAIL] RegionalLandscapeTests: seed-sensitivity mountain tile unexpectedly inactive\n");
        return false;
    }

    double maximumInitialDifferenceMeters = 0.0;
    for (std::uint32_t nodeIndex = 0U; nodeIndex < regionalTileNodeCount; ++nodeIndex) {
        const double differenceMeters = std::abs(static_cast<double>(firstWorkspace.elevationMeters[nodeIndex]) -
                                                 static_cast<double>(secondWorkspace.elevationMeters[nodeIndex]));
        maximumInitialDifferenceMeters = std::max(maximumInitialDifferenceMeters, differenceMeters);
    }
    const double maximumAllowedDifferenceMeters = 2.0 * maximumInitialSymmetryBreakerMeters + 1.0e-4;
    if (!(maximumInitialDifferenceMeters <= maximumAllowedDifferenceMeters) ||
        !(maximumInitialDifferenceMeters > 0.05)) {
        std::fprintf(stderr,
                     "[FAIL] RegionalLandscapeTests: seed-only initial elevation delta out of bounds "
                     "(maxDiff=%.4f m, limit=%.4f m)\n",
                     maximumInitialDifferenceMeters, maximumAllowedDifferenceMeters);
        return false;
    }
    return true;
}

// 9. Authoritative convergence-driven uplift & sensitivity check (Willett & Brandon 2002):
//    (a) Zero convergence on an elevated, heavily damaged plateau must yield exact 0.0 tectonic uplift everywhere;
//    (b) Scaling convergence rate scales uplift linearly and regional mountain relief monotonically.
[[nodiscard]] inline bool verifyConvergenceDrivenUpliftAndSensitivity(
    const SyntheticRegionalPlanetFixture& wetFixture) {
    using namespace regionalLandscape;
    constexpr double earthRadiusMeters = referenceEarthRadiusMeters;
    const std::uint32_t tilesPerFace = computeRegionalTilesPerCubeFace(earthRadiusMeters);
    const glm::dvec3 mountainCoreProbe = glm::normalize(glm::dvec3{1.0, 0.25, 0.0});
    const RegionalLandscapeTileKey mountainTileKey =
        evaluateRegionalTileBlendSet(mountainCoreProbe, earthRadiusMeters, tilesPerFace).entries[0U].tileKey;
    const double nodeSpacingMeters =
        computeRegionalTileCenterNodeSpacingMeters(mountainTileKey, earthRadiusMeters, tilesPerFace);

    // (a) Zero convergence + high elevation (3,000 m) + high damage (0.85) => exact 0.0 uplift everywhere.
    SyntheticRegionalPlanetFixture zeroConvergenceFixture = wetFixture;
    std::fill(zeroConvergenceFixture.processFields.deformation.signedConvergencePerSecond.begin(),
              zeroConvergenceFixture.processFields.deformation.signedConvergencePerSecond.end(), 0.0f);
    std::fill(zeroConvergenceFixture.processFields.deformation.maximumIncidentEdgeDamage.begin(),
              zeroConvergenceFixture.processFields.deformation.maximumIncidentEdgeDamage.end(), 0.85f);
    std::fill(zeroConvergenceFixture.processFields.cellTopographicReliefSlope.begin(),
              zeroConvergenceFixture.processFields.cellTopographicReliefSlope.end(), 0.03f);
    zeroConvergenceFixture.plasticDamages.assign(zeroConvergenceFixture.grid->totalCellCount, 0.85f);
    const auto zeroConvergenceContext = zeroConvergenceFixture.makeQueryContext(0.0);
    RegionalSolverWorkspace zeroWorkspace{};
    zeroWorkspace.ensureAllocated(regionalTileNodeCount);
    RegionalStructuralSiteCaches zeroCaches{};
    const bool zeroActive = initializeRegionalLandscapeTile(mountainTileKey,
                                                            RegionalTileSolveInputs{
                                                                .grid = zeroConvergenceFixture.grid.get(),
                                                                .sourceColumns = zeroConvergenceFixture.columns.get(),
                                                                .queryContext = &zeroConvergenceContext,
                                                                .planetRadiusMeters = earthRadiusMeters,
                                                                .planetSeed = 42U,
                                                                .tilesPerCubeFace = tilesPerFace,
                                                            },
                                                            nodeSpacingMeters, zeroWorkspace, zeroCaches);
    if (!zeroActive) {
        std::fprintf(stderr, "[FAIL] RegionalLandscapeTests: zero-convergence plateau tile unexpectedly inactive\n");
        return false;
    }
    float maximumZeroConvergenceUplift = 0.0f;
    for (std::uint32_t nodeIndex = 0U; nodeIndex < regionalTileNodeCount; ++nodeIndex) {
        maximumZeroConvergenceUplift = std::max(
            maximumZeroConvergenceUplift, zeroWorkspace.physicalInputs[nodeIndex].tectonicUpliftRateMetersPerYear);
    }
    if (maximumZeroConvergenceUplift != 0.0f) {
        std::fprintf(stderr,
                     "[FAIL] RegionalLandscapeTests: zero-convergence elevated damaged plateau produced non-zero "
                     "uplift=%.6e m/yr\n",
                     static_cast<double>(maximumZeroConvergenceUplift));
        return false;
    }

    // (b) Sensitivity of relief to convergence-driven uplift (0.5x vs 1.5x convergence strain rate).
    const auto measureScaledConvergenceRelief = [&](float convergenceScale, double& coreMeanUpliftOut) -> double {
        SyntheticRegionalPlanetFixture scaledFixture = wetFixture;
        for (float& convergenceValue : scaledFixture.processFields.deformation.signedConvergencePerSecond) {
            convergenceValue *= convergenceScale;
        }
        const auto scaledContext = scaledFixture.makeQueryContext(0.0);
        RegionalSolverWorkspace probeWorkspace{};
        probeWorkspace.ensureAllocated(regionalTileNodeCount);
        RegionalStructuralSiteCaches probeCaches{};
        static_cast<void>(initializeRegionalLandscapeTile(mountainTileKey,
                                                          RegionalTileSolveInputs{
                                                              .grid = scaledFixture.grid.get(),
                                                              .sourceColumns = scaledFixture.columns.get(),
                                                              .queryContext = &scaledContext,
                                                              .planetRadiusMeters = earthRadiusMeters,
                                                              .planetSeed = 42U,
                                                              .tilesPerCubeFace = tilesPerFace,
                                                          },
                                                          nodeSpacingMeters, probeWorkspace, probeCaches));
        double upliftSum = 0.0;
        for (std::uint32_t rowIndex = regionalTileApronCells; rowIndex < regionalTileApronCells + regionalTileCoreCells;
             ++rowIndex) {
            for (std::uint32_t columnIndex = regionalTileApronCells;
                 columnIndex < regionalTileApronCells + regionalTileCoreCells; ++columnIndex) {
                upliftSum +=
                    static_cast<double>(probeWorkspace.physicalInputs[rowIndex * regionalTileGridSide + columnIndex]
                                            .tectonicUpliftRateMetersPerYear);
            }
        }
        coreMeanUpliftOut = upliftSum / static_cast<double>(regionalTileCoreCells * regionalTileCoreCells);

        const RegionalLandscapeTileData solvedTile =
            solveRegionalLandscapeTile(mountainTileKey, RegionalTileSolveInputs{
                                                            .grid = scaledFixture.grid.get(),
                                                            .sourceColumns = scaledFixture.columns.get(),
                                                            .queryContext = &scaledContext,
                                                            .planetRadiusMeters = earthRadiusMeters,
                                                            .planetSeed = 42U,
                                                            .tilesPerCubeFace = tilesPerFace,
                                                        });
        double minimumDelta = 1.0e9;
        double maximumDelta = -1.0e9;
        for (std::uint32_t rowIndex = regionalTileApronCells; rowIndex < regionalTileApronCells + regionalTileCoreCells;
             ++rowIndex) {
            for (std::uint32_t columnIndex = regionalTileApronCells;
                 columnIndex < regionalTileApronCells + regionalTileCoreCells; ++columnIndex) {
                const double delta = static_cast<double>(
                    solvedTile.nodes[rowIndex * regionalTileGridSide + columnIndex].elevationDeltaMeters);
                minimumDelta = std::min(minimumDelta, delta);
                maximumDelta = std::max(maximumDelta, delta);
            }
        }
        return maximumDelta - minimumDelta;
    };

    double lowMeanUplift = 0.0;
    double highMeanUplift = 0.0;
    const double lowReliefMeters = measureScaledConvergenceRelief(0.5f, lowMeanUplift);
    const double highReliefMeters = measureScaledConvergenceRelief(1.5f, highMeanUplift);
    const double upliftRatio = highMeanUplift / std::max(lowMeanUplift, 1.0e-12);
    if (!(std::abs(upliftRatio - 3.0) < 1.0e-3) || !(highReliefMeters > 1.6 * lowReliefMeters)) {
        std::fprintf(stderr,
                     "[FAIL] RegionalLandscapeTests: convergence uplift sensitivity failed "
                     "(upliftRatio=%.4f lowRelief=%.1f m highRelief=%.1f m)\n",
                     upliftRatio, lowReliefMeters, highReliefMeters);
        return false;
    }
    return true;
}

} // namespace detail::regionalLandscapeTests
} // namespace derivean::engine::test

#include "regional-landscape/RegionalReliefOpticsRegressionTests.hpp"

namespace derivean::engine::test {

[[nodiscard]] inline bool runRegionalLandscapeTests() {
    using namespace detail::regionalLandscapeTests;
    if (!verifyCubeProjectionAndJacobianParity()) {
        return false;
    }
    if (!verifyClosedBasinNonInflation()) {
        return false;
    }
    if (!verifyShellLatticeBoundaryContinuity()) {
        return false;
    }
    const SyntheticRegionalPlanetFixture wetFixture = buildSyntheticRegionalPlanetFixture(false);
    if (!verifySeedOnlyInitialElevationSensitivity(wetFixture)) {
        return false;
    }
    if (!verifyConvergenceDrivenUpliftAndSensitivity(wetFixture)) {
        return false;
    }
    if (!verifyLatencyAndConcurrentBitwiseDeterminism(wetFixture)) {
        return false;
    }
    if (!verifyZeroSeamContinuityAndGradientParity(wetFixture)) {
        return false;
    }
    if (!verifyPhysicalMorphologyAndRegimeContrast(wetFixture)) {
        return false;
    }
    if (!verifyFilterWidthCutoffAndWeakExpirySafety(wetFixture)) {
        return false;
    }
    if (!runRegionalReliefOpticsRegressionTests(wetFixture)) {
        return false;
    }
    return true;
}

} // namespace derivean::engine::test
