// Cohesive GPU contract test suite (472 lines) for Issue #662 (28-Row Data-Driven Material Inventory, Uniform
// Metallic/Dielectric PBR BRDF & True 3D Volumetric Geochemical Veins/Seams):
// 1. Exhaustive 5-bit/5-bit/6-bit VisBuffer packing & 5-bit ColumnContextClipmap fallback packing parity (0..27).
// 2. Real Metal GPU conductor vs dielectric specular F0 response on identical geometry with identical solar elevation
//    (exact specular alignment vs opposite-azimuth off-specular control), verifying conductor sheen & finite radiance.
// 3. Real Metal GPU 3D volumetric vein/seam interior continuity across 3 excavated rock depths (120.0 m, 117.5 m,
//    115.0 m) plus live VisBuffer exposure of diverse new classes (> 12) across Orogenic and Canyon archetypes.
#include "GpuContractTests.hpp"
#include "GpuMeshletsHiZFluidTestHelpers.hpp"
#include "SurfaceLightingFixtures.hpp"
#include "TerrainArchetypeShowcaseFixtures.hpp"
#include "TerrainPolishMetrics.hpp"
#include "TerrainPolishTestHelpers.hpp"

#include "planet-columns/schema/PlanetColumns.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/constant/SurfaceMatterClassConstants.hpp"
#include "surface-relief/constant/SurfaceMatterOpticalTable.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <memory>
#include <numbers>
#include <vector>

namespace derivean::application::test {
namespace {

using namespace engine::surfaceExplorer;

[[nodiscard]] bool verifyFiveBitPackingRoundtrips() noexcept {
    constexpr std::uint32_t coneSentinelUpperBits = 0xA5C30000U;
    for (std::uint32_t primaryClass = 0U; primaryClass < surfaceMatterClassCount; ++primaryClass) {
        for (std::uint32_t secondaryClass = 0U; secondaryClass < surfaceMatterClassCount; ++secondaryClass) {
            for (std::uint32_t quantizedBlend = 0U; quantizedBlend < 64U; ++quantizedBlend) {
                const std::uint32_t packedLower =
                    (primaryClass & 0x1FU) | ((secondaryClass & 0x1FU) << 5U) | ((quantizedBlend & 0x3FU) << 10U);
                const std::uint32_t fullWord = coneSentinelUpperBits | packedLower;
                const std::uint32_t unpackedPrimary = fullWord & 0x1FU;
                const std::uint32_t unpackedSecondary = (fullWord >> 5U) & 0x1FU;
                const std::uint32_t unpackedBlend = (fullWord >> 10U) & 0x3FU;
                const std::uint32_t preservedUpper = fullWord & 0xFFFF0000U;
                if (unpackedPrimary != primaryClass || unpackedSecondary != secondaryClass ||
                    unpackedBlend != quantizedBlend || preservedUpper != coneSentinelUpperBits) {
                    return false;
                }
            }
        }
    }

    for (std::uint32_t matterClass = 0U; matterClass < 32U; ++matterClass) {
        for (std::uint32_t columnFlags = 0U; columnFlags <= terrain::sparseSdf::sparseSdfColumnFlagsBitMask;
             ++columnFlags) {
            const std::uint32_t packedMetadata =
                0x000ABCDEU | terrain::sparseSdf::packColumnFallbackMatterClassBits(matterClass) |
                ((columnFlags & terrain::sparseSdf::sparseSdfColumnFlagsBitMask) << 24U);
            const std::uint32_t unpackedClass = terrain::sparseSdf::unpackColumnFallbackMatterClass(packedMetadata);
            const std::uint32_t unpackedFlags =
                (packedMetadata >> 24U) & terrain::sparseSdf::sparseSdfColumnFlagsBitMask;
            if (unpackedClass != matterClass || unpackedFlags != columnFlags ||
                (packedMetadata & 0x000FFFFFU) != 0x000ABCDEU) {
                return false;
            }
        }
    }
    return true;
}

[[nodiscard]] SurfaceExplorer makeMaterialInventoryExplorer() noexcept {
    SurfaceExplorer explorer{};
    explorer.up = glm::normalize(glm::dvec3{0.60, 0.48, 0.64});
    glm::dvec3 eastAxis{};
    glm::dvec3 northAxis{};
    detail::computeSphericalEastNorthAxes(explorer.up, eastAxis, northAxis);
    explorer.east = eastAxis;
    explorer.south = -northAxis;
    explorer.flying = true;
    return explorer;
}

[[nodiscard]] SurfaceRelief buildControlledGeochemicalPlateauRelief(const SurfaceExplorer& explorer,
                                                                    bool highMetallicConductor,
                                                                    std::uint64_t runIdentity,
                                                                    double plateauElevationMeters = 120.0,
                                                                    bool highStrainFracturedBedrock = false) {
    using namespace simulation::planetColumns;
    constexpr double planetRadiusMeters = showcasePlanetRadiusMeters;
    auto grid = std::make_shared<const world::voronoiSphere::VoronoiSphereGrid>(
        world::voronoiSphere::buildVoronoiSphereGridForSubdivisionLevel(5U, planetRadiusMeters, 0U));
    const std::size_t cellCount = grid->totalCellCount;

    auto columns = std::make_shared<PlanetColumns>();
    columns->revision = 1U;
    columns->grid = grid;
    columns->parameters.seed = 202662U;
    columns->parameters.referenceRadiusMeters = planetRadiusMeters;
    columns->parameters.surfaceGravityMetersPerSecondSquared = 9.81;

    const auto assignAll = [cellCount](auto value, auto&... targets) {
        (targets.assign(cellCount, value), ...);
    };
    assignAll(0.0, columns->surfaceLiquidFraction, columns->coarseSiliciclasticMassKilograms,
              columns->fineSiliciclasticMassKilograms, columns->crustCarbonateCarbonDioxideMassKilograms,
              columns->biogenicCarbonateCarbonDioxideMassKilograms, columns->evaporiteThicknessMeters,
              columns->maficVolcanicEdificeThicknessMeters, columns->felsicVolcanicEdificeThicknessMeters,
              columns->glacialErosionDepthMeters, columns->soilRegolithMassKilograms,
              columns->vegetationCarbonMassKilograms, columns->waterMassKilograms, columns->surfaceIceMassKilograms,
              columns->surfaceIceFraction, columns->crustalPoreFluidMassKilograms);

    columns->elevationMeters.assign(cellCount, plateauElevationMeters);
    columns->surfaceTemperatureKelvin.assign(cellCount, 294.0);
    columns->lithosphereThicknessMeters.assign(cellCount, 80'000.0);
    columns->crustalTotalThicknessMeters.assign(cellCount, highStrainFracturedBedrock ? 56'000.0 : 28'000.0);
    columns->sedimentLithificationFraction.assign(cellCount, 0.92);
    columns->brittleDamage.assign(cellCount, highStrainFracturedBedrock ? 0.95 : 0.08);
    columns->lithosphereFabric.assign(cellCount, 0.15);
    columns->surfaceHeatFluxWattsPerSquareMeter.assign(cellCount, 0.065);
    columns->strainRatePerSecond.assign(cellCount, highStrainFracturedBedrock ? 3.6e-15 : 0.0);

    columns->felsicMassKilograms.assign(cellCount, highMetallicConductor ? 5.0e15 : 8.5e15);
    columns->basaltMassKilograms.assign(cellCount, highMetallicConductor ? 2.0e15 : 1.5e15);
    columns->surfaceIronMassKilograms.assign(cellCount, highMetallicConductor ? 4.2e15 : 0.0);

    auto planetary = std::make_shared<PlanetarySurfaceRelief>();
    planetary->grid = std::move(grid);
    planetary->referenceRadiusMeters = planetRadiusMeters;
    planetary->characteristicCellSpacingMeters = 120'000.0;
    planetary->planetSeed = columns->parameters.seed;
    planetary->sourceRunIdentity = runIdentity;
    planetary->sourceMatterRevision = 1U;
    planetary->sourceCrustalSurfaceRevision = 1U;
    planetary->interpolateDelaunay = true;
    planetary->hasPlasticDamage = true;
    planetary->hasAuthoritativeSurfaceWater = true;

    planetary->cellElevationsMeters.assign(cellCount, plateauElevationMeters);
    planetary->cellColumns.resize(cellCount);
    planetary->cellSlopeMagnitudes.assign(cellCount, 0.02f);
    planetary->cellSurfaceTemperaturesKelvin.assign(cellCount, 294.0f);
    planetary->cellMatteAlbedoRgb.assign(cellCount, highMetallicConductor ? glm::vec3{0.25f, 0.16f, 0.15f}
                                                                          : glm::vec3{0.24f, 0.25f, 0.27f});
    planetary->cellPlasticDamages.assign(cellCount, highStrainFracturedBedrock ? 0.95f : 0.08f);
    planetary->cellLiquidMassFractions.assign(cellCount, 0.0f);
    planetary->cellMobileFluidDepthMeters.assign(cellCount, 0.0f);
    planetary->cellSolidusTemperaturesKelvin.assign(cellCount, 1'180.0f);
    planetary->cellLiquidusTemperaturesKelvin.assign(cellCount, 1'480.0f);
    planetary->cellHasNearbyMoltenFluid.assign(cellCount, 0U);

    auto& hydrosphere = planetary->hydrosphere;
    hydrosphere.cellWaterDepthMeters.assign(cellCount, 0.0f);
    hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount, 0.0);
    hydrosphere.cellSurfaceIceFraction.assign(cellCount, 0.0f);
    hydrosphere.cellSeaIceThicknessMeters.assign(cellCount, 0.0f);
    hydrosphere.cellOceanSignificantWaveHeightMeters.assign(cellCount, 0.0f);
    hydrosphere.cellOceanPeakWavePeriodSeconds.assign(cellCount, 0.0f);
    hydrosphere.cellOceanWindDirectionX.assign(cellCount, static_cast<float>(explorer.east.x));
    hydrosphere.cellOceanWindDirectionY.assign(cellCount, static_cast<float>(explorer.east.y));
    hydrosphere.cellOceanWindDirectionZ.assign(cellCount, static_cast<float>(explorer.east.z));

    auto& fields = planetary->processFields;
    fields.valid = true;
    fields.hasAtmosphere = true;
    fields.hasSurfaceHydrosphere = true;
    fields.oxygenPartialPressurePascals = 21'000.0f;
    fields.referenceBaseElevationMeters = 0.0;
    fields.sourceColumns = columns;
    fields.deformation.felsicSilicateFraction.assign(cellCount, highMetallicConductor ? 0.50f : 0.85f);
    fields.deformation.crustalThicknessMeters.assign(cellCount, highStrainFracturedBedrock ? 56'000.0f : 28'000.0f);
    fields.deformation.maximumIncidentEdgeDamage.assign(cellCount, highStrainFracturedBedrock ? 0.95f : 0.08f);
    fields.deformation.signedConvergencePerSecond.assign(cellCount, highStrainFracturedBedrock ? 3.6e-15f : 0.0f);
    fields.deformation.deviatoricShearRatePerSecond.assign(cellCount, highStrainFracturedBedrock ? 2.4e-15f : 0.0f);
    fields.deformation.principalStrikeEast.assign(cellCount, 0.0f);
    fields.deformation.principalStrikeNorth.assign(cellCount, 1.0f);
    fields.deformation.scarpPolarityCrossStrike.assign(cellCount, 0.5f);
    fields.deformation.topographicGradientEast.assign(cellCount, 0.02f);
    fields.deformation.topographicGradientNorth.assign(cellCount, 0.0f);
    fields.cellSurfaceIronMassFraction.assign(cellCount, highMetallicConductor ? 0.38f : 0.0f);
    fields.cellBasaltFreshness.assign(cellCount, 0.0f);
    fields.cellCoarseSiliciclasticThicknessMeters.assign(cellCount, 0.0f);
    fields.cellFineSiliciclasticThicknessMeters.assign(cellCount, 0.0f);
    fields.cellCarbonateThicknessMeters.assign(cellCount, 0.0f);
    fields.cellBiogenicCarbonateThicknessMeters.assign(cellCount, 0.0f);
    fields.cellEvaporiteThicknessMeters.assign(cellCount, 0.0f);
    fields.cellSedimentLithificationFraction.assign(cellCount, 0.92f);
    fields.cellMaficVolcanicEdificeThicknessMeters.assign(cellCount, 0.0f);
    fields.cellFelsicVolcanicEdificeThicknessMeters.assign(cellCount, 0.0f);
    fields.cellGlacialErosionDepthMeters.assign(cellCount, 0.0f);
    fields.cellSoilThicknessMeters.assign(cellCount, 0.0f);
    fields.cellVegetationBiomassKilogramsPerSquareMeter.assign(cellCount, 0.0f);
    fields.cellTopographicReliefSlope.assign(cellCount, 0.02f);
    fields.cellTopographicLaplacianPerMeter.assign(cellCount, 0.0f);
    fields.cellDrainageAreaRatio.assign(cellCount, 1.0f);
    fields.drainage.grossPrecipitationMetersPerSecond.assign(cellCount, 1.0e-8f);
    fields.drainage.budykoAridityIndex.assign(cellCount, 1.4f);
    fields.drainage.runoffDischargeCubicMetersPerSecond.assign(cellCount, 0.0f);
    fields.drainage.closedBasinEvaporiteIndex.assign(cellCount, 0.0f);
    fields.drainage.equilibriumSnowIceFraction.assign(cellCount, 0.0f);
    fields.drainage.equilibriumGlacierFraction.assign(cellCount, 0.0f);
    fields.drainage.downhillFlowEast.assign(cellCount, -1.0f);
    fields.drainage.downhillFlowNorth.assign(cellCount, 0.0f);
    fields.aeolian.sandAccumulationPotential.assign(cellCount, 0.0f);
    fields.aeolian.deflationLagPotential.assign(cellCount, 0.0f);
    fields.aeolian.aerodynamicDragLengthMeters.assign(cellCount, 0.25f);
    fields.surfaceWind.windSpeedTenMetersPerSecond.assign(cellCount, 4.0f);
    fields.surfaceWind.windEastMetersPerSecond.assign(cellCount, 4.0f);
    fields.surfaceWind.windNorthMetersPerSecond.assign(cellCount, 0.0f);

    SurfaceRelief relief{};
    relief.planetaryCells = planetary;
    relief.sourceRunIdentity = runIdentity;
    relief.sourceMatterRevision = 1U;
    relief.baseRevision = 1U;
    relief.revision = 1U;
    return relief;
}

struct VisBufferMatterHistogram {
    std::array<std::uint32_t, 32U> primaryCounts{};
    std::array<std::uint32_t, 32U> secondaryCounts{};
    std::uint32_t validTerrainPixels = 0U;
    std::uint32_t outOfRangePixels = 0U;
    std::uint32_t extendedClassPixels = 0U;
    std::uint32_t veinOrSeamPixels = 0U;
    std::uint32_t metallicClassPixels = 0U;
};

[[nodiscard]] VisBufferMatterHistogram analyzeVisBufferMatterClasses(
    const std::vector<ResolvedSurfaceReadbackPixel>& samples) noexcept {
    VisBufferMatterHistogram histogram{};
    for (const auto& pixel : samples) {
        const std::uint32_t channel = unpackResolvedChannelIdentifier(pixel);
        if (channel != 1U && channel != 6U) {
            continue;
        }
        ++histogram.validTerrainPixels;
        const std::uint32_t primaryClass = pixel.word1[2] & 0x1FU;
        const std::uint32_t secondaryClass = (pixel.word1[2] >> 5U) & 0x1FU;
        const std::uint32_t blendQuantized = (pixel.word1[2] >> 10U) & 0x3FU;
        if (primaryClass >= surfaceMatterClassCount || secondaryClass >= surfaceMatterClassCount) {
            ++histogram.outOfRangePixels;
            continue;
        }
        ++histogram.primaryCounts[primaryClass];
        if (blendQuantized > 2U) {
            ++histogram.secondaryCounts[secondaryClass];
        }
        if (primaryClass >= 13U || (blendQuantized > 2U && secondaryClass >= 13U)) {
            ++histogram.extendedClassPixels;
        }
        const auto isVeinOrSeamClass = [](std::uint32_t matterClass) noexcept {
            return matterClass == surfaceMatterClassCarbonaceousCoalSeam ||
                   matterClass == surfaceMatterClassIronOxideHematite ||
                   matterClass == surfaceMatterClassCrystallineQuartzVein ||
                   matterClass == surfaceMatterClassCopperSulfideOre ||
                   matterClass == surfaceMatterClassNativeMetalQuartzVein;
        };
        if (isVeinOrSeamClass(primaryClass) || (blendQuantized > 2U && isVeinOrSeamClass(secondaryClass))) {
            ++histogram.veinOrSeamPixels;
        }
        if (lookupSurfaceMatterOpticalPropertyRow(primaryClass).metallic >= 0.40f ||
            (blendQuantized > 2U && lookupSurfaceMatterOpticalPropertyRow(secondaryClass).metallic >= 0.40f)) {
            ++histogram.metallicClassPixels;
        }
    }
    return histogram;
}

} // namespace

bool verifyMaterialInventoryGpu(render::device::GraphicsDevice& graphicsDevice) {
    if (!verifyFiveBitPackingRoundtrips()) {
        std::printf("[material-inventory-gpu] 5-bit VisBuffer/clipmap roundtrip FAILED\n");
        return false;
    }

    render::world::SpaceSkyTextures skyTextures;
    render::world::PlanetSurfaceRenderer renderer;
    if (!skyTextures.initialize(graphicsDevice) || !renderer.initialize(graphicsDevice)) {
        renderer.release();
        skyTextures.release();
        return false;
    }

    constexpr std::uint32_t widthPixels = 640U;
    constexpr std::uint32_t heightPixels = 360U;
    auto options = makeClearDaylightDrawOptions();
    options.allowProgressiveChunkStreaming = false;
    options.enableThreeDimensionalSurfels = false;
    options.depthTargetWidthPixels = widthPixels;
    options.depthTargetHeightPixels = heightPixels;

    const SurfaceExplorer baseExplorer = makeMaterialInventoryExplorer();

    // 1. Controlled Conductor vs Dielectric specular F0 response on identical flat plateau geometry & solar elevation.
    const SurfaceRelief dielectricRelief = buildControlledGeochemicalPlateauRelief(baseExplorer, false, 66201U);
    const SurfaceRelief conductorRelief = buildControlledGeochemicalPlateauRelief(baseExplorer, true, 66202U);

    SurfaceExplorer plateauExplorer = baseExplorer;
    plateauExplorer.chartMeters = {0.0, 0.0};
    plateauExplorer.altitudeMeters = 152.0;
    plateauExplorer.yawRadians = 0.0;
    plateauExplorer.pitchRadians = -0.52;
    const SurfaceExplorerView plateauView =
        readSurfaceExplorerView(plateauExplorer, showcasePlanetRadiusMeters, &dielectricRelief);
    const glm::dvec3 chartSurfaceNormal{0.0, 1.0, 0.0};
    const glm::dvec3 chartViewToCamera = glm::normalize(-plateauView.look);
    const glm::dvec3 chartSpecularSun =
        glm::normalize(2.0 * glm::dot(chartSurfaceNormal, chartViewToCamera) * chartSurfaceNormal - chartViewToCamera);
    const glm::dvec3 specularAlignedSun = surfaceDirectionToWorld(plateauExplorer, chartSpecularSun);
    const glm::dvec3 offSpecularSameElevationSun = surfaceDirectionToWorld(plateauExplorer, chartViewToCamera);

    const auto renderPlateau = [&](const SurfaceRelief& relief, const glm::dvec3& sunDirection,
                                   VisBufferMatterHistogram& histogramOut) {
        const auto skyLayout = makeDirectionalSunSkyLayout(sunDirection);
        PresentedFrame::Surface frame{nullptr, SDL_DestroySurface};
        for (int frameIndex = 0; frameIndex < 3; ++frameIndex) {
            frame = renderSurfaceAtResolution(graphicsDevice, renderer, skyTextures, plateauExplorer, relief, skyLayout,
                                              options, widthPixels, heightPixels);
        }
        std::vector<ResolvedSurfaceReadbackPixel> samples;
        if (frame && downloadResolvedSurfaceSamples(graphicsDevice, renderer, widthPixels, heightPixels, samples)) {
            histogramOut = analyzeVisBufferMatterClasses(samples);
        }
        return frame;
    };

    VisBufferMatterHistogram dielectricHistogram{};
    VisBufferMatterHistogram conductorHistogram{};
    const auto dielectricSpecularFrame = renderPlateau(dielectricRelief, specularAlignedSun, dielectricHistogram);
    const auto dielectricOffSpecFrame =
        renderPlateau(dielectricRelief, offSpecularSameElevationSun, dielectricHistogram);
    const auto conductorSpecularFrame = renderPlateau(conductorRelief, specularAlignedSun, conductorHistogram);
    const auto conductorOffSpecFrame = renderPlateau(conductorRelief, offSpecularSameElevationSun, conductorHistogram);

    bool metallicBrdfOk = false;
    double dielectricSpecRatio = 0.0;
    double conductorSpecRatio = 0.0;
    double conductorWarmRatio = 0.0;
    double dielectricWarmRatio = 0.0;
    double dielectricSpecLum = 0.0;
    double dielectricOffLum = 0.0;
    double conductorSpecLum = 0.0;
    double conductorOffLum = 0.0;
    if (dielectricSpecularFrame && dielectricOffSpecFrame && conductorSpecularFrame && conductorOffSpecFrame) {
        const PatchColorStatistics dielectricSpec =
            measureSurfacePatchColor(*dielectricSpecularFrame, 240, 140, 160, 80);
        const PatchColorStatistics dielectricOff = measureSurfacePatchColor(*dielectricOffSpecFrame, 240, 140, 160, 80);
        const PatchColorStatistics conductorSpec = measureSurfacePatchColor(*conductorSpecularFrame, 240, 140, 160, 80);
        const PatchColorStatistics conductorOff = measureSurfacePatchColor(*conductorOffSpecFrame, 240, 140, 160, 80);
        dielectricSpecLum = dielectricSpec.meanLuminance;
        dielectricOffLum = dielectricOff.meanLuminance;
        conductorSpecLum = conductorSpec.meanLuminance;
        conductorOffLum = conductorOff.meanLuminance;
        dielectricSpecRatio = dielectricSpecLum / std::max(dielectricOffLum, 1.0);
        conductorSpecRatio = conductorSpecLum / std::max(conductorOffLum, 1.0);
        conductorWarmRatio = conductorSpec.meanRed / std::max(conductorSpec.meanBlue, 1.0);
        dielectricWarmRatio = dielectricSpec.meanRed / std::max(dielectricSpec.meanBlue, 1.0);
        metallicBrdfOk = dielectricHistogram.outOfRangePixels == 0U && conductorHistogram.outOfRangePixels == 0U &&
                         conductorHistogram.metallicClassPixels > 20'000U &&
                         dielectricHistogram.metallicClassPixels == 0U && conductorSpecLum > 15.0 &&
                         conductorSpecRatio > dielectricSpecRatio + 0.06 &&
                         conductorWarmRatio > dielectricWarmRatio + 0.08;
    }

    // 2. Real GPU 3D volumetric vein/seam interior continuity across 3 progressive interior rock-wall slices &
    //    diverse extended classes (> 12) on live Orogenic + Canyon archetypes.
    const ShowcaseArchetypeFixture orogenicFixture = buildShowcaseReliefForArchetype("orogenic", baseExplorer);
    const ShowcaseArchetypeFixture canyonFixture = buildShowcaseReliefForArchetype("canyon", baseExplorer);

    std::array<std::uint32_t, 3U> sliceVeinPixelCounts{};
    std::array<std::uint32_t, 32U> combinedObservedClasses{};
    std::uint32_t totalOutOfRange = 0U;
    bool allSliceFramesValid = true;

    const auto inspectPoseAndAccumulate = [&](const SurfaceRelief& relief, const ShowcaseCameraPose& pose,
                                              VisBufferMatterHistogram& histogramOut) {
        SurfaceExplorer explorer = baseExplorer;
        explorer.chartMeters = pose.chartMeters;
        explorer.altitudeMeters = pose.altitudeMeters;
        explorer.yawRadians = pose.yawRadians;
        explorer.pitchRadians = pose.pitchRadians;
        const glm::dvec3 sunDirection =
            glm::normalize(explorer.east * pose.sunDirectionLocal.x + explorer.up * pose.sunDirectionLocal.y +
                           explorer.south * pose.sunDirectionLocal.z);
        const auto skyLayout = makeDirectionalSunSkyLayout(sunDirection);
        PresentedFrame::Surface frame{nullptr, SDL_DestroySurface};
        for (int frameIndex = 0; frameIndex < 3; ++frameIndex) {
            frame = renderSurfaceAtResolution(graphicsDevice, renderer, skyTextures, explorer, relief, skyLayout,
                                              options, widthPixels, heightPixels);
        }
        std::vector<ResolvedSurfaceReadbackPixel> samples;
        if (!frame || !downloadResolvedSurfaceSamples(graphicsDevice, renderer, widthPixels, heightPixels, samples)) {
            return false;
        }
        histogramOut = analyzeVisBufferMatterClasses(samples);
        totalOutOfRange += histogramOut.outOfRangePixels;
        for (std::uint32_t classIndex = 0U; classIndex < surfaceMatterClassCount; ++classIndex) {
            combinedObservedClasses[classIndex] +=
                histogramOut.primaryCounts[classIndex] + histogramOut.secondaryCounts[classIndex];
        }
        return true;
    };

    // Sweep 3 progressively excavated interior bedrock depths (120.0 m, 117.5 m, 115.0 m) on a high-strain fractured
    // felsic/mafic host plateau (host rock is non-vein Granite/Gneiss, verifying genuine sparse 3D hydrothermal veins
    // & tilted stratigraphic seams continuing through solid interior rock as elevation is excavated) plus live
    // Orogenic and Stratified Canyon archetypes for diverse extended classes (> 12).
    constexpr std::array<double, 3U> interiorSliceElevationsMeters{{120.0, 117.5, 115.0}};
    std::array<std::uint32_t, 3U> sliceTerrainPixelCounts{};
    for (std::size_t sliceIndex = 0U; sliceIndex < interiorSliceElevationsMeters.size(); ++sliceIndex) {
        const SurfaceRelief excavatedRelief = buildControlledGeochemicalPlateauRelief(
            baseExplorer, false, 66210U + sliceIndex, interiorSliceElevationsMeters[sliceIndex], true);
        ShowcaseCameraPose slicePose{};
        slicePose.chartMeters = {0.0, 0.0};
        slicePose.altitudeMeters = interiorSliceElevationsMeters[sliceIndex] + 18.0;
        slicePose.yawRadians = 0.0;
        slicePose.pitchRadians = -1.25;
        slicePose.sunDirectionLocal = {0.48, 0.72, -0.50};
        VisBufferMatterHistogram sliceHistogram{};
        allSliceFramesValid &= inspectPoseAndAccumulate(excavatedRelief, slicePose, sliceHistogram);
        sliceVeinPixelCounts[sliceIndex] = sliceHistogram.veinOrSeamPixels;
        sliceTerrainPixelCounts[sliceIndex] = sliceHistogram.validTerrainPixels;
    }

    VisBufferMatterHistogram orogenicHistogram{};
    VisBufferMatterHistogram canyonHistogram{};
    allSliceFramesValid &=
        inspectPoseAndAccumulate(orogenicFixture.relief, orogenicFixture.poses[1U], orogenicHistogram);
    allSliceFramesValid &= inspectPoseAndAccumulate(canyonFixture.relief, canyonFixture.poses[1U], canyonHistogram);

    std::uint32_t distinctExtendedClassesObserved = 0U;
    for (std::uint32_t classIndex = 13U; classIndex < surfaceMatterClassCount; ++classIndex) {
        if (combinedObservedClasses[classIndex] > 0U) {
            ++distinctExtendedClassesObserved;
        }
    }

    renderer.release();
    skyTextures.release();

    const bool allSlicesSparseAndPresent =
        sliceVeinPixelCounts[0U] > 50U && sliceVeinPixelCounts[1U] > 50U && sliceVeinPixelCounts[2U] > 50U &&
        sliceVeinPixelCounts[0U] < (sliceTerrainPixelCounts[0U] * 9U) / 10U &&
        sliceVeinPixelCounts[1U] < (sliceTerrainPixelCounts[1U] * 9U) / 10U &&
        sliceVeinPixelCounts[2U] < (sliceTerrainPixelCounts[2U] * 9U) / 10U &&
        (sliceVeinPixelCounts[0U] != sliceVeinPixelCounts[1U] || sliceVeinPixelCounts[1U] != sliceVeinPixelCounts[2U]);
    const bool volumetricVeinsOk = allSliceFramesValid && totalOutOfRange == 0U && allSlicesSparseAndPresent &&
                                   canyonHistogram.veinOrSeamPixels > 50U && distinctExtendedClassesObserved >= 3U;
    const bool passed = metallicBrdfOk && volumetricVeinsOk;
    std::printf("  [material-inventory-gpu] packing=1 metallicBrdf=(condLum=%.1f/%.1f,dielLum=%.1f/%.1f,condRatio=%.3f,"
                "dielRatio=%.3f,condWarm=%.3f,dielWarm=%.3f,condPx=%u,dielPx=%u,ok=%d) "
                "veins3D=(slices=%u/%u/%u,canyonVeins=%u,distinctNewClasses=%u,outOfRange=%u,ok=%d)\n",
                conductorSpecLum, conductorOffLum, dielectricSpecLum, dielectricOffLum, conductorSpecRatio,
                dielectricSpecRatio, conductorWarmRatio, dielectricWarmRatio, conductorHistogram.metallicClassPixels,
                dielectricHistogram.metallicClassPixels, metallicBrdfOk ? 1 : 0, sliceVeinPixelCounts[0U],
                sliceVeinPixelCounts[1U], sliceVeinPixelCounts[2U], canyonHistogram.veinOrSeamPixels,
                distinctExtendedClassesObserved, totalOutOfRange, volumetricVeinsOk ? 1 : 0);
    return passed;
}

} // namespace derivean::application::test
