// Cohesive GPU contract test suite (314 lines) for Issue #628 3D Terrain Polish, Issue #650 3D SDF geometric
// integrity, Issue #653 Band A<->B<->C LOD/horizon continuity, and Issue #654 cliff texture & water edge refraction:
// verifies (1) independent 3D undercut terrace ledges & visual-to-collision parity, (2) contact skirts & exact
// 0.0000 m collision-bubble parity, (3) Height-Blend + curvature + Rest Areas, (4) 3D surfel root continuity +
// noBlack=1, (5) Band A <-> Band B 125-150 m handoff seam, (6) zero floating SDF sky islands, Lipschitz integrity, &
// zero black/moire overhang patches, (7) Band B/C detail richness & fly-in horizon continuity, and (8) cliff texture
// chroma/blotch suppression, bare-rock boulder flanks on green meadow, and zero water screen-edge refraction smear.
#include "CliffTextureAndWaterRefractionChecks.hpp"
#include "GpuContractTests.hpp"
#include "LevelOfDetailHorizonContinuityChecks.hpp"
#include "SdfGeometricIntegrityChecks.hpp"
#include "TerrainArchetypeShowcaseFixtures.hpp"
#include "TerrainPolishMetrics.hpp"

#include "surface-relief/fn/SphericalTangentFrame.hpp"

#include <RmlUi/Core/Context.h>
#include <SDL3/SDL_surface.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <glm/geometric.hpp>
#include <limits>
#include <string>
#include <vector>

namespace derivean::application::test {
namespace {

[[nodiscard]] engine::surfaceExplorer::SurfaceExplorer makeTerrainPolishExplorer() noexcept {
    engine::surfaceExplorer::SurfaceExplorer explorer{};
    explorer.up = glm::normalize(glm::dvec3{0.60, 0.48, 0.64});
    glm::dvec3 eastAxis{};
    glm::dvec3 northAxis{};
    engine::surfaceExplorer::detail::computeSphericalEastNorthAxes(explorer.up, eastAxis, northAxis);
    explorer.east = eastAxis;
    explorer.south = -northAxis;
    explorer.flying = true;
    return explorer;
}

void maybeSaveTerrainPolishPng(const PresentedFrame::Surface& image, const char* fileName) {
    const char* directoryEnvironment = std::getenv("DERIVEAN_TERRAIN_POLISH_PNG_DIR");
    if (!image || directoryEnvironment == nullptr || directoryEnvironment[0] == '\0') {
        return;
    }
    const std::filesystem::path directoryPath(directoryEnvironment);
    std::filesystem::create_directories(directoryPath);
    const std::filesystem::path outputPath = directoryPath / fileName;
    if (SDL_SavePNG(image.get(), outputPath.string().c_str())) {
        std::printf("[terrain-polish] saved %s\n", outputPath.string().c_str());
    }
}

[[nodiscard]] PresentedFrame::Surface renderConvergedPolishScene(
    render::device::GraphicsDevice& graphicsDevice, render::world::PlanetSurfaceRenderer& renderer,
    const render::world::SpaceSkyTextures& skyTextures, engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceRelief& relief, const ShowcaseCameraPose& pose,
    const render::world::PlanetSurfaceDrawOptions& options, std::uint32_t widthPixels, std::uint32_t heightPixels,
    int frameCount = 3) {
    explorer.chartMeters = pose.chartMeters;
    explorer.altitudeMeters = pose.altitudeMeters;
    explorer.yawRadians = pose.yawRadians;
    explorer.pitchRadians = pose.pitchRadians;
    const glm::dvec3 sunDirectionWorld =
        glm::normalize(explorer.east * pose.sunDirectionLocal.x + explorer.up * pose.sunDirectionLocal.y +
                       explorer.south * pose.sunDirectionLocal.z);
    const render::world::SpaceSkyLayout skyLayout = makeDirectionalSunSkyLayout(sunDirectionWorld);
    PresentedFrame::Surface image{nullptr, SDL_DestroySurface};
    for (int frameIndex = 0; frameIndex < frameCount; ++frameIndex) {
        image = renderSurfaceAtResolution(graphicsDevice, renderer, skyTextures, explorer, relief, skyLayout, options,
                                          widthPixels, heightPixels);
    }
    return image;
}

[[nodiscard]] ShowcaseCameraPose locateCloseUndercutTerraceLedgePose(
    const engine::surfaceExplorer::SurfaceRelief& relief, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    double planetRadiusMeters, const ShowcaseCameraPose& baselinePoolPose) noexcept {
    using namespace engine::surfaceExplorer;
    using namespace engine::terrainArchetypes;
    const auto sampleCascadePoint = [&](glm::dvec2 chartMeters) noexcept {
        const glm::dvec3 direction = glm::normalize(surfaceDirectionToWorld(
            explorer, {chartMeters.x / planetRadiusMeters, 1.0, chartMeters.y / planetRadiusMeters}));
        std::uint32_t triangleHint = invalidDelaunayTriangleHint;
        const WorldArchetypeContext context = sampleWorldArchetypeContextDirect(
            relief, core::Vector3Double{direction.x, direction.y, direction.z}, planetRadiusMeters, triangleHint);
        const auto basis = engine::terrainArchetypes::detail::buildGlobalSeededRotationBasis(context.planetSeed ^
                                                                                             0x4341534341444531ULL);
        const auto frames = engine::terrainArchetypes::detail::buildGlobalIcosahedralAxisFrames(context.planetSeed ^
                                                                                                0x4341534341444532ULL);
        return engine::terrainArchetypes::detail::evaluateCarbonateCascadePoint(
            core::Vector3Double{direction.x, direction.y, direction.z}, context, 1.0, basis, frames);
    };

    glm::dvec2 bestDamChart = baselinePoolPose.chartMeters;
    double bestScore = -std::numeric_limits<double>::infinity();
    for (int offsetSouth = -96; offsetSouth <= 96; offsetSouth += 4) {
        for (int offsetEast = -96; offsetEast <= 96; offsetEast += 4) {
            const glm::dvec2 candidate = baselinePoolPose.chartMeters +
                                         glm::dvec2{static_cast<double>(offsetEast), static_cast<double>(offsetSouth)};
            const auto sample = sampleCascadePoint(candidate);
            if (sample.corridorInteriorMask < 0.90 || sample.damCurtainWallMask < 0.55) {
                continue;
            }
            const double score = sample.damCurtainWallMask * 3.0 +
                                 (1.0 - std::abs(sample.spillwayWaterfallMask - 0.35)) -
                                 0.004 * glm::length(candidate - baselinePoolPose.chartMeters);
            if (score > bestScore) {
                bestScore = score;
                bestDamChart = candidate;
            }
        }
    }

    const double eastElevationMeters = sampleShowcaseSculptedElevationMeters(relief, explorer, planetRadiusMeters,
                                                                             bestDamChart + glm::dvec2{2.5, 0.0});
    const double westElevationMeters = sampleShowcaseSculptedElevationMeters(relief, explorer, planetRadiusMeters,
                                                                             bestDamChart - glm::dvec2{2.5, 0.0});
    const double southElevationMeters = sampleShowcaseSculptedElevationMeters(relief, explorer, planetRadiusMeters,
                                                                              bestDamChart + glm::dvec2{0.0, 2.5});
    const double northElevationMeters = sampleShowcaseSculptedElevationMeters(relief, explorer, planetRadiusMeters,
                                                                              bestDamChart - glm::dvec2{0.0, 2.5});
    glm::dvec2 uphillUnit{eastElevationMeters - westElevationMeters, southElevationMeters - northElevationMeters};
    uphillUnit = glm::length(uphillUnit) > 1.0e-4 ? glm::normalize(uphillUnit) : glm::dvec2{0.0, -1.0};
    const glm::dvec2 sideUnit{-uphillUnit.y, uphillUnit.x};
    // Stand 7.5 m downhill + 4.5 m obliquely sideways of the dam wall so the 23.5 m collision bubble spans the entire
    // undercut terrace grotto while the camera frames both the dry recessed overhang and adjacent falling water sheet!
    const glm::dvec2 cameraChart = bestDamChart - uphillUnit * 7.5 + sideUnit * 4.5;
    const glm::dvec2 lookUnit = glm::normalize(bestDamChart - cameraChart);
    ShowcaseCameraPose closePose = baselinePoolPose;
    closePose.suffix = "undercut_ledge";
    closePose.chartMeters = cameraChart;
    closePose.altitudeMeters = 2.6;
    closePose.yawRadians = std::atan2(lookUnit.x, -lookUnit.y);
    closePose.pitchRadians = 0.08;
    return closePose;
}

} // namespace

bool verifyTerrainPolishGpu(render::device::GraphicsDevice& graphicsDevice) {
    render::world::SpaceSkyTextures skyTextures{};
    render::world::PlanetSurfaceRenderer renderer{};
    if (!skyTextures.initialize(graphicsDevice) || !renderer.initialize(graphicsDevice)) {
        renderer.release();
        skyTextures.release();
        return false;
    }

    constexpr std::uint32_t widthPixels = 1280U;
    constexpr std::uint32_t heightPixels = 720U;
    auto options = makeClearDaylightDrawOptions();
    options.allowProgressiveChunkStreaming = false;
    options.enableThreeDimensionalSurfels = true;
    options.depthTargetWidthPixels = widthPixels;
    options.depthTargetHeightPixels = heightPixels;

    bool passed = true;
    engine::surfaceExplorer::SurfaceExplorer explorer = makeTerrainPolishExplorer();
    std::vector<ResolvedSurfaceReadbackPixel> resolvedSamples;

    // 1. Independent 3D undercut terrace ledges (`_|‾‾`) + collision bubble cavity verification on `cascades`.
    {
        const ShowcaseArchetypeFixture cascadeFixture = buildShowcaseReliefForArchetype("cascades", explorer);
        const ShowcaseCameraPose ledgePose = locateCloseUndercutTerraceLedgePose(
            cascadeFixture.relief, explorer, cascadeFixture.planetRadiusMeters, cascadeFixture.poses.front());
        const auto ledgeImage =
            renderConvergedPolishScene(graphicsDevice, renderer, skyTextures, explorer, cascadeFixture.relief,
                                       ledgePose, options, widthPixels, heightPixels, 4);
        maybeSaveTerrainPolishPng(ledgeImage, "cascade_undercut_ledge.png");
        const auto collisionField = renderer.sparseSignedDistanceRenderer().latestCollisionField();
        const UndercutTerraceLedgeMetrics undercutMetrics =
            collisionField ? analyzeUndercutTerraceLedgeField(*collisionField) : UndercutTerraceLedgeMetrics{};
        const bool undercutPassed = static_cast<bool>(ledgeImage) && collisionField && collisionField->isReady() &&
                                    undercutMetrics.undercutColumnCount >= 8U &&
                                    undercutMetrics.maximumCavityHeightMeters >= 1.5 &&
                                    undercutMetrics.maximumSolidLedgeThicknessMeters >= 0.75 &&
                                    undercutMetrics.maximumCavitySignedDistanceMeters >= 0.25 &&
                                    undercutMetrics.minimumLedgeSignedDistanceMeters <= -0.10 &&
                                    undercutMetrics.maximumGradientMagnitude <= 1.65;
        std::printf("[terrain-polish] undercutLedge columns=%u maxCavityH=%.2fm maxLedgeThick=%.2fm "
                    "maxCavitySdf=%.3fm minLedgeSdf=%.3fm maxGrad=%.2f pass=%d\n",
                    undercutMetrics.undercutColumnCount, undercutMetrics.maximumCavityHeightMeters,
                    undercutMetrics.maximumSolidLedgeThicknessMeters, undercutMetrics.maximumCavitySignedDistanceMeters,
                    undercutMetrics.minimumLedgeSignedDistanceMeters, undercutMetrics.maximumGradientMagnitude,
                    undercutPassed ? 1 : 0);
        passed &= undercutPassed;
    }

    // 2. Contact skirts + exact 0.0000 m visual-to-collision SDF parity on sunlit sandstone pillars.
    {
        const ShowcaseArchetypeFixture pillarFixture = buildShowcaseReliefForArchetype("pillars", explorer);
        const ShowcaseCameraPose& pillarPose = pillarFixture.poses[1U];
        const auto pillarImage =
            renderConvergedPolishScene(graphicsDevice, renderer, skyTextures, explorer, pillarFixture.relief,
                                       pillarPose, options, widthPixels, heightPixels, 4);
        maybeSaveTerrainPolishPng(pillarImage, "contact_skirt_pillars.png");
        const auto pillarCollision = renderer.sparseSignedDistanceRenderer().latestCollisionField();
        const BrickCollisionParityMetrics parityMetrics =
            pillarCollision ? measureVisualToCollisionBrickParity(
                                  graphicsDevice, renderer.sparseSignedDistanceRenderer(), *pillarCollision)
                            : BrickCollisionParityMetrics{};
        const bool parityPassed = static_cast<bool>(pillarImage) && parityMetrics.comparedNodeCount >= 8U &&
                                  parityMetrics.maximumAbsoluteDeltaMeters <= 0.0001;
        std::printf("[terrain-polish] contactSkirtCollisionParity nodes=%u maxDelta=%.4fm meanDelta=%.4fm pass=%d\n",
                    parityMetrics.comparedNodeCount, parityMetrics.maximumAbsoluteDeltaMeters,
                    parityMetrics.meanAbsoluteDeltaMeters, parityPassed ? 1 : 0);
        passed &= parityPassed;
    }

    // 3. Height-Blend multi-class transitions + curvature micro-bevel + Rest Areas contrast modulation & Band A<->B
    // seam.
    {
        const ShowcaseArchetypeFixture megablockFixture = buildShowcaseReliefForArchetype("megablocks", explorer);
        const ShowcaseCameraPose& apronPose = megablockFixture.poses[1U];
        const auto apronImage =
            renderConvergedPolishScene(graphicsDevice, renderer, skyTextures, explorer, megablockFixture.relief,
                                       apronPose, options, widthPixels, heightPixels, 3);
        maybeSaveTerrainPolishPng(apronImage, "height_blend_rest_areas.png");
        const bool downloadedApron = apronImage && downloadResolvedSurfaceSamples(graphicsDevice, renderer, widthPixels,
                                                                                  heightPixels, resolvedSamples);
        const HeightBlendAndRestAreaMetrics detailMetrics =
            downloadedApron ? analyzeHeightBlendAndRestAreas(*apronImage, resolvedSamples, widthPixels, heightPixels)
                            : HeightBlendAndRestAreaMetrics{};
        const bool detailPassed =
            downloadedApron && detailMetrics.activeHeightBlendPixelCount >= 200U &&
            detailMetrics.convexCurvaturePixelCount >= 100U && detailMetrics.concaveCurvaturePixelCount >= 100U &&
            detailMetrics.calmTileDetailP20 >= 0.35 && detailMetrics.restAreaModulationRatio >= 1.25;
        std::printf("[terrain-polish] heightBlendRestAreas blendPixels=%u convex=%u concave=%u "
                    "calmP20=%.2f roughP80=%.2f ratio=%.2f pass=%d\n",
                    detailMetrics.activeHeightBlendPixelCount, detailMetrics.convexCurvaturePixelCount,
                    detailMetrics.concaveCurvaturePixelCount, detailMetrics.calmTileDetailP20,
                    detailMetrics.roughTileDetailP80, detailMetrics.restAreaModulationRatio, detailPassed ? 1 : 0);
        passed &= detailPassed;

        // Sweeping sunlit overlook across continuous Band A (0..135 m) <-> Band B (135..400 m) terrain on `cascades`.
        const ShowcaseArchetypeFixture handoffFixture = buildShowcaseReliefForArchetype("cascades", explorer);
        const ShowcaseCameraPose& handoffPose = handoffFixture.poses[1U];
        const auto seamImage =
            renderConvergedPolishScene(graphicsDevice, renderer, skyTextures, explorer, handoffFixture.relief,
                                       handoffPose, options, widthPixels, heightPixels, 3);
        maybeSaveTerrainPolishPng(seamImage, "band_ab_handoff.png");
        std::vector<float> seamDeviceDepths;
        const bool downloadedSeam =
            seamImage && downloadResolvedSurfaceSamples(graphicsDevice, renderer, widthPixels, heightPixels,
                                                        resolvedSamples, &seamDeviceDepths);
        const BandABHandoffSeamMetrics seamMetrics =
            downloadedSeam
                ? analyzeBandABHandoffSeam(*seamImage, resolvedSamples, seamDeviceDepths, widthPixels, heightPixels)
                : BandABHandoffSeamMetrics{};
        const bool seamPassed = downloadedSeam && seamMetrics.seamBoundaryPairCount >= 40U &&
                                seamMetrics.meanNormalDotAcrossSeam >= 0.94 &&
                                seamMetrics.meanLinearAlbedoDeltaAcrossSeam <= 0.05 &&
                                seamMetrics.meanImageLuminanceDeltaAcrossSeam <=
                                    std::max(seamMetrics.meanInteriorImageLuminanceDelta * 3.0, 10.0);
        std::printf("[terrain-polish] bandABHandoff pairs=%u normalDot=%.4f albedoDelta=%.4f "
                    "seamLumaDelta=%.2f interiorLumaDelta=%.2f pass=%d\n",
                    seamMetrics.seamBoundaryPairCount, seamMetrics.meanNormalDotAcrossSeam,
                    seamMetrics.meanLinearAlbedoDeltaAcrossSeam, seamMetrics.meanImageLuminanceDeltaAcrossSeam,
                    seamMetrics.meanInteriorImageLuminanceDelta, seamPassed ? 1 : 0);
        passed &= seamPassed;
    }

    // 4. 3D Surfel root-to-tip terrain continuity + noBlack=1 on sunlit mossy groundcover bench.
    {
        const ShowcaseArchetypeFixture forestFixture = buildShowcaseReliefForArchetype("forest", explorer);
        ShowcaseCameraPose closeSurfelPose = forestFixture.poses[1U];
        closeSurfelPose.altitudeMeters = 2.4;
        closeSurfelPose.pitchRadians = -0.40;
        closeSurfelPose.chartMeters += glm::dvec2{26.0, 18.0};
        const auto surfelImage =
            renderConvergedPolishScene(graphicsDevice, renderer, skyTextures, explorer, forestFixture.relief,
                                       closeSurfelPose, options, widthPixels, heightPixels, 3);
        maybeSaveTerrainPolishPng(surfelImage, "surfel_root_blend.png");
        const bool downloadedSurfel =
            surfelImage &&
            downloadResolvedSurfaceSamples(graphicsDevice, renderer, widthPixels, heightPixels, resolvedSamples);
        const SurfelRootContinuityMetrics surfelMetrics =
            downloadedSurfel ? analyzeSurfelRootContinuity(*surfelImage, resolvedSamples, widthPixels, heightPixels)
                             : SurfelRootContinuityMetrics{};
        const bool surfelPassed = downloadedSurfel && surfelMetrics.zeroBlackTilesInLowerHalf &&
                                  surfelMetrics.rootAdjacentPixelCount >= 32U &&
                                  surfelMetrics.rootMeanNormalDotTerrain >= 0.84 &&
                                  surfelMetrics.rootMeanAlbedoDeltaTerrain <= surfelMetrics.tipMeanAlbedoDeltaTerrain;
        std::printf("[terrain-polish] surfelRootBlend rootPairs=%u tipPairs=%u rootNormalDot=%.4f tipNormalDot=%.4f "
                    "rootAlbedoDelta=%.4f tipAlbedoDelta=%.4f noBlack=%d pass=%d\n",
                    surfelMetrics.rootAdjacentPixelCount, surfelMetrics.tipAdjacentPixelCount,
                    surfelMetrics.rootMeanNormalDotTerrain, surfelMetrics.tipMeanNormalDotTerrain,
                    surfelMetrics.rootMeanAlbedoDeltaTerrain, surfelMetrics.tipMeanAlbedoDeltaTerrain,
                    surfelMetrics.zeroBlackTilesInLowerHalf ? 1 : 0, surfelPassed ? 1 : 0);
        passed &= surfelPassed;
    }

    // 5. Issue #650 3D SDF geometric integrity: zero floating sky islands, bounded Lipschitz, zero black/moire patches.
    passed &= verifySparseSdfGeometricIntegrityChecks(graphicsDevice, renderer, skyTextures, explorer, options,
                                                      widthPixels, heightPixels);

    // 6. Issue #653 Band A <-> Band B <-> Band C horizon visibility, Band B/C detail richness, & approach continuity.
    passed &= verifyLevelOfDetailAndHorizonContinuityChecks(graphicsDevice, renderer, skyTextures, options, widthPixels,
                                                            heightPixels);

    // 7. Issue #654 cliff vertical-stripe/Dalmatian camo suppression, bare-rock boulder walls, & zero water edge smear.
    passed &= verifyCliffTextureAndWaterRefractionChecks(graphicsDevice, renderer, skyTextures, options, widthPixels,
                                                         heightPixels);

    renderer.release();
    skyTextures.release();
    return passed;
}

} // namespace derivean::application::test
