// Cohesive unified surface-relief, live Day-Time bolide parity, solidified basalt crust inheritance, mixed-crust phase
// consistency, and external bolide momentum diagnostics regression suite (6,388 lines).
#include "surface-relief/UnifiedSurfaceReliefTests.hpp"
#include "surface-relief/CoastalAndAeolianTests.hpp"
#include "surface-relief/MultiscaleLandformIntegrationTests.hpp"
#include "surface-relief/PureShallowWaterOceanPhysicsTests.hpp"
#include "surface-relief/RealEarthGeomorphologyTests.hpp"
#include "surface-relief/SurfaceAccessibleMeltGateTests.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-impacts/fn/EvolveColumnImpacts.hpp"
#include "column-impacts/fn/SampleColumnImpactProperties.hpp"
#include "crustal-impacts/fn/EvaluateAftermathHarmonics.hpp"
#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "crustal-impacts/fn/GenerateBolideImpactStream.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "jolt/service/JoltLibrary.hpp"
#include "planet-columns/fn/ColumnCrustProperties.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-diagnostics/fn/ReadPlanetInventory.hpp"
#include "planet-diagnostics/fn/ReadPlanetMaterialTotals.hpp"
#include "planet-interval/fn/CompareMaterialEndpoints.hpp"
#include "planet-run/schema/Configuration.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "seismic-mechanics/fn/EvaluateCrustalElasticProperties.hpp"
#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "seismic-mechanics/fn/GenerateSeismicEvents.hpp"
#include "seismic-mechanics/fn/PropagateSeismicWaves.hpp"
#include "seismic-mechanics/fn/TriggerCoseismicFissureAndRockfall.hpp"
#include "surface-bolides/fn/AdvanceLiveSurfaceBolides.hpp"
#include "surface-bolides/fn/BuildDynamicBolideVoxels.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-bolides/fn/ForecastUpcomingBolideImpacts.hpp"
#include "surface-collision-tile/fn/BuildSurfaceCollisionTile.hpp"
#include "surface-explorer/fn/SurfaceExplorerFlightStep.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-flow-patch/fn/AbsorbLandedBolideEjecta.hpp"
#include "surface-flow-patch/fn/ArchiveSurfaceFlowTileState.hpp"
#include "surface-flow-patch/fn/BuildCoupledSurfaceFlowDomain.hpp"
#include "surface-flow-patch/fn/BuildLocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/fn/InjectBolideImpactHeat.hpp"
#include "surface-flow-patch/fn/InjectBolideSplashWave.hpp"
#include "surface-flow-patch/fn/InjectSeismicFlowCoupling.hpp"
#include "surface-flow-patch/fn/InterpolateAuthoritativeFlowColumn.hpp"
#include "surface-flow-patch/fn/PersistentSurfaceFlowStore.hpp"
#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"
#include "surface-flow-patch/fn/ReadAuthoritativeFlowColumn.hpp"
#include "surface-flow-patch/fn/SolveTwoLayerThermalCell.hpp"
#include "surface-flow-patch/fn/StepLocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "surface-relief/fn/BuildDiagnosticSurfaceMapLayers.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/CompositeWaterFlowSeaIceOverlay.hpp"
#include "surface-relief/fn/EvaluateCachedMagmaCrust.hpp"
#include "surface-relief/fn/EvaluateGeologicalSurfaceOptics.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareChartRegionImpactCraters.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "surface-relief/fn/ReadSurfaceColumnProperties.hpp"
#include "surface-relief/fn/ResolveHydrosphereWetBasin.hpp"
#include "surface-relief/fn/SampleAuthoritativeSurfaceElevation.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <Jolt/Jolt.h>
#include <Jolt/Physics/Collision/CollideShape.h>
#include <Jolt/Physics/Collision/CollisionCollectorImpl.h>
#include <Jolt/Physics/Collision/CollisionDispatch.h>
#include <Jolt/Physics/Collision/Shape/MeshShape.h>
#include <Jolt/Physics/Collision/Shape/SphereShape.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <memory>
#include <numbers>
#include <stop_token>
#include <vector>

namespace derivean::engine::test {
namespace {

bool checkImpactCraterSamplerParityAndReconciliation(const planetRun::Snapshot& baseSnapshot) {
    if (!baseSnapshot.sample || !baseSnapshot.sample->columns) {
        std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: missing columns on base snapshot\n");
        return false;
    }

    // Clone snapshot with a 60 km sub-resolution solid macro crater at cell 0 so all three authoritative elevation
    // samplers (samplePlanetarySurfaceWithHint, UnifiedAuthoritativeElevationSampler, sampleAuthoritativeSurfaceDatum)
    // must observe the exact same crater bowl and rim relief (< 1e-6 m drift).
    auto modifiedColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*baseSnapshot.sample->columns);
    modifiedColumns->revision += 1U;
    const auto& grid = *modifiedColumns->grid;
    const core::Vector3Double craterCenter = grid.cellDirections[0U];
    const double gravity = modifiedColumns->parameters.surfaceGravityMetersPerSecondSquared;
    const double radiusMeters = modifiedColumns->parameters.referenceRadiusMeters;
    const auto dimensions = simulation::crustalImpacts::computeVolumeConservingCraterDimensions(60'000.0, gravity);
    if (!modifiedColumns->impactCraters.macroCraters.append(simulation::crustalImpacts::ImpactCraterRecord{
            .centerDirectionX = static_cast<float>(craterCenter.coordinateX),
            .centerDirectionY = static_cast<float>(craterCenter.coordinateY),
            .centerDirectionZ = static_cast<float>(craterCenter.coordinateZ),
            .rimRadiusMeters = static_cast<float>(dimensions.rimRadiusMeters),
            .excavationDepthMeters = static_cast<float>(dimensions.excavationDepthMeters),
            .rimHeightMeters = static_cast<float>(dimensions.rimHeightMeters),
            .centralUpliftHeightMeters = static_cast<float>(dimensions.centralUpliftHeightMeters),
            .burialFillMeters = 0.0F,
            .degradationFraction = 0.0F,
            .complexityBlend = static_cast<float>(dimensions.complexityBlend),
            .impactAngleRadians = static_cast<float>(0.35 * std::numbers::pi),
            .impactAzimuthRadians = 0.0F,
            .hostCellIndex = 0U,
        })) {
        return false;
    }
    modifiedColumns->impactCraters.referenceGravityMetersPerSecondSquared = gravity;
    modifiedColumns->impactCraters.elapsedBombardmentSeconds = 1.0e14;
    modifiedColumns->impactCraters.elapsedBombardmentWholeSeconds = 100'000'000'000'000LL;

    auto modifiedSample = std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
    modifiedSample->columns = modifiedColumns;
    planetRun::Snapshot craterSnapshot = baseSnapshot;
    craterSnapshot.sample = modifiedSample;

    const auto craterRelief = surfaceExplorer::prepareSurfaceRelief(craterSnapshot);
    if (!craterRelief || !craterRelief->planetaryCells || !craterRelief->planetaryCells->hasImpactCraters) {
        std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: crater relief failed to activate impact craters\n");
        return false;
    }

    const auto unifiedSampler = surfaceExplorer::UnifiedAuthoritativeElevationSampler::create(craterSnapshot);
    const core::Vector3Double rimDirection = core::normalizeVector(core::addVectors(
        craterCenter, core::scaleVector(grid.cellEastTangents[0U], dimensions.rimRadiusMeters / radiusMeters)));

    const auto verifyPointParity = [&](const char* label, const core::Vector3Double& direction,
                                       bool expectNegativeBowl) -> bool {
        const glm::dvec3 directionGlm{direction.coordinateX, direction.coordinateY, direction.coordinateZ};
        std::uint32_t hintPlanetary = surfaceExplorer::invalidDelaunayTriangleHint;
        double planetaryElevation = 0.0;
        static_cast<void>(surfaceExplorer::samplePlanetarySurfaceWithHint(*craterRelief->planetaryCells, directionGlm,
                                                                          hintPlanetary, &planetaryElevation));
        std::uint32_t hintUnified = surfaceExplorer::invalidDelaunayTriangleHint;
        const double unifiedElevation = unifiedSampler.sampleElevationMeters(directionGlm, hintUnified);
        const auto datum = surfaceExplorer::sampleAuthoritativeSurfaceDatum(craterSnapshot, direction);

        const double baseElevation =
            surfaceExplorer::sampleAuthoritativeSurfaceDatum(baseSnapshot, direction).elevationMeters;
        const double delta = datum.elevationMeters - baseElevation;
        if (expectNegativeBowl ? !(delta < -100.0) : !(delta > 50.0)) {
            std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: %s expected crater relief, got delta=%.3f m\n",
                         label, delta);
            return false;
        }
        if (std::abs(planetaryElevation - unifiedElevation) > 1.0e-6 ||
            std::abs(planetaryElevation - datum.elevationMeters) > 1.0e-6) {
            std::fprintf(
                stderr, "[FAIL] UnifiedSurfaceReliefTests: %s elevation drift planetary=%.6f unified=%.6f datum=%.6f\n",
                label, planetaryElevation, unifiedElevation, datum.elevationMeters);
            return false;
        }
        const core::Vector3Double contactPoint =
            core::scaleVector(direction, datum.surfaceRadiusMeters * (1.0 - 1.0e-12));
        const auto reading = planetView::inspectPosition(craterSnapshot, contactPoint);
        if (!reading.occupied || std::abs(reading.surfaceRadiusMeters - datum.surfaceRadiusMeters) > 1.0e-6 ||
            reading.depthBelowSurfaceMeters > 1.0e-3) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: %s inspectPosition mismatch occupied=%d depth=%.6f m\n",
                         label, static_cast<int>(reading.occupied), reading.depthBelowSurfaceMeters);
            return false;
        }
        const core::Vector3Double aboveSurfacePoint = core::scaleVector(direction, datum.surfaceRadiusMeters + 5.0);
        if (planetView::inspectPosition(craterSnapshot, aboveSurfacePoint).occupied) {
            std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: %s point +5 m above surface marked occupied\n",
                         label);
            return false;
        }
        return true;
    };

    if (!verifyPointParity("crater center", craterCenter, true) ||
        !verifyPointParity("crater rim", rimDirection, false)) {
        return false;
    }

    // Verify proximal ejecta ray/aftermath point maintains exact 3-sampler elevation parity and visible albedo
    // contrast.
    const core::Vector3Double proximalEjectaDirection = core::normalizeVector(core::addVectors(
        craterCenter,
        core::addVectors(
            core::scaleVector(grid.cellEastTangents[0U], (1.15 * dimensions.rimRadiusMeters) / radiusMeters),
            core::scaleVector(grid.cellNorthTangents[0U], (0.65 * dimensions.rimRadiusMeters) / radiusMeters))));
    if (!verifyPointParity("crater proximal ejecta", proximalEjectaDirection, false)) {
        return false;
    }
    std::uint32_t ejectaHint = surfaceExplorer::invalidDelaunayTriangleHint;
    glm::vec3 ejectaAlbedo{0.0f};
    static_cast<void>(unifiedSampler.sampleElevationMeters(glm::dvec3{proximalEjectaDirection.coordinateX,
                                                                      proximalEjectaDirection.coordinateY,
                                                                      proximalEjectaDirection.coordinateZ},
                                                           ejectaHint, nullptr, &ejectaAlbedo));
    const auto baseUnifiedSampler = surfaceExplorer::UnifiedAuthoritativeElevationSampler::create(baseSnapshot);
    std::uint32_t baseEjectaHint = surfaceExplorer::invalidDelaunayTriangleHint;
    glm::vec3 baseEjectaAlbedo{0.0f};
    static_cast<void>(baseUnifiedSampler.sampleElevationMeters(glm::dvec3{proximalEjectaDirection.coordinateX,
                                                                          proximalEjectaDirection.coordinateY,
                                                                          proximalEjectaDirection.coordinateZ},
                                                               baseEjectaHint, nullptr, &baseEjectaAlbedo));
    if (glm::length(ejectaAlbedo - baseEjectaAlbedo) <= 0.01f) {
        std::fprintf(
            stderr,
            "[FAIL] UnifiedSurfaceReliefTests: expected visible fresh ejecta albedo contrast on crater apron\n");
        return false;
    }

    // Verify live Day-Time crater overlay matches committed planetary crater overlay across BOTH single and overlapping
    // craters (elevation & matte RGB albedo) AND stays optically continuous across u = 0.96 at scale = 0.15.
    auto overlappingCrater = modifiedColumns->impactCraters.macroCraters[0U];
    const auto secondCenter = core::normalizeVector(
        core::addVectors(craterCenter, core::scaleVector(grid.cellEastTangents[0U], 120.0 / radiusMeters)));
    overlappingCrater.centerDirectionX = static_cast<float>(secondCenter.coordinateX);
    overlappingCrater.centerDirectionY = static_cast<float>(secondCenter.coordinateY);
    overlappingCrater.centerDirectionZ = static_cast<float>(secondCenter.coordinateZ);
    overlappingCrater.morphologySeed = simulation::crustalImpacts::computeImmutableBirthMorphologySeed(
        secondCenter, overlappingCrater.rimRadiusMeters, overlappingCrater.impactAngleRadians, 1.35);
    auto overlapColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*modifiedColumns);
    const bool appendedOverlap = overlapColumns->impactCraters.macroCraters.append(overlappingCrater).has_value();
    static_cast<void>(appendedOverlap);
    overlapColumns->revision += 1U;
    auto overlapSample = std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
    overlapSample->columns = overlapColumns;
    planetRun::Snapshot overlapSnapshot = baseSnapshot;
    overlapSnapshot.sample = overlapSample;
    const auto overlapSampler = surfaceExplorer::UnifiedAuthoritativeElevationSampler::create(overlapSnapshot);
    std::uint32_t overlapHint = surfaceExplorer::invalidDelaunayTriangleHint;
    glm::vec3 planetaryOverlapAlbedo{0.0f};
    const double planetaryOverlapElevation = overlapSampler.sampleElevationMeters(
        glm::dvec3{proximalEjectaDirection.coordinateX, proximalEjectaDirection.coordinateY,
                   proximalEjectaDirection.coordinateZ},
        overlapHint, nullptr, &planetaryOverlapAlbedo);

    surfaceBolides::LiveBolideCraterLedger liveOpticalLedger{};
    liveOpticalLedger.currentTimestamp = surfaceBolides::ExactBolideTimestamp{1000LL, 0.0};
    for (const auto& macroCrater : overlapColumns->impactCraters.macroCraters) {
        surfaceBolides::PersistentBolideCraterEdit liveOpticalEdit{};
        liveOpticalEdit.crater = macroCrater;
        liveOpticalEdit.preparedGeometry =
            simulation::crustalImpacts::prepareObliqueCraterGeometry(liveOpticalEdit.crater);
        liveOpticalEdit.planetRadiusMeters = radiusMeters;
        liveOpticalEdit.surfaceGravityMetersPerSecondSquared = gravity;
        liveOpticalEdit.outerBoundingRadiusMeters = liveOpticalEdit.preparedGeometry.outerBoundingRadiusMeters;
        liveOpticalEdit.minimumNormalDot = -1.0;
        liveOpticalEdit.impactTimestamp = surfaceBolides::ExactBolideTimestamp{0LL, 0.0};
        liveOpticalEdit.excavationDurationSeconds = 1.0;
        liveOpticalEdit.analyticalEjectaVolumeScale = 1.0;
        const bool appendedLiveOptical = liveOpticalLedger.craters.append(liveOpticalEdit).has_value();
        static_cast<void>(appendedLiveOptical);
    }

    double liveElevationMeters = 0.0;
    float liveTemperatureKelvin = 290.0f;
    glm::vec3 liveAlbedo = baseEjectaAlbedo;
    static_cast<void>(surfaceBolides::applyLiveBolideCraterLedgerOverlay(
        liveOpticalLedger,
        glm::dvec3{proximalEjectaDirection.coordinateX, proximalEjectaDirection.coordinateY,
                   proximalEjectaDirection.coordinateZ},
        liveElevationMeters, liveTemperatureKelvin, liveAlbedo, false));
    const double baseEjectaElevation =
        surfaceExplorer::sampleAuthoritativeSurfaceDatum(baseSnapshot, proximalEjectaDirection).elevationMeters;
    const double planetaryOverlapDelta = planetaryOverlapElevation - baseEjectaElevation;
    if (std::abs(liveElevationMeters - planetaryOverlapDelta) > 1.0e-6 ||
        glm::length(liveAlbedo - planetaryOverlapAlbedo) > 1.0e-5f) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: overlapping live vs planetary crater handoff mismatch "
                     "(liveElev=%.6f planetaryElev=%.6f albedoDiff=%.6f)\n",
                     liveElevationMeters, planetaryOverlapDelta, glm::length(liveAlbedo - planetaryOverlapAlbedo));
        return false;
    }

    // Codex P2 #4: verify mixed (1 committed planetary crater + 1 overlapping live bolide crater) matches
    // (2 committed planetary craters) identically in elevation & matte RGB albedo across both unified sampler and
    // solid-crust SurfaceRelief (tested at craterCenter and proximalEjectaDirection).
    auto solidOneCraterColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*modifiedColumns);
    std::fill(solidOneCraterColumns->crustTemperatureKelvin.begin(),
              solidOneCraterColumns->crustTemperatureKelvin.end(), 280.0);
    std::fill(solidOneCraterColumns->surfaceLiquidFraction.begin(), solidOneCraterColumns->surfaceLiquidFraction.end(),
              0.0);
    solidOneCraterColumns->revision += 1U;
    auto solidOneSample = std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
    solidOneSample->columns = solidOneCraterColumns;
    planetRun::Snapshot solidOneSnapshot = baseSnapshot;
    solidOneSnapshot.sample = solidOneSample;

    auto solidTwoCraterColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*solidOneCraterColumns);
    const bool appendedSolidTwo =
        solidTwoCraterColumns->impactCraters.macroCraters.append(overlappingCrater).has_value();
    static_cast<void>(appendedSolidTwo);
    solidTwoCraterColumns->revision += 1U;
    auto solidTwoSample = std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
    solidTwoSample->columns = solidTwoCraterColumns;
    planetRun::Snapshot solidTwoSnapshot = baseSnapshot;
    solidTwoSnapshot.sample = solidTwoSample;

    auto singleLiveLedger = std::make_shared<surfaceBolides::LiveBolideCraterLedger>();
    singleLiveLedger->currentTimestamp = surfaceBolides::ExactBolideTimestamp{1000LL, 0.0};
    const bool appendedSingleLive = singleLiveLedger->craters.append(liveOpticalLedger.craters[1U]).has_value();
    static_cast<void>(appendedSingleLive);
    const auto solidBothSampler = surfaceExplorer::UnifiedAuthoritativeElevationSampler::create(solidTwoSnapshot);
    auto solidMixedSampler = surfaceExplorer::UnifiedAuthoritativeElevationSampler::create(solidOneSnapshot);
    solidMixedSampler.liveBolideCraters = singleLiveLedger;
    const auto solidOneRelief = surfaceExplorer::prepareSurfaceRelief(solidOneSnapshot);
    const auto mixedRelief = surfaceExplorer::attachLiveBolideCraterLedger(solidOneRelief, singleLiveLedger);
    const auto bothPlanetaryRelief = surfaceExplorer::prepareSurfaceRelief(solidTwoSnapshot);
    for (const auto& probeDirection : {craterCenter, proximalEjectaDirection}) {
        const glm::dvec3 probeDirectionVector{probeDirection.coordinateX, probeDirection.coordinateY,
                                              probeDirection.coordinateZ};
        std::uint32_t hintBoth = surfaceExplorer::invalidDelaunayTriangleHint;
        std::uint32_t hintMixed = surfaceExplorer::invalidDelaunayTriangleHint;
        glm::vec3 bothAlbedo{0.0f};
        glm::vec3 mixedAlbedo{0.0f};
        const double bothElevation =
            solidBothSampler.sampleElevationMeters(probeDirectionVector, hintBoth, nullptr, &bothAlbedo);
        const double mixedElevation =
            solidMixedSampler.sampleElevationMeters(probeDirectionVector, hintMixed, nullptr, &mixedAlbedo);

        std::uint32_t reliefHintBoth = surfaceExplorer::invalidDelaunayTriangleHint;
        std::uint32_t reliefHintMixed = surfaceExplorer::invalidDelaunayTriangleHint;
        double reliefBothElevationMeters = 0.0;
        double reliefMixedElevationMeters = 0.0;
        const auto reliefBothSample = surfaceExplorer::sampleSurfaceReliefWithHint(
            *bothPlanetaryRelief, probeDirectionVector, reliefHintBoth, &reliefBothElevationMeters);
        const auto reliefMixedSample = surfaceExplorer::sampleSurfaceReliefWithHint(
            *mixedRelief, probeDirectionVector, reliefHintMixed, &reliefMixedElevationMeters);
        if (std::abs(mixedElevation - bothElevation) > 1.0e-6 || glm::length(mixedAlbedo - bothAlbedo) > 1.0e-5f ||
            std::abs(reliefMixedElevationMeters - reliefBothElevationMeters) > 1.0e-6 ||
            glm::length(reliefMixedSample.matteAlbedoRgb - reliefBothSample.matteAlbedoRgb) > 1.0e-5f) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: mixed (1 planetary + 1 live) vs (2 planetary) handoff "
                         "mismatch (elevDiff=%.6f albedoDiff=%.6f reliefAlbedoDiff=%.6f)\n",
                         std::abs(mixedElevation - bothElevation), glm::length(mixedAlbedo - bothAlbedo),
                         glm::length(reliefMixedSample.matteAlbedoRgb - reliefBothSample.matteAlbedoRgb));
            return false;
        }
    }

    // Codex P2 #3: verify zero matte RGB seam across the 64 m boundary of a local surface-flow patch when a
    // committed planetary crater overlaps an active live bolide crater.
    auto boundaryFlowPatch = std::make_shared<surfaceExplorer::LocalSurfaceFlowSnapshot>();
    boundaryFlowPatch->centerDirectionUnit =
        glm::dvec3{craterCenter.coordinateX, craterCenter.coordinateY, craterCenter.coordinateZ};
    boundaryFlowPatch->eastAxisUnit = glm::dvec3{
        grid.cellEastTangents[0U].coordinateX,
        grid.cellEastTangents[0U].coordinateY,
        grid.cellEastTangents[0U].coordinateZ,
    };
    boundaryFlowPatch->southAxisUnit = glm::dvec3{
        -grid.cellNorthTangents[0U].coordinateX,
        -grid.cellNorthTangents[0U].coordinateY,
        -grid.cellNorthTangents[0U].coordinateZ,
    };
    boundaryFlowPatch->planetRadiusMeters = radiusMeters;
    boundaryFlowPatch->minimumNormalDot = 0.0;
    boundaryFlowPatch->gridSideCells = 16U;
    boundaryFlowPatch->cellSpacingMeters = 8.0;
    boundaryFlowPatch->halfExtentMeters = 64.0;
    boundaryFlowPatch->edgeBlendMarginMeters = 8.0;
    boundaryFlowPatch->ambientOnly = false;
    boundaryFlowPatch->ambientSkinTemperatureKelvin = 280.0;
    boundaryFlowPatch->ambientSkinSolidusKelvin = 1280.0;
    boundaryFlowPatch->ambientSkinLiquidusKelvin = 1480.0;
    const std::size_t flowCellCount =
        static_cast<std::size_t>(boundaryFlowPatch->gridSideCells) * boundaryFlowPatch->gridSideCells;
    boundaryFlowPatch->surfaceElevationMeters.assign(flowCellCount, 0.0);
    boundaryFlowPatch->mobileDepthMeters.assign(flowCellCount, 0.0f);
    boundaryFlowPatch->temperatureKelvin.assign(flowCellCount, 280.0f);
    boundaryFlowPatch->bulkTemperatureKelvin.assign(flowCellCount, 280.0f);
    boundaryFlowPatch->liquidMassFraction.assign(flowCellCount, 0.0f);
    boundaryFlowPatch->matteAlbedoRgb.assign(flowCellCount, glm::vec3{0.08f, 0.075f, 0.07f});
    auto flowBoundaryRelief = std::make_shared<surfaceExplorer::SurfaceRelief>(*mixedRelief);
    flowBoundaryRelief->localFlow = boundaryFlowPatch;

    const auto insideFlowDirection = core::normalizeVector(
        core::addVectors(craterCenter, core::scaleVector(grid.cellEastTangents[0U], 63.9999 / radiusMeters)));
    const auto outsideFlowDirection = core::normalizeVector(
        core::addVectors(craterCenter, core::scaleVector(grid.cellEastTangents[0U], 64.0001 / radiusMeters)));
    std::uint32_t insideHint = surfaceExplorer::invalidDelaunayTriangleHint;
    std::uint32_t outsideHint = surfaceExplorer::invalidDelaunayTriangleHint;
    const auto insideFlowSample = surfaceExplorer::sampleSurfaceReliefWithHint(
        *flowBoundaryRelief,
        glm::dvec3{insideFlowDirection.coordinateX, insideFlowDirection.coordinateY, insideFlowDirection.coordinateZ},
        insideHint);
    const auto outsideFlowSample = surfaceExplorer::sampleSurfaceReliefWithHint(
        *flowBoundaryRelief,
        glm::dvec3{outsideFlowDirection.coordinateX, outsideFlowDirection.coordinateY,
                   outsideFlowDirection.coordinateZ},
        outsideHint);
    if (glm::length(insideFlowSample.matteAlbedoRgb - outsideFlowSample.matteAlbedoRgb) > 1.0e-3f) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: local-flow boundary optical seam with overlapping planetary "
                     "and live craters (albedoDiff=%.6f)\n",
                     glm::length(insideFlowSample.matteAlbedoRgb - outsideFlowSample.matteAlbedoRgb));
        return false;
    }

    // Local R5 P2-1: verify zero matte RGB seam across the 64 m boundary of a MOLTEN local surface-flow patch when
    // planetary crater ejecta overlaps an active live bolide crater (outer crust weight + albedo carried smoothly).
    auto moltenFlowPatch = std::make_shared<surfaceExplorer::LocalSurfaceFlowSnapshot>(*boundaryFlowPatch);
    moltenFlowPatch->ambientSkinTemperatureKelvin = 1550.0;
    moltenFlowPatch->mobileDepthMeters.assign(flowCellCount, 0.5f);
    moltenFlowPatch->temperatureKelvin.assign(flowCellCount, 1550.0f);
    moltenFlowPatch->bulkTemperatureKelvin.assign(flowCellCount, 1550.0f);
    moltenFlowPatch->liquidMassFraction.assign(flowCellCount, 0.7f);
    auto moltenPlanetaryColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*solidOneCraterColumns);
    std::fill(moltenPlanetaryColumns->surfaceTemperatureKelvin.begin(),
              moltenPlanetaryColumns->surfaceTemperatureKelvin.end(), 1550.0);
    std::fill(moltenPlanetaryColumns->surfaceLiquidFraction.begin(),
              moltenPlanetaryColumns->surfaceLiquidFraction.end(), 0.7);
    moltenPlanetaryColumns->revision += 1U;
    auto moltenPlanetarySample =
        std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
    moltenPlanetarySample->columns = moltenPlanetaryColumns;
    planetRun::Snapshot moltenPlanetarySnapshot = baseSnapshot;
    moltenPlanetarySnapshot.sample = moltenPlanetarySample;
    const auto moltenBaseRelief = surfaceExplorer::prepareSurfaceRelief(moltenPlanetarySnapshot);
    const auto moltenAttachedRelief = surfaceExplorer::attachLiveBolideCraterLedger(moltenBaseRelief, singleLiveLedger);
    auto moltenBoundaryRelief = std::make_shared<surfaceExplorer::SurfaceRelief>(*moltenAttachedRelief);
    moltenBoundaryRelief->localFlow = moltenFlowPatch;
    std::uint32_t moltenInsideHint = surfaceExplorer::invalidDelaunayTriangleHint;
    std::uint32_t moltenOutsideHint = surfaceExplorer::invalidDelaunayTriangleHint;
    const auto moltenInsideSample = surfaceExplorer::sampleSurfaceReliefWithHint(
        *moltenBoundaryRelief,
        glm::dvec3{insideFlowDirection.coordinateX, insideFlowDirection.coordinateY, insideFlowDirection.coordinateZ},
        moltenInsideHint);
    const auto moltenOutsideSample = surfaceExplorer::sampleSurfaceReliefWithHint(
        *moltenBoundaryRelief,
        glm::dvec3{outsideFlowDirection.coordinateX, outsideFlowDirection.coordinateY,
                   outsideFlowDirection.coordinateZ},
        moltenOutsideHint);
    if (glm::length(moltenInsideSample.matteAlbedoRgb - moltenOutsideSample.matteAlbedoRgb) > 1.0e-3f) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: molten local-flow boundary optical seam with overlapping "
                     "planetary and live craters (albedoDiff=%.6f)\n",
                     glm::length(moltenInsideSample.matteAlbedoRgb - moltenOutsideSample.matteAlbedoRgb));
        return false;
    }

    // Codex P2 #4: verify a flooded crater floor emits zero exposed optical darkening (preserves base matte albedo).
    auto floodedSolidColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*solidOneCraterColumns);
    floodedSolidColumns->impactCraters.macroCraters[0U].burialFillMeters = 100.0F;
    floodedSolidColumns->revision += 1U;
    auto floodedSolidSample =
        std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
    floodedSolidSample->columns = floodedSolidColumns;
    planetRun::Snapshot floodedSolidSnapshot = baseSnapshot;
    floodedSolidSnapshot.sample = floodedSolidSample;
    auto uncrateredSolidColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*solidOneCraterColumns);
    uncrateredSolidColumns->impactCraters.macroCraters.clear();
    uncrateredSolidColumns->revision += 1U;
    auto uncrateredSolidSample =
        std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
    uncrateredSolidSample->columns = uncrateredSolidColumns;
    planetRun::Snapshot uncrateredSolidSnapshot = baseSnapshot;
    uncrateredSolidSnapshot.sample = uncrateredSolidSample;
    const auto floodedSolidSampler =
        surfaceExplorer::UnifiedAuthoritativeElevationSampler::create(floodedSolidSnapshot);
    const auto uncrateredSolidSampler =
        surfaceExplorer::UnifiedAuthoritativeElevationSampler::create(uncrateredSolidSnapshot);
    const auto floodedFloorProbe = core::normalizeVector(
        core::addVectors(craterCenter, core::scaleVector(grid.cellEastTangents[0U], 9000.0 / radiusMeters)));
    const glm::dvec3 floodedFloorVector{floodedFloorProbe.coordinateX, floodedFloorProbe.coordinateY,
                                        floodedFloorProbe.coordinateZ};
    std::uint32_t floodedHint = surfaceExplorer::invalidDelaunayTriangleHint;
    std::uint32_t uncrateredHint = surfaceExplorer::invalidDelaunayTriangleHint;
    glm::vec3 floodedFloorAlbedo{0.0f};
    glm::vec3 uncrateredFloorAlbedo{0.0f};
    static_cast<void>(
        floodedSolidSampler.sampleElevationMeters(floodedFloorVector, floodedHint, nullptr, &floodedFloorAlbedo));
    static_cast<void>(uncrateredSolidSampler.sampleElevationMeters(floodedFloorVector, uncrateredHint, nullptr,
                                                                   &uncrateredFloorAlbedo));
    if (glm::length(floodedFloorAlbedo - uncrateredFloorAlbedo) > 1.0e-4f) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: flooded crater lake retained optical darkening (diff=%.6f)\n",
                     glm::length(floodedFloorAlbedo - uncrateredFloorAlbedo));
        return false;
    }

    // Verify scale = 0.15 live bolide ejecta matte albedo is continuous across u = 0.96 (no rim optical cliff).
    surfaceBolides::LiveBolideCraterLedger scaledLedger{};
    scaledLedger.currentTimestamp = surfaceBolides::ExactBolideTimestamp{1000LL, 0.0};
    surfaceBolides::PersistentBolideCraterEdit scaledEdit = liveOpticalLedger.craters[0U];
    scaledEdit.analyticalEjectaVolumeScale = 0.15;
    const bool appendedScaled = scaledLedger.craters.append(scaledEdit).has_value();
    static_cast<void>(appendedScaled);
    const double scaledRimMeters = scaledEdit.preparedGeometry.rimRadiusMeters;
    glm::vec3 previousScaledAlbedo{0.0f};
    float maximumScaledAlbedoStep = 0.0f;
    for (int stepIndex = 0; stepIndex <= 20; ++stepIndex) {
        const double radiusFraction = 0.95 + 0.001 * static_cast<double>(stepIndex);
        const auto probeDirection = core::normalizeVector(
            core::addVectors(craterCenter, core::scaleVector(grid.cellEastTangents[0U],
                                                             (radiusFraction * scaledRimMeters) / radiusMeters)));
        double probeElevation = 0.0;
        float probeTemperature = 290.0f;
        glm::vec3 probeAlbedo{0.12f, 0.12f, 0.12f};
        static_cast<void>(surfaceBolides::applyLiveBolideCraterLedgerOverlay(
            scaledLedger,
            glm::dvec3{probeDirection.coordinateX, probeDirection.coordinateY, probeDirection.coordinateZ},
            probeElevation, probeTemperature, probeAlbedo, false));
        if (stepIndex > 0) {
            maximumScaledAlbedoStep =
                std::max(maximumScaledAlbedoStep, glm::length(probeAlbedo - previousScaledAlbedo));
        }
        previousScaledAlbedo = probeAlbedo;
    }
    if (maximumScaledAlbedoStep > 0.01f) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: live scale=0.15 rim optical discontinuity (step=%.6f)\n",
                     maximumScaledAlbedoStep);
        return false;
    }

    // Verify surfaceIronMassKilograms constituent-volume bulk density, thickness, & bulk-crust phase parity across
    // surface relief, authoritative flow column reader/interpolator, planet diagnostics, and planet view inspection.
    modifiedColumns->surfaceIronMassKilograms[1U] =
        0.25 * (modifiedColumns->basaltMassKilograms[1U] + modifiedColumns->felsicMassKilograms[1U]);
    modifiedColumns->surfaceLiquidFraction[1U] = 0.50;
    const auto bulk1 = simulation::planetColumns::computeColumnCrustBulkProperties(*modifiedColumns, 1U);
    const auto crustPhase1 =
        simulation::planetColumns::computeCrustPhaseProperties(bulk1.felsicMassFraction, bulk1.ironMassFraction);
    const double expectedCell1TemperatureKelvin =
        crustPhase1.solidusTemperatureKelvin +
        0.50 * (crustPhase1.liquidusTemperatureKelvin - crustPhase1.solidusTemperatureKelvin);
    modifiedColumns->crustTemperatureKelvin[1U] = expectedCell1TemperatureKelvin;
    modifiedColumns->crustInternalEnergyJoules[1U] =
        bulk1.totalMassKilograms *
        simulation::planetColumns::crustSpecificEnthalpyWithProperties(expectedCell1TemperatureKelvin, crustPhase1);
    modifiedColumns->revision += 1U;
    const auto surfaceProperties1 = surfaceExplorer::readSurfaceColumnProperties(craterSnapshot, 1U);
    const auto flowColumn1 = surfaceFlowPatch::readAuthoritativeFlowColumnData(craterSnapshot, 1U);
    const auto interpolatedFlowColumn1 = surfaceFlowPatch::interpolateAuthoritativeFlowColumnData(
        {&flowColumn1, &flowColumn1, &flowColumn1}, {0.25, 0.50, 0.25});
    const auto updatedCraterRelief = surfaceExplorer::prepareSurfaceRelief(craterSnapshot);
    const auto planetInventory1 = planetDiagnostics::readPlanetInventory(craterSnapshot.columns());
    double expectedPlanetaryLiquidMass = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < modifiedColumns->columnCount(); ++cellIndex) {
        const double cellCrustMass = modifiedColumns->basaltMassKilograms[cellIndex] +
                                     modifiedColumns->felsicMassKilograms[cellIndex] +
                                     modifiedColumns->surfaceIronMassKilograms[cellIndex];
        expectedPlanetaryLiquidMass +=
            cellCrustMass * std::clamp(modifiedColumns->surfaceLiquidFraction[cellIndex], 0.0, 1.0);
        const double cellMantleMass = modifiedColumns->mantleMassKilograms[cellIndex];
        if (cellMantleMass > 0.0) {
            expectedPlanetaryLiquidMass +=
                cellMantleMass * simulation::planetColumns::invertMantleSpecificEnthalpy(
                                     modifiedColumns->mantleInternalEnergyJoules[cellIndex] / cellMantleMass)
                                     .liquidFraction;
        }
    }
    constexpr double expectedBulkLiquidFraction1 = 0.50;
    const double expectedBulkLiquidMass1 = bulk1.totalMassKilograms * expectedBulkLiquidFraction1;
    const double expectedCell1AvailableLiquidDepthMeters = bulk1.totalThicknessMeters * expectedBulkLiquidFraction1;
    const double expectedCell1MobileFluidDepthMeters = std::clamp(expectedCell1AvailableLiquidDepthMeters, 0.0, 200.0);
    const core::Vector3Double cell1Direction = grid.cellDirections[1U];
    const auto datum1 = surfaceExplorer::sampleAuthoritativeSurfaceDatum(craterSnapshot, cell1Direction);
    const double probeDepthInsideIronAugmentedCrust = bulk1.totalThicknessMeters - 50.0;
    const auto ironCrustReading = planetView::inspectPosition(
        craterSnapshot,
        core::scaleVector(cell1Direction, datum1.surfaceRadiusMeters - probeDepthInsideIronAugmentedCrust));
    const auto mobileLayerSample1 = surfaceFlowPatch::evaluateInitialMobileLayerSample(interpolatedFlowColumn1);
    const auto flowCellState1 = surfaceFlowPatch::buildInitialSurfaceFlowCellState(
        interpolatedFlowColumn1, interpolatedFlowColumn1.elevationMeters, mobileLayerSample1.mobileDepthMeters,
        mobileLayerSample1.temperatureKelvin, mobileLayerSample1.liquidMassFraction, 0.0);
    if (std::abs(surfaceProperties1.densityKilogramsPerCubicMeter - bulk1.bulkDensityKilogramsPerCubicMeter) > 1.0e-6 ||
        std::abs(surfaceProperties1.liquidFraction - expectedBulkLiquidFraction1) > 1.0e-9 || !flowColumn1.valid ||
        std::abs(flowColumn1.shellThicknessMeters - bulk1.totalThicknessMeters) > 1.0e-6 ||
        std::abs(flowColumn1.mixture.totalMassKilograms - bulk1.totalMassKilograms) > 1.0e-6 ||
        std::abs(flowColumn1.mixture.liquidMassKilograms - expectedBulkLiquidMass1) > 1.0e-6 ||
        std::abs(flowColumn1.mixture.densityKilogramsPerCubicMeter - bulk1.bulkDensityKilogramsPerCubicMeter) >
            1.0e-6 ||
        std::abs(flowColumn1.availableLiquidDepthMeters - expectedCell1AvailableLiquidDepthMeters) > 1.0e-6 ||
        std::abs(flowColumn1.liquidMassFraction - expectedBulkLiquidFraction1) > 1.0e-9 ||
        std::abs(interpolatedFlowColumn1.liquidMassFraction - expectedBulkLiquidFraction1) > 1.0e-9 ||
        std::abs(interpolatedFlowColumn1.availableLiquidDepthMeters - expectedCell1AvailableLiquidDepthMeters) >
            1.0e-6 ||
        std::abs(mobileLayerSample1.liquidMassFraction - expectedBulkLiquidFraction1) > 1.0e-9 ||
        !(mobileLayerSample1.mobileDepthMeters > 0.0) ||
        std::abs(flowCellState1.densityKilogramsPerCubicMeter - bulk1.bulkDensityKilogramsPerCubicMeter) > 1.0e-6 ||
        std::abs(flowCellState1.liquidMassFraction - expectedBulkLiquidFraction1) > 1.0e-9 || !updatedCraterRelief ||
        !updatedCraterRelief->planetaryCells ||
        std::abs(static_cast<double>(updatedCraterRelief->planetaryCells->cellLiquidMassFractions[1U]) -
                 expectedBulkLiquidFraction1) > 1.0e-5 ||
        std::abs(static_cast<double>(updatedCraterRelief->planetaryCells->cellMobileFluidDepthMeters[1U]) -
                 expectedCell1MobileFluidDepthMeters) > 1.0e-4 ||
        updatedCraterRelief->planetaryCells->cellHasNearbyMoltenFluid[1U] == 0U || !planetInventory1.thermodynamics ||
        std::abs(planetInventory1.thermodynamics->liquidMassKilograms - expectedPlanetaryLiquidMass) >
            1.0e-9 * std::max(expectedPlanetaryLiquidMass, 1.0) ||
        !ironCrustReading.occupied || ironCrustReading.layerIndex != 2U ||
        std::abs(ironCrustReading.densityKilogramsPerCubicMeter - bulk1.bulkDensityKilogramsPerCubicMeter) > 1.0e-6 ||
        std::abs(ironCrustReading.liquidMassFraction - expectedBulkLiquidFraction1) > 1.0e-9) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: surfaceIron constituent-volume/phase mismatch across relief, "
                     "flow, diagnostics, and view\n");
        return false;
    }

    // Verify half-open [begin, end) live macro-stream reconciliation: < retires, == retains, local edit preserved.
    auto liveLedger = std::make_shared<surfaceBolides::LiveBolideCraterLedger>();
    liveLedger->ledgerRevision = 1U;
    surfaceBolides::PersistentBolideCraterEdit committedMacroEdit{};
    committedMacroEdit.eventIdentifier = 1001U;
    committedMacroEdit.impactTimestamp = surfaceBolides::ExactBolideTimestamp{50'000'000'000'000LL, 0.0};
    committedMacroEdit.isMacroStreamEvent = true;
    surfaceBolides::PersistentBolideCraterEdit boundaryMacroEdit{};
    boundaryMacroEdit.eventIdentifier = 1003U;
    boundaryMacroEdit.impactTimestamp = surfaceBolides::ExactBolideTimestamp{100'000'000'000'000LL, 0.0};
    boundaryMacroEdit.isMacroStreamEvent = true;
    surfaceBolides::PersistentBolideCraterEdit localEdit{};
    localEdit.eventIdentifier = 1002U;
    localEdit.impactTimestamp = surfaceBolides::ExactBolideTimestamp{50'000'000'000'000LL, 0.0};
    localEdit.isMacroStreamEvent = false;
    const bool appendedReconcile = liveLedger->craters.append(committedMacroEdit).has_value() &&
                                   liveLedger->craters.append(boundaryMacroEdit).has_value() &&
                                   liveLedger->craters.append(localEdit).has_value();
    static_cast<void>(appendedReconcile);

    const auto reconciled = surfaceBolides::reconcileLiveBolideCraterLedgerWithCommittedBombardment(
        liveLedger,
        surfaceBolides::ExactBolideTimestamp{modifiedColumns->impactCraters.elapsedBombardmentWholeSeconds,
                                             modifiedColumns->impactCraters.elapsedBombardmentFractionalSeconds});
    if (!reconciled || reconciled->craters.size() != 2U || reconciled->craters[0U].eventIdentifier != 1003U ||
        reconciled->craters[1U].eventIdentifier != 1002U) {
        std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: half-open macro-stream crater reconciliation failed\n");
        return false;
    }
    // Verify append failure during reconciliation preserves the original valid ledger intact without losing local data.
    auto constrainedLedger = std::make_shared<surfaceBolides::LiveBolideCraterLedger>(*liveLedger);
    constrainedLedger->craters.setMaximumRecordCount(1U);
    const auto failedReconcile = surfaceBolides::reconcileLiveBolideCraterLedgerWithCommittedBombardment(
        constrainedLedger,
        surfaceBolides::ExactBolideTimestamp{modifiedColumns->impactCraters.elapsedBombardmentWholeSeconds,
                                             modifiedColumns->impactCraters.elapsedBombardmentFractionalSeconds});
    if (failedReconcile.get() != constrainedLedger.get() || failedReconcile->craters.size() != 3U) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: failed reconciliation did not preserve original ledger\n");
        return false;
    }

    // Verify canonical seed==0 parity and authoritative molten target sampling in Day-Time bolide forecast.
    const auto speciesCatalog =
        simulation::crustalImpacts::resolveBolideSpeciesCatalog(simulation::thermodynamics::defaultComponentLaws());
    const double escapeSpeed = std::sqrt(2.0 * gravity * radiusMeters);
    const auto seedZeroPlanetary = simulation::crustalImpacts::generateBolideImpactStream(0U, 0.0, 2.0e10, radiusMeters,
                                                                                          escapeSpeed, speciesCatalog);
    if (seedZeroPlanetary.empty()) {
        std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: expected seed-0 planetary bolide in [0, 2e10 s)\n");
        return false;
    }
    const double firstArrivalSeconds = seedZeroPlanetary.front().impactTimeSeconds;
    surfaceBolides::BolideForecastQuery seedZeroQuery{};
    seedZeroQuery.planetSeed = 0U;
    seedZeroQuery.startTimestamp =
        surfaceBolides::ExactBolideTimestamp{static_cast<std::int64_t>(std::floor(firstArrivalSeconds)) - 2LL, 0.0};
    seedZeroQuery.lookaheadDurationSeconds = 5.0;
    seedZeroQuery.maximumForecastCount = 8U;
    seedZeroQuery.planetRadiusMeters = radiusMeters;
    seedZeroQuery.surfaceGravityMetersPerSecondSquared = gravity;
    seedZeroQuery.escapeVelocityMetersPerSecond = escapeSpeed;
    seedZeroQuery.speciesCatalog = speciesCatalog;
    seedZeroQuery.sampleTargetAtDirection = [&](const core::Vector3Double& directionUnit) {
        const std::uint32_t cell = world::voronoiSphere::locateVoronoiCell(grid, directionUnit);
        return simulation::columnImpacts::sampleColumnImpactTargetProperties(*baseSnapshot.sample->columns, cell,
                                                                             escapeSpeed);
    };
    const auto seedZeroForecasts = surfaceBolides::forecastUpcomingBolideImpacts(seedZeroQuery);
    bool matchedSeedZeroMacroOnMoltenTarget = false;
    for (const auto& forecast : seedZeroForecasts) {
        if (forecast.isMacroStreamEvent && !forecast.hitsSolidCrust &&
            std::abs(forecast.impactTimeSeconds - firstArrivalSeconds) < 1.0e-3) {
            matchedSeedZeroMacroOnMoltenTarget = true;
            break;
        }
    }
    if (!matchedSeedZeroMacroOnMoltenTarget) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: seed-0 macro stream parity or molten target sampling failed\n");
        return false;
    }

    // Verify query-start-independent macro timestamp & eventIdentifier at ~100 Myr (bucket 4000), single activation,
    // single delivery across consecutive 0.125 s frames, shared response energy/volume parity, and exact sub-second
    // retirement without double excavation.
    constexpr std::int64_t bucket4000StartWhole = 4000LL * 25'000LL * simulation::chronology::secondsPerJulianYear;
    const auto bucket4000Events = simulation::crustalImpacts::generateBolideImpactStreamInExactWindow(
        42U, bucket4000StartWhole, 0.0, bucket4000StartWhole + 25'000LL * simulation::chronology::secondsPerJulianYear,
        0.0, radiusMeters, escapeSpeed, speciesCatalog);
    if (bucket4000Events.empty()) {
        std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: expected seed-42 macro event in bucket 4000\n");
        return false;
    }
    const auto& hundredMillionYearEvent = bucket4000Events.front();
    const surfaceBolides::ExactBolideTimestamp exactArrival{hundredMillionYearEvent.impactWholeSeconds,
                                                            hundredMillionYearEvent.impactFractionalSeconds};
    const auto exactSubSecondSlice = simulation::crustalImpacts::generateBolideImpactStreamInExactWindow(
        42U, exactArrival.wholeSeconds, exactArrival.fractionalSeconds,
        surfaceBolides::advanceBolideTimestamp(exactArrival, 0.125).wholeSeconds,
        surfaceBolides::advanceBolideTimestamp(exactArrival, 0.125).fractionalSeconds, radiusMeters, escapeSpeed,
        speciesCatalog);
    if (exactSubSecondSlice.size() != 1U ||
        exactSubSecondSlice.front().impactWholeSeconds != exactArrival.wholeSeconds) {
        std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: exact [T, T+0.125 s) window collapsed at 100 Myr\n");
        return false;
    }

    const auto findMacroForecastFrom = [&](const surfaceBolides::ExactBolideTimestamp& scanStart) {
        surfaceBolides::BolideForecastQuery query{};
        query.planetSeed = 42U;
        query.startTimestamp = scanStart;
        query.lookaheadDurationSeconds = 5.0;
        query.maximumForecastCount = 16U;
        query.planetRadiusMeters = radiusMeters;
        query.surfaceGravityMetersPerSecondSquared = gravity;
        query.escapeVelocityMetersPerSecond = escapeSpeed;
        query.speciesCatalog = speciesCatalog;
        query.filterByObserverRange = true;
        query.observerDirectionUnit = hundredMillionYearEvent.impactDirectionUnit;
        query.maximumObserverSurfaceRangeMeters = 250'000.0;
        for (const auto& forecast : surfaceBolides::forecastUpcomingBolideImpacts(query)) {
            if (forecast.isMacroStreamEvent) {
                return std::optional<surfaceBolides::UpcomingBolideForecast>{forecast};
            }
        }
        return std::optional<surfaceBolides::UpcomingBolideForecast>{};
    };
    const surfaceBolides::ExactBolideTimestamp scanStartA = surfaceBolides::advanceBolideTimestamp(exactArrival, -1.0);
    const surfaceBolides::ExactBolideTimestamp scanStartB =
        surfaceBolides::advanceBolideTimestamp(exactArrival, -0.875);
    const auto forecastA = findMacroForecastFrom(scanStartA);
    const auto forecastB = findMacroForecastFrom(scanStartB);
    if (!forecastA || !forecastB || forecastA->eventIdentifier != forecastB->eventIdentifier ||
        forecastA->impactTimestamp != exactArrival || forecastB->impactTimestamp != exactArrival) {
        std::fprintf(
            stderr, "[FAIL] UnifiedSurfaceReliefTests: 100 Myr macro event identity drifted across fractional scans\n");
        return false;
    }

    // Verify single-species silicate-only catalog never misclassifies live forecasted projectiles as metallic iron.
    const std::array<simulation::thermodynamics::ComponentLaw, 1U> singleSilicateLaws{
        simulation::thermodynamics::ComponentLaw{
            .equationOfState = simulation::thermodynamics::basaltEquationOfState,
        }};
    const auto singleSilicateCatalog = simulation::crustalImpacts::resolveBolideSpeciesCatalog(singleSilicateLaws);
    surfaceBolides::BolideForecastQuery singleSpeciesQuery{};
    singleSpeciesQuery.planetSeed = 42U;
    singleSpeciesQuery.startTimestamp = scanStartA;
    singleSpeciesQuery.lookaheadDurationSeconds = 5.0;
    singleSpeciesQuery.maximumForecastCount = 16U;
    singleSpeciesQuery.planetRadiusMeters = radiusMeters;
    singleSpeciesQuery.surfaceGravityMetersPerSecondSquared = gravity;
    singleSpeciesQuery.escapeVelocityMetersPerSecond = escapeSpeed;
    singleSpeciesQuery.speciesCatalog = singleSilicateCatalog;
    for (const auto& singleSpeciesForecast : surfaceBolides::forecastUpcomingBolideImpacts(singleSpeciesQuery)) {
        if (singleSpeciesForecast.isMetallicIron) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: single-species silicate forecast classified as metallic\n");
            return false;
        }
    }

    // Step LiveSurfaceBolideSystem in 0.125 s frames across [T - 1.0 s, T + 0.25 s] on solid crust: must activate once,
    // deliver once with exact computeBolideImpactResponse shock energy & accreted volume, and retire immediately upon
    // a fractional-second planetary commit inside the same integer second (zero double excavation).
    surfaceBolides::LiveSurfaceBolideSystem liveSystem{};
    surfaceBolides::synchronizeLiveSurfaceBolideSystem(liveSystem, baseSnapshot.runIdentity, modifiedColumns->revision,
                                                       42U, radiusMeters, gravity, escapeSpeed, scanStartA, {});
    simulation::crustalImpacts::LocalImpactTargetProperties solidTarget{};
    solidTarget.surfaceGravityMetersPerSecondSquared = gravity;
    solidTarget.escapeVelocityMetersPerSecond = escapeSpeed;
    solidTarget.planetRadiusMeters = radiusMeters;
    solidTarget.surfaceSkinTemperatureKelvin = 290.0;
    solidTarget.surfaceFluidMobilityFactor = 0.0;
    const auto expectedSharedResponse =
        simulation::crustalImpacts::computeBolideImpactResponse(hundredMillionYearEvent, solidTarget);
    const glm::dvec3 observerDirection{hundredMillionYearEvent.impactDirectionUnit.coordinateX,
                                       hundredMillionYearEvent.impactDirectionUnit.coordinateY,
                                       hundredMillionYearEvent.impactDirectionUnit.coordinateZ};
    std::size_t macroDeliveryCount = 0U;
    std::size_t maximumSimultaneousMacroIncoming = 0U;
    double deliveredShockThermalEnergyJoules = 0.0;
    double deliveredCraterEditShockEnergyJoules = 0.0;
    double deliveredAccretedVolumeCubicMeters = 0.0;
    surfaceBolides::ExactBolideTimestamp frameCursor = scanStartA;
    // Advance across [T - 1.0 s, T + 22.0 s] in 0.125 s frames so discrete ballistic ejecta actually land into
    // depositedVoxelPatches before fractional-second planetary reconciliation runs.
    for (int frameIndex = 0; frameIndex < 184; ++frameIndex) {
        frameCursor = surfaceBolides::advanceBolideTimestamp(frameCursor, 0.125);
        const auto stepOutcome = surfaceBolides::advanceLiveSurfaceBolideSystem(
            liveSystem, frameCursor, *craterRelief, solidTarget, speciesCatalog, observerDirection, 0.0,
            forecastA->eventIdentifier);
        std::size_t activeMacroCount = 0U;
        for (const auto& active : liveSystem.incomingBolides) {
            if (active.forecast.eventIdentifier == forecastA->eventIdentifier) {
                ++activeMacroCount;
            }
        }
        maximumSimultaneousMacroIncoming = std::max(maximumSimultaneousMacroIncoming, activeMacroCount);
        for (const auto& delivered : stepOutcome.newlyImpactedEvents) {
            if (delivered.forecast.eventIdentifier == forecastA->eventIdentifier) {
                ++macroDeliveryCount;
                deliveredShockThermalEnergyJoules = delivered.shockThermalEnergyJoules;
                deliveredCraterEditShockEnergyJoules =
                    delivered.craterEdit ? delivered.craterEdit->shockThermalEnergyJoules : 0.0;
                deliveredAccretedVolumeCubicMeters = delivered.forecast.predictedAccretedVolumeCubicMeters;
            }
        }
    }
    const std::size_t craterCountBeforeRetire = liveSystem.craterLedger ? liveSystem.craterLedger->craters.size() : 0U;
    const std::size_t depositedPatchCountBeforeRetire =
        liveSystem.craterLedger ? liveSystem.craterLedger->depositedVoxelPatches.size() : 0U;
    if (depositedPatchCountBeforeRetire == 0U || liveSystem.craterLedger->depositedVoxelPatches[0U].columns.empty()) {
        std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: expected landed macro ejecta patches by T+22 s\n");
        return false;
    }
    const auto& landedPatch = liveSystem.craterLedger->depositedVoxelPatches[0U];
    const auto& landedColumn = landedPatch.columns.front();
    const double landedOffsetEast = (static_cast<double>(landedColumn.cellX) + 0.5) * 0.25;
    const double landedOffsetSouth = (static_cast<double>(landedColumn.cellY) + 0.5) * 0.25;
    const glm::dvec3 landedVoxelDirection =
        glm::normalize(landedPatch.chartUpUnit * landedPatch.planetRadiusMeters +
                       landedPatch.chartEastUnit * landedOffsetEast + landedPatch.chartSouthUnit * landedOffsetSouth);

    // Verify grazing-angle (< 0.05 rad) buildPersistentBolideCraterEdit matches computeBolideImpactResponse exactly.
    simulation::crustalImpacts::PhysicalBolideImpactEvent grazingEvent = hundredMillionYearEvent;
    grazingEvent.impactAngleRadians = 0.028469; // 1.63 deg grazing strike (< 0.05 rad)
    const auto grazingResponse = simulation::crustalImpacts::computeBolideImpactResponse(grazingEvent, solidTarget);
    surfaceBolides::UpcomingBolideForecast grazingForecast = *forecastA;
    grazingForecast.impactAngleRadians = grazingEvent.impactAngleRadians;
    grazingForecast.kineticEnergyJoules = grazingEvent.kineticEnergyJoules;
    grazingForecast.predictedShockThermalEnergyJoules = grazingResponse.shockThermalEnergyJoules;
    const auto grazingCraterEdit =
        surfaceBolides::buildPersistentBolideCraterEdit(grazingForecast, radiusMeters, 290.0, speciesCatalog, gravity);
    if (std::abs(grazingCraterEdit.shockThermalEnergyJoules - grazingResponse.shockThermalEnergyJoules) >
        1.0e-9 * std::max(grazingResponse.shockThermalEnergyJoules, 1.0)) {
        std::fprintf(
            stderr,
            "[FAIL] UnifiedSurfaceReliefTests: grazing buildPersistentBolideCraterEdit shock energy diverged\n");
        return false;
    }

    // Verify Slice A2 Day-Time atmospheric airburst filtering: small stony bolides forecasted against a 1 bar
    // atmosphere airburst aloft without excavating a crater, triggering a magma-ocean splash, or spawning ejecta.
    {
        simulation::crustalImpacts::LocalImpactTargetProperties oneBarSolidTarget = solidTarget;
        oneBarSolidTarget.surfaceAtmosphericDensityKilogramsPerCubicMeter = 1.225;
        oneBarSolidTarget.atmosphericScaleHeightMeters = 8'400.0;

        surfaceBolides::BolideForecastQuery airburstQuery{};
        airburstQuery.planetSeed = 42U;
        airburstQuery.startTimestamp = surfaceBolides::ExactBolideTimestamp{30'000'000LL * 31'557'600LL, 0.0};
        airburstQuery.lookaheadDurationSeconds = 86'400.0;
        airburstQuery.maximumForecastCount = 16U;
        airburstQuery.planetRadiusMeters = radiusMeters;
        airburstQuery.surfaceGravityMetersPerSecondSquared = gravity;
        airburstQuery.escapeVelocityMetersPerSecond = escapeSpeed;
        airburstQuery.speciesCatalog = speciesCatalog;
        airburstQuery.defaultTargetProperties = oneBarSolidTarget;
        const auto atmosphericForecasts = surfaceBolides::forecastUpcomingBolideImpacts(airburstQuery);
        const surfaceBolides::UpcomingBolideForecast* airburstForecast = nullptr;
        for (const auto& candidate : atmosphericForecasts) {
            if (candidate.airburstOccurred && !candidate.isMacroStreamEvent) {
                airburstForecast = &candidate;
                break;
            }
        }
        if (airburstForecast == nullptr || !(airburstForecast->airburstAltitudeMeters > 1'000.0) ||
            airburstForecast->hitsSolidCrust || airburstForecast->predictedCrater.rimRadiusMeters != 0.0F ||
            airburstForecast->predictedMeltFraction != 0.0 ||
            std::abs(airburstForecast->predictedPeakShockFloorTemperatureKelvin -
                     oneBarSolidTarget.surfaceSkinTemperatureKelvin) > 1.0e-6) {
            std::fprintf(
                stderr,
                "[FAIL] UnifiedSurfaceReliefTests: Day-Time 1 bar stony airburst forecast invariants violated\n");
            return false;
        }

        surfaceBolides::LiveSurfaceBolideSystem airburstSystem{};
        const surfaceBolides::ExactBolideTimestamp airburstStart =
            surfaceBolides::advanceBolideTimestamp(airburstForecast->impactTimestamp, -0.5);
        surfaceBolides::synchronizeLiveSurfaceBolideSystem(airburstSystem, baseSnapshot.runIdentity,
                                                           modifiedColumns->revision, 42U, radiusMeters, gravity,
                                                           escapeSpeed, airburstStart, {});
        const glm::dvec3 airburstObserver{airburstForecast->impactDirectionUnit.coordinateX,
                                          airburstForecast->impactDirectionUnit.coordinateY,
                                          airburstForecast->impactDirectionUnit.coordinateZ};
        surfaceBolides::activateIncomingBolideForForecast(airburstSystem, *airburstForecast, *craterRelief, 1.0);
        const surfaceBolides::ExactBolideTimestamp airburstAfter =
            surfaceBolides::advanceBolideTimestamp(airburstForecast->impactTimestamp, 0.25);
        const double airburstInitialRadius =
            airburstSystem.incomingBolides.empty()
                ? 0.0
                : glm::length(airburstSystem.incomingBolides.front().impactGroundWorldPositionMeters);
        const auto airburstStep = surfaceBolides::advanceLiveSurfaceBolideSystem(
            airburstSystem, airburstAfter, *craterRelief, oneBarSolidTarget, speciesCatalog, airburstObserver, 0.0,
            airburstForecast->eventIdentifier);
        bool deliveredCleanAirburst = false;
        double deliveredAirburstRadius = 0.0;
        for (const auto& delivered : airburstStep.newlyImpactedEvents) {
            if (delivered.forecast.eventIdentifier == airburstForecast->eventIdentifier) {
                deliveredCleanAirburst = delivered.forecast.airburstOccurred && !delivered.hitMobileLiquidSurface &&
                                         delivered.shockThermalEnergyJoules == 0.0 && !delivered.craterEdit.has_value();
                deliveredAirburstRadius = glm::length(delivered.impactGroundWorldPositionMeters);
            }
        }
        const std::size_t airburstCraterCount =
            airburstSystem.craterLedger ? airburstSystem.craterLedger->craters.size() : 0U;
        if (!deliveredCleanAirburst || airburstCraterCount != 0U || !airburstSystem.ejectaVoxels.empty() ||
            !(airburstInitialRadius > radiusMeters + 0.5 * airburstForecast->airburstAltitudeMeters) ||
            !(deliveredAirburstRadius > radiusMeters + 0.5 * airburstForecast->airburstAltitudeMeters)) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: Day-Time airburst triggered crater/splash/ejecta or failed "
                         "to terminate aloft at airburstAltitudeMeters\n");
            return false;
        }

        // Verify Slice A2 Day-Time sub-hypervelocity braked solid fall (< 500 m/s, e.g. 0.5 m iron in 1 bar Earth)
        // AND decelerated Barringer cratering impact (50 m iron slowed from 15 km/s to ~8.9 km/s):
        // - Braked solid fall: zero crater, zero ballistic ejecta, ambient shock floor temperature, surface-KE seismic.
        // - Decelerated Barringer: seismic energy scales with post-entry surface KE (~35%), NOT pre-entry KE.
        const auto makeSolidFallEvent = [&](double diameterMeters, double speedMetersPerSecond) {
            simulation::crustalImpacts::PhysicalBolideImpactEvent event{};
            const double volume = (std::numbers::pi / 6.0) * diameterMeters * diameterMeters * diameterMeters;
            event.impactTimeSeconds = 100.0;
            event.impactDirectionUnit = {1.0, 0.0, 0.0};
            event.projectileDensityKilogramsPerCubicMeter = 7874.0;
            event.projectileMassKilograms = volume * 7874.0;
            event.projectileSpeciesKey = speciesCatalog.metallicIronSpeciesKey;
            event.impactSpeedMetersPerSecond = speedMetersPerSecond;
            event.impactAngleRadians = 0.25 * std::numbers::pi;
            event.kineticEnergyJoules =
                0.5 * event.projectileMassKilograms * speedMetersPerSecond * speedMetersPerSecond;
            return event;
        };

        const auto brakedIronEvent = makeSolidFallEvent(0.5, 17'000.0);
        const auto brakedResponse =
            simulation::crustalImpacts::computeBolideImpactResponse(brakedIronEvent, oneBarSolidTarget);
        const double brakedPeakKelvin = surfaceBolides::computePeakShockCraterFloorTemperatureKelvin(
            brakedIronEvent, brakedResponse, oneBarSolidTarget);
        surfaceBolides::UpcomingBolideForecast brakedForecast{};
        brakedForecast.eventIdentifier = 0xB8A4ED1001ULL;
        brakedForecast.impactTimestamp = surfaceBolides::ExactBolideTimestamp{10'000'000LL, 0.0};
        brakedForecast.impactTimeSeconds = brakedForecast.impactTimestamp.approximateTotalSeconds();
        brakedForecast.impactDirectionUnit = brakedIronEvent.impactDirectionUnit;
        brakedForecast.projectileDiameterMeters = brakedResponse.projectileDiameterMeters;
        brakedForecast.projectileMassKilograms = brakedIronEvent.projectileMassKilograms;
        brakedForecast.projectileDensityKilogramsPerCubicMeter =
            brakedIronEvent.projectileDensityKilogramsPerCubicMeter;
        brakedForecast.projectileSpeciesKey = brakedIronEvent.projectileSpeciesKey;
        brakedForecast.isMetallicIron = true;
        brakedForecast.impactSpeedMetersPerSecond = brakedIronEvent.impactSpeedMetersPerSecond;
        brakedForecast.surfaceImpactSpeedMetersPerSecond = brakedResponse.surfaceImpactSpeedMetersPerSecond;
        brakedForecast.impactAngleRadians = brakedIronEvent.impactAngleRadians;
        brakedForecast.kineticEnergyJoules = brakedIronEvent.kineticEnergyJoules;
        brakedForecast.surfaceDeliveredKineticEnergyJoules = brakedResponse.surfaceDeliveredKineticEnergyJoules;
        brakedForecast.predictedSeismicRadiatedEnergyJoules = brakedResponse.seismicRadiatedEnergyJoules;
        brakedForecast.predictedShockThermalEnergyJoules = brakedResponse.shockThermalEnergyJoules;
        brakedForecast.predictedPeakShockFloorTemperatureKelvin = brakedPeakKelvin;
        brakedForecast.hitsSolidCrust = brakedResponse.hitSolidCrust;
        brakedForecast.atmosphericEntryEvaluated = true;
        brakedForecast.airburstOccurred = brakedResponse.airburstOccurred;

        surfaceBolides::LiveSurfaceBolideSystem brakedSystem{};
        const surfaceBolides::ExactBolideTimestamp brakedStart =
            surfaceBolides::advanceBolideTimestamp(brakedForecast.impactTimestamp, -0.5);
        surfaceBolides::synchronizeLiveSurfaceBolideSystem(brakedSystem, baseSnapshot.runIdentity,
                                                           modifiedColumns->revision, 42U, radiusMeters, gravity,
                                                           escapeSpeed, brakedStart, {});
        const glm::dvec3 brakedObserver{1.0, 0.0, 0.0};
        surfaceBolides::activateIncomingBolideForForecast(brakedSystem, brakedForecast, *craterRelief, 1.0);
        // Verify strictly monotonic above-ground approach across T-90s..T-0s (never diving underground under vacuum
        // RK4).
        if (brakedSystem.incomingBolides.empty()) {
            std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: braked 0.5 m iron failed to activate\n");
            return false;
        }
        const auto& activatedBraked = brakedSystem.incomingBolides.front();
        const double groundRadiusMeters = glm::length(activatedBraked.impactGroundWorldPositionMeters);
        double previousRadiusMeters = std::numeric_limits<double>::infinity();
        for (const double leadSeconds : std::array<double, 6>{90.0, 30.0, 15.0, 5.0, 1.0, 0.0}) {
            const auto probeTime = surfaceBolides::advanceBolideTimestamp(brakedForecast.impactTimestamp, -leadSeconds);
            const double probeRadius = glm::length(
                surfaceBolides::evaluateIncomingBolideWorldPositionMeters(activatedBraked, probeTime, gravity));
            if (leadSeconds > 0.0 && !(probeRadius > groundRadiusMeters)) {
                std::fprintf(stderr,
                             "[FAIL] UnifiedSurfaceReliefTests: 1 bar braked iron plunged underground at T-%.1fs\n",
                             leadSeconds);
                return false;
            }
            if (!(probeRadius < previousRadiusMeters)) {
                std::fprintf(
                    stderr,
                    "[FAIL] UnifiedSurfaceReliefTests: 1 bar braked iron trajectory was non-monotonic at T-%.1fs\n",
                    leadSeconds);
                return false;
            }
            previousRadiusMeters = probeRadius;
        }
        const auto brakedStep = surfaceBolides::advanceLiveSurfaceBolideSystem(
            brakedSystem, surfaceBolides::advanceBolideTimestamp(brakedForecast.impactTimestamp, 0.25), *craterRelief,
            oneBarSolidTarget, speciesCatalog, brakedObserver, 1.0, brakedForecast.eventIdentifier);

        const seismicMechanics::LocalCrustalElasticProperties nominalElastic{};
        const auto brakedWave =
            seismicMechanics::buildSeismicWaveFromBolideImpact(brakedForecast, nominalElastic, radiusMeters, gravity);
        const std::size_t brakedCraterCount =
            brakedSystem.craterLedger ? brakedSystem.craterLedger->craters.size() : 0U;
        if (brakedResponse.airburstOccurred || !brakedResponse.hitSolidCrust ||
            brakedResponse.finalRimDiameterMeters != 0.0 ||
            std::abs(brakedPeakKelvin - oneBarSolidTarget.surfaceSkinTemperatureKelvin) > 1.0e-6 ||
            brakedCraterCount != 0U || !brakedSystem.ejectaVoxels.empty() ||
            !(brakedWave.radiatedSeismicEnergyJoules < 1.0e-4 * brakedForecast.kineticEnergyJoules)) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: Day-Time braked 0.5 m iron fall violated zero-crater, "
                         "zero-ejecta, ambient-temp, or surface-KE seismic invariants\n");
            return false;
        }

        // Verify 90 bar Venusian 0.5 m iron fall (underflows to 0 J surface KE): zero pre-entry KE fallback in seismic
        // wave, strictly above-ground monotonic approach across T-90s..T-0s, and zero incandescent ejecta on molten
        // sea.
        simulation::crustalImpacts::LocalImpactTargetProperties venusMoltenTarget = solidTarget;
        venusMoltenTarget.surfaceAtmosphericDensityKilogramsPerCubicMeter = 65.0;
        venusMoltenTarget.atmosphericScaleHeightMeters = 15'900.0;
        venusMoltenTarget.surfaceSkinTemperatureKelvin = 1600.0;
        venusMoltenTarget.surfaceFluidMobilityFactor = 1.0;
        const auto venusBrakedResponse =
            simulation::crustalImpacts::computeBolideImpactResponse(brakedIronEvent, venusMoltenTarget);
        const double venusBrakedPeakKelvin = surfaceBolides::computePeakShockCraterFloorTemperatureKelvin(
            brakedIronEvent, venusBrakedResponse, venusMoltenTarget);
        surfaceBolides::UpcomingBolideForecast venusBrakedForecast = brakedForecast;
        venusBrakedForecast.eventIdentifier = 0xB8A4ED1003ULL;
        venusBrakedForecast.surfaceImpactSpeedMetersPerSecond = venusBrakedResponse.surfaceImpactSpeedMetersPerSecond;
        venusBrakedForecast.surfaceDeliveredKineticEnergyJoules =
            venusBrakedResponse.surfaceDeliveredKineticEnergyJoules;
        venusBrakedForecast.predictedSeismicRadiatedEnergyJoules = venusBrakedResponse.seismicRadiatedEnergyJoules;
        venusBrakedForecast.predictedShockThermalEnergyJoules = venusBrakedResponse.shockThermalEnergyJoules;
        venusBrakedForecast.predictedPeakShockFloorTemperatureKelvin = venusBrakedPeakKelvin;
        venusBrakedForecast.hitsSolidCrust = venusBrakedResponse.hitSolidCrust;
        venusBrakedForecast.atmosphericEntryEvaluated = true;
        venusBrakedForecast.airburstOccurred = venusBrakedResponse.airburstOccurred;
        const auto venusBrakedWave = seismicMechanics::buildSeismicWaveFromBolideImpact(
            venusBrakedForecast, nominalElastic, radiusMeters, gravity);
        surfaceBolides::LiveSurfaceBolideSystem venusBrakedSystem{};
        surfaceBolides::synchronizeLiveSurfaceBolideSystem(venusBrakedSystem, baseSnapshot.runIdentity,
                                                           modifiedColumns->revision, 42U, radiusMeters, gravity,
                                                           escapeSpeed, brakedStart, {});
        surfaceBolides::activateIncomingBolideForForecast(venusBrakedSystem, venusBrakedForecast, *craterRelief, 90.0);
        double venusPreviousRadius = std::numeric_limits<double>::infinity();
        const double venusGroundRadius =
            venusBrakedSystem.incomingBolides.empty()
                ? 0.0
                : glm::length(venusBrakedSystem.incomingBolides.front().impactGroundWorldPositionMeters);
        for (const double leadSeconds : std::array<double, 6>{90.0, 30.0, 15.0, 5.0, 1.0, 0.0}) {
            const auto probeTime =
                surfaceBolides::advanceBolideTimestamp(venusBrakedForecast.impactTimestamp, -leadSeconds);
            const double probeRadius = glm::length(surfaceBolides::evaluateIncomingBolideWorldPositionMeters(
                venusBrakedSystem.incomingBolides.front(), probeTime, gravity));
            if ((leadSeconds > 0.0 && !(probeRadius > venusGroundRadius)) || !(probeRadius < venusPreviousRadius)) {
                std::fprintf(stderr,
                             "[FAIL] UnifiedSurfaceReliefTests: 90 bar braked iron trajectory failed monotonicity\n");
                return false;
            }
            venusPreviousRadius = probeRadius;
        }
        const auto venusBrakedStep = surfaceBolides::advanceLiveSurfaceBolideSystem(
            venusBrakedSystem, surfaceBolides::advanceBolideTimestamp(venusBrakedForecast.impactTimestamp, 0.25),
            *craterRelief, venusMoltenTarget, speciesCatalog, brakedObserver, 90.0,
            venusBrakedForecast.eventIdentifier);
        const bool anyAirborneVenusEjecta = std::ranges::any_of(
            venusBrakedSystem.ejectaVoxels, [](const surfaceBolides::ActiveBallisticEjectaVoxel& voxel) noexcept {
                return !voxel.pendingLiquidAbsorption;
            });
        double landedLiquidMeteoriteMassKilograms = 0.0;
        for (const auto& packet : venusBrakedStep.landedIntoLiquidEjecta) {
            landedLiquidMeteoriteMassKilograms += packet.massKilograms;
        }
        bool venusFallbackLedgerChanged = false;
        const std::vector<std::uint8_t> noFlowAbsorption(venusBrakedStep.landedIntoLiquidEjecta.size(), 0U);
        surfaceBolides::resolveLandedLiquidEjectaHandoff(venusBrakedSystem, venusBrakedStep.landedIntoLiquidEjecta,
                                                         noFlowAbsorption, venusFallbackLedgerChanged);
        if (venusBrakedResponse.surfaceDeliveredKineticEnergyJoules != 0.0 ||
            !(venusBrakedWave.radiatedSeismicEnergyJoules <= 1.0) ||
            std::abs(venusBrakedPeakKelvin - venusMoltenTarget.surfaceSkinTemperatureKelvin) > 1.0e-6 ||
            anyAirborneVenusEjecta || venusBrakedStep.landedIntoLiquidEjecta.empty() ||
            std::abs(landedLiquidMeteoriteMassKilograms - venusBrakedForecast.projectileMassKilograms) >
                1.0e-6 * venusBrakedForecast.projectileMassKilograms ||
            !venusFallbackLedgerChanged || !venusBrakedSystem.ejectaVoxels.empty()) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: 90 bar braked liquid fall reverted to pre-entry KE, "
                         "boosted shock temperature, spawned airborne ejecta, or failed meteorite mass conservation\n");
            return false;
        }

        const auto barringerIronEvent = makeSolidFallEvent(50.0, 15'000.0);
        const auto barringerResponse =
            simulation::crustalImpacts::computeBolideImpactResponse(barringerIronEvent, oneBarSolidTarget);
        surfaceBolides::UpcomingBolideForecast barringerForecast = brakedForecast;
        barringerForecast.eventIdentifier = 0xB8A4ED1002ULL;
        barringerForecast.projectileDiameterMeters = barringerResponse.projectileDiameterMeters;
        barringerForecast.projectileMassKilograms = barringerIronEvent.projectileMassKilograms;
        barringerForecast.impactSpeedMetersPerSecond = barringerIronEvent.impactSpeedMetersPerSecond;
        barringerForecast.surfaceImpactSpeedMetersPerSecond = barringerResponse.surfaceImpactSpeedMetersPerSecond;
        barringerForecast.kineticEnergyJoules = barringerIronEvent.kineticEnergyJoules;
        barringerForecast.surfaceDeliveredKineticEnergyJoules = barringerResponse.surfaceDeliveredKineticEnergyJoules;
        barringerForecast.predictedSeismicRadiatedEnergyJoules = barringerResponse.seismicRadiatedEnergyJoules;
        barringerForecast.predictedShockThermalEnergyJoules = barringerResponse.shockThermalEnergyJoules;
        barringerForecast.atmosphericEntryEvaluated = true;
        barringerForecast.predictedCrater.rimRadiusMeters =
            static_cast<float>(0.5 * barringerResponse.finalRimDiameterMeters);
        const auto barringerWave = seismicMechanics::buildSeismicWaveFromBolideImpact(barringerForecast, nominalElastic,
                                                                                      radiusMeters, gravity);
        if (std::abs(barringerWave.radiatedSeismicEnergyJoules - barringerResponse.seismicRadiatedEnergyJoules) >
                1.0e-9 * std::max(barringerResponse.seismicRadiatedEnergyJoules, 1.0) ||
            !(barringerWave.radiatedSeismicEnergyJoules <
              0.5 * simulation::crustalImpacts::impactSeismicRadiatedEnergyEfficiency *
                  barringerForecast.kineticEnergyJoules)) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: Barringer Day-Time seismic wave used pre-entry KE instead "
                         "of post-entry surface-delivered KE\n");
            return false;
        }
    }

    // Commit a fractional-second planetary impact step [N + 0.250, N + 0.375) inside the SAME integer second N so
    // planetary macroCraters records the crater while elapsedBombardmentWholeSeconds == N and fraction == 0.375.
    auto committedColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*baseSnapshot.sample->columns);
    for (std::uint32_t cellIndex = 0U; cellIndex < committedColumns->columnCount(); ++cellIndex) {
        committedColumns->surfaceTemperatureKelvin[cellIndex] = 290.0;
        committedColumns->crustTemperatureKelvin[cellIndex] = 500.0;
        committedColumns->surfaceLiquidFraction[cellIndex] = 0.0;
        committedColumns->lithosphereThicknessMeters[cellIndex] = 80'000.0;
        const auto bulkCell = simulation::planetColumns::computeColumnCrustBulkProperties(*committedColumns, cellIndex);
        committedColumns->crustInternalEnergyJoules[cellIndex] =
            bulkCell.totalMassKilograms * simulation::planetColumns::crustSpecificEnthalpyJoulesPerKilogram(
                                              500.0, bulkCell.felsicMassFraction, bulkCell.ironMassFraction);
        committedColumns->impactCraters.cellSurfaceGenerationId[cellIndex] = 0U;
    }
    committedColumns->revision = modifiedColumns->revision + 1U;
    const auto arrivalFractionFloorEighth =
        static_cast<std::uint64_t>(std::floor(exactArrival.fractionalSeconds * 8.0));
    const simulation::time::PhysicalInterval fractionalCommitInterval{
        .beginSeconds =
            simulation::time::ExactSeconds::fromNormalized(exactArrival.wholeSeconds, arrivalFractionFloorEighth, 8U),
        .durationSeconds = simulation::time::ExactSeconds{1U, 8U},
    };
    const auto fractionalPlanetaryCommit =
        simulation::columnImpacts::evolveColumnImpacts(*committedColumns, fractionalCommitInterval);
    if (!fractionalPlanetaryCommit || fractionalPlanetaryCommit->incomingBolideCount != 1U ||
        committedColumns->impactCraters.macroCraters.size() != 1U ||
        committedColumns->impactCraters.elapsedBombardmentWholeSeconds != exactArrival.wholeSeconds ||
        !(committedColumns->impactCraters.elapsedBombardmentFractionalSeconds > exactArrival.fractionalSeconds)) {
        std::fprintf(
            stderr, "[FAIL] UnifiedSurfaceReliefTests: fractional-second [N+0.250, N+0.375) planetary commit failed\n");
        return false;
    }

    auto committedSample = std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
    committedSample->columns = committedColumns;
    planetRun::Snapshot committedSnapshot = baseSnapshot;
    committedSnapshot.sample = committedSample;

    const auto watchedPreviousRelief =
        surfaceExplorer::attachLiveBolideCraterLedger(craterRelief, liveSystem.craterLedger);
    const auto watchedPostCommitRelief =
        surfaceExplorer::prepareSurfaceRelief(committedSnapshot, watchedPreviousRelief);
    const auto unwatchedPostCommitRelief = surfaceExplorer::prepareSurfaceRelief(committedSnapshot);
    const double watchedElevationAtCenter =
        surfaceExplorer::sampleSurfaceReliefElevationMeters(*watchedPostCommitRelief, observerDirection);
    const double unwatchedElevationAtCenter =
        surfaceExplorer::sampleSurfaceReliefElevationMeters(*unwatchedPostCommitRelief, observerDirection);
    const double watchedElevationAtEjecta =
        surfaceExplorer::sampleSurfaceReliefElevationMeters(*watchedPostCommitRelief, landedVoxelDirection);
    const double unwatchedElevationAtEjecta =
        surfaceExplorer::sampleSurfaceReliefElevationMeters(*unwatchedPostCommitRelief, landedVoxelDirection);
    const std::size_t watchedLiveCratersAfterFractionalCommit =
        (watchedPostCommitRelief && watchedPostCommitRelief->liveBolideCraters)
            ? watchedPostCommitRelief->liveBolideCraters->craters.size()
            : 0U;
    const std::size_t watchedDepositedPatchesAfterFractionalCommit =
        (watchedPostCommitRelief && watchedPostCommitRelief->liveBolideCraters)
            ? watchedPostCommitRelief->liveBolideCraters->depositedVoxelPatches.size()
            : 0U;
    const double fullProjectileVolume = hundredMillionYearEvent.projectileMassKilograms /
                                        std::max(hundredMillionYearEvent.projectileDensityKilogramsPerCubicMeter, 1.0);
    if (maximumSimultaneousMacroIncoming != 1U || macroDeliveryCount != 1U || craterCountBeforeRetire != 1U ||
        watchedLiveCratersAfterFractionalCommit != 0U || watchedDepositedPatchesAfterFractionalCommit != 0U ||
        std::abs(watchedElevationAtCenter - unwatchedElevationAtCenter) > 1.0e-9 ||
        std::abs(watchedElevationAtEjecta - unwatchedElevationAtEjecta) > 1.0e-9 ||
        std::abs(deliveredShockThermalEnergyJoules - expectedSharedResponse.shockThermalEnergyJoules) >
            1.0e-9 * std::max(expectedSharedResponse.shockThermalEnergyJoules, 1.0) ||
        std::abs(deliveredCraterEditShockEnergyJoules - expectedSharedResponse.shockThermalEnergyJoules) >
            1.0e-9 * std::max(expectedSharedResponse.shockThermalEnergyJoules, 1.0) ||
        std::abs(deliveredAccretedVolumeCubicMeters - expectedSharedResponse.accretedVolumeCubicMeters) >
            1.0e-9 * std::max(expectedSharedResponse.accretedVolumeCubicMeters, 1.0) ||
        !(deliveredAccretedVolumeCubicMeters < fullProjectileVolume)) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: 100 Myr fractional handoff/ejecta/response parity mismatch "
                     "(maxActive=%zu deliveries=%zu cratersBefore=%zu cratersAfter=%zu patchesAfter=%zu "
                     "centerDiff=%.6f m ejectaDiff=%.6f m)\n",
                     maximumSimultaneousMacroIncoming, macroDeliveryCount, craterCountBeforeRetire,
                     watchedLiveCratersAfterFractionalCommit, watchedDepositedPatchesAfterFractionalCommit,
                     std::abs(watchedElevationAtCenter - unwatchedElevationAtCenter),
                     std::abs(watchedElevationAtEjecta - unwatchedElevationAtEjecta));
        return false;
    }

    // Verify SingleDelaunayTriangleRegion fast path and deduplicated rebuildSurfaceCollisionPatchTiles match unhoisted
    // planetary sampling bit-for-bit across elevation, matte albedo, and collision voxel columns.
    {
        const auto& solidPlanetary = *solidOneRelief->planetaryCells;
        const auto& triangle = solidPlanetary.grid->triangles[0U];
        const core::Vector3Double interiorCenter = core::normalizeVector(core::addVectors(
            core::scaleVector(solidPlanetary.grid->cellDirections[triangle.vertexIndices[0U]], 0.70),
            core::addVectors(
                core::scaleVector(solidPlanetary.grid->cellDirections[triangle.vertexIndices[1U]], 0.15),
                core::scaleVector(solidPlanetary.grid->cellDirections[triangle.vertexIndices[2U]], 0.15))));
        core::Vector3Double eastTangent{};
        core::Vector3Double northTangent{};
        core::computeLocalEastNorthTangents(interiorCenter, eastTangent, northTangent);
        surfaceExplorer::SurfaceExplorer chartExplorer{};
        chartExplorer.up =
            glm::dvec3{interiorCenter.coordinateX, interiorCenter.coordinateY, interiorCenter.coordinateZ};
        chartExplorer.east = glm::dvec3{eastTangent.coordinateX, eastTangent.coordinateY, eastTangent.coordinateZ};

        simulation::crustalImpacts::RegionalImpactCraterSet chartRegionCraters{};
        surfaceExplorer::SingleDelaunayTriangleRegion singleTriangle{};
        surfaceExplorer::prepareChartRegionImpactCraters(solidPlanetary, chartExplorer, radiusMeters, {-8.0, -8.0},
                                                         {8.0, 8.0}, chartRegionCraters, nullptr, &singleTriangle);
        if (!singleTriangle.valid || !chartRegionCraters.valid) {
            std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: expected valid SingleDelaunayTriangleRegion & "
                                 "RegionalImpactCraterSet on interior triangle patch\n");
            return false;
        }
        for (int southIndex = -4; southIndex <= 4; ++southIndex) {
            for (int eastIndex = -4; eastIndex <= 4; ++eastIndex) {
                const glm::dvec2 chartPoint{2.0 * static_cast<double>(eastIndex),
                                            2.0 * static_cast<double>(southIndex)};
                const glm::dvec2 slope = chartPoint / radiusMeters;
                const glm::dvec3 direction =
                    glm::normalize(surfaceExplorer::surfaceDirectionToWorld(chartExplorer, {slope.x, 1.0, slope.y}));
                std::uint32_t directHint = surfaceExplorer::invalidDelaunayTriangleHint;
                std::uint32_t fastHint = surfaceExplorer::invalidDelaunayTriangleHint;
                std::uint32_t elevationOnlyHint = surfaceExplorer::invalidDelaunayTriangleHint;
                double directElevation = 0.0;
                double fastElevation = 0.0;
                double elevationOnlyMeters = 0.0;
                const auto directSample = surfaceExplorer::samplePlanetarySurfaceWithHint(solidPlanetary, direction,
                                                                                          directHint, &directElevation);
                const auto fastSample = surfaceExplorer::samplePlanetarySurfaceWithHint(
                    solidPlanetary, direction, fastHint, &fastElevation, nullptr, &chartRegionCraters, false,
                    &singleTriangle);
                const auto elevationOnlySample = surfaceExplorer::samplePlanetarySurfaceWithHint(
                    solidPlanetary, direction, elevationOnlyHint, &elevationOnlyMeters, nullptr, &chartRegionCraters,
                    true, &singleTriangle);
                if (std::abs(fastElevation - directElevation) > 1.0e-12 ||
                    std::abs(elevationOnlyMeters - directElevation) > 1.0e-12 ||
                    fastSample.column != directSample.column || elevationOnlySample.column != directSample.column ||
                    fastSample.nearestColumnIndex != directSample.nearestColumnIndex ||
                    fastSample.triangleIndex != directSample.triangleIndex ||
                    glm::length(fastSample.matteAlbedoRgb - directSample.matteAlbedoRgb) > 1.0e-6f) {
                    std::fprintf(stderr,
                                 "[FAIL] UnifiedSurfaceReliefTests: SingleDelaunayTriangleRegion parity mismatch "
                                 "(elevDiff=%.12f elevOnlyDiff=%.12f albedoDiff=%.6f)\n",
                                 std::abs(fastElevation - directElevation),
                                 std::abs(elevationOnlyMeters - directElevation),
                                 glm::length(fastSample.matteAlbedoRgb - directSample.matteAlbedoRgb));
                    return false;
                }
            }
        }

        // Verify batched 3x3 collision patch rebuild matches per-tile readSurfaceCollisionTile shapes.
        const auto joltLibrary = jolt::acquireSharedJoltLibrary();
        constexpr int patchWidth = surfaceExplorer::SurfaceCollisionPatch::width;
        std::array<std::array<bool, patchWidth>, patchWidth> fullMask{};
        for (auto& row : fullMask) {
            row.fill(true);
        }
        surfaceExplorer::SurfaceCollisionPatch batchedPatch{};
        surfaceExplorer::rebuildSurfaceCollisionPatchTiles(chartExplorer, solidOneRelief.get(), radiusMeters, {-1, -1},
                                                           fullMask, batchedPatch, &chartRegionCraters,
                                                           &singleTriangle);
        for (int south = 0; south < patchWidth; ++south) {
            for (int east = 0; east < patchWidth; ++east) {
                const glm::ivec2 minimumCell =
                    static_cast<int>(surfaceExplorer::cellsPerSurfaceChunkSide) * glm::ivec2{east - 1, south - 1};
                const auto directTile = surfaceExplorer::readSurfaceCollisionTile(chartExplorer, solidOneRelief.get(),
                                                                                  radiusMeters, minimumCell);
                const auto& batchedTile =
                    batchedPatch.tiles[static_cast<std::size_t>(south)][static_cast<std::size_t>(east)];
                if (batchedTile.index() != directTile.index()) {
                    std::fprintf(
                        stderr,
                        "[FAIL] UnifiedSurfaceReliefTests: batched collision tile variant mismatch at (%d,%d)\n", east,
                        south);
                    return false;
                }
                if (const auto* directElevationMeters = std::get_if<float>(&directTile)) {
                    if (std::abs(std::get<float>(batchedTile) - *directElevationMeters) > 1.0e-5f) {
                        std::fprintf(
                            stderr, "[FAIL] UnifiedSurfaceReliefTests: batched uniform collision elevation mismatch\n");
                        return false;
                    }
                } else {
                    const auto& directShape = std::get<JPH::RefConst<JPH::Shape>>(directTile);
                    const auto& batchedShape = std::get<JPH::RefConst<JPH::Shape>>(batchedTile);
                    const auto directBounds = directShape->GetLocalBounds();
                    const auto batchedBounds = batchedShape->GetLocalBounds();
                    if ((directBounds.mMin - batchedBounds.mMin).Length() > 1.0e-6f ||
                        (directBounds.mMax - batchedBounds.mMax).Length() > 1.0e-6f) {
                        std::fprintf(stderr,
                                     "[FAIL] UnifiedSurfaceReliefTests: batched mixed collision bounds mismatch\n");
                        return false;
                    }
                }
            }
        }

        // Verify mixed collision tile vertex interning welds coplanar adjacent voxel quads so Jolt marks internal
        // flat seams inactive (zero ghost horizontal snagging during active-edge sphere slide).
        auto steppedColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*baseSnapshot.sample->columns);
        steppedColumns->revision = modifiedColumns->revision + 2U;
        steppedColumns->impactCraters.macroCraters = {};
        steppedColumns->impactCraters.cellImpactFluencePerSquareKilometer.assign(steppedColumns->columnCount(), 0.0F);
        for (std::uint32_t cellIndex = 0U; cellIndex < steppedColumns->columnCount(); ++cellIndex) {
            steppedColumns->surfaceTemperatureKelvin[cellIndex] = 290.0;
            steppedColumns->surfaceLiquidFraction[cellIndex] = 0.0;
        }
        // Build a synthetic planetary relief with a steep 100 m north-south cliff across the equator so a tile near
        // the cliff contains both stepped vertical walls and coplanar flat neighbor cells.
        const auto& stepGrid = *steppedColumns->grid;
        std::vector<double> cliffElevations(stepGrid.totalCellCount, 0.0);
        for (std::uint32_t cellIndex = 0U; cellIndex < stepGrid.totalCellCount; ++cellIndex) {
            cliffElevations[cellIndex] = stepGrid.cellDirections[cellIndex].coordinateY >= 0.0 ? 0.0 : -80'000.0;
        }
        surfaceExplorer::PlanetarySurfaceRelief cliffPlanetary = surfaceExplorer::buildPlanetarySurfaceRelief(
            steppedColumns->grid, radiusMeters, cliffElevations, {}, {}, true);
        surfaceExplorer::SurfaceRelief cliffRelief{
            .reference = {},
            .planetaryCells =
                std::make_shared<const surfaceExplorer::PlanetarySurfaceRelief>(std::move(cliffPlanetary)),
            .baseRevision = 99U,
            .revision = 99U,
        };
        surfaceExplorer::SurfaceExplorer cliffExplorer = surfaceExplorer::placeSurfaceExplorer({1.0, 0.0, 0.0});
        // Verify mixed continuous heightfield collision tile welds shared vertices across coplanar interior seams so
        // Jolt marks flat/coplanar internal edges inactive (zero ghost horizontal snagging during active-edge slide).
        bool verifiedCoplanarActiveEdgeSlide = false;
        for (int tileSouth = -16; tileSouth <= 16 && !verifiedCoplanarActiveEdgeSlide; ++tileSouth) {
            const glm::ivec2 minimumCell{0, tileSouth * static_cast<int>(surfaceExplorer::cellsPerSurfaceChunkSide)};
            const auto tileVariant =
                surfaceExplorer::readSurfaceCollisionTile(cliffExplorer, &cliffRelief, radiusMeters, minimumCell);
            const auto* meshShapeRef = std::get_if<JPH::RefConst<JPH::Shape>>(&tileVariant);
            if (meshShapeRef == nullptr || !*meshShapeRef ||
                (*meshShapeRef)->GetSubType() != JPH::EShapeSubType::Mesh) {
                continue;
            }
            constexpr int side = static_cast<int>(surfaceExplorer::cellsPerSurfaceChunkSide);
            for (int localSouth = 2; localSouth < side - 2 && !verifiedCoplanarActiveEdgeSlide; ++localSouth) {
                for (int localEast = 2; localEast < side - 3 && !verifiedCoplanarActiveEdgeSlide; ++localEast) {
                    const auto sampleCornerElevation = [&](int offsetEast, int offsetSouth) {
                        const auto cornerSlope = (glm::dvec2(minimumCell + glm::ivec2{offsetEast, offsetSouth}) /
                                                  static_cast<double>(surfaceExplorer::surfaceCellsPerMeter)) /
                                                 radiusMeters;
                        const auto direction = glm::normalize(surfaceExplorer::surfaceDirectionToWorld(
                            cliffExplorer, {cornerSlope.x, 1.0, cornerSlope.y}));
                        return static_cast<double>(static_cast<float>(
                            surfaceExplorer::sampleSurfaceReliefElevationMeters(cliffRelief, direction)));
                    };
                    const double baseElevation = sampleCornerElevation(localEast, localSouth);
                    const double eastDelta = sampleCornerElevation(localEast + 1, localSouth) - baseElevation;
                    const double southDelta = sampleCornerElevation(localEast, localSouth + 1) - baseElevation;
                    bool coplanarPatch = true;
                    for (int southCorner = localSouth - 1; southCorner <= localSouth + 2 && coplanarPatch;
                         ++southCorner) {
                        for (int eastCorner = localEast; eastCorner <= localEast + 2 && coplanarPatch; ++eastCorner) {
                            const double expectedElevation = baseElevation +
                                                             static_cast<double>(eastCorner - localEast) * eastDelta +
                                                             static_cast<double>(southCorner - localSouth) * southDelta;
                            if (std::abs(sampleCornerElevation(eastCorner, southCorner) - expectedElevation) > 1.0e-3) {
                                coplanarPatch = false;
                            }
                        }
                    }
                    if (!coplanarPatch) {
                        continue;
                    }
                    const float seamX = static_cast<float>(localEast + 1) * 0.25f;
                    const float seamZ = (static_cast<float>(localSouth) + 0.5f) * 0.25f;
                    const float surfaceY = static_cast<float>(baseElevation + eastDelta + 0.5 * southDelta);
                    const JPH::Vec3 expectedNormal =
                        JPH::Vec3(static_cast<float>(-eastDelta * 4.0), 1.0f, static_cast<float>(-southDelta * 4.0))
                            .Normalized();
                    const JPH::Vec3 slideTangent =
                        (JPH::Vec3(1.0f, 0.0f, 0.0f) - expectedNormal * expectedNormal.GetX()).Normalized();
                    const JPH::SphereShape sphere(0.20f);
                    JPH::CollideShapeSettings settings{};
                    settings.mActiveEdgeMode = JPH::EActiveEdgeMode::CollideOnlyWithActive;
                    settings.mActiveEdgeMovementDirection = slideTangent;
                    JPH::AllHitCollisionCollector<JPH::CollideShapeCollector> collector;
                    // Position sphere slightly penetrating the coplanar surface right on the shared internal seam.
                    const JPH::Vec3 sphereCenter =
                        JPH::Vec3(seamX, surfaceY, seamZ) - 0.01f * slideTangent + 0.19f * expectedNormal;
                    const JPH::Mat44 sphereTransform = JPH::Mat44::sTranslation(sphereCenter);
                    JPH::CollisionDispatch::sCollideShapeVsShape(&sphere, meshShapeRef->GetPtr(), JPH::Vec3::sOne(),
                                                                 JPH::Vec3::sOne(), sphereTransform,
                                                                 JPH::Mat44::sIdentity(), JPH::SubShapeIDCreator(),
                                                                 JPH::SubShapeIDCreator(), settings, collector);
                    if (collector.mHits.empty()) {
                        continue;
                    }
                    for (const auto& hit : collector.mHits) {
                        const JPH::Vec3 contactNormal = -hit.mPenetrationAxis.Normalized();
                        if ((contactNormal - expectedNormal).Length() > 2.0e-3f) {
                            std::fprintf(stderr,
                                         "[FAIL] UnifiedSurfaceReliefTests: unwelded mixed-tile internal seam snagged "
                                         "active-edge slide (normal=%.4f, %.4f, %.4f expected=%.4f, %.4f, %.4f)\n",
                                         contactNormal.GetX(), contactNormal.GetY(), contactNormal.GetZ(),
                                         expectedNormal.GetX(), expectedNormal.GetY(), expectedNormal.GetZ());
                            return false;
                        }
                    }
                    verifiedCoplanarActiveEdgeSlide = true;
                }
            }
        }
        if (!verifiedCoplanarActiveEdgeSlide) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: failed to locate coplanar interior seam on mixed tile\n");
            return false;
        }
    }

    // Verify authoritative diagnostics readback exposes external bolide linear & angular momentum separately from
    // resolved material motion in both PlanetMaterialTotals and EndpointBalance.
    auto bolideAfterColumns = *baseSnapshot.sample->columns;
    const auto bolideApplied = simulation::columnImpacts::applyIncomingColumnBolides(
        bolideAfterColumns, simulation::time::PhysicalInterval{
                                .beginSeconds = simulation::time::ExactSeconds{0},
                                .durationSeconds = simulation::time::ExactSeconds{static_cast<std::int64_t>(
                                    500.0 * simulation::chronology::secondsPerJulianYear)},
                            });
    if (!bolideApplied || bolideApplied->incomingBolideCount == 0U) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: expected bolide delivery for momentum readback check\n");
        return false;
    }
    const auto materialTotals = planetDiagnostics::readPlanetMaterialTotals(bolideAfterColumns);
    const auto endpointBalance =
        planetInterval::compareMaterialEndpoints(*baseSnapshot.sample->columns, bolideAfterColumns);
    const double expectedLinearMagnitude =
        core::computeVectorLength(bolideAfterColumns.bolideLedger.deliveredLinearMomentumKilogramMetersPerSecond);
    const double expectedAngularMagnitude = core::computeVectorLength(
        bolideAfterColumns.bolideLedger.deliveredAngularMomentumKilogramMetersSquaredPerSecond);
    if (!materialTotals || !endpointBalance || !(expectedLinearMagnitude > 0.0) || !(expectedAngularMagnitude > 0.0) ||
        core::computeVectorLength(core::subtractVectors(
            materialTotals->externalLinearMomentumKilogramMetersPerSecond,
            bolideAfterColumns.bolideLedger.deliveredLinearMomentumKilogramMetersPerSecond)) > 1.0e-6 ||
        core::computeVectorLength(core::subtractVectors(
            endpointBalance->externalAngularMomentumKilogramMetersSquaredPerSecond,
            bolideAfterColumns.bolideLedger.deliveredAngularMomentumKilogramMetersSquaredPerSecond)) > 1.0e-3) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: external bolide linear/angular momentum readback mismatch\n");
        return false;
    }
    return true;
}

bool checkSolidifiedBasaltCrustInheritanceAndParity(const planetRun::Snapshot& baseSnapshot) {
    if (!baseSnapshot.sample || !baseSnapshot.sample->columns) {
        std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: missing columns for solidified basalt check\n");
        return false;
    }

    auto solidifiedColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*baseSnapshot.sample->columns);
    solidifiedColumns->revision += 10U;
    std::fill(solidifiedColumns->elevationMeters.begin(), solidifiedColumns->elevationMeters.end(), 0.0);
    std::fill(solidifiedColumns->surfaceTemperatureKelvin.begin(), solidifiedColumns->surfaceTemperatureKelvin.end(),
              424.0);
    std::fill(solidifiedColumns->surfaceLiquidFraction.begin(), solidifiedColumns->surfaceLiquidFraction.end(), 0.0);
    std::fill(solidifiedColumns->felsicMassKilograms.begin(), solidifiedColumns->felsicMassKilograms.end(), 0.0);
    std::fill(solidifiedColumns->brittleDamage.begin(), solidifiedColumns->brittleDamage.end(), 0.0);
    solidifiedColumns->impactCraters.macroCraters.clear();
    std::fill(solidifiedColumns->impactCraters.cellImpactFluencePerSquareKilometer.begin(),
              solidifiedColumns->impactCraters.cellImpactFluencePerSquareKilometer.end(), 0.0F);

    auto solidifiedSample = std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
    solidifiedSample->columns = solidifiedColumns;
    planetRun::Snapshot solidifiedSnapshot = baseSnapshot;
    solidifiedSnapshot.sample = solidifiedSample;

    const auto solidifiedRelief = surfaceExplorer::prepareSurfaceRelief(solidifiedSnapshot);
    if (!solidifiedRelief || !solidifiedRelief->planetaryCells ||
        !solidifiedRelief->planetaryCells->hasSolidifiedBasaltCrust) {
        std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: solidified basalt crust did not activate\n");
        return false;
    }

    const auto& grid = *solidifiedColumns->grid;
    const double radiusMeters = solidifiedColumns->parameters.referenceRadiusMeters;
    const core::Vector3Double origin = grid.cellDirections[0U];
    const core::Vector3Double east = grid.cellEastTangents[0U];
    const auto unifiedSampler = surfaceExplorer::UnifiedAuthoritativeElevationSampler::create(solidifiedSnapshot);

    double minimumElevation = 1.0e9;
    double maximumElevation = -1.0e9;
    float minimumAlbedoRed = 1.0f;
    float maximumAlbedoRed = 0.0f;
    for (int stepIndex = 0; stepIndex < 40; ++stepIndex) {
        const double offsetMeters = static_cast<double>(stepIndex) * 0.9;
        const core::Vector3Double direction =
            core::normalizeVector(core::addVectors(origin, core::scaleVector(east, offsetMeters / radiusMeters)));
        const glm::dvec3 directionGlm{direction.coordinateX, direction.coordinateY, direction.coordinateZ};
        std::uint32_t planetaryHint = surfaceExplorer::invalidDelaunayTriangleHint;
        double planetaryElevation = 0.0;
        const auto planetarySample = surfaceExplorer::samplePlanetarySurfaceWithHint(
            *solidifiedRelief->planetaryCells, directionGlm, planetaryHint, &planetaryElevation);
        std::uint32_t unifiedHint = surfaceExplorer::invalidDelaunayTriangleHint;
        double unifiedTemperature = 0.0;
        glm::vec3 unifiedAlbedo{0.0f};
        const double unifiedElevation =
            unifiedSampler.sampleElevationMeters(directionGlm, unifiedHint, &unifiedTemperature, &unifiedAlbedo);
        const auto datum = surfaceExplorer::sampleAuthoritativeSurfaceDatum(solidifiedSnapshot, direction);

        if (std::abs(planetaryElevation - unifiedElevation) > 1.0e-6 ||
            std::abs(planetaryElevation - datum.elevationMeters) > 1.0e-6 ||
            std::abs(static_cast<double>(planetarySample.surfaceTemperatureKelvin) - 424.0) > 1.0e-3 ||
            std::abs(unifiedTemperature - 424.0) > 1.0e-3 ||
            glm::length(planetarySample.matteAlbedoRgb - unifiedAlbedo) > 1.0e-5f) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: solidified basalt sampler parity mismatch "
                         "planetary=%.6f unified=%.6f datum=%.6f temp=%.3f\n",
                         planetaryElevation, unifiedElevation, datum.elevationMeters,
                         static_cast<double>(planetarySample.surfaceTemperatureKelvin));
            return false;
        }
        // Watertight quadtree LOD parity: coarse heightfield filter widths (32 m vs 64 m, 256 m vs 512 m) MUST
        // evaluate bit-identical elevationDeltaMeters to canonical 0.25 m (zero inter-LOD cracks).
        double elevationFilter32 = 0.0;
        double elevationFilter64 = 0.0;
        double elevationFilter256 = 0.0;
        double elevationFilter512 = 0.0;
        std::uint32_t hintCoarse = planetaryHint;
        static_cast<void>(surfaceExplorer::samplePlanetarySurfaceWithHint(*solidifiedRelief->planetaryCells,
                                                                          directionGlm, hintCoarse, &elevationFilter32,
                                                                          nullptr, nullptr, false, nullptr, 32.0));
        static_cast<void>(surfaceExplorer::samplePlanetarySurfaceWithHint(*solidifiedRelief->planetaryCells,
                                                                          directionGlm, hintCoarse, &elevationFilter64,
                                                                          nullptr, nullptr, false, nullptr, 64.0));
        static_cast<void>(surfaceExplorer::samplePlanetarySurfaceWithHint(*solidifiedRelief->planetaryCells,
                                                                          directionGlm, hintCoarse, &elevationFilter256,
                                                                          nullptr, nullptr, false, nullptr, 256.0));
        static_cast<void>(surfaceExplorer::samplePlanetarySurfaceWithHint(*solidifiedRelief->planetaryCells,
                                                                          directionGlm, hintCoarse, &elevationFilter512,
                                                                          nullptr, nullptr, false, nullptr, 512.0));
        if (elevationFilter32 != planetaryElevation || elevationFilter64 != planetaryElevation ||
            elevationFilter256 != planetaryElevation || elevationFilter512 != planetaryElevation) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: solidified basalt LOD elevation crack "
                         "e0.25=%.6f e32=%.6f e64=%.6f e256=%.6f e512=%.6f\n",
                         planetaryElevation, elevationFilter32, elevationFilter64, elevationFilter256,
                         elevationFilter512);
            return false;
        }
        minimumElevation = std::min(minimumElevation, planetaryElevation);
        maximumElevation = std::max(maximumElevation, planetaryElevation);
        minimumAlbedoRed = std::min(minimumAlbedoRed, planetarySample.matteAlbedoRgb.r);
        maximumAlbedoRed = std::max(maximumAlbedoRed, planetarySample.matteAlbedoRgb.r);
    }
    if (!((maximumElevation - minimumElevation) > 0.50) || !((maximumAlbedoRed - minimumAlbedoRed) > 0.005f)) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: solidified basalt relief/albedo contrast too weak "
                     "elevSpan=%.3f m albedoSpan=%.5f\n",
                     maximumElevation - minimumElevation, static_cast<double>(maximumAlbedoRed - minimumAlbedoRed));
        return false;
    }

    // Flight safety ceiling must strictly enclose solidified basalt peaks on a flat crater-free basalt plain.
    if (surfaceExplorer::maximumReliefElevationMeters(solidifiedRelief.get()) < maximumElevation) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: flight ceiling %.3f m below solidified basalt peak %.3f m\n",
                     surfaceExplorer::maximumReliefElevationMeters(solidifiedRelief.get()), maximumElevation);
        return false;
    }

    // Jolt collision uniform-tile fast path must not collapse crater-free solidified basalt tiles to a flat plane.
    {
        const jolt::JoltLibrary joltLibrary;
        surfaceExplorer::SurfaceExplorer basaltExplorer{};
        basaltExplorer.up = glm::dvec3{origin.coordinateX, origin.coordinateY, origin.coordinateZ};
        basaltExplorer.east = glm::dvec3{east.coordinateX, east.coordinateY, east.coordinateZ};
        basaltExplorer.south = glm::normalize(glm::cross(basaltExplorer.up, basaltExplorer.east));
        basaltExplorer.flying = true;
        basaltExplorer.altitudeMeters = 2.0;
        bool observedMixedCollisionTile = false;
        for (int tileX = 0; tileX < 6 && !observedMixedCollisionTile; ++tileX) {
            const auto tile = surfaceExplorer::buildSurfaceCollisionTile(basaltExplorer, solidifiedRelief.get(),
                                                                         radiusMeters, glm::ivec2{tileX, 0});
            if (tile != nullptr && tile->GetSubType() == JPH::EShapeSubType::Mesh) {
                observedMixedCollisionTile = true;
            }
        }
        if (!observedMixedCollisionTile) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: Jolt collision collapsed crater-free solidified basalt\n");
            return false;
        }
    }

    // Cooling shoreline Delaunay triangle mutual-exclusion & continuity check: vertex 0 molten (phi = 0.95, T = 2000
    // K), all neighbors solid basalt (phi = 0.0, T = 1000 K). At NO barycentric point may both solidified basalt AND
    // active molten magma crust activate simultaneously.
    {
        auto shorelineColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*solidifiedColumns);
        shorelineColumns->revision += 1U;
        std::fill(shorelineColumns->surfaceTemperatureKelvin.begin(), shorelineColumns->surfaceTemperatureKelvin.end(),
                  1000.0);
        shorelineColumns->surfaceTemperatureKelvin[0U] = 2000.0;
        shorelineColumns->surfaceLiquidFraction[0U] = 0.95;

        auto shorelineSample =
            std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
        shorelineSample->columns = shorelineColumns;
        planetRun::Snapshot shorelineSnapshot = baseSnapshot;
        shorelineSnapshot.sample = shorelineSample;
        const auto shorelineRelief = surfaceExplorer::prepareSurfaceRelief(shorelineSnapshot);
        if (!shorelineRelief || !shorelineRelief->planetaryCells ||
            !shorelineRelief->planetaryCells->hasAuthoritativeMoltenSurface ||
            !shorelineRelief->planetaryCells->hasSolidifiedBasaltCrust) {
            std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: shoreline snapshot missing mixed phases\n");
            return false;
        }
        const auto& shorelinePlanetary = *shorelineRelief->planetaryCells;
        const std::uint32_t neighborIndex = grid.cellNeighborIndices[0U][0U];
        const core::Vector3Double neighborDirection = grid.cellDirections[neighborIndex];
        for (int fractionIndex = 0; fractionIndex <= 40; ++fractionIndex) {
            const double moltenWeight = static_cast<double>(fractionIndex) / 40.0;
            const core::Vector3Double probeDirection = core::normalizeVector(core::addVectors(
                core::scaleVector(origin, moltenWeight), core::scaleVector(neighborDirection, 1.0 - moltenWeight)));
            const glm::dvec3 probeGlm{probeDirection.coordinateX, probeDirection.coordinateY,
                                      probeDirection.coordinateZ};
            std::uint32_t hint = surfaceExplorer::invalidDelaunayTriangleHint;
            double planetaryElevation = 0.0;
            const auto sample = surfaceExplorer::samplePlanetarySurfaceWithHint(shorelinePlanetary, probeGlm, hint,
                                                                                &planetaryElevation);
            const double resolvedBulkTemperature = surfaceExplorer::resolveAuthoritativeMoltenBulkTemperatureKelvin(
                static_cast<double>(sample.surfaceTemperatureKelvin),
                static_cast<double>(sample.solidusTemperatureKelvin),
                static_cast<double>(sample.liquidusTemperatureKelvin),
                static_cast<double>(sample.mobileFluidDepthMeters), static_cast<double>(sample.liquidMassFraction),
                static_cast<double>(sample.meltPercolationThreshold));
            const auto moltenCrust = surfaceExplorer::evaluateMagmaOceanCrust(
                surfaceExplorer::MagmaOceanCrustQuery{
                    .surfaceDirectionUnit = probeGlm,
                    .planetRadiusMeters = radiusMeters,
                    .bulkTemperatureKelvin = resolvedBulkTemperature,
                    .solidusTemperatureKelvin = static_cast<double>(sample.solidusTemperatureKelvin),
                    .liquidusTemperatureKelvin = static_cast<double>(sample.liquidusTemperatureKelvin),
                    .mobileDepthMeters = static_cast<double>(sample.mobileFluidDepthMeters),
                    .liquidMassFraction = static_cast<double>(sample.liquidMassFraction),
                    .meltPercolationThreshold = static_cast<double>(sample.meltPercolationThreshold),
                    .worldCrustSeed = surfaceExplorer::derivePlanetaryBasaltCrustSeed(shorelinePlanetary.planetSeed),
                    .hasNearbyMoltenFluid = sample.hasNearbyMoltenFluid,
                },
                sample.matteAlbedoRgb);
            const bool activeMoltenRelief = std::abs(moltenCrust.elevationDeltaMeters) > 1.0e-6;
            const bool activeSolidifiedRelief = std::abs(planetaryElevation) > 1.0e-6;
            if (activeMoltenRelief && activeSolidifiedRelief) {
                std::fprintf(stderr,
                             "[FAIL] UnifiedSurfaceReliefTests: shoreline double-application at w=%.3f "
                             "phi=%.3f solidified=%.4f m molten=%.4f m\n",
                             moltenWeight, static_cast<double>(sample.liquidMassFraction), planetaryElevation,
                             moltenCrust.elevationDeltaMeters);
                return false;
            }
        }
    }

    // Sub-percolation mush phase-ramp locality check: even when hasAuthoritativeMoltenSurface == false (no cell >
    // 0.40), cooling mush cells must still obey the [0.24, 0.38] phase ramp with zero global snap when a distant cell
    // cools from 0.45 (hasAuthoritativeMoltenSurface == true) to 0.39 (hasAuthoritativeMoltenSurface == false).
    {
        auto mushOnlyColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*solidifiedColumns);
        mushOnlyColumns->revision += 2U;
        std::fill(mushOnlyColumns->surfaceLiquidFraction.begin(), mushOnlyColumns->surfaceLiquidFraction.end(), 0.35);
        mushOnlyColumns->surfaceLiquidFraction[0U] = 0.39;
        const std::uint32_t distantCellIndex = static_cast<std::uint32_t>(mushOnlyColumns->columnCount() - 1U);
        mushOnlyColumns->surfaceLiquidFraction[distantCellIndex] = 0.39;

        auto mushWithDistantMoltenColumns =
            std::make_shared<simulation::planetColumns::PlanetColumns>(*mushOnlyColumns);
        mushWithDistantMoltenColumns->revision += 1U;
        mushWithDistantMoltenColumns->surfaceLiquidFraction[distantCellIndex] = 0.45;
        mushWithDistantMoltenColumns->surfaceTemperatureKelvin[distantCellIndex] = 1750.0;

        auto mushOnlySample =
            std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
        mushOnlySample->columns = mushOnlyColumns;
        planetRun::Snapshot mushOnlySnapshot = baseSnapshot;
        mushOnlySnapshot.sample = mushOnlySample;

        auto mushMoltenSample =
            std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
        mushMoltenSample->columns = mushWithDistantMoltenColumns;
        planetRun::Snapshot mushMoltenSnapshot = baseSnapshot;
        mushMoltenSnapshot.sample = mushMoltenSample;

        const auto mushOnlyRelief = surfaceExplorer::prepareSurfaceRelief(mushOnlySnapshot);
        const auto mushMoltenRelief = surfaceExplorer::prepareSurfaceRelief(mushMoltenSnapshot);
        if (!mushOnlyRelief || !mushOnlyRelief->planetaryCells || !mushMoltenRelief ||
            !mushMoltenRelief->planetaryCells || mushOnlyRelief->planetaryCells->hasAuthoritativeMoltenSurface ||
            !mushMoltenRelief->planetaryCells->hasAuthoritativeMoltenSurface) {
            std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: unexpected molten flag on mush locality check\n");
            return false;
        }

        const auto mushOriginDatum = surfaceExplorer::sampleAuthoritativeSurfaceDatum(mushOnlySnapshot, origin);
        if (std::abs(mushOriginDatum.elevationMeters) > 1.0e-9) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: phi=0.39 mush cell snapped to non-zero relief (%.6f m)\n",
                         mushOriginDatum.elevationMeters);
            return false;
        }
        const std::uint32_t probeCellIndex = grid.cellNeighborIndices[0U][0U];
        const core::Vector3Double probeDirection = grid.cellDirections[probeCellIndex];
        const glm::dvec3 probeGlm{probeDirection.coordinateX, probeDirection.coordinateY, probeDirection.coordinateZ};
        std::uint32_t hintOnly = surfaceExplorer::invalidDelaunayTriangleHint;
        std::uint32_t hintMolten = surfaceExplorer::invalidDelaunayTriangleHint;
        double elevationOnly = 0.0;
        double elevationMolten = 0.0;
        static_cast<void>(surfaceExplorer::samplePlanetarySurfaceWithHint(*mushOnlyRelief->planetaryCells, probeGlm,
                                                                          hintOnly, &elevationOnly));
        static_cast<void>(surfaceExplorer::samplePlanetarySurfaceWithHint(*mushMoltenRelief->planetaryCells, probeGlm,
                                                                          hintMolten, &elevationMolten));
        const auto datumOnly = surfaceExplorer::sampleAuthoritativeSurfaceDatum(mushOnlySnapshot, probeDirection);
        const auto datumMolten = surfaceExplorer::sampleAuthoritativeSurfaceDatum(mushMoltenSnapshot, probeDirection);
        const auto unifiedOnly = surfaceExplorer::UnifiedAuthoritativeElevationSampler::create(mushOnlySnapshot);
        const auto unifiedMolten = surfaceExplorer::UnifiedAuthoritativeElevationSampler::create(mushMoltenSnapshot);
        std::uint32_t unifiedHintOnly = surfaceExplorer::invalidDelaunayTriangleHint;
        std::uint32_t unifiedHintMolten = surfaceExplorer::invalidDelaunayTriangleHint;
        const double unifiedElevationOnly = unifiedOnly.sampleElevationMeters(probeGlm, unifiedHintOnly);
        const double unifiedElevationMolten = unifiedMolten.sampleElevationMeters(probeGlm, unifiedHintMolten);
        if (std::abs(elevationOnly - elevationMolten) > 1.0e-9 ||
            std::abs(datumOnly.elevationMeters - datumMolten.elevationMeters) > 1.0e-9 ||
            std::abs(elevationOnly - datumOnly.elevationMeters) > 1.0e-9 ||
            std::abs(unifiedElevationOnly - unifiedElevationMolten) > 1.0e-9 ||
            std::abs(elevationOnly - unifiedElevationOnly) > 1.0e-9) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: non-local mush phase snap only=%.6f molten=%.6f "
                         "datumOnly=%.6f unifiedOnly=%.6f\n",
                         elevationOnly, elevationMolten, datumOnly.elevationMeters, unifiedElevationOnly);
            return false;
        }
    }

    // Differentiated felsic continental crust (felsicSilicateFraction > 0.55) must receive exact zero basalt plates.
    auto felsicColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*solidifiedColumns);
    felsicColumns->revision += 1U;
    for (std::size_t index = 0U; index < felsicColumns->felsicMassKilograms.size(); ++index) {
        felsicColumns->felsicMassKilograms[index] = 3.0 * std::max(felsicColumns->basaltMassKilograms[index], 1.0);
    }
    auto felsicSample = std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
    felsicSample->columns = felsicColumns;
    planetRun::Snapshot felsicSnapshot = baseSnapshot;
    felsicSnapshot.sample = felsicSample;
    const auto felsicRelief = surfaceExplorer::prepareSurfaceRelief(felsicSnapshot);
    if (!felsicRelief || !felsicRelief->planetaryCells || felsicRelief->planetaryCells->hasSolidifiedBasaltCrust) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: felsic continent unexpectedly activated basalt rafts\n");
        return false;
    }
    const auto felsicDatum = surfaceExplorer::sampleAuthoritativeSurfaceDatum(felsicSnapshot, origin);
    auto felsicNoLandformsPlanetary = *felsicRelief->planetaryCells;
    felsicNoLandformsPlanetary.processFields.valid = false;
    std::uint32_t felsicHint = surfaceExplorer::invalidDelaunayTriangleHint;
    double felsicNoLandformsElevation = 0.0;
    static_cast<void>(surfaceExplorer::samplePlanetarySurfaceWithHint(
        felsicNoLandformsPlanetary, glm::dvec3{origin.coordinateX, origin.coordinateY, origin.coordinateZ}, felsicHint,
        &felsicNoLandformsElevation));
    std::uint32_t felsicFullHint = surfaceExplorer::invalidDelaunayTriangleHint;
    double felsicFullElevation = 0.0;
    static_cast<void>(surfaceExplorer::samplePlanetarySurfaceWithHint(
        *felsicRelief->planetaryCells, glm::dvec3{origin.coordinateX, origin.coordinateY, origin.coordinateZ},
        felsicFullHint, &felsicFullElevation));
    if (std::abs(felsicNoLandformsElevation) > 1.0e-9 ||
        std::abs(felsicDatum.elevationMeters - felsicFullElevation) > 1.0e-12) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: felsic continent basalt suppression or parity failed "
                     "(noLandforms=%.6f m datum=%.6f m full=%.6f m)\n",
                     felsicNoLandformsElevation, felsicDatum.elevationMeters, felsicFullElevation);
        return false;
    }
    return true;
}

bool checkLiquidSeismicAndHotWorldBolidePhysics() {
    // 1. Liquid phase (magma ocean) has strictly zero shear rigidity (mu == 0, v_S == 0, v_R == 0) and propagates
    // P-waves
    //    only with positive primary ground acceleration, zero shear/Rayleigh arrivals, and zero dynamic shear stress.
    const auto liquidElastic = seismicMechanics::computeElasticWaveSpeedsFromEquationOfState(
        2800.0, 3.0e10, 0.0, 0.0, 0.0, 0.0, glm::vec3{0.05f, 0.04f, 0.04f}, true);
    if (liquidElastic.shearModulusPascals != 0.0 || liquidElastic.shearWaveSpeedMetersPerSecond != 0.0 ||
        liquidElastic.rayleighWaveSpeedMetersPerSecond != 0.0 ||
        !(liquidElastic.primaryWaveSpeedMetersPerSecond > 2000.0)) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: liquid elastic speeds violated zero-shear physics "
                     "(shearModulus=%.3f primarySpeed=%.1f shearSpeed=%.1f rayleighSpeed=%.1f)\n",
                     liquidElastic.shearModulusPascals, liquidElastic.primaryWaveSpeedMetersPerSecond,
                     liquidElastic.shearWaveSpeedMetersPerSecond, liquidElastic.rayleighWaveSpeedMetersPerSecond);
        return false;
    }

    seismicMechanics::SeismicWaveEvent liquidWave{};
    liquidWave.originTimestamp = surfaceBolides::ExactBolideTimestamp{1000, 0.0};
    liquidWave.epicenterDirectionUnit = glm::dvec3{0.0, 1.0, 0.0};
    liquidWave.planetRadiusMeters = 6'371'000.0;
    liquidWave.radiatedSeismicEnergyJoules = 1.0e15;
    liquidWave.momentMagnitude = 6.0;
    liquidWave.seismicMomentNewtonMeters = seismicMechanics::computeSeismicMomentFromMagnitude(6.0);
    liquidWave.dominantFrequencyHertz = 0.5;
    liquidWave.primaryWaveSpeedMetersPerSecond = liquidElastic.primaryWaveSpeedMetersPerSecond;
    liquidWave.shearWaveSpeedMetersPerSecond = 0.0;
    liquidWave.rayleighWaveSpeedMetersPerSecond = 0.0;
    liquidWave.crustDensityKilogramsPerCubicMeter = liquidElastic.densityKilogramsPerCubicMeter;

    const glm::dvec3 observerDirection = glm::normalize(glm::dvec3{0.001, 1.0, 0.0});
    const double arcDistanceMeters =
        liquidWave.planetRadiusMeters *
        std::acos(std::clamp(glm::dot(observerDirection, liquidWave.epicenterDirectionUnit), -1.0, 1.0));
    const auto arrivals = seismicMechanics::computeSeismicWaveArrivalTimesSeconds(liquidWave, arcDistanceMeters);
    if (!(arrivals.primaryWaveSeconds > 0.0) || std::isfinite(arrivals.shearWaveSeconds) ||
        std::isfinite(arrivals.rayleighWaveSeconds)) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: liquid seismic arrivals did not suppress shear/Rayleigh waves "
                     "(primarySeconds=%.3f shearSeconds=%.3f rayleighSeconds=%.3f)\n",
                     arrivals.primaryWaveSeconds, arrivals.shearWaveSeconds, arrivals.rayleighWaveSeconds);
        return false;
    }
    const auto motionAtPrimary = seismicMechanics::evaluateSingleSeismicWaveMotion(
        liquidWave, surfaceBolides::ExactBolideTimestamp{1000, arrivals.primaryWaveSeconds + 0.5}, observerDirection,
        glm::dvec3{1.0, 0.0, 0.0}, observerDirection, glm::dvec3{0.0, 0.0, 1.0});
    if (!motionAtPrimary.primaryWaveArrived || motionAtPrimary.shearWaveArrived ||
        motionAtPrimary.rayleighWaveArrived ||
        !std::isfinite(motionAtPrimary.peakGroundAccelerationMetersPerSecondSquared) ||
        !(motionAtPrimary.peakGroundAccelerationMetersPerSecondSquared > 0.0) ||
        motionAtPrimary.dynamicShearStressPascals != 0.0) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: liquid seismic P-wave propagation invalid "
                     "(primaryArrived=%d shearArrived=%d rayleighArrived=%d peakAcceleration=%.6f "
                     "dynamicShearStress=%.3f Pa)\n",
                     motionAtPrimary.primaryWaveArrived ? 1 : 0, motionAtPrimary.shearWaveArrived ? 1 : 0,
                     motionAtPrimary.rayleighWaveArrived ? 1 : 0,
                     motionAtPrimary.peakGroundAccelerationMetersPerSecondSquared,
                     motionAtPrimary.dynamicShearStressPascals);
        return false;
    }

    // 2. Hot 4000 K solid-cratering impact must execute computePeakShockCraterFloorTemperatureKelvin's std::clamp
    //    without std::clamp(lo > hi) UB and stay within [ambient + 450 K, ambient + 900 K].
    const auto catalog =
        simulation::crustalImpacts::resolveBolideSpeciesCatalog(simulation::thermodynamics::defaultComponentLaws());
    simulation::crustalImpacts::PhysicalBolideImpactEvent hotBolide{};
    hotBolide.projectileSpeciesKey = catalog.silicateChondriticSpeciesKey;
    hotBolide.projectileMassKilograms = 5.0e6;
    hotBolide.projectileDensityKilogramsPerCubicMeter = 3300.0;
    hotBolide.impactSpeedMetersPerSecond = 18'000.0;
    hotBolide.impactAngleRadians = 0.7853981633974483;
    hotBolide.kineticEnergyJoules = 0.5 * hotBolide.projectileMassKilograms * hotBolide.impactSpeedMetersPerSecond *
                                    hotBolide.impactSpeedMetersPerSecond;
    simulation::crustalImpacts::LocalImpactTargetProperties hotTarget{};
    hotTarget.targetDensityKilogramsPerCubicMeter = 2850.0;
    hotTarget.surfaceSkinTemperatureKelvin = 4000.0;
    hotTarget.structuralSolidusTemperatureKelvin = 4200.0;
    hotTarget.structuralLiquidusTemperatureKelvin = 4500.0;
    hotTarget.surfaceFluidMobilityFactor = 0.0;
    const auto hotResponse = simulation::crustalImpacts::computeBolideImpactResponse(hotBolide, hotTarget);
    if (!hotResponse.hitSolidCrust || !(hotResponse.finalRimDiameterMeters > 0.0)) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: 4000 K solid-cratering target did not excavate solid crater "
                     "(hitSolidCrust=%d finalRimDiameterMeters=%.3f)\n",
                     hotResponse.hitSolidCrust ? 1 : 0, hotResponse.finalRimDiameterMeters);
        return false;
    }
    const double peakShockTemperature =
        surfaceBolides::computePeakShockCraterFloorTemperatureKelvin(hotBolide, hotResponse, hotTarget);
    if (!std::isfinite(peakShockTemperature) || peakShockTemperature < hotTarget.surfaceSkinTemperatureKelvin + 450.0 ||
        peakShockTemperature > hotTarget.surfaceSkinTemperatureKelvin + 900.0) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: 4000 K solid-crater shock floor temperature invalid (%.2f K)\n",
                     peakShockTemperature);
        return false;
    }

    // 3. Low-speed (400 m/s < 588.24 m/s) airburst braking path must clamp terminal speed cleanly without UB.
    surfaceBolides::ActiveIncomingBolide lowSpeedAirburst{};
    lowSpeedAirburst.forecast.impactTimestamp = surfaceBolides::ExactBolideTimestamp{1000, 0.0};
    lowSpeedAirburst.forecast.impactDirectionUnit = {0.0, 1.0, 0.0};
    lowSpeedAirburst.forecast.projectileDiameterMeters = 2.0;
    lowSpeedAirburst.forecast.projectileDensityKilogramsPerCubicMeter = 3300.0;
    lowSpeedAirburst.forecast.impactSpeedMetersPerSecond = 400.0;
    lowSpeedAirburst.forecast.surfaceImpactSpeedMetersPerSecond = 0.0;
    lowSpeedAirburst.forecast.impactAngleRadians = 0.7853981633974483;
    lowSpeedAirburst.forecast.atmosphericEntryEvaluated = true;
    lowSpeedAirburst.forecast.airburstOccurred = true;
    lowSpeedAirburst.forecast.airburstAltitudeMeters = 12'000.0;
    lowSpeedAirburst.impactGroundWorldPositionMeters = glm::dvec3{0.0, 6'371'000.0 + 12'000.0, 0.0};
    lowSpeedAirburst.impactVelocityWorldMetersPerSecond = glm::dvec3{0.0, -400.0, 0.0};
    lowSpeedAirburst.atmosphericPressureScale = 1.0;
    lowSpeedAirburst.atmosphericScaleHeightMeters = 8'400.0;
    const glm::dvec3 lowSpeedApproachPosition = surfaceBolides::evaluateIncomingBolideWorldPositionMeters(
        lowSpeedAirburst, surfaceBolides::ExactBolideTimestamp{995, 0.0}, 9.81);
    const double lowSpeedTravelMeters = lowSpeedApproachPosition.y - lowSpeedAirburst.impactGroundWorldPositionMeters.y;
    if (!std::isfinite(lowSpeedApproachPosition.x) || !std::isfinite(lowSpeedApproachPosition.y) ||
        !std::isfinite(lowSpeedApproachPosition.z) || !(lowSpeedTravelMeters > 1'500.0) ||
        !(lowSpeedTravelMeters <= 2'000.01)) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: low-speed 400 m/s airburst braking produced invalid approach "
                     "displacement (%.3f m)\n",
                     lowSpeedTravelMeters);
        return false;
    }

    // 4. Superheated magma ocean crust must remain continuous across the 3200 K meltout threshold with zero -160 K
    //    foundering-slab dip or +160 K jump.
    const glm::vec3 baseBasaltAlbedo{0.085f, 0.082f, 0.080f};
    for (int timeStepIndex = 0; timeStepIndex < 16; ++timeStepIndex) {
        surfaceExplorer::MagmaOceanCrustQuery superheatedQuery{};
        superheatedQuery.surfaceDirectionUnit =
            glm::normalize(glm::dvec3{0.25 + 0.02 * static_cast<double>(timeStepIndex), 0.94, 0.18});
        superheatedQuery.planetRadiusMeters = 6'371'000.0;
        superheatedQuery.solidusTemperatureKelvin = 1'320.0;
        superheatedQuery.liquidusTemperatureKelvin = 1'520.0;
        superheatedQuery.mobileDepthMeters = 25.0;
        superheatedQuery.liquidMassFraction = 1.0;
        superheatedQuery.meltPercolationThreshold = 0.40;
        superheatedQuery.elapsedSeconds = 4.0 * static_cast<double>(timeStepIndex);
        superheatedQuery.filterWidthMeters = 0.50;
        superheatedQuery.worldCrustSeed = 0x5150ULL;
        superheatedQuery.hasNearbyMoltenFluid = true;

        superheatedQuery.bulkTemperatureKelvin = 3'198.0;
        const auto sampleAt3198 = surfaceExplorer::evaluateMagmaOceanCrust(superheatedQuery, baseBasaltAlbedo);
        superheatedQuery.bulkTemperatureKelvin = 3'199.0;
        const auto sampleAt3199 = surfaceExplorer::evaluateMagmaOceanCrust(superheatedQuery, baseBasaltAlbedo);
        superheatedQuery.bulkTemperatureKelvin = 3'201.0;
        const auto sampleAt3201 = surfaceExplorer::evaluateMagmaOceanCrust(superheatedQuery, baseBasaltAlbedo);
        if (!std::isfinite(sampleAt3198.surfaceTemperatureKelvin) ||
            !std::isfinite(sampleAt3199.surfaceTemperatureKelvin) ||
            !std::isfinite(sampleAt3201.surfaceTemperatureKelvin) || sampleAt3198.surfaceTemperatureKelvin < 3'190.0f ||
            sampleAt3199.surfaceTemperatureKelvin < 3'190.0f ||
            std::abs(sampleAt3201.surfaceTemperatureKelvin - sampleAt3198.surfaceTemperatureKelvin) > 10.0f ||
            std::abs(sampleAt3201.surfaceTemperatureKelvin - sampleAt3199.surfaceTemperatureKelvin) > 10.0f) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: magma ocean crust discontinuity near 3200 K meltout "
                         "(step=%d temperatureAt3198=%.2f K temperatureAt3199=%.2f K temperatureAt3201=%.2f K)\n",
                         timeStepIndex, sampleAt3198.surfaceTemperatureKelvin, sampleAt3199.surfaceTemperatureKelvin,
                         sampleAt3201.surfaceTemperatureKelvin);
            return false;
        }
    }
    return true;
}

bool checkBulkCrustPhaseAndRadiativeParity(const planetRun::Snapshot& baseSnapshot) {
    if (!baseSnapshot.sample || !baseSnapshot.sample->columns || !baseSnapshot.sample->columns->grid) {
        std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: missing base columns for bulk-crust phase checks\n");
        return false;
    }

    const auto& baseColumns = *baseSnapshot.sample->columns;
    const auto& grid = *baseColumns.grid;

    // (a) 100% molten metallic iron crust (2000 K, surfaceLiquidFraction == 1.0): PlanetView must report
    // liquidMassFraction == 1.0, ironComponent.liquidMassKilograms == ironMass, and exact enthalpy match with
    // crustInternalEnergyJoules.
    auto pureIronColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(baseColumns);
    pureIronColumns->revision += 1U;
    constexpr std::uint32_t pureIronColumnIndex = 2U;
    const double pureIronMassKilograms = simulation::planetColumns::referenceIronDensityKilogramsPerCubicMeter *
                                         5000.0 * grid.cellAreasSquareMeters[pureIronColumnIndex];
    const auto pureIronPhase = simulation::planetColumns::computeCrustPhaseProperties(0.0, 1.0);
    const double expectedPureIronEnthalpyJoules =
        pureIronMassKilograms * simulation::planetColumns::crustSpecificEnthalpyWithProperties(2000.0, pureIronPhase);
    pureIronColumns->basaltMassKilograms[pureIronColumnIndex] = 0.0;
    pureIronColumns->felsicMassKilograms[pureIronColumnIndex] = 0.0;
    pureIronColumns->surfaceIronMassKilograms[pureIronColumnIndex] = pureIronMassKilograms;
    pureIronColumns->surfaceTemperatureKelvin[pureIronColumnIndex] = 2000.0;
    pureIronColumns->crustTemperatureKelvin[pureIronColumnIndex] = 2000.0;
    pureIronColumns->surfaceLiquidFraction[pureIronColumnIndex] = 1.0;
    pureIronColumns->crustInternalEnergyJoules[pureIronColumnIndex] = expectedPureIronEnthalpyJoules;

    auto pureIronSample = std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
    pureIronSample->columns = pureIronColumns;
    planetRun::Snapshot pureIronSnapshot = baseSnapshot;
    pureIronSnapshot.sample = pureIronSample;

    const auto pureIronBulk =
        simulation::planetColumns::computeColumnCrustBulkProperties(*pureIronColumns, pureIronColumnIndex);
    const core::Vector3Double pureIronDirection = grid.cellDirections[pureIronColumnIndex];
    const auto pureIronDatum = surfaceExplorer::sampleAuthoritativeSurfaceDatum(pureIronSnapshot, pureIronDirection);
    const auto pureIronReading = planetView::inspectPosition(
        pureIronSnapshot, core::scaleVector(pureIronDirection, pureIronDatum.surfaceRadiusMeters -
                                                                   0.5 * pureIronBulk.totalThicknessMeters));
    if (!pureIronReading.occupied || pureIronReading.layerIndex != 2U ||
        std::abs(pureIronReading.liquidMassFraction - 1.0) > 1.0e-12 || pureIronReading.components.size() != 1U) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: 100%% molten iron crust PlanetView reading invalid "
                     "(occupied=%d layer=%u liquidFraction=%.6f components=%zu)\n",
                     pureIronReading.occupied ? 1 : 0, pureIronReading.layerIndex, pureIronReading.liquidMassFraction,
                     pureIronReading.components.size());
        return false;
    }
    const auto& ironComponentPhase = pureIronReading.components[0U];
    const double observedPureIronEnthalpyJoules =
        (ironComponentPhase.solidMassKilograms + ironComponentPhase.liquidMassKilograms) *
        ironComponentPhase.specificInternalEnergyJoulesPerKilogram;
    if (ironComponentPhase.component != simulation::thermodynamics::ironComponent ||
        std::abs(ironComponentPhase.solidMassKilograms) > 1.0e-12 * pureIronMassKilograms ||
        std::abs(ironComponentPhase.liquidMassKilograms - pureIronMassKilograms) > 1.0e-12 * pureIronMassKilograms ||
        std::abs(observedPureIronEnthalpyJoules - expectedPureIronEnthalpyJoules) >
            1.0e-12 * expectedPureIronEnthalpyJoules) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: 100%% molten iron crust component/enthalpy mismatch "
                     "(liquidMass=%.6e expected=%.6e enthalpy=%.6e expectedEnthalpy=%.6e)\n",
                     ironComponentPhase.liquidMassKilograms, pureIronMassKilograms, observedPureIronEnthalpyJoules,
                     expectedPureIronEnthalpyJoules);
        return false;
    }

    // (b) 50% iron + 50% basalt crust (surfaceLiquidFraction == 0.60): BuildAuthoritativeCrustalReliefData and
    // ReadSurfaceColumnProperties must both agree on 0.60 with zero split molten-fluid vs solidified-overlay state.
    auto halfIronColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(baseColumns);
    halfIronColumns->revision += 1U;
    const auto halfIronPhase = simulation::planetColumns::computeCrustPhaseProperties(0.0, 0.50);
    const double halfIronTemperatureKelvin =
        halfIronPhase.solidusTemperatureKelvin +
        0.60 * (halfIronPhase.liquidusTemperatureKelvin - halfIronPhase.solidusTemperatureKelvin);
    const double halfIronSpecificEnthalpy =
        simulation::planetColumns::crustSpecificEnthalpyWithProperties(halfIronTemperatureKelvin, halfIronPhase);
    for (std::uint32_t columnIndex = 0U; columnIndex < halfIronColumns->columnCount(); ++columnIndex) {
        const double basaltMass = std::max(halfIronColumns->basaltMassKilograms[columnIndex], 1.0e12);
        halfIronColumns->basaltMassKilograms[columnIndex] = basaltMass;
        halfIronColumns->felsicMassKilograms[columnIndex] = 0.0;
        halfIronColumns->surfaceIronMassKilograms[columnIndex] = basaltMass;
        halfIronColumns->surfaceLiquidFraction[columnIndex] = 0.60;
        halfIronColumns->surfaceTemperatureKelvin[columnIndex] = halfIronTemperatureKelvin;
        halfIronColumns->crustTemperatureKelvin[columnIndex] = halfIronTemperatureKelvin;
        halfIronColumns->crustInternalEnergyJoules[columnIndex] = (2.0 * basaltMass) * halfIronSpecificEnthalpy;
    }
    auto halfIronSample = std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
    halfIronSample->columns = halfIronColumns;
    planetRun::Snapshot halfIronSnapshot = baseSnapshot;
    halfIronSnapshot.sample = halfIronSample;

    constexpr std::uint32_t halfIronColumnIndex = 3U;
    const auto halfIronSurfaceProperties =
        surfaceExplorer::readSurfaceColumnProperties(halfIronSnapshot, halfIronColumnIndex);
    const auto halfIronReliefData =
        surfaceExplorer::buildAuthoritativeCrustalReliefData(halfIronSnapshot, nullptr, false);
    const auto& halfIronRelief = halfIronReliefData.relief;
    if (std::abs(halfIronSurfaceProperties.ironFraction - 0.50) > 1.0e-9 ||
        std::abs(halfIronSurfaceProperties.liquidFraction - 0.60) > 1.0e-9 ||
        std::abs(static_cast<double>(halfIronRelief.cellLiquidMassFractions[halfIronColumnIndex]) - 0.60) > 1.0e-5 ||
        halfIronRelief.cellHasNearbyMoltenFluid[halfIronColumnIndex] == 0U ||
        !(halfIronRelief.cellMobileFluidDepthMeters[halfIronColumnIndex] > 0.0f) ||
        !halfIronRelief.hasAuthoritativeMoltenSurface || halfIronRelief.hasSolidifiedBasaltCrust) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: 50%% iron + 50%% basalt crust phase mismatch "
                     "(surfaceLiquid=%.6f reliefLiquid=%.6f hasMolten=%d hasSolidified=%d)\n",
                     halfIronSurfaceProperties.liquidFraction,
                     static_cast<double>(halfIronRelief.cellLiquidMassFractions[halfIronColumnIndex]),
                     halfIronRelief.hasAuthoritativeMoltenSurface ? 1 : 0,
                     halfIronRelief.hasSolidifiedBasaltCrust ? 1 : 0);
        return false;
    }

    // (c) 2400 K magma-ocean planet: ReadPlanetThermodynamics.liquidMassFraction must include molten 3 GPa mantle +
    // crust (~65-75% planetary liquid fraction, agreeing with PlanetView).
    const auto magmaOceanInventory = planetDiagnostics::readPlanetInventory(baseSnapshot.columns());
    if (!magmaOceanInventory.thermodynamics || magmaOceanInventory.thermodynamics->liquidMassFraction < 0.65 ||
        magmaOceanInventory.thermodynamics->liquidMassFraction > 0.75) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: 2400 K magma-ocean planetary liquid fraction out of range "
                     "(observed=%.6f, expected 0.65..0.75)\n",
                     magmaOceanInventory.thermodynamics ? magmaOceanInventory.thermodynamics->liquidMassFraction
                                                        : -1.0);
        return false;
    }
    const core::Vector3Double magmaProbeDirection = grid.cellDirections[0U];
    const auto magmaSurfaceDatum = surfaceExplorer::sampleAuthoritativeSurfaceDatum(baseSnapshot, magmaProbeDirection);
    const auto magmaCrustReading = planetView::inspectPosition(
        baseSnapshot, core::scaleVector(magmaProbeDirection, magmaSurfaceDatum.surfaceRadiusMeters - 100.0));
    const auto magmaMantleReading = planetView::inspectPosition(
        baseSnapshot, core::scaleVector(magmaProbeDirection, magmaSurfaceDatum.surfaceRadiusMeters - 500'000.0));
    const auto magmaCoreReading = planetView::inspectPosition(baseSnapshot, core::Vector3Double{0.0, 0.0, 0.0});
    if (!magmaCrustReading.occupied || magmaCrustReading.layerIndex != 2U ||
        std::abs(magmaCrustReading.liquidMassFraction - 1.0) > 1.0e-9 || !magmaMantleReading.occupied ||
        magmaMantleReading.layerIndex != 1U || std::abs(magmaMantleReading.liquidMassFraction - 1.0) > 1.0e-9 ||
        !magmaCoreReading.occupied || !magmaCoreReading.isCentralCore || magmaCoreReading.liquidMassFraction != 0.0) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: 2400 K magma-ocean PlanetView radial phase mismatch "
                     "(crustLiquid=%.4f mantleLiquid=%.4f coreLiquid=%.4f)\n",
                     magmaCrustReading.liquidMassFraction, magmaMantleReading.liquidMassFraction,
                     magmaCoreReading.liquidMassFraction);
        return false;
    }

    // (d) Day-Time vs Deep-Time radiative skin parity: iron in bare Bond albedo & emissivity, atmospheric shortwave
    // albedo composition without overwriting local bare albedo, and exp(-tau_IR) emissivity taper toward 0.94.
    const double expectedBareIronBasaltAlbedo =
        0.50 * simulation::thermodynamics::basaltEquationOfState.surfaceBondAlbedo +
        0.50 * simulation::thermodynamics::ironEquationOfState.surfaceBondAlbedo;
    const double expectedBareIronBasaltEmissivity =
        0.50 * simulation::thermodynamics::basaltEquationOfState.surfaceThermalEmissivity +
        0.50 * simulation::thermodynamics::ironEquationOfState.surfaceThermalEmissivity;

    auto vacuumHalfIronColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*halfIronColumns);
    vacuumHalfIronColumns->parameters.enableAtmosphere = false;
    vacuumHalfIronColumns->revision += 1U;
    auto vacuumHalfIronSample =
        std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
    vacuumHalfIronSample->columns = vacuumHalfIronColumns;
    planetRun::Snapshot vacuumHalfIronSnapshot = halfIronSnapshot;
    vacuumHalfIronSnapshot.sample = vacuumHalfIronSample;
    const auto vacuumFlowColumn =
        surfaceFlowPatch::readAuthoritativeFlowColumnData(vacuumHalfIronSnapshot, halfIronColumnIndex);
    if (!vacuumFlowColumn.valid ||
        std::abs(vacuumFlowColumn.mixture.surfaceAlbedo - expectedBareIronBasaltAlbedo) > 1.0e-12 ||
        std::abs(vacuumFlowColumn.mixture.surfaceEmissivity - expectedBareIronBasaltEmissivity) > 1.0e-12) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: vacuum iron+basalt bare albedo/emissivity mismatch "
                     "(albedo=%.6f expected=%.6f emissivity=%.6f expected=%.6f)\n",
                     vacuumFlowColumn.mixture.surfaceAlbedo, expectedBareIronBasaltAlbedo,
                     vacuumFlowColumn.mixture.surfaceEmissivity, expectedBareIronBasaltEmissivity);
        return false;
    }

    auto atmosphereHalfIronColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*halfIronColumns);
    atmosphereHalfIronColumns->parameters.enableAtmosphere = true;
    atmosphereHalfIronColumns->revision += 1U;
    const double gravityMetersPerSecondSquared =
        atmosphereHalfIronColumns->parameters.surfaceGravityMetersPerSecondSquared;
    const double planetRadiusMeters = atmosphereHalfIronColumns->parameters.referenceRadiusMeters;
    const double planetSurfaceAreaSquareMeters = 4.0 * std::numbers::pi * planetRadiusMeters * planetRadiusMeters;
    atmosphereHalfIronColumns->atmosphere = {};
    atmosphereHalfIronColumns->atmosphere.atmosphericNitrogenMassKilograms =
        (1.0e5 * planetSurfaceAreaSquareMeters) / gravityMetersPerSecondSquared;
    atmosphereHalfIronColumns->atmosphere.atmosphericCarbonDioxideMassKilograms =
        (5.0e5 * planetSurfaceAreaSquareMeters) / gravityMetersPerSecondSquared;
    simulation::columnAtmosphere::refreshDerivedAtmosphereState(
        atmosphereHalfIronColumns->atmosphere, gravityMetersPerSecondSquared, planetSurfaceAreaSquareMeters, 300.0,
        simulation::thermodynamics::basaltEquationOfState.surfaceBondAlbedo);
    auto atmosphereHalfIronSample =
        std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
    atmosphereHalfIronSample->columns = atmosphereHalfIronColumns;
    planetRun::Snapshot atmosphereHalfIronSnapshot = halfIronSnapshot;
    atmosphereHalfIronSnapshot.sample = atmosphereHalfIronSample;
    atmosphereHalfIronSnapshot.balance.meanSurfaceTemperatureKelvin = 300.0;

    const auto atmosphereRadiative = simulation::columnAtmosphere::evaluateAtmosphericRadiativeProperties(
        atmosphereHalfIronColumns->atmosphere, gravityMetersPerSecondSquared, 300.0, expectedBareIronBasaltAlbedo);
    const double expectedCombinedBondAlbedo =
        std::clamp(1.0 - (1.0 - expectedBareIronBasaltAlbedo) * (1.0 - atmosphereRadiative.atmosphericShortwaveAlbedo),
                   expectedBareIronBasaltAlbedo, std::max(expectedBareIronBasaltAlbedo, 0.72));
    const double opticalDepth = atmosphereHalfIronColumns->atmosphere.infraredOpticalDepth;
    const double infraredTransmission = std::exp(-std::min(std::max(opticalDepth, 0.0), 80.0));
    const double expectedTaperedEmissivity =
        expectedBareIronBasaltEmissivity * infraredTransmission +
        simulation::columnAtmosphere::atmosphericPhotosphereReferenceEmissivity * (1.0 - infraredTransmission);
    const double expectedEffectiveEmissivity =
        std::max(1.0e-5, expectedTaperedEmissivity /
                             std::max(atmosphereHalfIronColumns->atmosphere.greenhouseBlanketingFactor, 1.0));
    const auto atmosphereFlowColumn =
        surfaceFlowPatch::readAuthoritativeFlowColumnData(atmosphereHalfIronSnapshot, halfIronColumnIndex);
    const double directEffectiveEmissivity = surfaceFlowPatch::computeEffectiveRadiativeEmissivity(
        expectedBareIronBasaltEmissivity, atmosphereFlowColumn.greenhouseBlanketingFactor, opticalDepth);
    const double flowCellEffectiveEmissivity = surfaceFlowPatch::computeEffectiveRadiativeEmissivity(
        atmosphereFlowColumn.mixture.surfaceEmissivity, atmosphereFlowColumn.greenhouseBlanketingFactor);
    if (!atmosphereFlowColumn.valid ||
        !(atmosphereFlowColumn.mixture.surfaceAlbedo > atmosphereHalfIronColumns->atmosphere.effectiveBondAlbedo) ||
        std::abs(atmosphereFlowColumn.mixture.surfaceAlbedo - expectedCombinedBondAlbedo) > 1.0e-12 ||
        std::abs(atmosphereFlowColumn.mixture.surfaceEmissivity - expectedTaperedEmissivity) > 1.0e-12 ||
        std::abs(directEffectiveEmissivity - expectedEffectiveEmissivity) > 1.0e-12 ||
        std::abs(flowCellEffectiveEmissivity - expectedEffectiveEmissivity) > 1.0e-12) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: atmospheric radiative skin parity mismatch "
                     "(albedo=%.6f expectedAlbedo=%.6f taperedEmissivity=%.6f expectedTapered=%.6f "
                     "effectiveDirect=%.6f effectiveCell=%.6f expectedEffective=%.6f)\n",
                     atmosphereFlowColumn.mixture.surfaceAlbedo, expectedCombinedBondAlbedo,
                     atmosphereFlowColumn.mixture.surfaceEmissivity, expectedTaperedEmissivity,
                     directEffectiveEmissivity, flowCellEffectiveEmissivity, expectedEffectiveEmissivity);
        return false;
    }

    // (e) Day-Time crater gravity pass-through: buildPersistentBolideCraterEdit must forward local surface gravity into
    // prepareObliqueCraterGeometry so peak-ring transition scales with planetary gravity instead of defaulting to
    // Earth.
    const auto speciesCatalog =
        simulation::crustalImpacts::resolveBolideSpeciesCatalog(simulation::thermodynamics::defaultComponentLaws());
    surfaceBolides::UpcomingBolideForecast lunarCraterForecast{};
    lunarCraterForecast.eventIdentifier = 777U;
    lunarCraterForecast.impactDirectionUnit = {0.0, 1.0, 0.0};
    lunarCraterForecast.predictedCrater.centerDirectionY = 1.0F;
    lunarCraterForecast.predictedCrater.rimRadiusMeters = 50'000.0F;
    lunarCraterForecast.predictedCrater.excavationDepthMeters = 2'500.0F;
    lunarCraterForecast.predictedCrater.rimHeightMeters = 800.0F;
    lunarCraterForecast.predictedCrater.complexityBlend = 1.0F;
    lunarCraterForecast.predictedCrater.impactAngleRadians = 0.78539816F;
    constexpr double lunarGravityMetersPerSecondSquared = 1.62;
    const auto lunarCraterEdit = surfaceBolides::buildPersistentBolideCraterEdit(
        lunarCraterForecast, 1'737'400.0, 250.0, speciesCatalog, lunarGravityMetersPerSecondSquared);
    const double expectedLunarPeakRingBlend =
        simulation::crustalImpacts::computePeakRingBlend(100'000.0, lunarGravityMetersPerSecondSquared);
    const double earthPeakRingBlend = simulation::crustalImpacts::computePeakRingBlend(100'000.0, 9.80665);
    if (std::abs(lunarCraterEdit.preparedGeometry.preparedGravityMetersPerSecondSquared -
                 lunarGravityMetersPerSecondSquared) > 1.0e-12 ||
        std::abs(lunarCraterEdit.preparedGeometry.peakRingBlend - expectedLunarPeakRingBlend) > 1.0e-12 ||
        !(earthPeakRingBlend > lunarCraterEdit.preparedGeometry.peakRingBlend + 0.5)) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: Day-Time crater gravity pass-through mismatch "
                     "(preparedGravity=%.4f lunarPeakRing=%.6f expectedLunar=%.6f earthPeakRing=%.6f)\n",
                     lunarCraterEdit.preparedGeometry.preparedGravityMetersPerSecondSquared,
                     lunarCraterEdit.preparedGeometry.peakRingBlend, expectedLunarPeakRingBlend, earthPeakRingBlend);
        return false;
    }

    // (f) EvaluateShallowMeltAvailability must use bulk crust thickness continuously across silicateMass -> 0+
    // (no jump discontinuity between 1 mm basalt + 5 km molten iron vs 0 m basalt + 5 km molten iron).
    auto traceBasaltIronColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(baseColumns);
    traceBasaltIronColumns->revision += 2U;
    const double cellArea = grid.cellAreasSquareMeters[0U];
    const double traceIronMass =
        5'000.0 * simulation::planetColumns::referenceIronDensityKilogramsPerCubicMeter * cellArea;
    const double traceBasaltMass =
        0.001 * simulation::planetColumns::referenceBasaltDensityKilogramsPerCubicMeter * cellArea;
    const double traceTotalMass = traceIronMass + traceBasaltMass;
    const auto tracePhase = simulation::planetColumns::computeCrustPhaseProperties(0.0, traceIronMass / traceTotalMass);
    const double traceTemperatureKelvin =
        tracePhase.solidusTemperatureKelvin +
        0.60 * (tracePhase.liquidusTemperatureKelvin - tracePhase.solidusTemperatureKelvin);
    traceBasaltIronColumns->basaltMassKilograms[0U] = traceBasaltMass;
    traceBasaltIronColumns->basaltThicknessMeters[0U] = 0.001;
    traceBasaltIronColumns->felsicMassKilograms[0U] = 0.0;
    traceBasaltIronColumns->felsicThicknessMeters[0U] = 0.0;
    traceBasaltIronColumns->surfaceIronMassKilograms[0U] = traceIronMass;
    traceBasaltIronColumns->surfaceLiquidFraction[0U] = 0.60;
    traceBasaltIronColumns->surfaceTemperatureKelvin[0U] = traceTemperatureKelvin;
    traceBasaltIronColumns->crustTemperatureKelvin[0U] = traceTemperatureKelvin;
    auto traceSample = std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
    traceSample->columns = traceBasaltIronColumns;
    planetRun::Snapshot traceSnapshot = baseSnapshot;
    traceSnapshot.sample = traceSample;

    const glm::dvec3 zeroCellDirection{grid.cellDirections[0U].coordinateX, grid.cellDirections[0U].coordinateY,
                                       grid.cellDirections[0U].coordinateZ};
    const auto traceMeltSample =
        seismicMechanics::sampleAuthoritativeShallowMeltAvailability(&traceSnapshot, nullptr, zeroCellDirection);

    auto zeroBasaltIronColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*traceBasaltIronColumns);
    zeroBasaltIronColumns->revision += 1U;
    zeroBasaltIronColumns->basaltMassKilograms[0U] = 0.0;
    zeroBasaltIronColumns->basaltThicknessMeters[0U] = 0.0;
    auto zeroBasaltSample = std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
    zeroBasaltSample->columns = zeroBasaltIronColumns;
    planetRun::Snapshot zeroBasaltSnapshot = baseSnapshot;
    zeroBasaltSnapshot.sample = zeroBasaltSample;
    const auto zeroBasaltMeltSample =
        seismicMechanics::sampleAuthoritativeShallowMeltAvailability(&zeroBasaltSnapshot, nullptr, zeroCellDirection);

    if (!traceMeltSample.hasAuthoritativeShallowMelt || !zeroBasaltMeltSample.hasAuthoritativeShallowMelt ||
        std::abs(traceMeltSample.availableMeltThicknessMeters - 2.0) > 1.0e-12 ||
        std::abs(zeroBasaltMeltSample.availableMeltThicknessMeters - 2.0) > 1.0e-12) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: EvaluateShallowMeltAvailability continuity failed across "
                     "silicateMass -> 0+ (traceBasalt=%.6f m zeroBasalt=%.6f m)\n",
                     traceMeltSample.availableMeltThicknessMeters, zeroBasaltMeltSample.availableMeltThicknessMeters);
        return false;
    }

    return true;
}

[[nodiscard]] bool checkOceanAndSeaIceReliefAndLayerParity(const planetRun::Snapshot& baseSnapshot) {
    if (!baseSnapshot.sample || !baseSnapshot.sample->columns || !baseSnapshot.sample->columns->grid) {
        return false;
    }
    auto wetColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*baseSnapshot.sample->columns);
    const auto& grid = *wetColumns->grid;
    const std::uint32_t cellCount = wetColumns->columnCount();
    constexpr double waterDensity = simulation::planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    constexpr double seaIceDensity = simulation::columnHydrosphere::seaIceDensityKilogramsPerCubicMeter;

    // Sculpt three distinct zones:
    //  - Dry sub-zero depression (x < -0.35): bedrock = -2500 m, waterMass = 0 kg -> MUST render dry rock (zero blue!).
    //  - Warm liquid ocean (x > +0.35, y < 0.35): bedrock = -2000 m, waterDepth = 2000 m, equipotential = 0.0 m.
    //  - Frozen polar ocean (x > +0.35, y >= 0.35): bedrock = -2000 m, waterDepth = 2000 m, iceThickness = 4.0 m, 85%
    //  cover.
    std::uint32_t drySubZeroCell = cellCount;
    std::uint32_t warmOceanCell = cellCount;
    std::uint32_t frozenPolarCell = cellCount;
    double bestDryX = 1.0;
    double bestWarmX = -1.0;
    double bestPolarY = -1.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double area = grid.cellAreasSquareMeters[cellIndex];
        wetColumns->surfaceLiquidFraction[cellIndex] = 0.0;
        wetColumns->waterMassKilograms[cellIndex] = 0.0;
        wetColumns->surfaceIceMassKilograms[cellIndex] = 0.0;
        wetColumns->surfaceIceFraction[cellIndex] = 0.0;
        if (direction.coordinateX < -0.35) {
            wetColumns->elevationMeters[cellIndex] = -2500.0;
            wetColumns->surfaceTemperatureKelvin[cellIndex] = 250.0;
            if (direction.coordinateX < bestDryX) {
                bestDryX = direction.coordinateX;
                drySubZeroCell = cellIndex;
            }
        } else if (direction.coordinateX > 0.35) {
            wetColumns->elevationMeters[cellIndex] = -2000.0;
            wetColumns->waterMassKilograms[cellIndex] = 2000.0 * area * waterDensity;
            if (direction.coordinateY >= 0.35) {
                wetColumns->surfaceTemperatureKelvin[cellIndex] = 250.0;
                wetColumns->surfaceIceMassKilograms[cellIndex] = 4.0 * area * seaIceDensity;
                wetColumns->surfaceIceFraction[cellIndex] = 0.85;
                if (direction.coordinateY > bestPolarY) {
                    bestPolarY = direction.coordinateY;
                    frozenPolarCell = cellIndex;
                }
            } else {
                wetColumns->surfaceTemperatureKelvin[cellIndex] = 290.0;
                if (direction.coordinateX > bestWarmX) {
                    bestWarmX = direction.coordinateX;
                    warmOceanCell = cellIndex;
                }
            }
        } else {
            wetColumns->elevationMeters[cellIndex] = 1200.0;
            wetColumns->surfaceTemperatureKelvin[cellIndex] = 285.0;
        }
    }
    wetColumns->revision += 100U;
    if (drySubZeroCell >= cellCount || warmOceanCell >= cellCount || frozenPolarCell >= cellCount) {
        std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: failed to locate ocean/dry/polar cells\n");
        return false;
    }

    auto wetSample = std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
    wetSample->columns = wetColumns;
    planetRun::Snapshot wetSnapshot = baseSnapshot;
    wetSnapshot.sample = wetSample;

    // 1. Elevation layer must NEVER paint dry sub-zero terrain ocean blue.
    const auto elevationLayer = surfaceExplorer::buildElevationDiagnosticLayer(wetColumns->elevationMeters);
    const glm::vec3 dryElevationColor{elevationLayer.colorsAndScalars[drySubZeroCell]};
    if (dryElevationColor.b > dryElevationColor.r + 0.05f) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: dry sub-zero Elevation color is blue (%.3f,%.3f,%.3f)\n",
                     dryElevationColor.r, dryElevationColor.g, dryElevationColor.b);
        return false;
    }

    // 2. Pope & Fry (1997) depth transmittance + Case-1 subsurface reflectance (Morel & Prieur 1977; Gordon et al.
    // 1988) vs orbital hemisphere-averaged sky Fresnel (~0.06 open-ocean Bond albedo): shallow transmits turquoise,
    // deep 3D subsurface stays physically dark (deepColor.b < 0.04f), while orbital retains ~0.06 open-ocean albedo.
    const glm::vec3 brightSand{0.42f, 0.36f, 0.28f};
    const glm::vec3 dryColor = surfaceExplorer::evaluateOrbitalWaterAndIceAlbedoRgb(brightSand, 0.0, 0.0, 250.0);
    const glm::vec3 shallowColor = surfaceExplorer::evaluatePopeFryWaterAlbedoRgb(brightSand, 2.0);
    const glm::vec3 deepColor = surfaceExplorer::evaluatePopeFryWaterAlbedoRgb(brightSand, 2000.0);
    const glm::vec3 orbitalDeepColor =
        surfaceExplorer::evaluateOrbitalWaterAndIceAlbedoRgb(brightSand, 2000.0, 0.0, 288.0);
    const float orbitalDeepLuminance =
        0.2126f * orbitalDeepColor.r + 0.7152f * orbitalDeepColor.g + 0.0722f * orbitalDeepColor.b;
    if (glm::length(dryColor - brightSand) > 1.0e-6f || !(shallowColor.g > shallowColor.r) ||
        !(deepColor.b > deepColor.g && deepColor.g > deepColor.r && deepColor.b < shallowColor.b) ||
        !(deepColor.b < 0.04f) || !(orbitalDeepLuminance > 0.045f && orbitalDeepLuminance < 0.075f) ||
        !(orbitalDeepColor.b > deepColor.b + 0.08f)) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: Pope & Fry water depth optics invalid "
                     "(deep=(%.4f,%.4f,%.4f) orbital=(%.4f,%.4f,%.4f) orbitalY=%.4f)\n",
                     deepColor.r, deepColor.g, deepColor.b, orbitalDeepColor.r, orbitalDeepColor.g, orbitalDeepColor.b,
                     orbitalDeepLuminance);
        return false;
    }

    // 3. Water Depth & Sea Ice diagnostic layers strictly distinguish dry sub-zero, warm ocean, and frozen polar ice.
    const auto waterDepthLayer = surfaceExplorer::buildWaterDepthDiagnosticLayer(wetColumns.get(), cellCount);
    const auto seaIceLayer = surfaceExplorer::buildSeaIceDiagnosticLayer(wetColumns.get(), cellCount);
    if (waterDepthLayer.colorsAndScalars[drySubZeroCell].w != 0.0f ||
        waterDepthLayer.colorsAndScalars[drySubZeroCell].b >
            waterDepthLayer.colorsAndScalars[drySubZeroCell].r + 0.05f ||
        std::abs(waterDepthLayer.colorsAndScalars[warmOceanCell].w - 2000.0f) > 1.0e-2f ||
        seaIceLayer.colorsAndScalars[drySubZeroCell].w != 0.0f ||
        seaIceLayer.colorsAndScalars[warmOceanCell].w != 0.0f ||
        std::abs(seaIceLayer.colorsAndScalars[frozenPolarCell].w - 85.0f) > 1.0e-2f) {
        std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: Water Depth or Sea Ice diagnostic layer mismatch\n");
        return false;
    }

    // 4. Exact 3-sampler + datum parity and resolution-independent LOD seam invariance across dry sub-zero,
    //    warm equipotential ocean, and 3D polygonal sea-ice floes.
    const auto relief = surfaceExplorer::prepareSurfaceRelief(wetSnapshot);
    const auto unifiedSampler = surfaceExplorer::UnifiedAuthoritativeElevationSampler::create(wetSnapshot);
    if (!relief || !relief->planetaryCells || !relief->planetaryCells->hasAuthoritativeSurfaceWater ||
        !relief->planetaryCells->hasAuthoritativeSeaIce || !unifiedSampler.active) {
        std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: water/sea-ice relief extraction inactive\n");
        return false;
    }

    const auto verifyDirectionParity = [&](const char* label, const core::Vector3Double& unitVector,
                                           double& elevationOut, glm::vec3& albedoOut) -> bool {
        const glm::dvec3 direction{unitVector.coordinateX, unitVector.coordinateY, unitVector.coordinateZ};
        std::uint32_t hintSingle = surfaceExplorer::invalidDelaunayTriangleHint;
        std::uint32_t hintDual = surfaceExplorer::invalidDelaunayTriangleHint;
        std::uint32_t hintUnified = surfaceExplorer::invalidDelaunayTriangleHint;
        std::uint32_t hintCoarse = surfaceExplorer::invalidDelaunayTriangleHint;
        double singleElevation = 0.0;
        double coarseElevation = 0.0;
        const auto singleSample = surfaceExplorer::samplePlanetarySurfaceWithHint(
            *relief->planetaryCells, direction, hintSingle, &singleElevation, nullptr, nullptr, false, nullptr, 0.25);
        const auto coarseSample = surfaceExplorer::samplePlanetarySurfaceWithHint(
            *relief->planetaryCells, direction, hintCoarse, &coarseElevation, nullptr, nullptr, false, nullptr, 8000.0);
        const auto dualSample = surfaceExplorer::samplePlanetarySurfaceDualStageWithHint(
            *relief->planetaryCells, direction, hintDual, surfaceExplorer::PlanetaryCascadeEvaluationMode::BaseOnly,
            true, nullptr, nullptr, false, nullptr, 0.25);
        glm::vec3 unifiedAlbedo{0.0f};
        const double unifiedElevation =
            unifiedSampler.sampleElevationMeters(direction, hintUnified, nullptr, &unifiedAlbedo);
        const auto datum = surfaceExplorer::sampleAuthoritativeSurfaceDatum(wetSnapshot, unitVector);
        const bool match = std::abs(singleElevation - dualSample.primaryElevationMeters) <= 1.0e-12 &&
                           std::abs(singleElevation - unifiedElevation) <= 1.0e-12 &&
                           std::abs(singleElevation - datum.elevationMeters) <= 1.0e-12 &&
                           std::abs(singleElevation - coarseElevation) <= 1.0e-12 &&
                           glm::length(singleSample.matteAlbedoRgb - unifiedAlbedo) <= 1.0e-5f;
        if (!match) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: ocean/ice 3-sampler parity failed on %s "
                         "(single=%.6f dual=%.6f unified=%.6f datum=%.6f coarse=%.6f)\n",
                         label, singleElevation, dualSample.primaryElevationMeters, unifiedElevation,
                         datum.elevationMeters, coarseElevation);
            return false;
        }
        static_cast<void>(coarseSample);
        elevationOut = singleElevation;
        albedoOut = singleSample.matteAlbedoRgb;
        return true;
    };

    double dryElevation = 0.0;
    glm::vec3 dryAlbedo{0.0f};
    double warmElevation = 0.0;
    glm::vec3 warmAlbedo{0.0f};
    if (!verifyDirectionParity("dry sub-zero basin", grid.cellDirections[drySubZeroCell], dryElevation, dryAlbedo) ||
        !verifyDirectionParity("warm open ocean", grid.cellDirections[warmOceanCell], warmElevation, warmAlbedo)) {
        return false;
    }
    std::uint32_t dryCheckHint = surfaceExplorer::invalidDelaunayTriangleHint;
    const auto& dryDirectionVector = grid.cellDirections[drySubZeroCell];
    const auto drySubZeroSample = surfaceExplorer::samplePlanetarySurfaceWithHint(
        *relief->planetaryCells,
        glm::dvec3{dryDirectionVector.coordinateX, dryDirectionVector.coordinateY, dryDirectionVector.coordinateZ},
        dryCheckHint);
    const bool drySubZeroOpticsValid =
        !drySubZeroSample.oceanSurfaceDecomposition.hasWater &&
        (dryAlbedo.b <= dryAlbedo.r + 0.03f ||
         (drySubZeroSample.opticalProperties.snowIceCover > 0.5f && dryAlbedo.r > 0.35f));
    if (std::abs(dryElevation - (-2500.0)) > 15.0 || !drySubZeroOpticsValid || std::abs(warmElevation) > 1.0e-9 ||
        !(warmAlbedo.b > warmAlbedo.g && warmAlbedo.g > warmAlbedo.r)) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: dry sub-zero or open ocean elevation/albedo invalid "
                     "(dryElev=%.2f dryAlbedo=(%.3f,%.3f,%.3f) drySnow=%.3f dryHasWater=%d)\n",
                     dryElevation, dryAlbedo.r, dryAlbedo.g, dryAlbedo.b,
                     drySubZeroSample.opticalProperties.snowIceCover,
                     drySubZeroSample.oceanSurfaceDecomposition.hasWater ? 1 : 0);
        return false;
    }

    // Sample multiple points across the frozen polar ocean to confirm positive Archimedes freeboard & Voronoi floes.
    const auto polarCenter = grid.cellDirections[frozenPolarCell];
    const double radiusMeters = wetSnapshot.reference.meanSurfaceRadiusMeters;
    double minimumPolarElevation = 1.0e9;
    double maximumPolarElevation = -1.0e9;
    float maximumPolarLuminance = 0.0f;
    for (int sampleIndex = 0; sampleIndex < 16; ++sampleIndex) {
        const double offsetMeters = static_cast<double>(sampleIndex) * 9.5;
        const auto probeDirection = core::normalizeVector(
            core::addVectors(polarCenter, core::scaleVector(grid.cellEastTangents[frozenPolarCell],
                                                            offsetMeters / std::max(radiusMeters, 1.0))));
        double polarElevation = 0.0;
        glm::vec3 polarAlbedo{0.0f};
        if (!verifyDirectionParity("frozen polar sea ice", probeDirection, polarElevation, polarAlbedo)) {
            return false;
        }
        minimumPolarElevation = std::min(minimumPolarElevation, polarElevation);
        maximumPolarElevation = std::max(maximumPolarElevation, polarElevation);
        maximumPolarLuminance = std::max(maximumPolarLuminance, polarAlbedo.r + polarAlbedo.g + polarAlbedo.b);
    }
    if (!(maximumPolarElevation > 0.10 && maximumPolarElevation < 1.50 &&
          (maximumPolarElevation - minimumPolarElevation) > 0.02 && maximumPolarLuminance > 1.2f)) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: polar sea-ice floe freeboard/variation invalid "
                     "(min=%.4f m max=%.4f m maxLum=%.3f)\n",
                     minimumPolarElevation, maximumPolarElevation, maximumPolarLuminance);
        return false;
    }

    // 5. Continuous C^0 Delaunay edge transitions:
    //    (a) Dry coastal edge V1-V2 depressed below H_wet (e.g., crater bowl) tapers smoothly to 0 as wetWeight -> 0;
    //    (b) Shared wet-dry edge V0-V1 between normal dry V3 and dry sub-water pit V2 agrees bit-for-bit at w2 == w3 ==
    //    0.
    {
        surfaceExplorer::SurfaceHydrosphereReliefFields syntheticHydrosphere{};
        syntheticHydrosphere.cellWaterDepthMeters = {1000.0f, 0.0f, 0.0f, 0.0f};
        syntheticHydrosphere.cellWaterSurfaceElevationMeters = {0.0, 50.0, -500.0, 50.0};
        const glm::dvec3 sampleUnit{1.0, 0.0, 0.0};

        double depressedDryEdgeWetSide = -100.0;
        double depressedDryEdgeDrySide = -100.0;
        surfaceExplorer::applyOceanAndSeaIceSurfaceOverlay(syntheticHydrosphere, {0U, 1U, 3U},
                                                           {1.0e-5, 0.5, 0.5 - 1.0e-5}, sampleUnit, radiusMeters, 42U,
                                                           288.0, depressedDryEdgeWetSide, nullptr, 0.25);
        surfaceExplorer::applyOceanAndSeaIceSurfaceOverlay(syntheticHydrosphere, {1U, 3U, 2U}, {0.5, 0.5, 0.0},
                                                           sampleUnit, radiusMeters, 42U, 288.0,
                                                           depressedDryEdgeDrySide, nullptr, 0.25);

        double sharedEdgeWithDryPit = -340.0;
        double sharedEdgeWithDryCoast = -340.0;
        surfaceExplorer::applyOceanAndSeaIceSurfaceOverlay(syntheticHydrosphere, {0U, 1U, 2U}, {0.4, 0.6, 0.0},
                                                           sampleUnit, radiusMeters, 42U, 288.0, sharedEdgeWithDryPit,
                                                           nullptr, 0.25);
        surfaceExplorer::applyOceanAndSeaIceSurfaceOverlay(syntheticHydrosphere, {0U, 1U, 3U}, {0.4, 0.6, 0.0},
                                                           sampleUnit, radiusMeters, 42U, 288.0, sharedEdgeWithDryCoast,
                                                           nullptr, 0.25);

        if (std::abs(depressedDryEdgeWetSide - depressedDryEdgeDrySide) > 0.01 ||
            std::abs(sharedEdgeWithDryPit - sharedEdgeWithDryCoast) > 1.0e-12) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: Delaunay water edge discontinuity "
                         "(dryEdge=%.4f vs %.4f sharedEdge=%.4f vs %.4f)\n",
                         depressedDryEdgeWetSide, depressedDryEdgeDrySide, sharedEdgeWithDryPit,
                         sharedEdgeWithDryCoast);
            return false;
        }

        // (c) Sea-ice margin cutoff C^0 continuity across localIceFraction == 1.0e-4 (both elevation and albedo).
        syntheticHydrosphere.cellWaterDepthMeters = {5000.0f, 5000.0f, 5000.0f, 0.0f};
        syntheticHydrosphere.cellWaterSurfaceElevationMeters = {0.0, 0.0, 0.0, 50.0};
        syntheticHydrosphere.cellSurfaceIceFraction = {1.01e-4f, 0.99e-4f, 0.0f, 0.0f};
        syntheticHydrosphere.cellSeaIceThicknessMeters = {4.0f, 4.0f, 0.0f, 0.0f};
        for (int probeIndex = 0; probeIndex < 16; ++probeIndex) {
            const double offsetMeters = static_cast<double>(probeIndex) * 19.0;
            const glm::dvec3 probeDirection = glm::normalize(
                glm::dvec3{1.0, offsetMeters / std::max(radiusMeters, 1.0), 0.3 * offsetMeters / radiusMeters});
            double aboveElevation = -5000.0;
            double belowElevation = -5000.0;
            glm::vec3 aboveAlbedo{0.10f, 0.09f, 0.08f};
            glm::vec3 belowAlbedo{0.10f, 0.09f, 0.08f};
            surfaceExplorer::applyOceanAndSeaIceSurfaceOverlay(syntheticHydrosphere, {0U, 1U, 2U}, {1.0, 0.0, 0.0},
                                                               probeDirection, radiusMeters, 42U, 260.0, aboveElevation,
                                                               &aboveAlbedo, 0.25);
            surfaceExplorer::applyOceanAndSeaIceSurfaceOverlay(syntheticHydrosphere, {0U, 1U, 2U}, {0.0, 1.0, 0.0},
                                                               probeDirection, radiusMeters, 42U, 260.0, belowElevation,
                                                               &belowAlbedo, 0.25);
            if (std::abs(aboveElevation - belowElevation) > 1.0e-3 ||
                glm::length(aboveAlbedo - belowAlbedo) > 1.0e-2f) {
                std::fprintf(stderr,
                             "[FAIL] UnifiedSurfaceReliefTests: sea-ice margin discontinuity at probe %d "
                             "(deltaH=%.6f deltaAlbedo=%.6f)\n",
                             probeIndex, std::abs(aboveElevation - belowElevation),
                             glm::length(aboveAlbedo - belowAlbedo));
                return false;
            }
        }

        // (d) Disconnected wet basins (|H_0 - H_1| > 1.0 m) hold flat dominant basin water level rather than tilting
        //     across a 110 km Delaunay triangle, and dry sub-sea-level basins never tilt ocean water downward.
        surfaceExplorer::SurfaceHydrosphereReliefFields disconnectedBasinFields{};
        disconnectedBasinFields.cellWaterDepthMeters = {2000.0f, 50.0f, 0.0f};
        disconnectedBasinFields.cellWaterSurfaceElevationMeters = {0.0, 400.0, 600.0};
        double oceanDominantElevation = -200.0;
        double alpineLakeDominantElevation = 360.0;
        surfaceExplorer::applyOceanAndSeaIceSurfaceOverlay(disconnectedBasinFields, {0U, 1U, 2U}, {0.60, 0.25, 0.15},
                                                           sampleUnit, radiusMeters, 42U, 288.0, oceanDominantElevation,
                                                           nullptr, 0.25);
        surfaceExplorer::applyOceanAndSeaIceSurfaceOverlay(disconnectedBasinFields, {0U, 1U, 2U}, {0.25, 0.60, 0.15},
                                                           sampleUnit, radiusMeters, 42U, 288.0,
                                                           alpineLakeDominantElevation, nullptr, 0.25);

        surfaceExplorer::SurfaceHydrosphereReliefFields subSeaDryBasinFields{};
        subSeaDryBasinFields.cellWaterDepthMeters = {2000.0f, 0.0f, 0.0f};
        subSeaDryBasinFields.cellWaterSurfaceElevationMeters = {0.0, -500.0, -500.0};
        double wetSideSubSeaElevation = -400.0;
        double drySideSubSeaElevation = -400.0;
        surfaceExplorer::OceanAndSeaIceSurfaceDecomposition drySideSubSeaDecomposition{};
        surfaceExplorer::applyOceanAndSeaIceSurfaceOverlay(subSeaDryBasinFields, {0U, 1U, 2U}, {0.65, 0.20, 0.15},
                                                           sampleUnit, radiusMeters, 42U, 288.0, wetSideSubSeaElevation,
                                                           nullptr, 0.25);
        surfaceExplorer::applyOceanAndSeaIceSurfaceOverlay(subSeaDryBasinFields, {0U, 1U, 2U}, {0.45, 0.30, 0.25},
                                                           sampleUnit, radiusMeters, 42U, 288.0, drySideSubSeaElevation,
                                                           nullptr, 0.25, &drySideSubSeaDecomposition);
        if (std::abs(oceanDominantElevation - 0.0) > 1.0e-9 || std::abs(alpineLakeDominantElevation - 400.0) > 1.0e-9 ||
            std::abs(wetSideSubSeaElevation - 0.0) > 1.0e-9 || std::abs(drySideSubSeaElevation - (-400.0)) > 1.0e-9 ||
            drySideSubSeaDecomposition.hasWater) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: disconnected/sub-sea basin water tilted "
                         "(ocean=%.3f lake=%.3f wetSubSea=%.3f drySubSea=%.3f dryHasWater=%d)\n",
                         oceanDominantElevation, alpineLakeDominantElevation, wetSideSubSeaElevation,
                         drySideSubSeaElevation, drySideSubSeaDecomposition.hasWater ? 1 : 0);
            return false;
        }
    }

    // 6. Sea-ice Jolt collision tile must not collapse interior floe/lead steps when hasImpactCraters == false and
    //    hasSolidifiedBasaltCrust == false.
    {
        const auto joltLibrary = jolt::acquireSharedJoltLibrary();
        auto seaIceOnlyRelief = *relief->planetaryCells;
        seaIceOnlyRelief.hasImpactCraters = false;
        seaIceOnlyRelief.hasSolidifiedBasaltCrust = false;
        seaIceOnlyRelief.cellSolidifiedBasaltCrustWeight.clear();
        auto seaIceSurfaceRelief = std::make_shared<surfaceExplorer::SurfaceRelief>(*relief);
        seaIceSurfaceRelief->planetaryCells =
            std::make_shared<const surfaceExplorer::PlanetarySurfaceRelief>(std::move(seaIceOnlyRelief));
        const surfaceExplorer::SurfaceExplorer polarExplorer = surfaceExplorer::placeSurfaceExplorer(
            {polarCenter.coordinateX, polarCenter.coordinateY, polarCenter.coordinateZ});
        constexpr int tileStride = static_cast<int>(surfaceExplorer::cellsPerSurfaceChunkSide);
        bool sawMixedSeaIceCollisionShape = false;
        for (int tileStep = 0; tileStep < 16 && !sawMixedSeaIceCollisionShape; ++tileStep) {
            const auto tile = surfaceExplorer::readSurfaceCollisionTile(
                polarExplorer, seaIceSurfaceRelief.get(), radiusMeters, glm::ivec2{tileStep * tileStride, 0});
            if (const auto* meshShapeReference = std::get_if<JPH::RefConst<JPH::Shape>>(&tile);
                meshShapeReference != nullptr && *meshShapeReference) {
                sawMixedSeaIceCollisionShape = true;
            }
        }
        if (!sawMixedSeaIceCollisionShape) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: sea-ice collision tile collapsed interior floe relief\n");
            return false;
        }
    }

    // 7. Slice W1: liquid ocean water mode in LocalSurfaceFlowPatch (open ocean seawater EOS & zero-seam rest parity,
    //    dry sub-zero inactivity, coseismic tsunami propagation + conservation, bolide ocean splash + boiling cap,
    //    coastal beach run-up + Pope & Fry optical transition, and polar sea-ice heave + archive/restore parity).
    {
        const auto baseClock = wetSnapshot.sample->time.elapsedSeconds.toSimulationClock();
        const glm::dvec3 warmDirection{grid.cellDirections[warmOceanCell].coordinateX,
                                       grid.cellDirections[warmOceanCell].coordinateY,
                                       grid.cellDirections[warmOceanCell].coordinateZ};
        const glm::dvec3 dryDirection{grid.cellDirections[drySubZeroCell].coordinateX,
                                      grid.cellDirections[drySubZeroCell].coordinateY,
                                      grid.cellDirections[drySubZeroCell].coordinateZ};
        const glm::dvec3 polarDirection{grid.cellDirections[frozenPolarCell].coordinateX,
                                        grid.cellDirections[frozenPolarCell].coordinateY,
                                        grid.cellDirections[frozenPolarCell].coordinateZ};

        // (a) Dry sub-zero depression must never activate a water flow patch.
        surfaceFlowPatch::LocalSurfaceFlowPatch dryPatch{};
        surfaceFlowPatch::initializeLocalSurfaceFlowPatch(dryPatch, wetSnapshot, dryDirection, baseClock);
        if (dryPatch.hasActiveMobileFlow) {
            std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: dry sub-zero basin activated ocean flow patch\n");
            return false;
        }

        // (b) Warm open ocean activates Water fluid mode with seawater EOS, 16 m active free-surface layer, 1984 m
        //     submerged abyssal depth, no ambient magma cooling reference, and exact zero-seam rest parity.
        surfaceFlowPatch::LocalSurfaceFlowPatch warmPatch{};
        warmPatch.enableAstronomicalForcing = false;
        surfaceFlowPatch::initializeLocalSurfaceFlowPatch(warmPatch, wetSnapshot, warmDirection, baseClock, nullptr, 0U,
                                                          true, true, nullptr, nullptr, false);
        if (!warmPatch.hasActiveMobileFlow || warmPatch.fluidKind != surfaceExplorer::SurfaceFlowFluidKind::Water ||
            warmPatch.quiescentAmbientReference.valid || !warmPatch.snapshot ||
            warmPatch.snapshot->fluidKind != surfaceExplorer::SurfaceFlowFluidKind::Water) {
            std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: warm ocean failed Water flow activation\n");
            return false;
        }
        const std::size_t centerCellIndex =
            static_cast<std::size_t>(warmPatch.gridSideCells / 2U) * warmPatch.gridSideCells +
            (warmPatch.gridSideCells / 2U);
        const auto& centerCell = warmPatch.state.cells[centerCellIndex];
        surfaceExplorer::OceanAndSeaIceSurfaceDecomposition warmCenterDecomposition{};
        std::uint32_t warmCenterHint = surfaceExplorer::invalidDelaunayTriangleHint;
        static_cast<void>(unifiedSampler.sampleElevationMeters(
            warmPatch.cellDirectionsUnit[centerCellIndex], warmCenterHint, nullptr, nullptr, &warmCenterDecomposition));
        const double expectedAbyssalDepthMeters =
            std::max(0.0, warmCenterDecomposition.effectiveWaterDepthMeters -
                              surfaceFlowPatch::defaultLocalFlowMaximumFreeSurfaceLayerDepthMeters);
        if (std::abs(centerCell.densityKilogramsPerCubicMeter -
                     simulation::planetColumns::referenceWaterDensityKilogramsPerCubicMeter) > 1.0e-6 ||
            std::abs(centerCell.liquidViscosityPascalSeconds - 1.0e-3) > 1.0e-9 ||
            std::abs(centerCell.mobileDepthMeters -
                     surfaceFlowPatch::defaultLocalFlowMaximumFreeSurfaceLayerDepthMeters) > 1.0e-6 ||
            std::abs(warmPatch.cellSubmergedAbyssalDepthsMeters[centerCellIndex] - expectedAbyssalDepthMeters) >
                1.0e-6) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: seawater cell EOS/depth mismatch (rho=%.3f mu=%.6f h=%.3f "
                         "abyss=%.3f)\n",
                         centerCell.densityKilogramsPerCubicMeter, centerCell.liquidViscosityPascalSeconds,
                         centerCell.mobileDepthMeters, warmPatch.cellSubmergedAbyssalDepthsMeters[centerCellIndex]);
            return false;
        }
        const auto reliefWithWarmFlow = surfaceExplorer::attachLocalSurfaceFlowSnapshot(relief, warmPatch.snapshot);
        for (double offsetMeters : {0.0, 20.0, 48.0, 62.0}) {
            const glm::dvec3 probeDirection =
                glm::normalize(warmDirection + warmPatch.eastAxisUnit * (offsetMeters / std::max(radiusMeters, 1.0)));
            std::uint32_t hintStatic = surfaceExplorer::invalidDelaunayTriangleHint;
            std::uint32_t hintDynamic = surfaceExplorer::invalidDelaunayTriangleHint;
            std::uint32_t hintDual = surfaceExplorer::invalidDelaunayTriangleHint;
            double staticElevation = 0.0;
            double dynamicElevation = 0.0;
            const auto staticSample =
                surfaceExplorer::sampleSurfaceReliefWithHint(*relief, probeDirection, hintStatic, &staticElevation);
            const auto dynamicSample = surfaceExplorer::sampleSurfaceReliefWithHint(*reliefWithWarmFlow, probeDirection,
                                                                                    hintDynamic, &dynamicElevation);
            const auto dualSample = surfaceExplorer::sampleSurfaceReliefDualStageWithHint(
                *reliefWithWarmFlow, probeDirection, hintDual,
                surfaceExplorer::PlanetaryCascadeEvaluationMode::BaseOnly, true, nullptr, true, nullptr, false);
            const auto voxelColumn = surfaceExplorer::sampleSurfaceVoxelColumn(*reliefWithWarmFlow, probeDirection);
            if (std::abs(dualSample.primaryElevationMeters - dynamicElevation) > 1.0e-9 ||
                voxelColumn.topLayer != dynamicSample.column.topLayer ||
                std::abs(dynamicSample.surfaceTemperatureKelvin - staticSample.surfaceTemperatureKelvin) > 0.5f ||
                glm::length(dynamicSample.matteAlbedoRgb - staticSample.matteAlbedoRgb) > 1.0e-3f) {
                std::fprintf(stderr,
                             "[FAIL] UnifiedSurfaceReliefTests: open-ocean Water flow sampler parity failed at %.1f m "
                             "(dDual=%.6f dT=%.3f dRgb=%.6f)\n",
                             offsetMeters, std::abs(dualSample.primaryElevationMeters - dynamicElevation),
                             std::abs(dynamicSample.surfaceTemperatureKelvin - staticSample.surfaceTemperatureKelvin),
                             glm::length(dynamicSample.matteAlbedoRgb - staticSample.matteAlbedoRgb));
                return false;
            }
        }
        // Perimeter boundary (radius == halfExtentMeters) must have exact 0.000 m seam between dynamic waves & static.
        {
            const glm::dvec3 perimeterDirection =
                glm::normalize(warmDirection + warmPatch.eastAxisUnit * (warmPatch.snapshot->halfExtentMeters /
                                                                         std::max(radiusMeters, 1.0)));
            std::uint32_t hintStatic = surfaceExplorer::invalidDelaunayTriangleHint;
            std::uint32_t hintDynamic = surfaceExplorer::invalidDelaunayTriangleHint;
            double staticElevation = 0.0;
            double dynamicElevation = 0.0;
            static_cast<void>(surfaceExplorer::sampleSurfaceReliefWithHint(*relief, perimeterDirection, hintStatic,
                                                                           &staticElevation));
            static_cast<void>(surfaceExplorer::sampleSurfaceReliefWithHint(*reliefWithWarmFlow, perimeterDirection,
                                                                           hintDynamic, &dynamicElevation));
            if (std::abs(dynamicElevation - staticElevation) > 1.0e-3) {
                std::fprintf(stderr,
                             "[FAIL] UnifiedSurfaceReliefTests: open-ocean wave perimeter seam non-zero (dH=%.6f)\n",
                             std::abs(dynamicElevation - staticElevation));
                return false;
            }
        }

        // (c) Real coseismic tsunami propagation + strict volume conservation + blue Pope & Fry optics.
        seismicMechanics::SeismicWaveEvent tsunamiEvent{};
        tsunamiEvent.epicenterDirectionUnit = warmDirection;
        tsunamiEvent.strikeAxisUnit = warmPatch.southAxisUnit;
        tsunamiEvent.hypocenterDepthMeters = 800.0;
        tsunamiEvent.faultLengthMeters = 500.0;
        tsunamiEvent.coseismicVerticalOffsetMeters = 2.0;
        double tsunamiNetVolume = 1.0;
        if (!surfaceFlowPatch::injectCoseismicTsunamiOffsetIntoSurfaceFlowPatch(warmPatch, tsunamiEvent,
                                                                                &tsunamiNetVolume) ||
            std::abs(tsunamiNetVolume) > 1.0e-6) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: ocean coseismic tsunami injection failed (dV=%.6g)\n",
                         tsunamiNetVolume);
            return false;
        }
        const auto tsunamiLedger = surfaceFlowPatch::stepLocalSurfaceFlowPatch(warmPatch, baseClock, 2.0);
        if (!tsunamiLedger || tsunamiLedger->relativeVolumeConservationError > 1.0e-10 || !warmPatch.snapshot ||
            !(warmPatch.snapshot->peakWaveHeightMeters > 0.25)) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: ocean tsunami propagation/conservation failed "
                         "(ok=%d peak=%.4f)\n",
                         static_cast<int>(tsunamiLedger.has_value()),
                         warmPatch.snapshot ? warmPatch.snapshot->peakWaveHeightMeters : -1.0);
            return false;
        }
        const glm::vec3 postTsunamiCenterAlbedo = warmPatch.snapshot->matteAlbedoRgb[centerCellIndex];
        if (!(postTsunamiCenterAlbedo.b > postTsunamiCenterAlbedo.g &&
              postTsunamiCenterAlbedo.g > postTsunamiCenterAlbedo.r)) {
            std::fprintf(
                stderr,
                "[FAIL] UnifiedSurfaceReliefTests: ocean tsunami lost Pope & Fry blue optics (%.3f,%.3f,%.3f)\n",
                postTsunamiCenterAlbedo.r, postTsunamiCenterAlbedo.g, postTsunamiCenterAlbedo.b);
            return false;
        }

        // (d) Hypervelocity bolide ocean splash creates real ring wave and caps liquid water temperature <= 373.15 K.
        surfaceFlowPatch::LocalSurfaceFlowPatch splashPatch{};
        splashPatch.enableAstronomicalForcing = false;
        surfaceFlowPatch::initializeLocalSurfaceFlowPatch(splashPatch, wetSnapshot, warmDirection, baseClock, nullptr,
                                                          0U, true, true, nullptr, nullptr, false);
        surfaceBolides::LiveBolideImpactEventRecord splashEvent{};
        splashEvent.forecast.impactDirectionUnit = {warmDirection.x, warmDirection.y, warmDirection.z};
        splashEvent.forecast.projectileDiameterMeters = 4.0;
        splashEvent.forecast.predictedCrater.rimRadiusMeters = 18.0f;
        splashEvent.forecast.kineticEnergyJoules = 1.0e12;
        splashEvent.forecast.surfaceDeliveredKineticEnergyJoules = 1.0e12;
        splashEvent.forecast.atmosphericEntryEvaluated = true;
        splashEvent.peakShockTemperatureKelvin = 3000.0;
        splashEvent.hitMobileLiquidSurface = true;
        double splashNetVolume = 1.0;
        double splashNetMass = 1.0;
        double splashNetEnthalpy = 0.0;
        double splashDepositedShockEnergy = 0.0;
        surfaceFlowPatch::LocalSurfaceFlowPatch* splashPatchPointer = &splashPatch;
        if (!surfaceFlowPatch::injectBolideSplashWaveAcrossSurfaceFlowPatches(
                std::span{&splashPatchPointer, 1U}, splashEvent, &splashNetVolume, &splashNetMass, &splashNetEnthalpy,
                &splashDepositedShockEnergy) ||
            std::abs(splashNetVolume) > 1.0e-6 || std::abs(splashNetMass) > 1.0e-3 ||
            std::abs(splashNetEnthalpy - splashDepositedShockEnergy) >
                1.0e-6 * std::max(std::abs(splashDepositedShockEnergy), 1.0) ||
            !(splashDepositedShockEnergy > 0.0) ||
            splashDepositedShockEnergy > 0.25 * splashEvent.forecast.surfaceDeliveredKineticEnergyJoules + 1.0) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: bolide ocean splash conservation failed "
                         "(dV=%.6g dM=%.6g dH=%.6g shock=%.6g)\n",
                         splashNetVolume, splashNetMass, splashNetEnthalpy, splashDepositedShockEnergy);
            return false;
        }
        double maximumWaterTemperatureKelvin = 0.0;
        for (const auto& cell : splashPatch.state.cells) {
            maximumWaterTemperatureKelvin = std::max(maximumWaterTemperatureKelvin, cell.temperatureKelvin);
        }
        const auto splashLedger = surfaceFlowPatch::stepLocalSurfaceFlowPatch(splashPatch, baseClock, 1.5);
        float maximumPublishedSplashTemperatureKelvin = 0.0f;
        if (splashPatch.snapshot) {
            for (const float temperature : splashPatch.snapshot->temperatureKelvin) {
                maximumPublishedSplashTemperatureKelvin =
                    std::max(maximumPublishedSplashTemperatureKelvin, temperature);
            }
        }
        if (!splashLedger || splashLedger->relativeVolumeConservationError > 1.0e-10 ||
            maximumWaterTemperatureKelvin > 373.16 || maximumPublishedSplashTemperatureKelvin > 373.16f ||
            !splashPatch.snapshot || !(splashPatch.snapshot->peakWaveHeightMeters > 0.35)) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: bolide ocean splash failed (maxT=%.2f snapT=%.2f "
                         "peak=%.4f)\n",
                         maximumWaterTemperatureKelvin, static_cast<double>(maximumPublishedSplashTemperatureKelvin),
                         splashPatch.snapshot ? splashPatch.snapshot->peakWaveHeightMeters : -1.0);
            return false;
        }

        // Verify live hazard-to-flow Water guards (P1-3): dry-shoreline bolide heat caps at 373.15 K,
        // silicate fissure melt never injects into Water tiles, and rockfall/ejecta never mixes into Water.
        {
            surfaceBolides::PersistentBolideCraterEdit shoreCrater{};
            shoreCrater.planetRadiusMeters = radiusMeters;
            shoreCrater.outerBoundingRadiusMeters = 40.0;
            shoreCrater.minimumNormalDot = 0.9999;
            shoreCrater.peakShockFloorTemperatureKelvin = 3000.0;
            shoreCrater.shockThermalEnergyJoules = 1.0e14;
            shoreCrater.preparedGeometry.centerDirection = {warmDirection.x, warmDirection.y, warmDirection.z};
            shoreCrater.preparedGeometry.rimRadiusMeters = 20.0;
            if (!surfaceFlowPatch::injectBolideImpactHeatIntoSurfaceFlowPatch(warmPatch, shoreCrater)) {
                std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: Water bolide impact heat check failed\n");
                return false;
            }
            for (const auto& cell : warmPatch.state.cells) {
                if (cell.temperatureKelvin > 373.16) {
                    std::fprintf(stderr,
                                 "[FAIL] UnifiedSurfaceReliefTests: Water bolide impact heat exceeded boiling (%.2f)\n",
                                 cell.temperatureKelvin);
                    return false;
                }
            }

            seismicMechanics::PersistentSeismicFissureEdit fissureEdit{};
            fissureEdit.hasEmergentMelt = true;
            fissureEdit.planetRadiusMeters = radiusMeters;
            fissureEdit.centerDirectionUnit = warmDirection;
            fissureEdit.strikeAxisUnit = warmPatch.southAxisUnit;
            fissureEdit.crossAxisUnit = warmPatch.eastAxisUnit;
            fissureEdit.halfLengthMeters = 30.0;
            fissureEdit.maximumHalfWidthMeters = 5.0;
            seismicMechanics::ConservedFissureMeltTransaction meltTransaction{};
            meltTransaction.authorized = true;
            meltTransaction.withdrawnVolumeCubicMeters = 25.0;
            meltTransaction.withdrawnMassKilograms = 72'500.0;
            meltTransaction.meltTemperatureKelvin = 1600.0;
            meltTransaction.solidusTemperatureKelvin = 1350.0;
            meltTransaction.liquidusTemperatureKelvin = 1650.0;
            meltTransaction.specificHeatJoulesPerKilogramKelvin = 1100.0;
            meltTransaction.latentHeatOfFusionJoulesPerKilogram = 4.0e5;
            meltTransaction.densityKilogramsPerCubicMeter = 2900.0;
            meltTransaction.withdrawnEnthalpyJoules = 1.4e11;
            if (surfaceFlowPatch::injectEmergentFissureMeltIntoSurfaceFlowPatch(warmPatch, fissureEdit,
                                                                                meltTransaction)) {
                std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: magma fissure injected into Water tile\n");
                return false;
            }

            surfaceBolides::LandedLiquidEjectaPacket ejectaPacket{};
            ejectaPacket.landingDirectionUnit = warmDirection;
            ejectaPacket.volumeCubicMeters = 0.5;
            ejectaPacket.massKilograms = 1450.0;
            ejectaPacket.temperatureKelvin = 2400.0;
            ejectaPacket.specificHeatJoulesPerKilogramKelvin = 1100.0;
            ejectaPacket.impactSpeedMetersPerSecond = 80.0;
            if (surfaceFlowPatch::absorbLandedEjectaIntoSurfaceFlowPatch(warmPatch, ejectaPacket)) {
                std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: solid rock ejecta mixed into Water tile\n");
                return false;
            }
        }

        // (e) Sloping coastal beach run-up + real wet/dry Delaunay coastline initialization + Laplace tides.
        surfaceFlowPatch::LocalSurfaceFlowPatch beachPatch{};
        beachPatch.enableAstronomicalForcing = false;
        surfaceFlowPatch::initializeLocalSurfaceFlowPatch(beachPatch, wetSnapshot, warmDirection, baseClock, nullptr,
                                                          0U, true, true, nullptr, nullptr, false);
        const std::uint32_t side = beachPatch.gridSideCells;
        const glm::vec3 dryBeachRock{0.34f, 0.28f, 0.22f};
        for (std::uint32_t row = 0U; row < side; ++row) {
            for (std::uint32_t column = 0U; column < side; ++column) {
                const std::size_t index = static_cast<std::size_t>(row) * side + column;
                auto& cell = beachPatch.state.cells[index];
                // West half (col < 32): sloping shallow sea (-6.4 m -> 0 m); East half (col >= 32): rising dry beach.
                const double bedMeters = (static_cast<double>(column) - 31.5) * 0.16;
                const double depthMeters = std::max(0.0, -bedMeters);
                cell.bedElevationMeters = bedMeters;
                cell.mobileDepthMeters = depthMeters;
                cell.liquidMassFraction = depthMeters > 0.0 ? 1.0 : 0.0;
                cell.boundaryRelaxationRatePerSecond = 0.0;
                cell.boundaryPrescribedHeadMeters = std::max(0.0, bedMeters);
                beachPatch.cellBaseElevationsMeters[index] = std::max(0.0, bedMeters);
                beachPatch.cellInitialBedsMeters[index] = bedMeters;
                beachPatch.cellSubmergedAbyssalDepthsMeters[index] = 0.0;
                beachPatch.cellBaseMatteAlbedosRgb[index] = dryBeachRock;
                beachPatch.cellInitialSkinTemperaturesKelvin[index] = 280.0f;
                beachPatch.cellInitialBulkTemperaturesKelvin[index] = depthMeters > 0.0 ? 288.0f : 0.0f;
                beachPatch.cellSkinTemperaturesKelvin[index] = 280.0;
                beachPatch.cellOpenBoundaryMask[index] = (column == 0U) ? 1U : 0U;
                beachPatch.cellBoundaryOpenFaceLengthsMeters[index] =
                    (column == 0U) ? beachPatch.cellSpacingMeters : 0.0;
            }
        }
        // Launch an onshore tsunami bore from the offshore side toward the dry eastern beach.
        for (std::uint32_t row = 0U; row < side; ++row) {
            for (std::uint32_t column = 18U; column < 32U; ++column) {
                const std::size_t index = static_cast<std::size_t>(row) * side + column;
                beachPatch.state.cells[index].mobileDepthMeters += 1.6;
            }
        }
        beachPatch.snapshot = surfaceFlowPatch::publishLocalSurfaceFlowSnapshot(beachPatch);
        const std::size_t dryBeachProbeIndex = static_cast<std::size_t>(side / 2U) * side + 34U;
        const glm::vec3 preRunUpAlbedo = beachPatch.snapshot->matteAlbedoRgb[dryBeachProbeIndex];
        const float preRunUpLiquidFraction = beachPatch.snapshot->liquidMassFraction[dryBeachProbeIndex];
        const auto beachLedger = surfaceFlowPatch::stepLocalSurfaceFlowPatch(beachPatch, baseClock, 4.0);
        const double postRunUpDepth = beachPatch.state.cells[dryBeachProbeIndex].mobileDepthMeters;
        const glm::vec3 postRunUpAlbedo = beachPatch.snapshot->matteAlbedoRgb[dryBeachProbeIndex];
        if (!beachLedger || beachLedger->relativeVolumeConservationError > 1.0e-10 || preRunUpLiquidFraction != 0.0f ||
            glm::length(preRunUpAlbedo - dryBeachRock) > 1.0e-5f || !(postRunUpDepth > 0.15) ||
            !(postRunUpAlbedo.b / std::max(postRunUpAlbedo.r, 1.0e-4f) >
              preRunUpAlbedo.b / std::max(preRunUpAlbedo.r, 1.0e-4f) + 0.15f)) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: coastal beach tsunami run-up failed "
                         "(depth=%.4f prePhi=%.2f preRgb=%.3f,%.3f,%.3f postRgb=%.3f,%.3f,%.3f)\n",
                         postRunUpDepth, preRunUpLiquidFraction, preRunUpAlbedo.r, preRunUpAlbedo.g, preRunUpAlbedo.b,
                         postRunUpAlbedo.r, postRunUpAlbedo.g, postRunUpAlbedo.b);
            return false;
        }

        // Exercise actual wet-ocean / dry-land Delaunay coastline initialization and astronomical Laplace tides.
        {
            const std::uint32_t dryNeighborCell = grid.cellNeighborIndices[warmOceanCell].front();
            auto coastalColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*wetColumns);
            coastalColumns->revision += 1U;
            coastalColumns->elevationMeters[dryNeighborCell] = 200.0;
            coastalColumns->waterMassKilograms[dryNeighborCell] = 0.0;
            coastalColumns->surfaceIceMassKilograms[dryNeighborCell] = 0.0;
            coastalColumns->surfaceIceFraction[dryNeighborCell] = 0.0;
            auto coastalSample =
                std::make_shared<std::remove_cvref_t<decltype(*wetSnapshot.sample)>>(*wetSnapshot.sample);
            coastalSample->columns = coastalColumns;
            planetRun::Snapshot coastalSnapshot = wetSnapshot;
            coastalSnapshot.sample = coastalSample;

            // Locate the exact wet/dry shoreline between warmOceanCell (-2000 m, water=0 m) and dryNeighborCell (+200
            // m).
            const core::Vector3Double wetVertex = grid.cellDirections[warmOceanCell];
            const core::Vector3Double dryVertex = grid.cellDirections[dryNeighborCell];
            const core::Vector3Double coastDirectionCore = core::normalizeVector(
                core::addVectors(core::scaleVector(wetVertex, 1.0 / 11.0), core::scaleVector(dryVertex, 10.0 / 11.0)));
            const glm::dvec3 coastDirection{coastDirectionCore.coordinateX, coastDirectionCore.coordinateY,
                                            coastDirectionCore.coordinateZ};
            surfaceFlowPatch::LocalSurfaceFlowPatch realCoastPatch{};
            realCoastPatch.enableAstronomicalForcing = true;
            surfaceFlowPatch::initializeLocalSurfaceFlowPatch(realCoastPatch, coastalSnapshot, coastDirection,
                                                              baseClock);
            std::size_t realCoastDryCells = 0U;
            std::size_t realCoastWetCells = 0U;
            bool dryCellHasSeawaterEquationOfState = true;
            for (std::size_t cellIndex = 0U; cellIndex < realCoastPatch.state.cells.size(); ++cellIndex) {
                const auto& cell = realCoastPatch.state.cells[cellIndex];
                if (cell.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters) {
                    ++realCoastWetCells;
                } else {
                    ++realCoastDryCells;
                    if (std::abs(cell.densityKilogramsPerCubicMeter -
                                 simulation::planetColumns::referenceWaterDensityKilogramsPerCubicMeter) > 1.0e-6 ||
                        cell.liquidMassFraction != 0.0 ||
                        (realCoastPatch.snapshot && realCoastPatch.snapshot->liquidMassFraction[cellIndex] != 0.0f)) {
                        dryCellHasSeawaterEquationOfState = false;
                    }
                }
            }
            const auto tidalCoastLedger = surfaceFlowPatch::stepLocalSurfaceFlowPatch(realCoastPatch, baseClock, 0.5);
            if (!realCoastPatch.hasActiveMobileFlow ||
                realCoastPatch.fluidKind != surfaceExplorer::SurfaceFlowFluidKind::Water || realCoastWetCells == 0U ||
                realCoastDryCells == 0U || !dryCellHasSeawaterEquationOfState || !tidalCoastLedger ||
                tidalCoastLedger->relativeVolumeConservationError > 1.0e-10) {
                std::fprintf(stderr,
                             "[FAIL] UnifiedSurfaceReliefTests: real Delaunay coastline/tidal Water patch failed "
                             "(wet=%zu dry=%zu eosOk=%d)\n",
                             realCoastWetCells, realCoastDryCells, static_cast<int>(dryCellHasSeawaterEquationOfState));
                return false;
            }

            // Frozen-solid-to-bed snowball column (surfaceIceMass == waterMass) must NOT activate liquid Water mode.
            auto snowballColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*wetColumns);
            snowballColumns->revision += 2U;
            snowballColumns->surfaceIceMassKilograms[frozenPolarCell] =
                snowballColumns->waterMassKilograms[frozenPolarCell];
            snowballColumns->surfaceIceFraction[frozenPolarCell] = 1.0;
            auto snowballSample =
                std::make_shared<std::remove_cvref_t<decltype(*wetSnapshot.sample)>>(*wetSnapshot.sample);
            snowballSample->columns = snowballColumns;
            planetRun::Snapshot snowballSnapshot = wetSnapshot;
            snowballSnapshot.sample = snowballSample;
            const auto snowballColumn =
                surfaceFlowPatch::readAuthoritativeFlowColumnData(snowballSnapshot, frozenPolarCell);
            if (!snowballColumn.valid || snowballColumn.fluidKind == surfaceExplorer::SurfaceFlowFluidKind::Water ||
                snowballColumn.availableLiquidDepthMeters > 0.0) {
                std::fprintf(stderr,
                             "[FAIL] UnifiedSurfaceReliefTests: frozen-solid snowball column activated liquid Water\n");
                return false;
            }
        }

        // (f) Polar sea-ice ocean activates Water mode, preserves polygonal sea-ice floes & temperature at rest
        //     across single-stage, dual-stage, and elevationOnly voxel column samplers, preserves polar skin
        //     temperature after stepping, respects pressure-ridged grounding, lifts floes on tsunami crest,
        //     isolates Water vs Magma seams, and survives archive/restore bit-for-bit.
        surfaceFlowPatch::LocalSurfaceFlowPatch polarPatch{};
        polarPatch.tileKey = surfaceFlowPatch::quantizeWorldSurfaceFlowTileKey(
            wetSnapshot.runIdentity, wetSnapshot.revision(), polarDirection, radiusMeters);
        polarPatch.enableAstronomicalForcing = false;
        const glm::dvec3 canonicalPolarCenter =
            surfaceFlowPatch::computeWorldSurfaceFlowTileCenterDirection(polarPatch.tileKey, radiusMeters);
        surfaceFlowPatch::initializeLocalSurfaceFlowPatch(polarPatch, wetSnapshot, canonicalPolarCenter, baseClock,
                                                          nullptr, 0U, true, true, nullptr, nullptr, false);
        if (!polarPatch.hasActiveMobileFlow || polarPatch.fluidKind != surfaceExplorer::SurfaceFlowFluidKind::Water ||
            !polarPatch.snapshot) {
            std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: polar sea-ice ocean failed Water activation\n");
            return false;
        }
        const auto reliefWithPolarFlow = surfaceExplorer::attachLocalSurfaceFlowSnapshot(relief, polarPatch.snapshot);
        std::uint32_t polarHintStatic = surfaceExplorer::invalidDelaunayTriangleHint;
        std::uint32_t polarHintDynamic = surfaceExplorer::invalidDelaunayTriangleHint;
        std::uint32_t polarHintDual = surfaceExplorer::invalidDelaunayTriangleHint;
        double polarStaticElevation = 0.0;
        double polarDynamicElevation = 0.0;
        const auto polarStaticSample = surfaceExplorer::sampleSurfaceReliefWithHint(
            *relief, canonicalPolarCenter, polarHintStatic, &polarStaticElevation);
        const auto polarDynamicSample = surfaceExplorer::sampleSurfaceReliefWithHint(
            *reliefWithPolarFlow, canonicalPolarCenter, polarHintDynamic, &polarDynamicElevation);
        const auto polarDualSample = surfaceExplorer::sampleSurfaceReliefDualStageWithHint(
            *reliefWithPolarFlow, canonicalPolarCenter, polarHintDual,
            surfaceExplorer::PlanetaryCascadeEvaluationMode::BaseOnly, true, nullptr, true, nullptr, false);
        const auto polarElevationOnlyColumn =
            surfaceExplorer::sampleSurfaceVoxelColumn(*reliefWithPolarFlow, canonicalPolarCenter);
        if (std::abs(polarDynamicElevation - polarStaticElevation) > 1.0e-3 ||
            std::abs(polarDualSample.primaryElevationMeters - polarDynamicElevation) > 1.0e-9 ||
            polarElevationOnlyColumn.topLayer != polarDynamicSample.column.topLayer ||
            std::abs(polarDynamicSample.surfaceTemperatureKelvin - polarStaticSample.surfaceTemperatureKelvin) > 0.5f ||
            glm::length(polarDynamicSample.matteAlbedoRgb - polarStaticSample.matteAlbedoRgb) > 1.0e-3f) {
            std::fprintf(
                stderr,
                "[FAIL] UnifiedSurfaceReliefTests: polar sea-ice rest/dual/elevationOnly parity failed "
                "(dH=%.6f dDual=%.6f dT=%.3f dRgb=%.6f)\n",
                std::abs(polarDynamicElevation - polarStaticElevation),
                std::abs(polarDualSample.primaryElevationMeters - polarDynamicElevation),
                std::abs(polarDynamicSample.surfaceTemperatureKelvin - polarStaticSample.surfaceTemperatureKelvin),
                glm::length(polarDynamicSample.matteAlbedoRgb - polarStaticSample.matteAlbedoRgb));
            return false;
        }

        // Verify P1-4: shallow pressure-ridged sea ice preserves exact rest freeboard (no cliff) and grounds cleanly
        // (both freeboard and ice albedo -> 0) on exposed seabed drawdown.
        {
            surfaceExplorer::OceanAndSeaIceSurfaceDecomposition ridgedIce{};
            ridgedIce.solidBedElevationMeters = -1.0;
            ridgedIce.effectiveWaterDepthMeters = 1.0;
            ridgedIce.seaIceFreeboardDeltaMeters = 0.125; // Exceeds flat 0.1181 seawater ratio due to 1.45x ridge boost
            ridgedIce.seaIceBlendWeight = 0.85f;
            ridgedIce.dryBedAlbedoRgb = {0.20f, 0.18f, 0.16f};
            ridgedIce.seaIceSurfaceAlbedoRgb = {0.82f, 0.86f, 0.90f};
            ridgedIce.hasWater = true;

            double restElevation = 0.0;
            glm::vec3 restAlbedo{0.05f, 0.12f, 0.24f};
            surfaceExplorer::applyFloatingSeaIceOverlayOnDynamicWater(ridgedIce, restElevation, &restAlbedo);
            double drawdownElevation = -1.0;
            glm::vec3 drawdownAlbedo = ridgedIce.dryBedAlbedoRgb;
            surfaceExplorer::applyFloatingSeaIceOverlayOnDynamicWater(ridgedIce, drawdownElevation, &drawdownAlbedo);
            if (std::abs(restElevation - 0.125) > 1.0e-9 || std::abs(drawdownElevation - (-1.0)) > 1.0e-9 ||
                glm::length(drawdownAlbedo - ridgedIce.dryBedAlbedoRgb) > 1.0e-6f) {
                std::fprintf(stderr,
                             "[FAIL] UnifiedSurfaceReliefTests: ridged sea-ice rest/drawdown grounding failed "
                             "(rest=%.6f drawdown=%.6f)\n",
                             restElevation, drawdownElevation);
                return false;
            }
        }

        // Verify P1-2: quiescent stepping of polarPatch preserves cold polar cellSkinTemperaturesKelvin (~250 K).
        const double preStepPolarSkinKelvin = polarPatch.cellSkinTemperaturesKelvin[centerCellIndex];
        if (!surfaceFlowPatch::stepLocalSurfaceFlowPatch(polarPatch, baseClock, 0.2) ||
            std::abs(polarPatch.cellSkinTemperaturesKelvin[centerCellIndex] - preStepPolarSkinKelvin) > 0.5) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: polar cellSkinTemperaturesKelvin drifted after step "
                         "(before=%.2f after=%.2f)\n",
                         preStepPolarSkinKelvin, polarPatch.cellSkinTemperaturesKelvin[centerCellIndex]);
            return false;
        }

        // Verify a tsunami crest under polar sea ice heaves crisp polygonal floes upward cleanly.
        seismicMechanics::SeismicWaveEvent polarTsunami{};
        polarTsunami.epicenterDirectionUnit = canonicalPolarCenter;
        polarTsunami.strikeAxisUnit = polarPatch.southAxisUnit;
        polarTsunami.hypocenterDepthMeters = 800.0;
        polarTsunami.faultLengthMeters = 500.0;
        polarTsunami.coseismicVerticalOffsetMeters = 2.0;
        if (!surfaceFlowPatch::injectCoseismicTsunamiOffsetIntoSurfaceFlowPatch(polarPatch, polarTsunami) ||
            !surfaceFlowPatch::stepLocalSurfaceFlowPatch(polarPatch, baseClock, 1.0)) {
            std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: polar sea-ice tsunami heave step failed\n");
            return false;
        }
        const auto reliefWithPolarTsunami =
            surfaceExplorer::attachLocalSurfaceFlowSnapshot(relief, polarPatch.snapshot);
        double maximumPolarFloeHeaveMeters = 0.0;
        for (int probeIndex = 0; probeIndex < 12; ++probeIndex) {
            const double offsetMeters = (static_cast<double>(probeIndex) - 5.5) * 4.5;
            const glm::dvec3 probeDirection = glm::normalize(
                canonicalPolarCenter + polarPatch.eastAxisUnit * (offsetMeters / std::max(radiusMeters, 1.0)));
            std::uint32_t hintBefore = surfaceExplorer::invalidDelaunayTriangleHint;
            std::uint32_t hintAfter = surfaceExplorer::invalidDelaunayTriangleHint;
            double beforeElevation = 0.0;
            double afterElevation = 0.0;
            static_cast<void>(
                surfaceExplorer::sampleSurfaceReliefWithHint(*relief, probeDirection, hintBefore, &beforeElevation));
            static_cast<void>(surfaceExplorer::sampleSurfaceReliefWithHint(*reliefWithPolarTsunami, probeDirection,
                                                                           hintAfter, &afterElevation));
            maximumPolarFloeHeaveMeters = std::max(maximumPolarFloeHeaveMeters, afterElevation - beforeElevation);
        }
        if (!(maximumPolarFloeHeaveMeters > 0.25)) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: polar sea-ice floes did not heave on tsunami (%.4f m)\n",
                         maximumPolarFloeHeaveMeters);
            return false;
        }

        // Verify Water-vs-Magma seam isolation: tiles with differing fluidKind never couple across a permeable seam.
        {
            surfaceFlowPatch::LocalSurfaceFlowPatch magmaNeighborPatch = polarPatch;
            magmaNeighborPatch.tileKey.tileHorizontalIndex += 1;
            magmaNeighborPatch.fluidKind = surfaceExplorer::SurfaceFlowFluidKind::Magma;
            if (surfaceFlowPatch::tilesSharePermeableWetSeam(polarPatch, magmaNeighborPatch)) {
                std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: Water and Magma tiles coupled across seam\n");
                return false;
            }
        }

        const auto archivedPolar = surfaceFlowPatch::archiveLocalSurfaceFlowPatch(polarPatch, 1U, nullptr);
        surfaceFlowPatch::LocalSurfaceFlowPatch restoredPolar{};
        if (!surfaceFlowPatch::restoreArchivedSurfaceFlowTile(restoredPolar, archivedPolar, wetSnapshot, nullptr,
                                                              false) ||
            restoredPolar.fluidKind != surfaceExplorer::SurfaceFlowFluidKind::Water ||
            restoredPolar.cellSubmergedAbyssalDepthsMeters != polarPatch.cellSubmergedAbyssalDepthsMeters ||
            restoredPolar.cellInitialBulkTemperaturesKelvin != polarPatch.cellInitialBulkTemperaturesKelvin) {
            std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: polar Water tile archive/restore mismatch\n");
            return false;
        }

        // (g) Falsifiable multi-tile PersistentSurfaceFlowStore coupled ocean tsunami propagation across tile seams:
        //     inject strictly into activeOceanTile ONLY, assert 0.000 m wave in all neighbors pre-step, then verify
        //     conservative cross-seam propagation into an adjacent ocean tile post-step.
        surfaceFlowPatch::PersistentSurfaceFlowStore oceanStore{};
        oceanStore.initializeWithAmbientOceanWaves = false;
        auto selectedOceanTile = surfaceFlowPatch::selectOrAcquirePersistentSurfaceFlowTile(oceanStore, wetSnapshot,
                                                                                            warmDirection, 0.0, true);
        if (!selectedOceanTile || *selectedOceanTile == nullptr || !(*selectedOceanTile)->hasActiveMobileFlow ||
            (*selectedOceanTile)->fluidKind != surfaceExplorer::SurfaceFlowFluidKind::Water ||
            oceanStore.tiles.size() < 2U) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: PersistentSurfaceFlowStore failed multi-tile Water init\n");
            return false;
        }
        auto* activeOceanTile = *selectedOceanTile;
        for (auto& [tileKey, entry] : oceanStore.tiles) {
            static_cast<void>(tileKey);
            entry.patch.enableAstronomicalForcing = false;
        }
        const auto measureMaximumNeighborWaveMeters = [&]() noexcept {
            double peakNeighborWaveMeters = 0.0;
            for (const auto& [tileKey, entry] : oceanStore.tiles) {
                if (tileKey == activeOceanTile->tileKey) {
                    continue;
                }
                for (std::size_t cellIndex = 0U; cellIndex < entry.patch.state.cells.size(); ++cellIndex) {
                    const auto& cell = entry.patch.state.cells[cellIndex];
                    const double elevation = cell.bedElevationMeters + cell.mobileDepthMeters;
                    peakNeighborWaveMeters = std::max(
                        peakNeighborWaveMeters, std::abs(elevation - entry.patch.cellBaseElevationsMeters[cellIndex]));
                }
            }
            return peakNeighborWaveMeters;
        };
        seismicMechanics::SeismicWaveEvent seamTsunami{};
        seamTsunami.epicenterDirectionUnit =
            glm::normalize(activeOceanTile->centerDirectionUnit +
                           activeOceanTile->eastAxisUnit * (52.0 / std::max(radiusMeters, 1.0)));
        seamTsunami.strikeAxisUnit = activeOceanTile->southAxisUnit;
        seamTsunami.hypocenterDepthMeters = 800.0;
        seamTsunami.faultLengthMeters = 500.0;
        seamTsunami.coseismicVerticalOffsetMeters = 2.0;
        if (!surfaceFlowPatch::injectCoseismicTsunamiOffsetIntoSurfaceFlowPatch(*activeOceanTile, seamTsunami)) {
            std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: single-tile ocean tsunami injection failed\n");
            return false;
        }
        const double preStepMaximumNeighborWaveMeters = measureMaximumNeighborWaveMeters();
        const auto multiTileLedger = surfaceFlowPatch::stepActivePersistentSurfaceFlowTile(oceanStore, baseClock, 2.0);
        const double maximumNeighborWaveMeters = measureMaximumNeighborWaveMeters();
        if (preStepMaximumNeighborWaveMeters > 1.0e-9 || !multiTileLedger ||
            multiTileLedger->relativeVolumeConservationError > 1.0e-10 || !activeOceanTile->snapshot ||
            activeOceanTile->snapshot->fluidKind != surfaceExplorer::SurfaceFlowFluidKind::Water ||
            !(maximumNeighborWaveMeters > 0.10)) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: multi-tile Water tsunami propagation failed "
                         "(pre=%.6f ok=%d relErr=%.3e post=%.4f)\n",
                         preStepMaximumNeighborWaveMeters, static_cast<int>(multiTileLedger.has_value()),
                         multiTileLedger ? multiTileLedger->relativeVolumeConservationError : -1.0,
                         maximumNeighborWaveMeters);
            return false;
        }

        // 8. Slice W2: Vacuum ocean has exact 0.000 m wind-wave displacement while atmospheric open ocean exhibits
        //    real propagating dispersive waves that travel over live time and preserve seabed clearance & 0 m
        //    perimeter.
        {
            auto vacuumColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*wetColumns);
            vacuumColumns->revision += 10U;
            vacuumColumns->parameters.enableAtmosphere = false;
            auto vacuumSample =
                std::make_shared<std::remove_cvref_t<decltype(*wetSnapshot.sample)>>(*wetSnapshot.sample);
            vacuumSample->columns = vacuumColumns;
            planetRun::Snapshot vacuumSnapshot = wetSnapshot;
            vacuumSnapshot.sample = vacuumSample;
            const auto vacuumRelief = surfaceExplorer::prepareSurfaceRelief(vacuumSnapshot);
            surfaceFlowPatch::LocalSurfaceFlowPatch vacuumPatch{};
            vacuumPatch.enableAstronomicalForcing = false;
            surfaceFlowPatch::initializeLocalSurfaceFlowPatch(vacuumPatch, vacuumSnapshot, warmDirection, baseClock);
            if (!vacuumRelief || !vacuumPatch.snapshot) {
                std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: vacuum ocean Water init failed\n");
                return false;
            }
            const auto vacuumReliefWithFlow =
                surfaceExplorer::attachLocalSurfaceFlowSnapshot(vacuumRelief, vacuumPatch.snapshot);
            std::uint32_t vacuumHintStatic = surfaceExplorer::invalidDelaunayTriangleHint;
            std::uint32_t vacuumHintDynamic = surfaceExplorer::invalidDelaunayTriangleHint;
            double vacuumStaticElevation = 0.0;
            double vacuumDynamicElevation = 0.0;
            static_cast<void>(surfaceExplorer::sampleSurfaceReliefWithHint(*vacuumRelief, warmDirection,
                                                                           vacuumHintStatic, &vacuumStaticElevation));
            static_cast<void>(surfaceExplorer::sampleSurfaceReliefWithHint(*vacuumReliefWithFlow, warmDirection,
                                                                           vacuumHintDynamic, &vacuumDynamicElevation));
            if (std::abs(vacuumDynamicElevation - vacuumStaticElevation) > 1.0e-3) {
                std::fprintf(stderr,
                             "[FAIL] UnifiedSurfaceReliefTests: vacuum ocean had non-zero wind wave (dH=%.6f)\n",
                             std::abs(vacuumDynamicElevation - vacuumStaticElevation));
                return false;
            }

            // Atmospheric wind-wave propagation over time on a 1-bar Earth-like ocean: advance sessionElapsedSeconds
            // and verify meter-scale dispersive waves propagate cleanly while remaining above the solid seabed.
            auto earthWindColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*wetColumns);
            earthWindColumns->revision += 11U;
            earthWindColumns->parameters.enableAtmosphere = true;
            earthWindColumns->atmosphere.surfacePressurePascals = 101'325.0;
            earthWindColumns->atmosphere.meanMolarMassKilogramsPerMole = 0.02897;
            earthWindColumns->atmosphere.infraredOpticalDepth = 1.0;
            earthWindColumns->atmosphere.effectiveBondAlbedo = 0.30;
            auto earthWindSample =
                std::make_shared<std::remove_cvref_t<decltype(*wetSnapshot.sample)>>(*wetSnapshot.sample);
            earthWindSample->columns = earthWindColumns;
            planetRun::Snapshot earthWindSnapshot = wetSnapshot;
            earthWindSnapshot.sample = earthWindSample;
            const auto earthWindRelief = surfaceExplorer::prepareSurfaceRelief(earthWindSnapshot);
            surfaceFlowPatch::LocalSurfaceFlowPatch earthWindPatch{};
            earthWindPatch.enableAstronomicalForcing = false;
            surfaceFlowPatch::initializeLocalSurfaceFlowPatch(earthWindPatch, earthWindSnapshot, warmDirection,
                                                              baseClock);
            if (!earthWindRelief || !earthWindPatch.snapshot) {
                std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: Earth-like windy ocean Water init failed\n");
                return false;
            }
            const auto windySnapshot0 = earthWindPatch.snapshot;
            const auto windyStepLedger = surfaceFlowPatch::stepLocalSurfaceFlowPatch(earthWindPatch, baseClock, 8.0);
            if (!windyStepLedger || windyStepLedger->relativeVolumeConservationError > 1.0e-10 ||
                !earthWindPatch.snapshot) {
                std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: Earth-like windy ocean Water step failed\n");
                return false;
            }
            const auto windySnapshot1 = earthWindPatch.snapshot;
            const auto windyRelief0 = surfaceExplorer::attachLocalSurfaceFlowSnapshot(earthWindRelief, windySnapshot0);
            const auto windyRelief1 = surfaceExplorer::attachLocalSurfaceFlowSnapshot(earthWindRelief, windySnapshot1);
            double maximumTemporalWaveDelta = 0.0;
            double peakSignificantWaveHeightMeters = 0.0;
            for (int probeIndex = 0; probeIndex < 16; ++probeIndex) {
                const double offsetMeters = (static_cast<double>(probeIndex) - 7.5) * 3.0;
                const glm::dvec3 probeDirection = glm::normalize(
                    warmDirection + earthWindPatch.eastAxisUnit * (offsetMeters / std::max(radiusMeters, 1.0)));
                std::uint32_t hint0 = surfaceExplorer::invalidDelaunayTriangleHint;
                std::uint32_t hint1 = surfaceExplorer::invalidDelaunayTriangleHint;
                std::uint32_t hintDual1 = surfaceExplorer::invalidDelaunayTriangleHint;
                double elevation0 = 0.0;
                double elevation1 = 0.0;
                const auto sample0 =
                    surfaceExplorer::sampleSurfaceReliefWithHint(*windyRelief0, probeDirection, hint0, &elevation0);
                const auto sample1 =
                    surfaceExplorer::sampleSurfaceReliefWithHint(*windyRelief1, probeDirection, hint1, &elevation1);
                const auto dualSample1 = surfaceExplorer::sampleSurfaceReliefDualStageWithHint(
                    *windyRelief1, probeDirection, hintDual1, surfaceExplorer::PlanetaryCascadeEvaluationMode::BaseOnly,
                    true, nullptr, true, nullptr, false);
                const auto voxelColumn1 = surfaceExplorer::sampleSurfaceVoxelColumn(*windyRelief1, probeDirection);
                if (elevation0 < sample0.oceanSurfaceDecomposition.solidBedElevationMeters - 1.0e-6 ||
                    elevation1 < sample1.oceanSurfaceDecomposition.solidBedElevationMeters - 1.0e-6 ||
                    std::abs(dualSample1.primaryElevationMeters - elevation1) > 1.0e-9 ||
                    voxelColumn1.topLayer != sample1.column.topLayer) {
                    std::fprintf(stderr,
                                 "[FAIL] UnifiedSurfaceReliefTests: windy ocean seabed clearance or sampler parity "
                                 "failed\n");
                    return false;
                }
                peakSignificantWaveHeightMeters =
                    std::max(peakSignificantWaveHeightMeters,
                             static_cast<double>(sample0.oceanSurfaceDecomposition.oceanSignificantWaveHeightMeters));
                maximumTemporalWaveDelta = std::max(maximumTemporalWaveDelta, std::abs(elevation1 - elevation0));
            }
            // Verify 0.000 m perimeter seam & Jolt collision tile validity on active 1-bar wind waves.
            const glm::dvec3 windyPerimeter =
                glm::normalize(warmDirection + earthWindPatch.eastAxisUnit *
                                                   (windySnapshot1->halfExtentMeters / std::max(radiusMeters, 1.0)));
            std::uint32_t perimeterHintStatic = surfaceExplorer::invalidDelaunayTriangleHint;
            std::uint32_t perimeterHintDynamic = surfaceExplorer::invalidDelaunayTriangleHint;
            double perimeterStaticElevation = 0.0;
            double perimeterDynamicElevation = 0.0;
            static_cast<void>(surfaceExplorer::sampleSurfaceReliefWithHint(
                *earthWindRelief, windyPerimeter, perimeterHintStatic, &perimeterStaticElevation));
            static_cast<void>(surfaceExplorer::sampleSurfaceReliefWithHint(
                *windyRelief1, windyPerimeter, perimeterHintDynamic, &perimeterDynamicElevation));
            const auto joltLibrary = jolt::acquireSharedJoltLibrary();
            const surfaceExplorer::SurfaceExplorer windyExplorer = surfaceExplorer::placeSurfaceExplorer(warmDirection);
            const auto windyCollisionTile =
                surfaceExplorer::readSurfaceCollisionTile(windyExplorer, windyRelief1.get(), radiusMeters, {0, 0});
            const bool hasValidCollisionTile = std::holds_alternative<JPH::RefConst<JPH::Shape>>(windyCollisionTile) ||
                                               std::holds_alternative<float>(windyCollisionTile);
            if (!(peakSignificantWaveHeightMeters > 0.50) || !(maximumTemporalWaveDelta > 0.25) ||
                std::abs(perimeterDynamicElevation - perimeterStaticElevation) > 1.0e-3 || !hasValidCollisionTile) {
                std::fprintf(stderr,
                             "[FAIL] UnifiedSurfaceReliefTests: 1-bar atmospheric ocean wind waves did not propagate "
                             "(Hs=%.4f m maxTemporalDelta=%.4f m seam=%.6f m)\n",
                             peakSignificantWaveHeightMeters, maximumTemporalWaveDelta,
                             std::abs(perimeterDynamicElevation - perimeterStaticElevation));
                return false;
            }

            // 9a. Coastal drawdown parity: drained equilibrium ocean cells (initialWaterMask = 1, mobileDepth = 0)
            // must expose solid seabed without snapping back to static sea level, while dry land (initialWaterMask = 0,
            // mobileDepth = 0) keeps static 0.25 m terrain and skips dynamic chunk promotion.
            {
                auto drainedRelief = std::make_shared<surfaceExplorer::SurfaceRelief>(*earthWindRelief);
                auto drainedPlanetary =
                    std::make_shared<surfaceExplorer::PlanetarySurfaceRelief>(*earthWindRelief->planetaryCells);
                const std::size_t drainedCells = drainedPlanetary->cellElevationsMeters.size();
                drainedPlanetary->cellElevationsMeters.assign(drainedCells, -1.0);
                for (std::size_t index = 0U; index < drainedCells; ++index) {
                    drainedPlanetary->cellColumns[index] = surfaceExplorer::makeSurfaceVoxelColumn(-1.0);
                }
                drainedPlanetary->hydrosphere.cellWaterDepthMeters.assign(drainedCells, 1.0f);
                drainedPlanetary->hydrosphere.cellWaterSurfaceElevationMeters.assign(drainedCells, 0.0);
                drainedPlanetary->hydrosphere.cellSurfaceIceFraction.assign(drainedCells, 0.80f);
                drainedPlanetary->hydrosphere.cellSeaIceThicknessMeters.assign(drainedCells, 1.2f);
                drainedPlanetary->hasAuthoritativeSurfaceWater = true;
                drainedPlanetary->hasAuthoritativeSeaIce = true;
                drainedPlanetary->processFields.valid = false;
                drainedRelief->planetaryCells = drainedPlanetary;

                auto drawdownSnapshot = std::make_shared<surfaceExplorer::LocalSurfaceFlowSnapshot>();
                drawdownSnapshot->centerDirectionUnit = warmDirection;
                drawdownSnapshot->eastAxisUnit = windyExplorer.east;
                drawdownSnapshot->southAxisUnit = windyExplorer.south;
                drawdownSnapshot->planetRadiusMeters = radiusMeters;
                drawdownSnapshot->minimumNormalDot = 0.999;
                drawdownSnapshot->gridSideCells = 16U;
                drawdownSnapshot->cellSpacingMeters = 2.0;
                drawdownSnapshot->halfExtentMeters = 16.0;
                drawdownSnapshot->edgeBlendMarginMeters = 2.0;
                drawdownSnapshot->fluidKind = surfaceExplorer::SurfaceFlowFluidKind::Water;
                drawdownSnapshot->hasActiveMobileFlow = true;
                const std::size_t patchCells = 16U * 16U;
                const glm::vec3 drySeabedAlbedo{0.31f, 0.24f, 0.16f};
                drawdownSnapshot->surfaceElevationMeters.assign(patchCells, -1.0);
                drawdownSnapshot->temperatureKelvin.assign(patchCells, 275.0f);
                drawdownSnapshot->bulkTemperatureKelvin.assign(patchCells, 275.0f);
                drawdownSnapshot->liquidMassFraction.assign(patchCells, 0.0f);
                drawdownSnapshot->mobileDepthMeters.assign(patchCells, 0.0f);
                drawdownSnapshot->accretedBedThicknessMeters.assign(patchCells, 0.0f);
                drawdownSnapshot->matteAlbedoRgb.assign(patchCells, drySeabedAlbedo);
                drawdownSnapshot->initialWaterMask.assign(patchCells, 1U);

                const auto attachedDrawdown =
                    surfaceExplorer::attachLocalSurfaceFlowSnapshot(drainedRelief, drawdownSnapshot);
                std::uint32_t drawdownHint = surfaceExplorer::invalidDelaunayTriangleHint;
                double drawdownElevation = 0.0;
                const auto drawdownSample = surfaceExplorer::sampleSurfaceReliefWithHint(
                    *attachedDrawdown, warmDirection, drawdownHint, &drawdownElevation);
                const bool drainedOverlap = surfaceExplorer::chartBoundsOverlapWetWaterFlowCells(
                    *drawdownSnapshot, windyExplorer, radiusMeters, glm::dvec2{-4.0, -4.0}, glm::dvec2{4.0, 4.0});
                drawdownSnapshot->initialWaterMask.assign(patchCells, 0U);
                const bool dryLandOverlap = surfaceExplorer::chartBoundsOverlapWetWaterFlowCells(
                    *drawdownSnapshot, windyExplorer, radiusMeters, glm::dvec2{-4.0, -4.0}, glm::dvec2{4.0, 4.0});
                if (std::abs(drawdownElevation - (-1.0)) > 0.05 ||
                    glm::length(drawdownSample.matteAlbedoRgb - drySeabedAlbedo) > 0.02f || !drainedOverlap ||
                    dryLandOverlap) {
                    std::fprintf(stderr,
                                 "[FAIL] UnifiedSurfaceReliefTests: coastal drawdown parity failed (elev=%.4f "
                                 "drainedOverlap=%d dryOverlap=%d)\n",
                                 drawdownElevation, static_cast<int>(drainedOverlap), static_cast<int>(dryLandOverlap));
                    return false;
                }
            }

            // 9b. Marine impact crater rim uplift through > 510 m basalt-crusted ocean must retain basalt crust and
            // match SampleAuthoritativeSurfaceElevation identically on the emerging rim island.
            {
                auto marineColumns =
                    std::make_shared<simulation::planetColumns::PlanetColumns>(*baseSnapshot.sample->columns);
                marineColumns->revision += 77U;
                const std::size_t cellCount = marineColumns->columnCount();
                std::fill(marineColumns->elevationMeters.begin(), marineColumns->elevationMeters.end(), -600.0);
                std::fill(marineColumns->surfaceTemperatureKelvin.begin(),
                          marineColumns->surfaceTemperatureKelvin.end(), 285.0);
                std::fill(marineColumns->crustTemperatureKelvin.begin(), marineColumns->crustTemperatureKelvin.end(),
                          285.0);
                std::fill(marineColumns->surfaceLiquidFraction.begin(), marineColumns->surfaceLiquidFraction.end(),
                          0.0);
                for (std::size_t index = 0U; index < cellCount; ++index) {
                    marineColumns->waterMassKilograms[index] =
                        marineColumns->grid->cellAreasSquareMeters[index] * 600.0 *
                        simulation::planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
                    marineColumns->surfaceIceMassKilograms[index] = 0.0;
                    marineColumns->surfaceIceFraction[index] = 0.0;
                }
                const double gravity = marineColumns->parameters.surfaceGravityMetersPerSecondSquared;
                const auto dimensions =
                    simulation::crustalImpacts::computeVolumeConservingCraterDimensions(60'000.0, gravity);
                const core::Vector3Double craterCenter = marineColumns->grid->cellDirections[0U];
                const bool appendedMarineCrater =
                    marineColumns->impactCraters.macroCraters
                        .append(simulation::crustalImpacts::ImpactCraterRecord{
                            .centerDirectionX = static_cast<float>(craterCenter.coordinateX),
                            .centerDirectionY = static_cast<float>(craterCenter.coordinateY),
                            .centerDirectionZ = static_cast<float>(craterCenter.coordinateZ),
                            .rimRadiusMeters = static_cast<float>(dimensions.rimRadiusMeters),
                            .excavationDepthMeters = static_cast<float>(dimensions.excavationDepthMeters),
                            .rimHeightMeters = 800.0F,
                            .centralUpliftHeightMeters = 900.0F,
                            .burialFillMeters = 0.0F,
                            .degradationFraction = 0.0F,
                            .complexityBlend = static_cast<float>(dimensions.complexityBlend),
                            .impactAngleRadians = static_cast<float>(0.35 * std::numbers::pi),
                            .impactAzimuthRadians = 0.0F,
                            .hostCellIndex = 0U,
                        })
                        .has_value();
                static_cast<void>(appendedMarineCrater);
                marineColumns->impactCraters.referenceGravityMetersPerSecondSquared = gravity;
                marineColumns->impactCraters.elapsedBombardmentSeconds = 1.0e14;
                marineColumns->impactCraters.elapsedBombardmentWholeSeconds = 100'000'000'000'000LL;
                auto marineSample =
                    std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
                marineSample->columns = marineColumns;
                planetRun::Snapshot marineSnapshot = baseSnapshot;
                marineSnapshot.sample = marineSample;
                const auto marineRelief = surfaceExplorer::prepareSurfaceRelief(marineSnapshot);
                if (!marineRelief || !marineRelief->planetaryCells || !marineRelief->planetaryCells->hasImpactCraters ||
                    !marineRelief->planetaryCells->hasSolidifiedBasaltCrust) {
                    std::fprintf(stderr,
                                 "[FAIL] UnifiedSurfaceReliefTests: marine crater test did not activate both craters "
                                 "and basalt crust\n");
                    return false;
                }
                const auto unifiedMarineSampler =
                    surfaceExplorer::UnifiedAuthoritativeElevationSampler::create(marineSnapshot);
                const core::Vector3Double rimDirectionVector = core::normalizeVector(
                    core::addVectors(craterCenter, core::scaleVector(marineColumns->grid->cellEastTangents[0U],
                                                                     dimensions.rimRadiusMeters / radiusMeters)));
                const glm::dvec3 rimDirection{rimDirectionVector.coordinateX, rimDirectionVector.coordinateY,
                                              rimDirectionVector.coordinateZ};
                std::uint32_t hintRim = surfaceExplorer::invalidDelaunayTriangleHint;
                double rimPlanetaryElevation = 0.0;
                static_cast<void>(surfaceExplorer::samplePlanetarySurfaceWithHint(
                    *marineRelief->planetaryCells, rimDirection, hintRim, &rimPlanetaryElevation));
                std::uint32_t hintUnifiedRim = surfaceExplorer::invalidDelaunayTriangleHint;
                const double rimUnifiedElevation =
                    unifiedMarineSampler.sampleElevationMeters(rimDirection, hintUnifiedRim);
                const auto rimDatum =
                    surfaceExplorer::sampleAuthoritativeSurfaceDatum(marineSnapshot, rimDirectionVector);
                if (!(rimPlanetaryElevation > 50.0) || std::abs(rimPlanetaryElevation - rimUnifiedElevation) > 1.0e-6 ||
                    std::abs(rimPlanetaryElevation - rimDatum.elevationMeters) > 1.0e-6) {
                    std::fprintf(stderr,
                                 "[FAIL] UnifiedSurfaceReliefTests: marine crater rim basalt parity failed "
                                 "(planetary=%.6f unified=%.6f authoritative=%.6f)\n",
                                 rimPlanetaryElevation, rimUnifiedElevation, rimDatum.elevationMeters);
                    return false;
                }
            }

            // 10. Slice W3 Marginal Ice Zone wave-ice interaction: end-to-end prepareSurfaceRelief propagation and
            // UnifiedAuthoritativeElevationSampler / sampleAuthoritativeSurfaceDatum parity, continuous floe-diameter
            // taper across localIceFraction = 1e-4, flexural breakup diameter shift, and elevationOnly parity.
            {
                // 10a. End-to-end prepareSurfaceRelief propagation on a windy marginal-ice planet must retain both W3
                // hydrosphere vectors and match UnifiedAuthoritativeElevationSampler + sampleAuthoritativeSurfaceDatum.
                auto endToEndColumns =
                    std::make_shared<simulation::planetColumns::PlanetColumns>(*baseSnapshot.sample->columns);
                endToEndColumns->revision += 88U;
                auto compactGrid = std::make_shared<world::voronoiSphere::VoronoiSphereGrid>(*endToEndColumns->grid);
                const double compactScale = 3.2e5 / std::max(compactGrid->planetRadiusMeters, 1.0);
                compactGrid->planetRadiusMeters = 3.2e5;
                for (double& area : compactGrid->cellAreasSquareMeters) {
                    area *= compactScale * compactScale;
                }
                endToEndColumns->grid = compactGrid;
                endToEndColumns->parameters.enableAtmosphere = true;
                endToEndColumns->atmosphere.surfacePressurePascals = 101'325.0;
                endToEndColumns->atmosphere.meanMolarMassKilogramsPerMole = 0.02897;
                endToEndColumns->atmosphere.infraredOpticalDepth = 1.0;
                endToEndColumns->atmosphere.effectiveBondAlbedo = 0.30;
                const std::size_t endToEndCellCount = endToEndColumns->columnCount();
                std::size_t marginalIceEdgeCell = endToEndCellCount;
                for (std::size_t index = 0U; index < endToEndCellCount; ++index) {
                    const double area = compactGrid->cellAreasSquareMeters[index];
                    const double coordinateY = compactGrid->cellDirections[index].coordinateY;
                    endToEndColumns->elevationMeters[index] = -2000.0;
                    endToEndColumns->waterMassKilograms[index] =
                        2000.0 * area * simulation::planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
                    endToEndColumns->surfaceTemperatureKelvin[index] = 295.0 - 50.0 * std::abs(coordinateY);
                    endToEndColumns->crustTemperatureKelvin[index] = 295.0 - 50.0 * std::abs(coordinateY);
                    endToEndColumns->surfaceLiquidFraction[index] = 0.0;
                    if (coordinateY > 0.55) {
                        endToEndColumns->surfaceIceFraction[index] = 0.88;
                        endToEndColumns->surfaceIceMassKilograms[index] =
                            1.0 * area * simulation::columnHydrosphere::seaIceDensityKilogramsPerCubicMeter;
                    } else {
                        endToEndColumns->surfaceIceFraction[index] = 0.0;
                        endToEndColumns->surfaceIceMassKilograms[index] = 0.0;
                    }
                }
                auto endToEndSample =
                    std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
                endToEndSample->columns = endToEndColumns;
                endToEndSample->time.elapsedSeconds = simulation::time::ExactSeconds{100'000'000'000'000'000LL};
                planetRun::Snapshot endToEndSnapshot = baseSnapshot;
                endToEndSnapshot.sample = endToEndSample;
                endToEndSnapshot.reference.meanSurfaceRadiusMeters = compactGrid->planetRadiusMeters;

                const auto preparedMarginalIceRelief = surfaceExplorer::prepareSurfaceRelief(endToEndSnapshot);
                if (!preparedMarginalIceRelief || !preparedMarginalIceRelief->planetaryCells) {
                    std::fprintf(stderr,
                                 "[FAIL] UnifiedSurfaceReliefTests: end-to-end prepareSurfaceRelief failed for MIZ\n");
                    return false;
                }
                const auto& preparedHydrosphere = preparedMarginalIceRelief->planetaryCells->hydrosphere;
                std::size_t nonZeroPenetrationCount = 0U;
                std::size_t nonZeroBreakupCount = 0U;
                for (std::size_t index = 0U; index < endToEndCellCount; ++index) {
                    if (index < preparedHydrosphere.cellMarginalIcePenetrationMeters.size() &&
                        preparedHydrosphere.cellMarginalIcePenetrationMeters[index] > 0.0f) {
                        ++nonZeroPenetrationCount;
                    }
                    if (index < preparedHydrosphere.cellSeaIceFlexuralBreakupFraction.size() &&
                        preparedHydrosphere.cellSeaIceFlexuralBreakupFraction[index] > 0.10f) {
                        ++nonZeroBreakupCount;
                        if (marginalIceEdgeCell >= endToEndCellCount) {
                            marginalIceEdgeCell = index;
                        }
                    }
                }
                if (preparedHydrosphere.cellMarginalIcePenetrationMeters.size() != endToEndCellCount ||
                    preparedHydrosphere.cellSeaIceFlexuralBreakupFraction.size() != endToEndCellCount ||
                    nonZeroPenetrationCount == 0U || nonZeroBreakupCount == 0U ||
                    marginalIceEdgeCell >= endToEndCellCount) {
                    std::fprintf(stderr,
                                 "[FAIL] UnifiedSurfaceReliefTests: prepareSurfaceRelief dropped W3 hydrosphere "
                                 "vectors (penetration=%zu breakup=%zu)\n",
                                 nonZeroPenetrationCount, nonZeroBreakupCount);
                    return false;
                }
                const auto unifiedMarginalIceSampler =
                    surfaceExplorer::UnifiedAuthoritativeElevationSampler::create(endToEndSnapshot);
                const core::Vector3Double edgeDirectionVector = compactGrid->cellDirections[marginalIceEdgeCell];
                const glm::dvec3 edgeDirection{edgeDirectionVector.coordinateX, edgeDirectionVector.coordinateY,
                                               edgeDirectionVector.coordinateZ};
                std::uint32_t edgeHintPlanetary = surfaceExplorer::invalidDelaunayTriangleHint;
                double edgePlanetaryElevation = 0.0;
                static_cast<void>(surfaceExplorer::samplePlanetarySurfaceWithHint(
                    *preparedMarginalIceRelief->planetaryCells, edgeDirection, edgeHintPlanetary,
                    &edgePlanetaryElevation));
                std::uint32_t edgeHintUnified = surfaceExplorer::invalidDelaunayTriangleHint;
                const double edgeUnifiedElevation =
                    unifiedMarginalIceSampler.sampleElevationMeters(edgeDirection, edgeHintUnified);
                const auto edgeDatum =
                    surfaceExplorer::sampleAuthoritativeSurfaceDatum(endToEndSnapshot, edgeDirectionVector);
                if (std::abs(edgePlanetaryElevation - edgeUnifiedElevation) > 1.0e-6 ||
                    std::abs(edgePlanetaryElevation - edgeDatum.elevationMeters) > 1.0e-6) {
                    std::fprintf(stderr,
                                 "[FAIL] UnifiedSurfaceReliefTests: MIZ datum/relief elevation parity failed "
                                 "(planetary=%.6f unified=%.6f datum=%.6f)\n",
                                 edgePlanetaryElevation, edgeUnifiedElevation, edgeDatum.elevationMeters);
                    return false;
                }

                // 10b. Flexural breakup floe-diameter shift, elevationOnly parity, and 1e-4 margin taper continuity.
                auto marginalIcePlanetary =
                    std::make_shared<surfaceExplorer::PlanetarySurfaceRelief>(*earthWindRelief->planetaryCells);
                const std::size_t cellCount = marginalIcePlanetary->cellElevationsMeters.size();
                marginalIcePlanetary->cellElevationsMeters.assign(cellCount, -2000.0);
                for (std::size_t index = 0U; index < cellCount; ++index) {
                    marginalIcePlanetary->cellColumns[index] = surfaceExplorer::makeSurfaceVoxelColumn(-2000.0);
                }
                marginalIcePlanetary->hydrosphere.cellWaterDepthMeters.assign(cellCount, 2000.0f);
                marginalIcePlanetary->hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount, 0.0);
                marginalIcePlanetary->hydrosphere.cellSurfaceIceFraction.assign(cellCount, 0.90f);
                marginalIcePlanetary->hydrosphere.cellSeaIceThicknessMeters.assign(cellCount, 1.2f);
                marginalIcePlanetary->hydrosphere.cellOceanSignificantWaveHeightMeters.assign(cellCount, 3.8f);
                marginalIcePlanetary->hydrosphere.cellOceanPeakWavePeriodSeconds.assign(cellCount, 7.5f);
                marginalIcePlanetary->hydrosphere.cellOceanWindDirectionX.assign(cellCount, 0.0f);
                marginalIcePlanetary->hydrosphere.cellOceanWindDirectionY.assign(cellCount, 1.0f);
                marginalIcePlanetary->hydrosphere.cellOceanWindDirectionZ.assign(cellCount, 0.0f);
                marginalIcePlanetary->hydrosphere.cellMarginalIcePenetrationMeters.assign(cellCount, 8'000.0f);
                marginalIcePlanetary->hydrosphere.cellSeaIceFlexuralBreakupFraction.assign(cellCount, 1.0f);
                marginalIcePlanetary->hydrosphere.surfaceGravityMetersPerSecondSquared =
                    baseSnapshot.sample->columns->parameters.surfaceGravityMetersPerSecondSquared;
                marginalIcePlanetary->hasAuthoritativeSurfaceWater = true;
                marginalIcePlanetary->hasAuthoritativeSeaIce = true;

                auto intactPlanetary = std::make_shared<surfaceExplorer::PlanetarySurfaceRelief>(*marginalIcePlanetary);
                intactPlanetary->hydrosphere.cellSeaIceFlexuralBreakupFraction.assign(cellCount, 0.0f);
                intactPlanetary->hydrosphere.cellMarginalIcePenetrationMeters.assign(cellCount, 280'000.0f);

                auto sparseIceMarginPlanetary =
                    std::make_shared<surfaceExplorer::PlanetarySurfaceRelief>(*marginalIcePlanetary);
                sparseIceMarginPlanetary->hydrosphere.cellSurfaceIceFraction.assign(cellCount, 1.1e-4f);
                sparseIceMarginPlanetary->hydrosphere.cellSeaIceThicknessMeters.assign(cellCount, 0.002f);

                const glm::dvec3 probeCenter = warmDirection;
                const auto marginalIceExplorer = surfaceExplorer::placeSurfaceExplorer(probeCenter);
                double fracturedDiameterSum = 0.0;
                double intactDiameterSum = 0.0;
                std::size_t fracturedFloeHits = 0U;
                std::size_t intactFloeHits = 0U;
                double maximumElevationOnlyDrift = 0.0;
                double maximumFloeDiameterDrift = 0.0;
                double maximumSparseMarginDiameter = 0.0;
                for (int sampleIndex = 0; sampleIndex < 36; ++sampleIndex) {
                    const double eastMeters = static_cast<double>((sampleIndex % 6) - 3) * 18.0;
                    const int southGridOffset = (sampleIndex / 6) - 3;
                    const double southMeters = static_cast<double>(southGridOffset) * 18.0;
                    const glm::dvec3 direction =
                        glm::normalize(probeCenter + (marginalIceExplorer.east * eastMeters +
                                                      marginalIceExplorer.south * southMeters) /
                                                         std::max(radiusMeters, 1.0));
                    std::uint32_t hintFull = surfaceExplorer::invalidDelaunayTriangleHint;
                    std::uint32_t hintElevationOnly = surfaceExplorer::invalidDelaunayTriangleHint;
                    std::uint32_t hintIntact = surfaceExplorer::invalidDelaunayTriangleHint;
                    std::uint32_t hintSparseMargin = surfaceExplorer::invalidDelaunayTriangleHint;
                    double fullElevation = 0.0;
                    double elevationOnlyElevation = 0.0;
                    const auto fullSample = surfaceExplorer::samplePlanetarySurfaceWithHint(
                        *marginalIcePlanetary, direction, hintFull, &fullElevation);
                    const auto elevationOnlySample = surfaceExplorer::samplePlanetarySurfaceWithHint(
                        *marginalIcePlanetary, direction, hintElevationOnly, &elevationOnlyElevation, nullptr, nullptr,
                        true);
                    const auto intactSample =
                        surfaceExplorer::samplePlanetarySurfaceWithHint(*intactPlanetary, direction, hintIntact);
                    const auto sparseMarginSample = surfaceExplorer::samplePlanetarySurfaceWithHint(
                        *sparseIceMarginPlanetary, direction, hintSparseMargin);
                    maximumElevationOnlyDrift =
                        std::max(maximumElevationOnlyDrift, std::abs(fullElevation - elevationOnlyElevation));
                    maximumFloeDiameterDrift = std::max(
                        maximumFloeDiameterDrift,
                        std::abs(static_cast<double>(fullSample.oceanSurfaceDecomposition.effectiveFloeDiameterMeters) -
                                 static_cast<double>(
                                     elevationOnlySample.oceanSurfaceDecomposition.effectiveFloeDiameterMeters)));
                    maximumSparseMarginDiameter = std::max(
                        maximumSparseMarginDiameter,
                        static_cast<double>(sparseMarginSample.oceanSurfaceDecomposition.effectiveFloeDiameterMeters));
                    if (fullSample.oceanSurfaceDecomposition.effectiveFloeDiameterMeters > 4.0f) {
                        fracturedDiameterSum +=
                            static_cast<double>(fullSample.oceanSurfaceDecomposition.effectiveFloeDiameterMeters);
                        ++fracturedFloeHits;
                    }
                    if (intactSample.oceanSurfaceDecomposition.effectiveFloeDiameterMeters > 4.0f) {
                        intactDiameterSum +=
                            static_cast<double>(intactSample.oceanSurfaceDecomposition.effectiveFloeDiameterMeters);
                        ++intactFloeHits;
                    }
                }
                const double meanFracturedDiameter =
                    fracturedFloeHits > 0U ? (fracturedDiameterSum / static_cast<double>(fracturedFloeHits)) : 0.0;
                const double meanIntactDiameter =
                    intactFloeHits > 0U ? (intactDiameterSum / static_cast<double>(intactFloeHits)) : 0.0;
                if (fracturedFloeHits < 10U || intactFloeHits < 10U ||
                    !(meanFracturedDiameter < 0.75 * meanIntactDiameter) || maximumElevationOnlyDrift > 1.0e-9 ||
                    maximumFloeDiameterDrift > 1.0e-6 || maximumSparseMarginDiameter > 0.05) {
                    std::fprintf(
                        stderr,
                        "[FAIL] UnifiedSurfaceReliefTests: W3 marginal ice flexural breakup, elevationOnly, or "
                        "margin continuity failed (fracturedMean=%.2f m intactMean=%.2f m elevationDrift=%.3e "
                        "diameterDrift=%.3e sparseMarginDiameter=%.4f m)\n",
                        meanFracturedDiameter, meanIntactDiameter, maximumElevationOnlyDrift, maximumFloeDiameterDrift,
                        maximumSparseMarginDiameter);
                    return false;
                }
            }

            // 11. Slice W4 authoritative CPU breaking whitecap sea foam (Koepke 1984) and coastal wet-rock darkening
            //     (Lekner & Dorf 1988; Stockdon et al. 2006) with exact waterline continuity and zero inland drift.
            {
                // 11a. Core optical laws: Lekner & Dorf exact reflectance, edge bounds, Koepke foam, swash scaling.
                const glm::vec3 dryMediumRock{0.25f, 0.20f, 0.10f};
                const glm::vec3 zeroWetRock = surfaceExplorer::evaluateLeknerDorfWetRockAlbedoRgb(dryMediumRock, 0.0);
                const glm::vec3 halfWetRock = surfaceExplorer::evaluateLeknerDorfWetRockAlbedoRgb(dryMediumRock, 0.5);
                const glm::vec3 fullWetRock = surfaceExplorer::evaluateLeknerDorfWetRockAlbedoRgb(dryMediumRock, 1.0);
                const glm::vec3 clampedHighWetRock =
                    surfaceExplorer::evaluateLeknerDorfWetRockAlbedoRgb(dryMediumRock, 2.0);
                const glm::vec3 negativeWetRock =
                    surfaceExplorer::evaluateLeknerDorfWetRockAlbedoRgb(dryMediumRock, -0.5);
                const glm::vec3 nonFiniteWetRock = surfaceExplorer::evaluateLeknerDorfWetRockAlbedoRgb(
                    dryMediumRock, std::numeric_limits<double>::quiet_NaN());
                const glm::vec3 nonFiniteChannelWetRock = surfaceExplorer::evaluateLeknerDorfWetRockAlbedoRgb(
                    glm::vec3{std::numeric_limits<float>::quiet_NaN(), 1.5f, -0.2f}, 1.0);
                const double expectedRed = (1.0 - 0.02037) * (1.0 - 0.475) * 0.25 / (1.0 - 0.475 * 0.25);
                const double expectedBlue = (1.0 - 0.02037) * (1.0 - 0.475) * 0.10 / (1.0 - 0.475 * 0.10);
                if (glm::length(zeroWetRock - dryMediumRock) > 1.0e-6f ||
                    glm::length(negativeWetRock - dryMediumRock) > 1.0e-6f ||
                    glm::length(nonFiniteWetRock - dryMediumRock) > 1.0e-6f ||
                    glm::length(clampedHighWetRock - fullWetRock) > 1.0e-6f ||
                    !std::isfinite(nonFiniteChannelWetRock.r) || !std::isfinite(nonFiniteChannelWetRock.g) ||
                    !std::isfinite(nonFiniteChannelWetRock.b) ||
                    !(fullWetRock.r < halfWetRock.r && halfWetRock.r < dryMediumRock.r) ||
                    std::abs(static_cast<double>(fullWetRock.r) - expectedRed) > 1.0e-4 ||
                    std::abs(static_cast<double>(fullWetRock.b) - expectedBlue) > 1.0e-4 ||
                    !(fullWetRock.b / dryMediumRock.b < fullWetRock.r / dryMediumRock.r)) {
                    std::fprintf(stderr,
                                 "[FAIL] UnifiedSurfaceReliefTests: Lekner & Dorf wet-rock reflectance law failed\n");
                    return false;
                }
                const glm::vec3 deepWaterRgb{0.015f, 0.054f, 0.145f};
                const glm::vec3 calmFoam = surfaceExplorer::evaluateKoepkeWhitecapFoamAlbedoRgb(deepWaterRgb, 0.0);
                const glm::vec3 peakFoam = surfaceExplorer::evaluateKoepkeWhitecapFoamAlbedoRgb(deepWaterRgb, 1.0);
                const glm::vec3 nonFiniteFoam = surfaceExplorer::evaluateKoepkeWhitecapFoamAlbedoRgb(
                    deepWaterRgb, std::numeric_limits<double>::quiet_NaN());
                if (glm::length(calmFoam - deepWaterRgb) > 1.0e-6f ||
                    glm::length(nonFiniteFoam - deepWaterRgb) > 1.0e-6f ||
                    !(peakFoam.r > 0.50f && peakFoam.g > 0.52f && peakFoam.b > 0.54f)) {
                    std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: Koepke whitecap foam reflectance failed\n");
                    return false;
                }

                glm::vec3 calmLowShore = dryMediumRock;
                glm::vec3 calmMiddleShore = dryMediumRock;
                glm::vec3 stormMiddleShore = dryMediumRock;
                glm::vec3 stormHighShore = dryMediumRock;
                glm::vec3 cappedExtremeStormShore = dryMediumRock;
                glm::vec3 negativeHeightShore = dryMediumRock;
                surfaceExplorer::applyCoastalSwashWetRockAlbedo(calmLowShore, 0.12, 0.0, 1.0);
                surfaceExplorer::applyCoastalSwashWetRockAlbedo(calmMiddleShore, 0.60, 0.0, 1.0);
                surfaceExplorer::applyCoastalSwashWetRockAlbedo(stormMiddleShore, 1.00, 4.0, 1.0);
                surfaceExplorer::applyCoastalSwashWetRockAlbedo(stormHighShore, 2.50, 4.0, 1.0);
                surfaceExplorer::applyCoastalSwashWetRockAlbedo(cappedExtremeStormShore, 3.05, 12.0, 1.0);
                surfaceExplorer::applyCoastalSwashWetRockAlbedo(negativeHeightShore, -0.10, 4.0, 1.0);
                if (!(calmLowShore.r < dryMediumRock.r - 0.03f) ||
                    glm::length(calmMiddleShore - dryMediumRock) > 1.0e-6f ||
                    !(stormMiddleShore.r < dryMediumRock.r - 0.03f) ||
                    glm::length(stormHighShore - dryMediumRock) > 1.0e-6f ||
                    glm::length(cappedExtremeStormShore - dryMediumRock) > 1.0e-6f ||
                    glm::length(negativeHeightShore - dryMediumRock) > 1.0e-6f) {
                    std::fprintf(stderr,
                                 "[FAIL] UnifiedSurfaceReliefTests: coastal swash band height scaling failed\n");
                    return false;
                }

                // 11b. Exact waterline C^0 continuity, Delaunay-edge & dry-pit exclusion, frozen-coast freeze-out,
                //      seabedWetnessFraction parity through sea-ice stripping, and elevationOnly invariance.
                surfaceExplorer::SurfaceHydrosphereReliefFields shorelineFields{};
                shorelineFields.cellWaterDepthMeters = {20.0f, 0.0f, 0.0f};
                shorelineFields.cellWaterSurfaceElevationMeters = {0.0, 0.0, 0.0};
                shorelineFields.cellSurfaceIceFraction = {0.0f, 0.0f, 0.0f};
                shorelineFields.cellSeaIceThicknessMeters = {0.0f, 0.0f, 0.0f};
                shorelineFields.cellOceanSignificantWaveHeightMeters = {3.5f, 0.0f, 0.0f};
                shorelineFields.cellOceanPeakWavePeriodSeconds = {9.0f, 0.0f, 0.0f};
                shorelineFields.cellOceanWindDirectionX = {1.0f, 0.0f, 0.0f};
                shorelineFields.cellOceanWindDirectionY = {0.0f, 0.0f, 0.0f};
                shorelineFields.cellOceanWindDirectionZ = {0.0f, 0.0f, 0.0f};
                shorelineFields.surfaceGravityMetersPerSecondSquared = 9.80665;
                const std::array<std::uint32_t, 3U> shorelineVertices{0U, 1U, 2U};
                const std::array<double, 3U> shorelineWeights{0.50, 0.25, 0.25};

                double dryJustAboveElevation = 1.0e-4;
                double wetJustBelowElevation = -1.0e-4;
                double dryInlandElevation = 5.0;
                double elevationOnlyCoastal = 0.20;
                double delaunayEdgeElevation = 0.10;
                glm::vec3 dryJustAboveAlbedo = dryMediumRock;
                glm::vec3 wetJustBelowAlbedo = dryMediumRock;
                glm::vec3 dryInlandAlbedo = dryMediumRock;
                glm::vec3 delaunayEdgeAlbedo = dryMediumRock;
                surfaceExplorer::applyOceanAndSeaIceSurfaceOverlay(shorelineFields, shorelineVertices, shorelineWeights,
                                                                   glm::dvec3{1.0, 0.0, 0.0}, radiusMeters, 42U, 288.0,
                                                                   dryJustAboveElevation, &dryJustAboveAlbedo);
                surfaceExplorer::applyOceanAndSeaIceSurfaceOverlay(shorelineFields, shorelineVertices, shorelineWeights,
                                                                   glm::dvec3{1.0, 0.0, 0.0}, radiusMeters, 42U, 288.0,
                                                                   wetJustBelowElevation, &wetJustBelowAlbedo);
                surfaceExplorer::applyOceanAndSeaIceSurfaceOverlay(shorelineFields, shorelineVertices, shorelineWeights,
                                                                   glm::dvec3{1.0, 0.0, 0.0}, radiusMeters, 42U, 288.0,
                                                                   dryInlandElevation, &dryInlandAlbedo);
                surfaceExplorer::applyOceanAndSeaIceSurfaceOverlay(shorelineFields, shorelineVertices, shorelineWeights,
                                                                   glm::dvec3{1.0, 0.0, 0.0}, radiusMeters, 42U, 288.0,
                                                                   elevationOnlyCoastal, nullptr);
                surfaceExplorer::applyOceanAndSeaIceSurfaceOverlay(
                    shorelineFields, shorelineVertices, std::array<double, 3U>{1.0e-5, 0.50, 0.49999},
                    glm::dvec3{1.0, 0.0, 0.0}, radiusMeters, 42U, 288.0, delaunayEdgeElevation, &delaunayEdgeAlbedo);

                auto dryPitFields = shorelineFields;
                dryPitFields.cellWaterSurfaceElevationMeters = {0.0, -5.0, -5.0};
                double dryPitElevation = 0.10;
                glm::vec3 dryPitAlbedo = dryMediumRock;
                surfaceExplorer::applyOceanAndSeaIceSurfaceOverlay(
                    dryPitFields, shorelineVertices, std::array<double, 3U>{0.20, 0.40, 0.40},
                    glm::dvec3{1.0, 0.0, 0.0}, radiusMeters, 42U, 288.0, dryPitElevation, &dryPitAlbedo);

                shorelineFields.cellSurfaceIceFraction = {0.95f, 0.0f, 0.0f};
                shorelineFields.cellSeaIceThicknessMeters = {1.0f, 0.0f, 0.0f};
                double frozenCoastElevation = 0.10;
                glm::vec3 frozenCoastAlbedo = dryMediumRock;
                surfaceExplorer::applyOceanAndSeaIceSurfaceOverlay(shorelineFields, shorelineVertices, shorelineWeights,
                                                                   glm::dvec3{1.0, 0.0, 0.0}, radiusMeters, 42U, 250.0,
                                                                   frozenCoastElevation, &frozenCoastAlbedo);
                // Shallow frozen polar shore (depth = 0.01 m < 0.05 m): verify seabedWetnessFraction matches
                // between static terrain and sea-ice stripping at the 192 m patch perimeter.
                double shallowFrozenElevation = -0.01;
                glm::vec3 shallowFrozenAlbedo = dryMediumRock;
                surfaceExplorer::OceanAndSeaIceSurfaceDecomposition shallowFrozenDecomposition{};
                surfaceExplorer::applyOceanAndSeaIceSurfaceOverlay(
                    shorelineFields, shorelineVertices, shorelineWeights, glm::dvec3{1.0, 0.0, 0.0}, radiusMeters, 42U,
                    250.0, shallowFrozenElevation, &shallowFrozenAlbedo, 0.25, &shallowFrozenDecomposition);
                const glm::vec3 strippedFrozenLiquidAlbedo = surfaceExplorer::evaluatePopeFryWaterAlbedoRgb(
                    shallowFrozenDecomposition.dryBedAlbedoRgb, shallowFrozenDecomposition.effectiveWaterDepthMeters,
                    static_cast<double>(shallowFrozenDecomposition.seabedWetnessFraction));
                const glm::vec3 recomposedFrozenAlbedo =
                    glm::mix(strippedFrozenLiquidAlbedo, shallowFrozenDecomposition.seaIceSurfaceAlbedoRgb,
                             shallowFrozenDecomposition.seaIceBlendWeight);
                if (glm::length(dryJustAboveAlbedo - wetJustBelowAlbedo) > 0.005f ||
                    !(dryJustAboveAlbedo.r < dryMediumRock.r - 0.05f) ||
                    glm::length(dryInlandAlbedo - dryMediumRock) > 1.0e-6f ||
                    glm::length(delaunayEdgeAlbedo - dryMediumRock) > 1.0e-3f ||
                    glm::length(dryPitAlbedo - dryMediumRock) > 1.0e-6f ||
                    std::abs(elevationOnlyCoastal - 0.20) > 1.0e-12 ||
                    glm::length(frozenCoastAlbedo - dryMediumRock) > 1.0e-6f ||
                    !(shallowFrozenDecomposition.seabedWetnessFraction < 0.20f) ||
                    glm::length(recomposedFrozenAlbedo - shallowFrozenAlbedo) > 1.0e-4f) {
                    std::fprintf(stderr,
                                 "[FAIL] UnifiedSurfaceReliefTests: W4 waterline continuity, dry-pit exclusion, or "
                                 "frozen-shore parity failed (seamDifference=%.5f frozenDifference=%.5f "
                                 "polarSeam=%.5f)\n",
                                 glm::length(dryJustAboveAlbedo - wetJustBelowAlbedo),
                                 glm::length(frozenCoastAlbedo - dryMediumRock),
                                 glm::length(recomposedFrozenAlbedo - shallowFrozenAlbedo));
                    return false;
                }

                // 11c. Dynamic Water shoreline stencil wetting (smooth C^0 taper across wetWeightSum -> 0 for coastal
                //      drawdown continuity, warm ocean wets dry neighbor, cold ice & Magma skip) and pre-swash
                //      dryBedAlbedoRgb preservation preventing double darkening.
                const auto makeShoreCorners = [&](double wetCornerWeight, float temperatureKelvin) {
                    const double dryShare = (1.0 - wetCornerWeight) / 3.0;
                    return std::array<surfaceExplorer::ShorelineBlendCornerSample, 4U>{{
                        {.temperatureKelvin = temperatureKelvin,
                         .bulkTemperatureKelvin = temperatureKelvin,
                         .liquidMassFraction = 1.0f,
                         .mobileDepthMeters = 0.5f,
                         .matteAlbedoRgb = deepWaterRgb,
                         .bilinearWeight = wetCornerWeight,
                         .wasInitiallyWater = true},
                        {.temperatureKelvin = temperatureKelvin,
                         .bulkTemperatureKelvin = temperatureKelvin,
                         .liquidMassFraction = 0.0f,
                         .mobileDepthMeters = 0.0f,
                         .matteAlbedoRgb = dryMediumRock,
                         .bilinearWeight = dryShare,
                         .wasInitiallyWater = true},
                        {.temperatureKelvin = temperatureKelvin,
                         .bulkTemperatureKelvin = temperatureKelvin,
                         .liquidMassFraction = 0.0f,
                         .mobileDepthMeters = 0.0f,
                         .matteAlbedoRgb = dryMediumRock,
                         .bilinearWeight = dryShare,
                         .wasInitiallyWater = true},
                        {.temperatureKelvin = temperatureKelvin,
                         .bulkTemperatureKelvin = temperatureKelvin,
                         .liquidMassFraction = 0.0f,
                         .mobileDepthMeters = 0.0f,
                         .matteAlbedoRgb = dryMediumRock,
                         .bilinearWeight = dryShare,
                         .wasInitiallyWater = true},
                    }};
                };
                const auto warmShoreCorners = makeShoreCorners(0.32, 288.0f);
                const auto nearZeroWetShoreCorners = makeShoreCorners(1.0e-5, 288.0f);
                const auto frozenShoreCorners = makeShoreCorners(0.32, 250.0f);
                const auto warmWaterShore =
                    surfaceExplorer::blendFourCornerShorelineOverlayAttributes(warmShoreCorners, true);
                const auto nearZeroWetShore =
                    surfaceExplorer::blendFourCornerShorelineOverlayAttributes(nearZeroWetShoreCorners, true);
                const auto magmaShoreControl =
                    surfaceExplorer::blendFourCornerShorelineOverlayAttributes(warmShoreCorners, false);
                const auto frozenWaterShore =
                    surfaceExplorer::blendFourCornerShorelineOverlayAttributes(frozenShoreCorners, true);
                if (!(warmWaterShore.matteAlbedoRgb.r < magmaShoreControl.matteAlbedoRgb.r - 0.05f) ||
                    glm::length(nearZeroWetShore.matteAlbedoRgb - dryMediumRock) > 1.0e-4f ||
                    glm::length(frozenWaterShore.matteAlbedoRgb - magmaShoreControl.matteAlbedoRgb) > 1.0e-5f) {
                    std::fprintf(stderr,
                                 "[FAIL] UnifiedSurfaceReliefTests: W4 dynamic shoreline wetting gate or C^0 drawdown "
                                 "continuity failed (nearZeroDifference=%.5f)\n",
                                 glm::length(nearZeroWetShore.matteAlbedoRgb - dryMediumRock));
                    return false;
                }

                // End-to-end single-darkening check on a temperate coastal swash rock point via
                // UnifiedAuthoritativeElevationSampler: dryBedAlbedoRgb must stay strictly un-wetted while surface
                // albedo receives single Lekner & Dorf darkening.
                {
                    auto coastalColumns =
                        std::make_shared<simulation::planetColumns::PlanetColumns>(*baseSnapshot.sample->columns);
                    coastalColumns->revision += 99U;
                    const std::size_t coastalCellCount = coastalColumns->columnCount();
                    for (std::size_t index = 0U; index < coastalCellCount; ++index) {
                        const double area = coastalColumns->grid->cellAreasSquareMeters[index];
                        coastalColumns->surfaceTemperatureKelvin[index] = 288.0;
                        coastalColumns->crustTemperatureKelvin[index] = 288.0;
                        coastalColumns->surfaceLiquidFraction[index] = 0.0;
                        coastalColumns->surfaceIceFraction[index] = 0.0;
                        coastalColumns->surfaceIceMassKilograms[index] = 0.0;
                        if (coastalColumns->grid->cellDirections[index].coordinateX >= 0.0) {
                            coastalColumns->elevationMeters[index] = -20.0;
                            coastalColumns->waterMassKilograms[index] =
                                20.0 * area * simulation::planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
                        } else {
                            coastalColumns->elevationMeters[index] = 0.15;
                            coastalColumns->waterMassKilograms[index] = 0.0;
                        }
                    }
                    auto coastalSample =
                        std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
                    coastalSample->columns = coastalColumns;
                    planetRun::Snapshot coastalSnapshot = baseSnapshot;
                    coastalSnapshot.sample = coastalSample;
                    const auto coastalSampler =
                        surfaceExplorer::UnifiedAuthoritativeElevationSampler::create(coastalSnapshot);
                    bool foundDrySwashCell = false;
                    bool singleDarkeningValid = true;
                    for (std::size_t index = 0U; index < coastalCellCount && !foundDrySwashCell; ++index) {
                        if (coastalColumns->waterMassKilograms[index] > 0.0) {
                            continue;
                        }
                        const auto& dryDirectionVector = coastalColumns->grid->cellDirections[index];
                        const std::uint8_t neighborCount = coastalColumns->grid->cellPolygonVertexCounts[index];
                        for (std::uint8_t slot = 0U; slot < neighborCount && !foundDrySwashCell; ++slot) {
                            const std::uint32_t neighborIndex = coastalColumns->grid->cellNeighborIndices[index][slot];
                            if (neighborIndex >= coastalCellCount ||
                                !(coastalColumns->waterMassKilograms[neighborIndex] > 0.0)) {
                                continue;
                            }
                            const auto& wetDirectionVector = coastalColumns->grid->cellDirections[neighborIndex];
                            for (int blendStep = 1; blendStep <= 19 && !foundDrySwashCell; ++blendStep) {
                                const double wetShare = static_cast<double>(blendStep) * 0.05;
                                const glm::dvec3 probeDirection = glm::normalize(
                                    glm::dvec3{dryDirectionVector.coordinateX, dryDirectionVector.coordinateY,
                                               dryDirectionVector.coordinateZ} *
                                        (1.0 - wetShare) +
                                    glm::dvec3{wetDirectionVector.coordinateX, wetDirectionVector.coordinateY,
                                               wetDirectionVector.coordinateZ} *
                                        wetShare);
                                std::uint32_t hintCoastal = surfaceExplorer::invalidDelaunayTriangleHint;
                                double probeSkinKelvin = 0.0;
                                glm::vec3 probeSurfaceAlbedo{0.0f};
                                surfaceExplorer::OceanAndSeaIceSurfaceDecomposition probeDecomposition{};
                                static_cast<void>(
                                    coastalSampler.sampleElevationMeters(probeDirection, hintCoastal, &probeSkinKelvin,
                                                                         &probeSurfaceAlbedo, &probeDecomposition));
                                if (!probeDecomposition.hasWater &&
                                    probeSurfaceAlbedo.r < probeDecomposition.dryBedAlbedoRgb.r - 0.01f) {
                                    foundDrySwashCell = true;
                                    const glm::vec3 expectedFullWet =
                                        surfaceExplorer::evaluateLeknerDorfWetRockAlbedoRgb(
                                            probeDecomposition.dryBedAlbedoRgb, 1.0);
                                    // Surface albedo must be single-darkened (>= fullWet, never double-darkened).
                                    singleDarkeningValid = probeSurfaceAlbedo.r >= expectedFullWet.r - 1.0e-3f &&
                                                           probeSurfaceAlbedo.r < probeDecomposition.dryBedAlbedoRgb.r;
                                }
                            }
                        }
                    }
                    if (!foundDrySwashCell || !singleDarkeningValid) {
                        std::fprintf(stderr,
                                     "[FAIL] UnifiedSurfaceReliefTests: W4 pre-swash dryBedAlbedoRgb single-darkening "
                                     "invariant failed (found=%d valid=%d)\n",
                                     static_cast<int>(foundDrySwashCell), static_cast<int>(singleDarkeningValid));
                        return false;
                    }
                }

                // 11d. Shallow surf breaking whitecap brightening on crests vs troughs, plus zero-foam controls for
                //      calm vacuum ocean, solid floating sea-ice floes, Magma patches, and perimeter taper.
                surfaceExplorer::LocalSurfaceFlowSnapshot surfFlowSnapshot{};
                surfFlowSnapshot.fluidKind = surfaceExplorer::SurfaceFlowFluidKind::Water;
                surfFlowSnapshot.planetRadiusMeters = radiusMeters;
                surfFlowSnapshot.worldCrustSeed = 42U;
                surfaceExplorer::OceanAndSeaIceSurfaceDecomposition surfOcean{};
                surfOcean.solidBedElevationMeters = -1.2;
                surfOcean.effectiveWaterDepthMeters = 1.2;
                surfOcean.hasWater = true;
                surfOcean.oceanSignificantWaveHeightMeters = 3.5f;
                surfOcean.oceanPeakWavePeriodSeconds = 9.5f;
                surfOcean.oceanSurfaceGravityMetersPerSecondSquared = 9.80665f;
                surfOcean.oceanDominantWaveDirectionUnit = {0.0f, 0.0f, 1.0f};
                const glm::vec3 baseSurfWaterAlbedo =
                    surfaceExplorer::evaluatePopeFryWaterAlbedoRgb(dryMediumRock, 1.2);
                double minimumSurfLuminance = 10.0;
                double maximumSurfLuminance = 0.0;
                double peakBreakingTimeSeconds = 0.0;
                for (int stepIndex = 0; stepIndex < 160; ++stepIndex) {
                    surfFlowSnapshot.sessionElapsedSeconds = static_cast<double>(stepIndex) * 0.25;
                    double surfElevation = 0.0;
                    glm::vec3 surfAlbedo = baseSurfWaterAlbedo;
                    surfaceExplorer::applyDispersiveWavesWhitecapAndSeaIceOnDynamicWater(
                        surfFlowSnapshot, surfOcean, glm::dvec3{1.0, 0.0, 0.0}, 1.0, false, surfElevation, &surfAlbedo);
                    const double luminance = 0.2126 * surfAlbedo.r + 0.7152 * surfAlbedo.g + 0.0722 * surfAlbedo.b;
                    minimumSurfLuminance = std::min(minimumSurfLuminance, luminance);
                    if (luminance > maximumSurfLuminance) {
                        maximumSurfLuminance = luminance;
                        peakBreakingTimeSeconds = surfFlowSnapshot.sessionElapsedSeconds;
                    }
                }
                surfFlowSnapshot.sessionElapsedSeconds = peakBreakingTimeSeconds;
                auto calmVacuumOcean = surfOcean;
                calmVacuumOcean.oceanSignificantWaveHeightMeters = 0.0f;
                double controlElevation = 0.0;
                glm::vec3 calmVacuumAlbedo = baseSurfWaterAlbedo;
                surfaceExplorer::applyDispersiveWavesWhitecapAndSeaIceOnDynamicWater(
                    surfFlowSnapshot, calmVacuumOcean, glm::dvec3{1.0, 0.0, 0.0}, 1.0, false, controlElevation,
                    &calmVacuumAlbedo);

                auto solidFloeOcean = surfOcean;
                solidFloeOcean.effectiveFloeDiameterMeters = 16.0f;
                glm::vec3 solidFloeAlbedo = baseSurfWaterAlbedo;
                controlElevation = 0.0;
                surfaceExplorer::applyDispersiveWavesWhitecapAndSeaIceOnDynamicWater(
                    surfFlowSnapshot, solidFloeOcean, glm::dvec3{1.0, 0.0, 0.0}, 1.0, false, controlElevation,
                    &solidFloeAlbedo);

                auto magmaControlSnapshot = surfFlowSnapshot;
                magmaControlSnapshot.fluidKind = surfaceExplorer::SurfaceFlowFluidKind::Magma;
                glm::vec3 magmaControlAlbedo = baseSurfWaterAlbedo;
                controlElevation = 0.0;
                surfaceExplorer::applyDispersiveWavesWhitecapAndSeaIceOnDynamicWater(
                    magmaControlSnapshot, surfOcean, glm::dvec3{1.0, 0.0, 0.0}, 1.0, false, controlElevation,
                    &magmaControlAlbedo);

                glm::vec3 perimeterTaperAlbedo = baseSurfWaterAlbedo;
                controlElevation = 0.0;
                surfaceExplorer::applyDispersiveWavesWhitecapAndSeaIceOnDynamicWater(
                    surfFlowSnapshot, surfOcean, glm::dvec3{1.0, 0.0, 0.0}, 0.0, false, controlElevation,
                    &perimeterTaperAlbedo);

                if (!(maximumSurfLuminance > minimumSurfLuminance + 0.15) ||
                    glm::length(calmVacuumAlbedo - baseSurfWaterAlbedo) > 1.0e-6f ||
                    glm::length(solidFloeAlbedo - baseSurfWaterAlbedo) > 1.0e-6f ||
                    glm::length(magmaControlAlbedo - baseSurfWaterAlbedo) > 1.0e-6f ||
                    glm::length(perimeterTaperAlbedo - baseSurfWaterAlbedo) > 1.0e-6f) {
                    std::fprintf(stderr,
                                 "[FAIL] UnifiedSurfaceReliefTests: W4 surf whitecap contrast or zero-foam controls "
                                 "failed (minimumLuminance=%.4f maximumLuminance=%.4f)\n",
                                 minimumSurfLuminance, maximumSurfLuminance);
                    return false;
                }
            }

            // 12. Sea-ice Archimedes seawater buoyancy freeboard regression:
            //     (a) At 36% ice concentration with 1.6 m true floe thickness (0.576 m cell-average thickness) over
            //         deep 2000 m seawater at 266 K, floe interior freeboard matches seawater Archimedes buoyancy
            //         (~0.169 m base, >= 1 voxel on the 0.25 m grid instead of the double-attenuated 0.049 m / 0
            //         voxels), while consolidated pack pressure ridges reach ~0.20..0.245 m and relief vertical bounds
            //         cover the tallest floe layer.
            //     (b) Grounded shallow-water clamping, smooth vanishing at 0% ice / dry-pit transitions, and
            //         CompositeWaterFlowSeaIceOverlay rest parity & seawater freeboard-to-draft drawdown remain exact.
            {
                constexpr double seawaterDraftRatio = simulation::columnHydrosphere::archimedesSeaIceDraftRatio;
                constexpr double seawaterFreeboardRatio = simulation::columnHydrosphere::archimedesSeaIceFreeboardRatio;
                constexpr double expectedFreeboardToDraftRatio = seawaterFreeboardRatio / seawaterDraftRatio;
                constexpr double trueFloeThicknessMeters = 1.6;
                constexpr double marginalIceFraction = 0.36;
                constexpr double cellAverageThicknessMeters = marginalIceFraction * trueFloeThicknessMeters;
                constexpr double expectedBaseArchimedesFreeboardMeters =
                    trueFloeThicknessMeters * seawaterFreeboardRatio;
                constexpr double expectedRidgeUpperBoundMeters = expectedBaseArchimedesFreeboardMeters * 1.45;
                const std::array<std::uint32_t, 3U> uniformVertices{0U, 1U, 2U};
                const std::array<double, 3U> uniformWeights{1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0};
                const double safeRadiusMeters = std::max(radiusMeters, 10'000.0);

                surfaceExplorer::SurfaceHydrosphereReliefFields marginalFields{};
                marginalFields.cellWaterDepthMeters = {2000.0f, 2000.0f, 2000.0f};
                marginalFields.cellWaterSurfaceElevationMeters = {0.0, 0.0, 0.0};
                marginalFields.cellSurfaceIceFraction = {static_cast<float>(marginalIceFraction),
                                                         static_cast<float>(marginalIceFraction),
                                                         static_cast<float>(marginalIceFraction)};
                marginalFields.cellSeaIceThicknessMeters = {static_cast<float>(cellAverageThicknessMeters),
                                                            static_cast<float>(cellAverageThicknessMeters),
                                                            static_cast<float>(cellAverageThicknessMeters)};

                double minimumMarginalFreeboardMeters = 1.0e9;
                double maximumMarginalFreeboardMeters = -1.0e9;
                double interiorFreeboardSumMeters = 0.0;
                std::size_t interiorFloeSamples = 0U;
                std::size_t elevatedVoxelFloeSamples = 0U;
                bool matchedPhysicalInFloeThickness = true;
                surfaceExplorer::OceanAndSeaIceSurfaceDecomposition tallestMarginalDecomposition{};
                for (int sampleEastIndex = 0; sampleEastIndex < 24; ++sampleEastIndex) {
                    for (int sampleNorthIndex = 0; sampleNorthIndex < 24; ++sampleNorthIndex) {
                        const double eastMeters = static_cast<double>(sampleEastIndex) * 7.5;
                        const double northMeters = static_cast<double>(sampleNorthIndex) * 7.5;
                        const glm::dvec3 sampleDirectionUnit = glm::normalize(
                            glm::dvec3{1.0, eastMeters / safeRadiusMeters, northMeters / safeRadiusMeters});
                        double elevationMeters = -2000.0;
                        glm::vec3 sampleAlbedo{0.10f, 0.09f, 0.08f};
                        surfaceExplorer::OceanAndSeaIceSurfaceDecomposition decomposition{};
                        surfaceExplorer::applyOceanAndSeaIceSurfaceOverlay(
                            marginalFields, uniformVertices, uniformWeights, sampleDirectionUnit, safeRadiusMeters, 42U,
                            266.0, elevationMeters, &sampleAlbedo, 0.25, &decomposition);
                        if (std::abs(static_cast<double>(decomposition.seaIceThicknessMeters) -
                                     trueFloeThicknessMeters) > 1.0e-3 ||
                            std::abs(elevationMeters - decomposition.seaIceFreeboardDeltaMeters) > 1.0e-12) {
                            matchedPhysicalInFloeThickness = false;
                        }
                        minimumMarginalFreeboardMeters = std::min(minimumMarginalFreeboardMeters, elevationMeters);
                        if (elevationMeters > maximumMarginalFreeboardMeters) {
                            maximumMarginalFreeboardMeters = elevationMeters;
                            tallestMarginalDecomposition = decomposition;
                        }
                        if (decomposition.seaIceBlendWeight > 0.95f) {
                            interiorFreeboardSumMeters += elevationMeters;
                            ++interiorFloeSamples;
                        }
                        if (surfaceExplorer::makeSurfaceVoxelColumn(elevationMeters).topLayer >= 1) {
                            ++elevatedVoxelFloeSamples;
                        }
                    }
                }
                const double meanInteriorFreeboardMeters =
                    interiorFloeSamples > 0U ? (interiorFreeboardSumMeters / static_cast<double>(interiorFloeSamples))
                                             : 0.0;
                double farDistanceMarginalElevationMeters = -2000.0;
                glm::vec3 farDistanceMarginalAlbedo{0.10f, 0.09f, 0.08f};
                surfaceExplorer::OceanAndSeaIceSurfaceDecomposition farDistanceMarginalDecomposition{};
                surfaceExplorer::applyOceanAndSeaIceSurfaceOverlay(
                    marginalFields, uniformVertices, uniformWeights, glm::dvec3{1.0, 0.0, 0.0}, safeRadiusMeters, 42U,
                    266.0, farDistanceMarginalElevationMeters, &farDistanceMarginalAlbedo, 8000.0,
                    &farDistanceMarginalDecomposition);

                // Consolidated pack ice with the same 1.6 m true floe thickness (0.95 cover -> 1.52 m cell average)
                // verifies full pressure-ridge freeboard (~0.20..0.245 m) without exceeding the 1.45x ridge bound.
                surfaceExplorer::SurfaceHydrosphereReliefFields consolidatedPackFields = marginalFields;
                consolidatedPackFields.cellSurfaceIceFraction = {0.95f, 0.95f, 0.95f};
                consolidatedPackFields.cellSeaIceThicknessMeters = {static_cast<float>(0.95 * trueFloeThicknessMeters),
                                                                    static_cast<float>(0.95 * trueFloeThicknessMeters),
                                                                    static_cast<float>(0.95 * trueFloeThicknessMeters)};
                double maximumConsolidatedRidgeFreeboardMeters = -1.0e9;
                for (int sampleEastIndex = 0; sampleEastIndex < 24; ++sampleEastIndex) {
                    for (int sampleNorthIndex = 0; sampleNorthIndex < 24; ++sampleNorthIndex) {
                        const double eastMeters = static_cast<double>(sampleEastIndex) * 7.5;
                        const double northMeters = static_cast<double>(sampleNorthIndex) * 7.5;
                        const glm::dvec3 sampleDirectionUnit = glm::normalize(
                            glm::dvec3{1.0, eastMeters / safeRadiusMeters, northMeters / safeRadiusMeters});
                        double elevationMeters = -2000.0;
                        surfaceExplorer::applyOceanAndSeaIceSurfaceOverlay(
                            consolidatedPackFields, uniformVertices, uniformWeights, sampleDirectionUnit,
                            safeRadiusMeters, 42U, 260.0, elevationMeters, nullptr, 0.25);
                        maximumConsolidatedRidgeFreeboardMeters =
                            std::max(maximumConsolidatedRidgeFreeboardMeters, elevationMeters);
                    }
                }

                // Vertical bounding-box refresh must cover the resolved in-floe freeboard of 36%-concentration ice.
                auto marginalBoundsRelief = *earthWindRelief->planetaryCells;
                const std::size_t boundsCellCount = marginalBoundsRelief.cellElevationsMeters.size();
                marginalBoundsRelief.cellElevationsMeters.assign(boundsCellCount, -2000.0);
                for (std::size_t index = 0U; index < boundsCellCount; ++index) {
                    marginalBoundsRelief.cellColumns[index] = surfaceExplorer::makeSurfaceVoxelColumn(-2000.0);
                }
                marginalBoundsRelief.hydrosphere.cellWaterDepthMeters.assign(boundsCellCount, 2000.0f);
                marginalBoundsRelief.hydrosphere.cellWaterSurfaceElevationMeters.assign(boundsCellCount, 0.0);
                marginalBoundsRelief.hydrosphere.cellOceanSignificantWaveHeightMeters.clear();
                marginalBoundsRelief.hydrosphere.cellSurfaceIceFraction.assign(boundsCellCount,
                                                                               static_cast<float>(marginalIceFraction));
                marginalBoundsRelief.hydrosphere.cellSeaIceThicknessMeters.assign(
                    boundsCellCount, static_cast<float>(cellAverageThicknessMeters));
                surfaceExplorer::refreshPlanetarySurfaceReliefBounds(marginalBoundsRelief);
                const std::int32_t expectedTallestVoxelLayer =
                    surfaceExplorer::makeSurfaceVoxelColumn(maximumMarginalFreeboardMeters).topLayer;

                if (!matchedPhysicalInFloeThickness || !(minimumMarginalFreeboardMeters < 0.01) ||
                    interiorFloeSamples < 100U ||
                    !(meanInteriorFreeboardMeters >= 0.155 && meanInteriorFreeboardMeters <= 0.21) ||
                    !(maximumMarginalFreeboardMeters >= 0.20 &&
                      maximumMarginalFreeboardMeters <= expectedRidgeUpperBoundMeters + 1.0e-6) ||
                    elevatedVoxelFloeSamples < 100U ||
                    std::abs(static_cast<double>(farDistanceMarginalDecomposition.seaIceBlendWeight) -
                             marginalIceFraction) > 1.0e-5 ||
                    !(maximumConsolidatedRidgeFreeboardMeters >= 0.20 &&
                      maximumConsolidatedRidgeFreeboardMeters <= expectedRidgeUpperBoundMeters + 1.0e-6) ||
                    marginalBoundsRelief.maximumTopLayer < expectedTallestVoxelLayer) {
                    std::fprintf(
                        stderr,
                        "[FAIL] UnifiedSurfaceReliefTests: 36%% 1.6m sea-ice Archimedes freeboard regression failed "
                        "(minMarginal=%.4f m meanInterior=%.4f m maxMarginal=%.4f m maxPackRidge=%.4f m base=%.4f m "
                        "interiorHits=%zu voxelHits=%zu farBlend=%.4f boundLayer=%d expectedLayer=%d)\n",
                        minimumMarginalFreeboardMeters, meanInteriorFreeboardMeters, maximumMarginalFreeboardMeters,
                        maximumConsolidatedRidgeFreeboardMeters, expectedBaseArchimedesFreeboardMeters,
                        interiorFloeSamples, elevatedVoxelFloeSamples,
                        farDistanceMarginalDecomposition.seaIceBlendWeight, marginalBoundsRelief.maximumTopLayer,
                        expectedTallestVoxelLayer);
                    return false;
                }

                // Grounded shallow-water clamping (0.80 m seawater depth with 5.0 m unconstrained floe thickness ->
                // clamped to 0.80 / archimedesSeaIceDraftRatio ~ 0.8945 m) and shoreline vanishing at 0.04 m depth.
                constexpr double shallowWaterDepthMeters = 0.80;
                constexpr double expectedMaximumFloatingThicknessMeters = shallowWaterDepthMeters / seawaterDraftRatio;
                constexpr double expectedGroundedUpperFreeboardMeters =
                    shallowWaterDepthMeters * expectedFreeboardToDraftRatio * 1.45;
                surfaceExplorer::SurfaceHydrosphereReliefFields shallowGroundedFields{};
                shallowGroundedFields.cellWaterDepthMeters = {static_cast<float>(shallowWaterDepthMeters),
                                                              static_cast<float>(shallowWaterDepthMeters),
                                                              static_cast<float>(shallowWaterDepthMeters)};
                shallowGroundedFields.cellWaterSurfaceElevationMeters = {0.0, 0.0, 0.0};
                shallowGroundedFields.cellSurfaceIceFraction = {static_cast<float>(marginalIceFraction),
                                                                static_cast<float>(marginalIceFraction),
                                                                static_cast<float>(marginalIceFraction)};
                shallowGroundedFields.cellSeaIceThicknessMeters = {static_cast<float>(marginalIceFraction * 5.0),
                                                                   static_cast<float>(marginalIceFraction * 5.0),
                                                                   static_cast<float>(marginalIceFraction * 5.0)};
                double maximumShallowFreeboardMeters = 0.0;
                bool matchedGroundedThicknessClamp = true;
                for (int probeIndex = 0; probeIndex < 32; ++probeIndex) {
                    const double eastMeters = static_cast<double>(probeIndex) * 9.0;
                    const glm::dvec3 sampleDirectionUnit =
                        glm::normalize(glm::dvec3{1.0, eastMeters / safeRadiusMeters, 0.0});
                    double shallowElevationMeters = -shallowWaterDepthMeters;
                    surfaceExplorer::OceanAndSeaIceSurfaceDecomposition shallowDecomposition{};
                    surfaceExplorer::applyOceanAndSeaIceSurfaceOverlay(
                        shallowGroundedFields, uniformVertices, uniformWeights, sampleDirectionUnit, safeRadiusMeters,
                        42U, 266.0, shallowElevationMeters, nullptr, 0.25, &shallowDecomposition);
                    if (std::abs(static_cast<double>(shallowDecomposition.seaIceThicknessMeters) -
                                 expectedMaximumFloatingThicknessMeters) > 1.0e-3) {
                        matchedGroundedThicknessClamp = false;
                    }
                    maximumShallowFreeboardMeters = std::max(maximumShallowFreeboardMeters, shallowElevationMeters);
                }

                // Ultra-shallow water (< 0.05 m shoreline taper floor), 0% ice cover, and dry-pit wetDomainWeight < 1.0
                // transition must never amplify in-floe thickness or leak non-zero freeboard.
                double ultraShallowElevationMeters = -0.04;
                surfaceExplorer::OceanAndSeaIceSurfaceDecomposition ultraShallowDecomposition{};
                surfaceExplorer::applyOceanAndSeaIceSurfaceOverlay(
                    shallowGroundedFields, uniformVertices, uniformWeights, glm::dvec3{1.0, 0.0, 0.0}, safeRadiusMeters,
                    42U, 266.0, ultraShallowElevationMeters, nullptr, 0.25, &ultraShallowDecomposition);

                surfaceExplorer::SurfaceHydrosphereReliefFields zeroIceFields = marginalFields;
                zeroIceFields.cellSurfaceIceFraction = {0.0f, 0.0f, 0.0f};
                double zeroIceElevationMeters = -2000.0;
                surfaceExplorer::OceanAndSeaIceSurfaceDecomposition zeroIceDecomposition{};
                surfaceExplorer::applyOceanAndSeaIceSurfaceOverlay(
                    zeroIceFields, uniformVertices, uniformWeights, glm::dvec3{1.0, 0.0, 0.0}, safeRadiusMeters, 42U,
                    266.0, zeroIceElevationMeters, nullptr, 0.25, &zeroIceDecomposition);

                surfaceExplorer::SurfaceHydrosphereReliefFields dryPitTransitionFields{};
                dryPitTransitionFields.cellWaterDepthMeters = {2000.0f, 0.0f, 0.0f};
                dryPitTransitionFields.cellWaterSurfaceElevationMeters = {0.0, -50.0, -50.0};
                dryPitTransitionFields.cellSurfaceIceFraction = {static_cast<float>(marginalIceFraction), 0.0f, 0.0f};
                dryPitTransitionFields.cellSeaIceThicknessMeters = {static_cast<float>(cellAverageThicknessMeters),
                                                                    0.0f, 0.0f};
                double dryPitElevationMeters = -2000.0;
                surfaceExplorer::OceanAndSeaIceSurfaceDecomposition dryPitDecomposition{};
                surfaceExplorer::applyOceanAndSeaIceSurfaceOverlay(
                    dryPitTransitionFields, uniformVertices, std::array<double, 3U>{0.65, 0.20, 0.15},
                    glm::dvec3{1.0, 0.0, 0.0}, safeRadiusMeters, 42U, 266.0, dryPitElevationMeters, nullptr, 0.25,
                    &dryPitDecomposition);

                if (!matchedGroundedThicknessClamp || !(maximumShallowFreeboardMeters > 0.06) ||
                    !(maximumShallowFreeboardMeters <= expectedGroundedUpperFreeboardMeters + 1.0e-9) ||
                    std::abs(ultraShallowDecomposition.seaIceFreeboardDeltaMeters) > 1.0e-12 ||
                    std::abs(zeroIceElevationMeters) > 1.0e-12 ||
                    std::abs(zeroIceDecomposition.seaIceFreeboardDeltaMeters) > 1.0e-12 ||
                    std::abs(static_cast<double>(dryPitDecomposition.seaIceThicknessMeters) - trueFloeThicknessMeters) >
                        1.0e-3 ||
                    dryPitDecomposition.seaIceFreeboardDeltaMeters > expectedRidgeUpperBoundMeters + 1.0e-6) {
                    std::fprintf(
                        stderr,
                        "[FAIL] UnifiedSurfaceReliefTests: sea-ice shallow grounding, 0%% ice vanishing, or dry-pit "
                        "invariance failed (maxShallow=%.4f m bound=%.4f m ultraShallow=%.6f m zeroIce=%.6f m "
                        "dryPitThickness=%.4f m)\n",
                        maximumShallowFreeboardMeters, expectedGroundedUpperFreeboardMeters,
                        ultraShallowDecomposition.seaIceFreeboardDeltaMeters, zeroIceElevationMeters,
                        dryPitDecomposition.seaIceThicknessMeters);
                    return false;
                }

                // CompositeWaterFlowSeaIceOverlay exact rest parity, seawater freeboard-to-draft drawdown clamp, and
                // dry-seabed grounding on the real 36%-concentration 1.6 m floe decomposition.
                double overlayRestElevationMeters = 0.0;
                glm::vec3 overlayRestAlbedo{0.05f, 0.12f, 0.24f};
                surfaceExplorer::applyFloatingSeaIceOverlayOnDynamicWater(
                    tallestMarginalDecomposition, overlayRestElevationMeters, &overlayRestAlbedo);

                constexpr double partialDrawdownDepthMeters = 0.50;
                double overlayPartialElevationMeters =
                    tallestMarginalDecomposition.solidBedElevationMeters + partialDrawdownDepthMeters;
                surfaceExplorer::applyFloatingSeaIceOverlayOnDynamicWater(tallestMarginalDecomposition,
                                                                          overlayPartialElevationMeters, nullptr);
                const double expectedPartialFreeboardMeters =
                    partialDrawdownDepthMeters * expectedFreeboardToDraftRatio;

                double overlayDryElevationMeters = tallestMarginalDecomposition.solidBedElevationMeters;
                glm::vec3 overlayDryAlbedo = tallestMarginalDecomposition.dryBedAlbedoRgb;
                surfaceExplorer::applyFloatingSeaIceOverlayOnDynamicWater(tallestMarginalDecomposition,
                                                                          overlayDryElevationMeters, &overlayDryAlbedo);

                if (std::abs(overlayRestElevationMeters - tallestMarginalDecomposition.seaIceFreeboardDeltaMeters) >
                        1.0e-12 ||
                    std::abs((overlayPartialElevationMeters -
                              (tallestMarginalDecomposition.solidBedElevationMeters + partialDrawdownDepthMeters)) -
                             expectedPartialFreeboardMeters) > 1.0e-12 ||
                    std::abs(overlayDryElevationMeters - tallestMarginalDecomposition.solidBedElevationMeters) >
                        1.0e-12 ||
                    glm::length(overlayDryAlbedo - tallestMarginalDecomposition.dryBedAlbedoRgb) > 1.0e-6f) {
                    std::fprintf(stderr,
                                 "[FAIL] UnifiedSurfaceReliefTests: CompositeWaterFlowSeaIceOverlay rest parity or "
                                 "seawater drawdown grounding failed (rest=%.6f expected=%.6f partial=%.6f "
                                 "expectedPartial=%.6f)\n",
                                 overlayRestElevationMeters, tallestMarginalDecomposition.seaIceFreeboardDeltaMeters,
                                 overlayPartialElevationMeters - (tallestMarginalDecomposition.solidBedElevationMeters +
                                                                  partialDrawdownDepthMeters),
                                 expectedPartialFreeboardMeters);
                    return false;
                }
            }
        }
    }
    return true;
}

bool checkSurfaceReliefOverlayAndNearestSeaIceParity(const planetRun::Snapshot& baseSnapshot) {
    if (!baseSnapshot.sample || !baseSnapshot.sample->columns || !baseSnapshot.sample->columns->grid) {
        std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: missing grid for overlay parity test\n");
        return false;
    }
    const auto grid = baseSnapshot.sample->columns->grid;
    const double radiusMeters = baseSnapshot.sample->columns->parameters.referenceRadiusMeters;
    const std::size_t cellCount = grid->totalCellCount;
    const core::Vector3Double anchorDirection = grid->cellDirections[0U];
    const core::Vector3Double eastAxis = grid->cellEastTangents[0U];
    const core::Vector3Double northAxis = grid->cellNorthTangents[0U];
    const glm::dvec3 anchorVector{anchorDirection.coordinateX, anchorDirection.coordinateY,
                                  anchorDirection.coordinateZ};
    const glm::dvec3 eastVector{eastAxis.coordinateX, eastAxis.coordinateY, eastAxis.coordinateZ};
    const glm::dvec3 southVector{-northAxis.coordinateX, -northAxis.coordinateY, -northAxis.coordinateZ};

    const auto makeOceanPlanetaryRelief = [&](double waterDepthMeters, double seaIceFraction, double seaIceThickness,
                                              double significantWaveHeightMeters, double surfaceTemperatureKelvin,
                                              bool interpolateDelaunay) {
        auto planetary = std::make_shared<surfaceExplorer::PlanetarySurfaceRelief>();
        planetary->grid = grid;
        planetary->referenceRadiusMeters = radiusMeters;
        planetary->planetSeed = 42U;
        planetary->interpolateDelaunay = interpolateDelaunay;
        planetary->cellElevationsMeters.assign(cellCount, waterDepthMeters > 0.0 ? -waterDepthMeters : 0.0);
        planetary->cellColumns.assign(
            cellCount, surfaceExplorer::makeSurfaceVoxelColumn(waterDepthMeters > 0.0 ? -waterDepthMeters : 0.0));
        planetary->cellSurfaceTemperaturesKelvin.assign(cellCount, static_cast<float>(surfaceTemperatureKelvin));
        planetary->cellMatteAlbedoRgb.assign(cellCount, glm::vec3{0.10f, 0.09f, 0.08f});
        if (waterDepthMeters > 0.0) {
            planetary->hydrosphere.cellWaterDepthMeters.assign(cellCount, static_cast<float>(waterDepthMeters));
            planetary->hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount, 0.0);
            if (seaIceFraction > 0.0) {
                planetary->hydrosphere.cellSurfaceIceFraction.assign(cellCount, static_cast<float>(seaIceFraction));
                planetary->hydrosphere.cellSeaIceThicknessMeters.assign(cellCount, static_cast<float>(seaIceThickness));
            }
            if (significantWaveHeightMeters > 0.0) {
                planetary->hydrosphere.surfaceGravityMetersPerSecondSquared = 9.80665;
                planetary->hydrosphere.cellOceanSignificantWaveHeightMeters.assign(
                    cellCount, static_cast<float>(significantWaveHeightMeters));
                planetary->hydrosphere.cellOceanPeakWavePeriodSeconds.assign(cellCount, 7.5f);
                planetary->hydrosphere.cellOceanWindDirectionX.assign(cellCount, static_cast<float>(eastVector.x));
                planetary->hydrosphere.cellOceanWindDirectionY.assign(cellCount, static_cast<float>(eastVector.y));
                planetary->hydrosphere.cellOceanWindDirectionZ.assign(cellCount, static_cast<float>(eastVector.z));
            }
        }
        surfaceExplorer::refreshPlanetarySurfaceReliefBounds(*planetary);
        return planetary;
    };

    const auto makeLocalFlowPatch = [&](surfaceExplorer::SurfaceFlowFluidKind fluidKind, float mobileDepthMeters,
                                        double surfaceElevationMeters, float temperatureKelvin, bool markInitialWater) {
        auto patch = std::make_shared<surfaceExplorer::LocalSurfaceFlowSnapshot>();
        patch->fluidKind = fluidKind;
        patch->centerDirectionUnit = anchorVector;
        patch->eastAxisUnit = eastVector;
        patch->southAxisUnit = southVector;
        patch->planetRadiusMeters = radiusMeters;
        patch->minimumNormalDot = 0.0;
        patch->gridSideCells = 16U;
        patch->cellSpacingMeters = 8.0;
        patch->halfExtentMeters = 64.0;
        patch->edgeBlendMarginMeters = 8.0;
        patch->hasActiveMobileFlow = true;
        patch->ambientOnly = false;
        patch->sessionElapsedSeconds = 4.25;
        patch->worldCrustSeed = 42U;
        patch->ambientSkinTemperatureKelvin = temperatureKelvin;
        const std::size_t patchCells = static_cast<std::size_t>(patch->gridSideCells) * patch->gridSideCells;
        patch->surfaceElevationMeters.assign(patchCells, surfaceElevationMeters);
        patch->mobileDepthMeters.assign(patchCells, mobileDepthMeters);
        patch->temperatureKelvin.assign(patchCells, temperatureKelvin);
        patch->bulkTemperatureKelvin.assign(patchCells, temperatureKelvin);
        patch->liquidMassFraction.assign(patchCells,
                                         fluidKind == surfaceExplorer::SurfaceFlowFluidKind::Magma ? 0.9f : 1.0f);
        patch->matteAlbedoRgb.assign(patchCells, glm::vec3{0.02f, 0.06f, 0.14f});
        patch->initialWaterMask.assign(patchCells, markInitialWater ? 1U : 0U);
        return patch;
    };

    // 1. Breaking surf crests update breakingWaveFoamFraction > 0 and oceanSurfaceDecomposition on Water flow.
    surfaceExplorer::SurfaceRelief surfRelief{};
    surfRelief.planetaryCells = makeOceanPlanetaryRelief(1.2, 0.0, 0.0, 2.8, 288.0, true);
    surfRelief.localFlow = makeLocalFlowPatch(surfaceExplorer::SurfaceFlowFluidKind::Water, 1.2f, 0.0, 288.0f, true);
    float peakBreakingFoamFraction = 0.0f;
    bool surfHasWaterAndDepth = false;
    for (int sampleIndex = 0; sampleIndex < 32; ++sampleIndex) {
        const double offsetMeters = static_cast<double>(sampleIndex) * 1.1;
        const glm::dvec3 probeDirection = glm::normalize(anchorVector + eastVector * (offsetMeters / radiusMeters));
        std::uint32_t hint = surfaceExplorer::invalidDelaunayTriangleHint;
        const auto sampled = surfaceExplorer::sampleSurfaceReliefWithHint(surfRelief, probeDirection, hint);
        if (sampled.breakingWaveFoamFraction > peakBreakingFoamFraction) {
            peakBreakingFoamFraction = sampled.breakingWaveFoamFraction;
        }
        if (sampled.oceanSurfaceDecomposition.hasWater &&
            std::abs(sampled.oceanSurfaceDecomposition.effectiveWaterDepthMeters - 1.2) < 1.0e-4) {
            surfHasWaterAndDepth = true;
        }
    }
    if (!(peakBreakingFoamFraction > 0.0f) || !surfHasWaterAndDepth) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: Water surf relief overlay did not propagate breaking foam "
                     "or dynamic water depth (peakFoam=%.4f hasWaterDepth=%d)\n",
                     peakBreakingFoamFraction, surfHasWaterAndDepth ? 1 : 0);
        return false;
    }

    // 2. Water flow drawdown clears hasWater/seaIceBlendWeight; run-up onto dry shore activates hasWater & depth.
    surfaceExplorer::SurfaceRelief drawdownRelief{};
    drawdownRelief.planetaryCells = makeOceanPlanetaryRelief(1.5, 0.90, 1.0, 0.0, 260.0, false);
    drawdownRelief.localFlow =
        makeLocalFlowPatch(surfaceExplorer::SurfaceFlowFluidKind::Water, 0.0f, -1.5, 260.0f, true);
    std::uint32_t drawdownHint = surfaceExplorer::invalidDelaunayTriangleHint;
    const auto drawdownSample =
        surfaceExplorer::sampleSurfaceReliefWithHint(drawdownRelief, anchorVector, drawdownHint);

    surfaceExplorer::SurfaceRelief runupRelief{};
    runupRelief.planetaryCells = makeOceanPlanetaryRelief(0.0, 0.0, 0.0, 0.0, 288.0, false);
    runupRelief.localFlow = makeLocalFlowPatch(surfaceExplorer::SurfaceFlowFluidKind::Water, 0.65f, 0.65, 288.0f, true);
    std::uint32_t runupHint = surfaceExplorer::invalidDelaunayTriangleHint;
    const auto runupSample = surfaceExplorer::sampleSurfaceReliefWithHint(runupRelief, anchorVector, runupHint);

    if (drawdownSample.oceanSurfaceDecomposition.hasWater ||
        drawdownSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters > 1.0e-6 ||
        drawdownSample.oceanSurfaceDecomposition.seaIceBlendWeight > 1.0e-5f ||
        !runupSample.oceanSurfaceDecomposition.hasWater ||
        std::abs(runupSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters - 0.65) > 1.0e-4) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: Water drawdown/run-up ocean decomposition parity failed "
                     "(drawdownHasWater=%d drawdownIce=%.4f runupHasWater=%d runupDepth=%.4f)\n",
                     drawdownSample.oceanSurfaceDecomposition.hasWater ? 1 : 0,
                     drawdownSample.oceanSurfaceDecomposition.seaIceBlendWeight,
                     runupSample.oceanSurfaceDecomposition.hasWater ? 1 : 0,
                     runupSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters);
        return false;
    }

    // 3. Magma flow and emerging crater rims clear oceanDecomposition; submerged bolide craters and seismic fissures
    // preserve overlying liquid water at sea level while deepening the solid seabed and effective water depth.
    surfaceExplorer::SurfaceRelief magmaOverlayRelief{};
    magmaOverlayRelief.planetaryCells = makeOceanPlanetaryRelief(500.0, 0.0, 0.0, 0.0, 288.0, false);
    magmaOverlayRelief.localFlow =
        makeLocalFlowPatch(surfaceExplorer::SurfaceFlowFluidKind::Magma, 1.5f, 1.5, 1450.0f, false);
    std::uint32_t magmaHint = surfaceExplorer::invalidDelaunayTriangleHint;
    const auto magmaSample = surfaceExplorer::sampleSurfaceReliefWithHint(magmaOverlayRelief, anchorVector, magmaHint);

    auto bolideLedger = std::make_shared<surfaceBolides::LiveBolideCraterLedger>();
    bolideLedger->currentTimestamp = surfaceBolides::ExactBolideTimestamp{100LL, 0.0};
    surfaceBolides::PersistentBolideCraterEdit bolideEdit{};
    bolideEdit.crater.centerDirectionX = static_cast<float>(anchorVector.x);
    bolideEdit.crater.centerDirectionY = static_cast<float>(anchorVector.y);
    bolideEdit.crater.centerDirectionZ = static_cast<float>(anchorVector.z);
    bolideEdit.crater.rimRadiusMeters = 40.0f;
    bolideEdit.crater.excavationDepthMeters = 8.0f;
    bolideEdit.crater.rimHeightMeters = 2.0f;
    bolideEdit.crater.impactAngleRadians = static_cast<float>(0.5 * std::numbers::pi);
    bolideEdit.preparedGeometry = simulation::crustalImpacts::prepareObliqueCraterGeometry(bolideEdit.crater);
    bolideEdit.planetRadiusMeters = radiusMeters;
    bolideEdit.surfaceGravityMetersPerSecondSquared = 9.80665;
    bolideEdit.outerBoundingRadiusMeters = bolideEdit.preparedGeometry.outerBoundingRadiusMeters;
    bolideEdit.minimumNormalDot = -1.0;
    bolideEdit.impactTimestamp = surfaceBolides::ExactBolideTimestamp{0LL, 0.0};
    bolideEdit.excavationDurationSeconds = 1.0;
    bolideEdit.analyticalEjectaVolumeScale = 1.0;
    if (!bolideLedger->craters.append(bolideEdit).has_value()) {
        return false;
    }

    surfaceExplorer::SurfaceRelief bolideOceanRelief{};
    bolideOceanRelief.planetaryCells = makeOceanPlanetaryRelief(500.0, 0.0, 0.0, 0.0, 288.0, false);
    bolideOceanRelief.liveBolideCraters = bolideLedger;
    std::uint32_t bolideHint = surfaceExplorer::invalidDelaunayTriangleHint;
    double bolideOceanElevationMeters = 0.0;
    const auto bolideOceanSample = surfaceExplorer::sampleSurfaceReliefWithHint(
        bolideOceanRelief, anchorVector, bolideHint, &bolideOceanElevationMeters);

    // Emerging shoal crater rim (0.6 m shallow water, 2.0 m rim height) clears oceanDecomposition above sea level.
    surfaceExplorer::SurfaceRelief shoalBolideRelief{};
    shoalBolideRelief.planetaryCells = makeOceanPlanetaryRelief(0.6, 0.0, 0.0, 0.0, 288.0, false);
    shoalBolideRelief.liveBolideCraters = bolideLedger;
    const glm::dvec3 shoalRimDirection = glm::normalize(anchorVector + eastVector * (40.0 / radiusMeters));
    std::uint32_t shoalRimHint = surfaceExplorer::invalidDelaunayTriangleHint;
    double shoalRimElevationMeters = 0.0;
    const auto shoalRimSample = surfaceExplorer::sampleSurfaceReliefWithHint(shoalBolideRelief, shoalRimDirection,
                                                                             shoalRimHint, &shoalRimElevationMeters);

    auto seismicLedger = std::make_shared<seismicMechanics::LiveSeismicLedger>();
    seismicMechanics::PersistentSeismicFissureEdit fissureEdit{};
    fissureEdit.centerDirectionUnit = anchorVector;
    fissureEdit.strikeAxisUnit = eastVector;
    fissureEdit.crossAxisUnit = southVector;
    fissureEdit.boundingCenterDirection = anchorDirection;
    fissureEdit.planetRadiusMeters = radiusMeters;
    fissureEdit.boundingRadiusMeters = 30.0;
    fissureEdit.minimumNormalDot = -1.0;
    fissureEdit.halfLengthMeters = 18.0;
    fissureEdit.maximumHalfWidthMeters = 4.0;
    fissureEdit.maximumDepthMeters = 3.0;
    fissureEdit.roughnessSeed = 1U;
    if (!seismicLedger->fissures.append(fissureEdit).has_value()) {
        return false;
    }

    surfaceExplorer::SurfaceRelief seismicOceanRelief{};
    seismicOceanRelief.planetaryCells = makeOceanPlanetaryRelief(500.0, 0.0, 0.0, 0.0, 288.0, false);
    seismicOceanRelief.liveSeismicEdits = seismicLedger;
    bool hitSeismicCleftAndPreservedWater = false;
    for (int stepIndex = -8; stepIndex <= 8; ++stepIndex) {
        const double crossMeters = 0.5 * static_cast<double>(stepIndex);
        const glm::dvec3 probeDirection = glm::normalize(anchorVector + southVector * (crossMeters / radiusMeters));
        double probeElevation = 0.0;
        std::uint32_t seismicHint = surfaceExplorer::invalidDelaunayTriangleHint;
        const auto seismicSample = surfaceExplorer::sampleSurfaceReliefWithHint(seismicOceanRelief, probeDirection,
                                                                                seismicHint, &probeElevation);
        if (seismicSample.oceanSurfaceDecomposition.solidBedElevationMeters < -500.2) {
            hitSeismicCleftAndPreservedWater =
                seismicSample.oceanSurfaceDecomposition.hasWater && std::abs(probeElevation) < 1.0e-6 &&
                seismicSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters > 500.2 &&
                seismicSample.breakingWaveFoamFraction == 0.0f;
            break;
        }
    }
    const bool submergedBolidePreservedWater =
        bolideOceanSample.oceanSurfaceDecomposition.hasWater && std::abs(bolideOceanElevationMeters) < 1.0e-6 &&
        bolideOceanSample.oceanSurfaceDecomposition.solidBedElevationMeters < -504.0 &&
        bolideOceanSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters > 504.0 &&
        bolideOceanSample.breakingWaveFoamFraction == 0.0f;
    const bool emergingShoalRimClearedWater =
        !shoalRimSample.oceanSurfaceDecomposition.hasWater &&
        shoalRimSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters == 0.0 && shoalRimElevationMeters > 0.5 &&
        shoalRimSample.breakingWaveFoamFraction == 0.0f;
    if (magmaSample.oceanSurfaceDecomposition.hasWater || magmaSample.breakingWaveFoamFraction != 0.0f ||
        !submergedBolidePreservedWater || !emergingShoalRimClearedWater || !hitSeismicCleftAndPreservedWater) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: magma/bolide/seismic ocean water-overlay contract failed "
                     "(magmaHasWater=%d bolidePreserved=%d shoalRimCleared=%d seismicPreserved=%d)\n",
                     magmaSample.oceanSurfaceDecomposition.hasWater ? 1 : 0, submergedBolidePreservedWater ? 1 : 0,
                     emergingShoalRimClearedWater ? 1 : 0, hitSeismicCleftAndPreservedWater ? 1 : 0);
        return false;
    }

    // 4. Non-interpolated relief (sampleNearestPlanetaryCell) populates seaIceSurfaceAlbedoRgb so composing a Water
    // flow overlay on a 0.95-ice cell preserves evaluateOrbitalWaterAndIceAlbedoRgb reflectance instead of black.
    const auto nearestIcePlanetary = makeOceanPlanetaryRelief(2000.0, 0.95, 1.5, 0.0, 260.0, false);
    std::uint32_t nearestHint = surfaceExplorer::invalidDelaunayTriangleHint;
    double nearestElevationMeters = 0.0;
    const auto nearestSample = surfaceExplorer::samplePlanetarySurfaceWithHint(*nearestIcePlanetary, anchorVector,
                                                                               nearestHint, &nearestElevationMeters);
    const glm::vec3 expectedIceTopAlbedo = surfaceExplorer::evaluateSeaIceTopAlbedoRgb(260.0);
    const glm::vec3 expectedOrbitalIceAlbedo =
        surfaceExplorer::evaluateOrbitalWaterAndIceAlbedoRgb(glm::vec3{0.10f, 0.09f, 0.08f}, 2000.0, 0.95, 260.0);
    const auto restWaterFlow =
        makeLocalFlowPatch(surfaceExplorer::SurfaceFlowFluidKind::Water, 2000.0f, 0.0, 260.0f, true);
    double overlayElevationMeters = nearestElevationMeters;
    float overlayTemperatureKelvin = nearestSample.surfaceTemperatureKelvin;
    glm::vec3 overlayAlbedoRgb = nearestSample.matteAlbedoRgb;
    const bool appliedNearestOverlay = surfaceExplorer::sampleLocalSurfaceFlowOverlayWithSeaIce(
        *restWaterFlow, nearestSample.oceanSurfaceDecomposition, anchorVector, nearestElevationMeters,
        nearestSample.surfaceTemperatureKelvin, nearestSample.matteAlbedoRgb, overlayElevationMeters,
        overlayTemperatureKelvin, overlayAlbedoRgb);
    if (!appliedNearestOverlay ||
        glm::length(nearestSample.oceanSurfaceDecomposition.seaIceSurfaceAlbedoRgb - expectedIceTopAlbedo) > 1.0e-5f ||
        glm::length(overlayAlbedoRgb - expectedOrbitalIceAlbedo) > 0.03f || glm::length(overlayAlbedoRgb) < 0.45f) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: non-interpolated 0.95-ice cell lost sea-ice reflectance "
                     "under Water flow overlay (iceTop=(%.3f,%.3f,%.3f) overlay=(%.3f,%.3f,%.3f) "
                     "expected=(%.3f,%.3f,%.3f))\n",
                     nearestSample.oceanSurfaceDecomposition.seaIceSurfaceAlbedoRgb.r,
                     nearestSample.oceanSurfaceDecomposition.seaIceSurfaceAlbedoRgb.g,
                     nearestSample.oceanSurfaceDecomposition.seaIceSurfaceAlbedoRgb.b, overlayAlbedoRgb.r,
                     overlayAlbedoRgb.g, overlayAlbedoRgb.b, expectedOrbitalIceAlbedo.r, expectedOrbitalIceAlbedo.g,
                     expectedOrbitalIceAlbedo.b);
        return false;
    }
    return true;
}

bool checkTwoPassOceanWaterlineAndSeaIceDraft(const planetRun::Snapshot& baseSnapshot) {
    const double safeRadiusMeters = baseSnapshot.reference.meanSurfaceRadiusMeters;
    const std::array<std::uint32_t, 3U> uniformVertices{0U, 1U, 2U};
    const std::array<double, 3U> uniformWeights{1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0};

    // 1. Deep polar sea-ice floe: seaIceDraftMeters matches Archimedes ratio rho_ice / rho_sw (~8.46x unridged
    // freeboard), waterSurfaceReferenceElevationMeters stays strictly at the pure liquid equilibrium waterline
    // (0.0 m, zero freeboard contamination), and shallow water clamps seaIceDraftMeters <= effectiveWaterDepthMeters.
    constexpr double deepWaterDepthMeters = 2700.0;
    constexpr double inFloeThicknessMeters = 2.0;
    constexpr double seaIceFraction = 0.85;
    surfaceExplorer::SurfaceHydrosphereReliefFields deepPolarFields{};
    deepPolarFields.cellWaterDepthMeters = {static_cast<float>(deepWaterDepthMeters),
                                            static_cast<float>(deepWaterDepthMeters),
                                            static_cast<float>(deepWaterDepthMeters)};
    deepPolarFields.cellWaterSurfaceElevationMeters = {0.0, 0.0, 0.0};
    deepPolarFields.cellSurfaceIceFraction = {static_cast<float>(seaIceFraction), static_cast<float>(seaIceFraction),
                                              static_cast<float>(seaIceFraction)};
    deepPolarFields.cellSeaIceThicknessMeters = {static_cast<float>(seaIceFraction * inFloeThicknessMeters),
                                                 static_cast<float>(seaIceFraction * inFloeThicknessMeters),
                                                 static_cast<float>(seaIceFraction * inFloeThicknessMeters)};
    constexpr double expectedArchimedesDraftMeters =
        inFloeThicknessMeters * simulation::columnHydrosphere::archimedesSeaIceDraftRatio;
    constexpr double expectedDraftToBaseFreeboardRatio = simulation::columnHydrosphere::archimedesSeaIceDraftRatio /
                                                         simulation::columnHydrosphere::archimedesSeaIceFreeboardRatio;
    bool foundFullInteriorFloe = false;
    bool waterlineRemainedPureLiquid = true;
    for (int probeIndex = 0; probeIndex < 64; ++probeIndex) {
        const double eastMeters = static_cast<double>(probeIndex) * 4.5;
        const glm::dvec3 sampleDirection = glm::normalize(glm::dvec3{1.0, eastMeters / safeRadiusMeters, 0.0});
        double fullElevationMeters = -deepWaterDepthMeters;
        glm::vec3 sampleAlbedo{0.10f, 0.09f, 0.08f};
        surfaceExplorer::OceanAndSeaIceSurfaceDecomposition decomposition{};
        surfaceExplorer::applyOceanAndSeaIceSurfaceOverlay(deepPolarFields, uniformVertices, uniformWeights,
                                                           sampleDirection, safeRadiusMeters, 42U, 260.0,
                                                           fullElevationMeters, &sampleAlbedo, 0.25, &decomposition);
        if (!decomposition.hasWater || !decomposition.hasNearbyWaterSurface ||
            std::abs(decomposition.waterSurfaceReferenceElevationMeters) > 1.0e-12) {
            waterlineRemainedPureLiquid = false;
        }
        if (decomposition.seaIceBlendWeight > 0.99f && decomposition.seaIceFreeboardDeltaMeters > 0.15) {
            const double draftError = std::abs(decomposition.seaIceDraftMeters - expectedArchimedesDraftMeters);
            const double draftToFreeboardRatio =
                decomposition.seaIceDraftMeters / decomposition.seaIceFreeboardDeltaMeters;
            if (draftError < 1.0e-3 && draftToFreeboardRatio >= expectedDraftToBaseFreeboardRatio / 1.46 &&
                draftToFreeboardRatio <= expectedDraftToBaseFreeboardRatio / 0.69) {
                foundFullInteriorFloe = true;
            }
        }
    }

    constexpr double shallowDepthMeters = 0.60;
    surfaceExplorer::SurfaceHydrosphereReliefFields shallowIceFields = deepPolarFields;
    shallowIceFields.cellWaterDepthMeters = {static_cast<float>(shallowDepthMeters),
                                             static_cast<float>(shallowDepthMeters),
                                             static_cast<float>(shallowDepthMeters)};
    bool shallowDraftClamped = true;
    bool foundShallowIceFloe = false;
    for (int probeIndex = 0; probeIndex < 64; ++probeIndex) {
        const double eastMeters = static_cast<double>(probeIndex) * 4.5;
        const glm::dvec3 sampleDirection = glm::normalize(glm::dvec3{1.0, eastMeters / safeRadiusMeters, 0.0});
        double shallowElevationMeters = -shallowDepthMeters;
        surfaceExplorer::OceanAndSeaIceSurfaceDecomposition shallowDecomposition{};
        surfaceExplorer::applyOceanAndSeaIceSurfaceOverlay(
            shallowIceFields, uniformVertices, uniformWeights, sampleDirection, safeRadiusMeters, 42U, 260.0,
            shallowElevationMeters, nullptr, 0.25, &shallowDecomposition);
        if (shallowDecomposition.seaIceDraftMeters > shallowDecomposition.effectiveWaterDepthMeters + 1.0e-12) {
            shallowDraftClamped = false;
        }
        if (shallowDecomposition.seaIceBlendWeight > 0.99f &&
            std::abs(shallowDecomposition.seaIceDraftMeters - shallowDepthMeters) < 1.0e-3) {
            foundShallowIceFloe = true;
        }
    }

    // 2. Dry coastal beach cell adjacent to water (wetWeightSum > 0, wetDomainWeight > 0, rawWaterDepthMeters <= 0):
    // must populate waterSurfaceReferenceElevationMeters and hasNearbyWaterSurface for BOTH full and elevationOnly
    // queries without altering the dry beach elevation.
    surfaceExplorer::SurfaceHydrosphereReliefFields coastalFields{};
    coastalFields.cellWaterDepthMeters = {100.0f, 0.0f, 0.0f};
    coastalFields.cellWaterSurfaceElevationMeters = {12.5, 25.0, 25.0};
    const std::array<double, 3U> coastalWeights{0.40, 0.30, 0.30};
    double dryBeachElevationFull = 18.0;
    glm::vec3 dryBeachAlbedo{0.18f, 0.16f, 0.14f};
    surfaceExplorer::OceanAndSeaIceSurfaceDecomposition dryBeachFullDecomposition{};
    surfaceExplorer::applyOceanAndSeaIceSurfaceOverlay(
        coastalFields, uniformVertices, coastalWeights, glm::dvec3{1.0, 0.0, 0.0}, safeRadiusMeters, 42U, 288.0,
        dryBeachElevationFull, &dryBeachAlbedo, 0.25, &dryBeachFullDecomposition);

    double dryBeachElevationOnly = 18.0;
    surfaceExplorer::OceanAndSeaIceSurfaceDecomposition dryBeachElevationOnlyDecomposition{};
    surfaceExplorer::applyOceanAndSeaIceSurfaceOverlay(
        coastalFields, uniformVertices, coastalWeights, glm::dvec3{1.0, 0.0, 0.0}, safeRadiusMeters, 42U, 288.0,
        dryBeachElevationOnly, nullptr, 0.25, &dryBeachElevationOnlyDecomposition);

    if (!waterlineRemainedPureLiquid || !foundFullInteriorFloe || !shallowDraftClamped || !foundShallowIceFloe ||
        dryBeachFullDecomposition.hasWater || !dryBeachFullDecomposition.hasNearbyWaterSurface ||
        std::abs(dryBeachFullDecomposition.waterSurfaceReferenceElevationMeters - 12.5) > 1.0e-12 ||
        std::abs(dryBeachElevationFull - 18.0) > 1.0e-12 || dryBeachElevationOnlyDecomposition.hasWater ||
        !dryBeachElevationOnlyDecomposition.hasNearbyWaterSurface ||
        std::abs(dryBeachElevationOnlyDecomposition.waterSurfaceReferenceElevationMeters - 12.5) > 1.0e-12 ||
        std::abs(dryBeachElevationOnly - 18.0) > 1.0e-12) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: two-pass ocean waterline / Archimedes sea-ice draft check "
                     "failed (pureLiquid=%d interiorFloe=%d shallowClamp=%d shallowFloe=%d beachNearFull=%d "
                     "beachRefFull=%.3f beachNearElevOnly=%d beachRefElevOnly=%.3f)\n",
                     waterlineRemainedPureLiquid ? 1 : 0, foundFullInteriorFloe ? 1 : 0, shallowDraftClamped ? 1 : 0,
                     foundShallowIceFloe ? 1 : 0, dryBeachFullDecomposition.hasNearbyWaterSurface ? 1 : 0,
                     dryBeachFullDecomposition.waterSurfaceReferenceElevationMeters,
                     dryBeachElevationOnlyDecomposition.hasNearbyWaterSurface ? 1 : 0,
                     dryBeachElevationOnlyDecomposition.waterSurfaceReferenceElevationMeters);
        return false;
    }
    return true;
}

[[nodiscard]] bool checkObstacleAwareCoastalShallowWaterWaves(const planetRun::Snapshot& baseSnapshot) {
    if (!baseSnapshot.sample || !baseSnapshot.sample->columns || !baseSnapshot.sample->columns->grid) {
        std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: missing base snapshot for obstacle-aware wave test\n");
        return false;
    }

    auto windyColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*baseSnapshot.sample->columns);
    const auto& grid = *windyColumns->grid;
    const std::uint32_t cellCount = windyColumns->columnCount();
    constexpr double waterDensity = simulation::planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    std::uint32_t openOceanCellIndex = cellCount;
    double highestOceanCoordinateX = -1.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double area = grid.cellAreasSquareMeters[cellIndex];
        windyColumns->surfaceLiquidFraction[cellIndex] = 0.0;
        windyColumns->surfaceIceMassKilograms[cellIndex] = 0.0;
        windyColumns->surfaceIceFraction[cellIndex] = 0.0;
        windyColumns->elevationMeters[cellIndex] = -2000.0;
        windyColumns->waterMassKilograms[cellIndex] = 2000.0 * area * waterDensity;
        windyColumns->surfaceTemperatureKelvin[cellIndex] = 290.0;
        windyColumns->crustTemperatureKelvin[cellIndex] = 290.0;
        if (direction.coordinateX > highestOceanCoordinateX && std::abs(direction.coordinateY) < 0.35) {
            highestOceanCoordinateX = direction.coordinateX;
            openOceanCellIndex = cellIndex;
        }
    }
    windyColumns->parameters.enableAtmosphere = true;
    windyColumns->atmosphere.surfacePressurePascals = 101'325.0;
    windyColumns->atmosphere.meanMolarMassKilogramsPerMole = 0.02897;
    windyColumns->atmosphere.infraredOpticalDepth = 1.0;
    windyColumns->atmosphere.effectiveBondAlbedo = 0.30;
    windyColumns->revision += 300U;
    if (openOceanCellIndex >= cellCount) {
        std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: failed to locate windy ocean column\n");
        return false;
    }

    auto windySample = std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
    windySample->columns = windyColumns;
    planetRun::Snapshot windySnapshot = baseSnapshot;
    windySnapshot.sample = windySample;
    const auto windyRelief = surfaceExplorer::prepareSurfaceRelief(windySnapshot);
    if (!windyRelief) {
        std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: failed to prepare windy ocean relief\n");
        return false;
    }

    const auto baseClock = windySnapshot.sample->time.elapsedSeconds.toSimulationClock();
    const glm::dvec3 oceanDirection{grid.cellDirections[openOceanCellIndex].coordinateX,
                                    grid.cellDirections[openOceanCellIndex].coordinateY,
                                    grid.cellDirections[openOceanCellIndex].coordinateZ};

    // 1. Standalone open-ocean patch with Flather open-boundary wave injection:
    //    exact t = 0 rest parity (mobileDepthMeters == 16.0, 0.000 m static/dynamic seam), then real conservative
    //    shallow-water wave injection across t = 5 s and t = 15 s with relativeVolumeConservationError <= 1e-10.
    {
        surfaceFlowPatch::LocalSurfaceFlowPatch openOceanPatch{};
        openOceanPatch.enableAstronomicalForcing = false;
        openOceanPatch.enableOpenBoundaryOceanWaves = true;
        surfaceFlowPatch::initializeLocalSurfaceFlowPatch(openOceanPatch, windySnapshot, oceanDirection, baseClock,
                                                          nullptr, 0U, true, true, nullptr, nullptr, false);
        if (!openOceanPatch.hasActiveMobileFlow ||
            openOceanPatch.fluidKind != surfaceExplorer::SurfaceFlowFluidKind::Water ||
            !openOceanPatch.oceanWaveForcing.valid || !openOceanPatch.snapshot ||
            !openOceanPatch.snapshot->carriesObstacleAwareWaves || openOceanPatch.initializedWithAmbientOceanWaves ||
            openOceanPatch.snapshot->initializedWithAmbientOceanWaves) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: windy Water patch did not capture ocean wave forcing\n");
            return false;
        }
        const std::size_t centerIndex =
            static_cast<std::size_t>(openOceanPatch.gridSideCells / 2U) * openOceanPatch.gridSideCells +
            (openOceanPatch.gridSideCells / 2U);
        const auto reliefAtRest = surfaceExplorer::attachLocalSurfaceFlowSnapshot(windyRelief, openOceanPatch.snapshot);
        std::uint32_t hintStatic = surfaceExplorer::invalidDelaunayTriangleHint;
        std::uint32_t hintDynamic = surfaceExplorer::invalidDelaunayTriangleHint;
        double staticElevationMeters = 0.0;
        double dynamicElevationMeters = 0.0;
        static_cast<void>(surfaceExplorer::sampleSurfaceReliefWithHint(*windyRelief, oceanDirection, hintStatic,
                                                                       &staticElevationMeters));
        static_cast<void>(surfaceExplorer::sampleSurfaceReliefWithHint(*reliefAtRest, oceanDirection, hintDynamic,
                                                                       &dynamicElevationMeters));
        if (std::abs(openOceanPatch.state.cells[centerIndex].mobileDepthMeters -
                     surfaceFlowPatch::defaultLocalFlowMaximumFreeSurfaceLayerDepthMeters) > 1.0e-12 ||
            std::abs(dynamicElevationMeters - staticElevationMeters) > 1.0e-9 ||
            std::abs(openOceanPatch.snapshot->waveExposureFraction[centerIndex] - 1.0f) > 1.0e-6f ||
            openOceanPatch.snapshot->breakingFoamFraction[centerIndex] != 0.0f) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: windy ocean t=0 rest parity failed "
                         "(depth=%.6f deltaElevation=%.6f exposure=%.4f foam=%.4f)\n",
                         openOceanPatch.state.cells[centerIndex].mobileDepthMeters,
                         std::abs(dynamicElevationMeters - staticElevationMeters),
                         openOceanPatch.snapshot->waveExposureFraction[centerIndex],
                         openOceanPatch.snapshot->breakingFoamFraction[centerIndex]);
            return false;
        }

        const auto ledgerAtFiveSeconds = surfaceFlowPatch::stepLocalSurfaceFlowPatch(openOceanPatch, baseClock, 5.0);
        const double peakWaveAtFiveSeconds =
            openOceanPatch.snapshot ? openOceanPatch.snapshot->peakWaveHeightMeters : 0.0;
        const auto ledgerAtFifteenSeconds =
            surfaceFlowPatch::stepLocalSurfaceFlowPatch(openOceanPatch, openOceanPatch.lastSimulationClock, 10.0);
        const double peakWaveAtFifteenSeconds =
            openOceanPatch.snapshot ? openOceanPatch.snapshot->peakWaveHeightMeters : 0.0;

        // Bitwise canonical substep invariance across arbitrary batch chunking (1 x 2.0 s vs 4 x 0.5 s).
        surfaceFlowPatch::LocalSurfaceFlowPatch singleBatchPatch{};
        singleBatchPatch.enableAstronomicalForcing = false;
        singleBatchPatch.enableOpenBoundaryOceanWaves = true;
        surfaceFlowPatch::initializeLocalSurfaceFlowPatch(singleBatchPatch, windySnapshot, oceanDirection, baseClock);
        surfaceFlowPatch::LocalSurfaceFlowPatch splitBatchPatch{};
        splitBatchPatch.enableAstronomicalForcing = false;
        splitBatchPatch.enableOpenBoundaryOceanWaves = true;
        surfaceFlowPatch::initializeLocalSurfaceFlowPatch(splitBatchPatch, windySnapshot, oceanDirection, baseClock);
        const auto singleBatchLedger = surfaceFlowPatch::stepLocalSurfaceFlowPatch(singleBatchPatch, baseClock, 2.0);
        bool splitBatchSucceeded = true;
        for (int batchIndex = 0; batchIndex < 4; ++batchIndex) {
            const auto splitLedger =
                surfaceFlowPatch::stepLocalSurfaceFlowPatch(splitBatchPatch, splitBatchPatch.lastSimulationClock, 0.5);
            if (!splitLedger || splitLedger->relativeVolumeConservationError > 1.0e-10) {
                splitBatchSucceeded = false;
                break;
            }
        }
        bool batchWaveStateBitExact =
            singleBatchLedger.has_value() && splitBatchSucceeded && singleBatchPatch.snapshot &&
            splitBatchPatch.snapshot && singleBatchPatch.initializedWithAmbientOceanWaves &&
            singleBatchPatch.snapshot->initializedWithAmbientOceanWaves &&
            singleBatchPatch.snapshot->surfaceElevationMeters == splitBatchPatch.snapshot->surfaceElevationMeters &&
            singleBatchPatch.snapshot->waveExposureFraction == splitBatchPatch.snapshot->waveExposureFraction &&
            singleBatchPatch.snapshot->breakingFoamFraction == splitBatchPatch.snapshot->breakingFoamFraction &&
            singleBatchPatch.snapshot->surfaceVelocityEastMetersPerSecond ==
                splitBatchPatch.snapshot->surfaceVelocityEastMetersPerSecond &&
            singleBatchPatch.snapshot->surfaceVelocitySouthMetersPerSecond ==
                splitBatchPatch.snapshot->surfaceVelocitySouthMetersPerSecond &&
            !singleBatchPatch.snapshot->surfaceVelocityEastMetersPerSecond.empty();
        if (!ledgerAtFiveSeconds || ledgerAtFiveSeconds->relativeVolumeConservationError > 1.0e-10 ||
            !ledgerAtFifteenSeconds || ledgerAtFifteenSeconds->relativeVolumeConservationError > 1.0e-10 ||
            !(peakWaveAtFiveSeconds > 0.05) || !(peakWaveAtFifteenSeconds > 0.05) || !batchWaveStateBitExact) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: Flather open-ocean wave injection failed "
                         "(fiveSecondError=%.3e fifteenSecondError=%.3e peakFiveSeconds=%.4f peakFifteenSeconds=%.4f "
                         "batchBitExact=%d)\n",
                         ledgerAtFiveSeconds ? ledgerAtFiveSeconds->relativeVolumeConservationError : -1.0,
                         ledgerAtFifteenSeconds ? ledgerAtFifteenSeconds->relativeVolumeConservationError : -1.0,
                         peakWaveAtFiveSeconds, peakWaveAtFifteenSeconds, batchWaveStateBitExact ? 1 : 0);
            return false;
        }
    }

    // 2. Coupled 3x3 persistent domain injects Flather waves on outer ocean rim and preserves <= 1e-10 conservation.
    {
        surfaceFlowPatch::PersistentSurfaceFlowStore coupledOceanStore{};
        coupledOceanStore.enableAstronomicalForcing = false;
        auto selectedTile = surfaceFlowPatch::selectOrAcquirePersistentSurfaceFlowTile(coupledOceanStore, windySnapshot,
                                                                                       oceanDirection, 0.0, true);
        if (!selectedTile || *selectedTile == nullptr || coupledOceanStore.tiles.size() < 2U) {
            std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: failed to initialize coupled windy ocean domain\n");
            return false;
        }
        for (auto& [tileKey, entry] : coupledOceanStore.tiles) {
            static_cast<void>(tileKey);
            entry.patch.enableAstronomicalForcing = false;
            entry.patch.enableOpenBoundaryOceanWaves = true;
        }
        const auto coupledLedger =
            surfaceFlowPatch::stepActivePersistentSurfaceFlowTile(coupledOceanStore, baseClock, 3.0);
        double domainPeakWaveMeters = 0.0;
        for (const auto& [tileKey, entry] : coupledOceanStore.tiles) {
            static_cast<void>(tileKey);
            for (std::size_t cellIndex = 0U; cellIndex < entry.patch.state.cells.size(); ++cellIndex) {
                const auto& cell = entry.patch.state.cells[cellIndex];
                const double surfaceElevation = cell.bedElevationMeters + cell.mobileDepthMeters;
                domainPeakWaveMeters = std::max(
                    domainPeakWaveMeters, std::abs(surfaceElevation - entry.patch.cellBaseElevationsMeters[cellIndex]));
            }
        }
        const auto& publishedSnapshot = (*selectedTile)->snapshot;
        const std::size_t snapshotCenterIndex =
            publishedSnapshot
                ? (static_cast<std::size_t>(publishedSnapshot->gridSideCells / 2U) * publishedSnapshot->gridSideCells +
                   (publishedSnapshot->gridSideCells / 2U))
                : 0U;
        if (!coupledLedger || coupledLedger->relativeVolumeConservationError > 1.0e-10 ||
            !(domainPeakWaveMeters > 0.05) || !publishedSnapshot || !publishedSnapshot->carriesObstacleAwareWaves ||
            std::abs(publishedSnapshot->waveExposureFraction[snapshotCenterIndex] - 1.0f) > 1.0e-5f) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: coupled 3x3 ocean Flather wave injection failed "
                         "(error=%.3e domainPeak=%.4f exposure=%.4f)\n",
                         coupledLedger ? coupledLedger->relativeVolumeConservationError : -1.0, domainPeakWaveMeters,
                         publishedSnapshot ? publishedSnapshot->waveExposureFraction[snapshotCenterIndex] : -1.0f);
            return false;
        }
    }

    // 3. Solid dry rock barrier separating open ocean from an enclosed tidal rock pool:
    //    waves enter from West open ocean, reflect/collide against solid rock, and NEVER cross into the enclosed
    //    rock pool (pool waveExposureFraction == 0.0, shallow-water |deltaElevation| < 1e-4 m, and composite
    //    SurfaceRelief elevation |delta| < 1e-4 m with 0.0 breaking foam).
    {
        surfaceFlowPatch::LocalSurfaceFlowPatch barrierPatch{};
        barrierPatch.enableAstronomicalForcing = false;
        barrierPatch.enableOpenBoundaryOceanWaves = true;
        surfaceFlowPatch::initializeLocalSurfaceFlowPatch(barrierPatch, windySnapshot, oceanDirection, baseClock,
                                                          nullptr, 0U, true, true, nullptr, nullptr, false);
        barrierPatch.oceanWaveForcing.significantWaveHeightMeters = 2.8;
        barrierPatch.oceanWaveForcing.peakWavePeriodSeconds = 6.5;
        barrierPatch.oceanWaveForcing.dominantWaveDirectionUnit = barrierPatch.eastAxisUnit;
        barrierPatch.oceanWaveForcing.valid = true;

        const std::uint32_t side = barrierPatch.gridSideCells;
        const glm::vec3 dryRockAlbedo{0.30f, 0.27f, 0.24f};
        for (std::uint32_t row = 0U; row < side; ++row) {
            for (std::uint32_t column = 0U; column < side; ++column) {
                const std::size_t cellIndex = static_cast<std::size_t>(row) * side + column;
                auto& cell = barrierPatch.state.cells[cellIndex];
                const bool isOpenOcean = column < 26U;
                const bool isEnclosedPool = (column >= 34U && column <= 54U && row >= 12U && row <= 51U);
                double bedElevationMeters = 6.0;
                double mobileDepthMeters = 0.0;
                if (isOpenOcean) {
                    bedElevationMeters = -8.0;
                    mobileDepthMeters = 8.0;
                } else if (isEnclosedPool) {
                    bedElevationMeters = -3.5;
                    mobileDepthMeters = 3.5;
                }
                const double baseElevationMeters = std::max(0.0, bedElevationMeters);
                cell.bedElevationMeters = bedElevationMeters;
                cell.mobileDepthMeters = mobileDepthMeters;
                cell.liquidMassFraction = mobileDepthMeters > 0.0 ? 1.0 : 0.0;
                cell.boundaryRelaxationRatePerSecond = 0.0;
                cell.boundaryPrescribedHeadMeters = baseElevationMeters;
                barrierPatch.cellBaseElevationsMeters[cellIndex] = baseElevationMeters;
                barrierPatch.cellInitialBedsMeters[cellIndex] = bedElevationMeters;
                barrierPatch.cellSubmergedAbyssalDepthsMeters[cellIndex] = 0.0;
                barrierPatch.cellBaseMatteAlbedosRgb[cellIndex] = dryRockAlbedo;
                barrierPatch.cellInitialBulkTemperaturesKelvin[cellIndex] = mobileDepthMeters > 0.0 ? 290.0f : 0.0f;
                const bool isWestOceanRim = (column == 0U);
                barrierPatch.cellOpenBoundaryMask[cellIndex] = isWestOceanRim ? 1U : 0U;
                barrierPatch.cellBoundaryOpenFaceLengthsMeters[cellIndex] =
                    isWestOceanRim ? barrierPatch.cellSpacingMeters : 0.0;
            }
        }
        barrierPatch.snapshot = surfaceFlowPatch::publishLocalSurfaceFlowSnapshot(barrierPatch);

        const auto barrierLedger = surfaceFlowPatch::stepLocalSurfaceFlowPatch(barrierPatch, baseClock, 10.0);
        if (!barrierLedger || barrierLedger->relativeVolumeConservationError > 1.0e-10 || !barrierPatch.snapshot) {
            std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: rock-barrier coastal step failed (error=%.3e)\n",
                         barrierLedger ? barrierLedger->relativeVolumeConservationError : -1.0);
            return false;
        }

        double maximumOpenOceanWaveDeltaMeters = 0.0;
        double maximumEnclosedPoolWaveDeltaMeters = 0.0;
        float minimumOpenOceanExposure = 1.0f;
        float maximumEnclosedPoolExposure = 0.0f;
        float maximumEnclosedPoolFoam = 0.0f;
        for (std::uint32_t row = 14U; row <= 49U; ++row) {
            for (std::uint32_t column = 4U; column <= 24U; ++column) {
                const std::size_t cellIndex = static_cast<std::size_t>(row) * side + column;
                const double elevation = barrierPatch.snapshot->surfaceElevationMeters[cellIndex];
                maximumOpenOceanWaveDeltaMeters = std::max(maximumOpenOceanWaveDeltaMeters, std::abs(elevation));
                minimumOpenOceanExposure =
                    std::min(minimumOpenOceanExposure, barrierPatch.snapshot->waveExposureFraction[cellIndex]);
            }
            for (std::uint32_t column = 36U; column <= 52U; ++column) {
                const std::size_t cellIndex = static_cast<std::size_t>(row) * side + column;
                const double elevation = barrierPatch.snapshot->surfaceElevationMeters[cellIndex];
                maximumEnclosedPoolWaveDeltaMeters = std::max(maximumEnclosedPoolWaveDeltaMeters, std::abs(elevation));
                maximumEnclosedPoolExposure =
                    std::max(maximumEnclosedPoolExposure, barrierPatch.snapshot->waveExposureFraction[cellIndex]);
                maximumEnclosedPoolFoam =
                    std::max(maximumEnclosedPoolFoam, barrierPatch.snapshot->breakingFoamFraction[cellIndex]);
            }
        }

        // Verify composite SurfaceRelief sampler at the center of the enclosed rock pool receives zero analytic wave
        // bleed and zero breaking foam even under an active windy planetary atmosphere.
        const std::size_t poolCenterCellIndex = static_cast<std::size_t>(32U) * side + 44U;
        const glm::dvec3 poolCenterDirection = barrierPatch.cellDirectionsUnit[poolCenterCellIndex];
        const auto barrierRelief = surfaceExplorer::attachLocalSurfaceFlowSnapshot(windyRelief, barrierPatch.snapshot);
        std::uint32_t poolHint = surfaceExplorer::invalidDelaunayTriangleHint;
        double poolCompositeElevationMeters = 0.0;
        const auto poolCompositeSample = surfaceExplorer::sampleSurfaceReliefWithHint(
            *barrierRelief, poolCenterDirection, poolHint, &poolCompositeElevationMeters);

        if (!(maximumOpenOceanWaveDeltaMeters > 0.15) || !(minimumOpenOceanExposure > 0.90f) ||
            maximumEnclosedPoolWaveDeltaMeters > 1.0e-4 || maximumEnclosedPoolExposure > 0.0f ||
            maximumEnclosedPoolFoam > 0.0f || std::abs(poolCompositeElevationMeters) > 1.0e-4 ||
            poolCompositeSample.breakingWaveFoamFraction > 0.0f) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: rock-barrier wave isolation failed "
                         "(oceanDelta=%.4f oceanExposure=%.4f poolDelta=%.6f poolExposure=%.6f poolFoam=%.6f "
                         "compositePoolElevation=%.6f compositePoolFoam=%.6f)\n",
                         maximumOpenOceanWaveDeltaMeters, minimumOpenOceanExposure, maximumEnclosedPoolWaveDeltaMeters,
                         maximumEnclosedPoolExposure, maximumEnclosedPoolFoam, poolCompositeElevationMeters,
                         poolCompositeSample.breakingWaveFoamFraction);
            return false;
        }
    }

    // 4. Partial rock breakwater headland creates a sheltered leeward shadow while keeping windward ocean exposed,
    //    and shallow-water breaking surf bore foam activates strictly on steep wave fronts (0.0 next to calm cliffs).
    {
        surfaceFlowPatch::LocalSurfaceFlowPatch breakwaterPatch{};
        breakwaterPatch.enableAstronomicalForcing = false;
        breakwaterPatch.enableOpenBoundaryOceanWaves = true;
        surfaceFlowPatch::initializeLocalSurfaceFlowPatch(breakwaterPatch, windySnapshot, oceanDirection, baseClock,
                                                          nullptr, 0U, true, true, nullptr, nullptr, false);
        breakwaterPatch.oceanWaveForcing.significantWaveHeightMeters = 2.5;
        breakwaterPatch.oceanWaveForcing.peakWavePeriodSeconds = 6.5;
        breakwaterPatch.oceanWaveForcing.dominantWaveDirectionUnit = breakwaterPatch.eastAxisUnit;
        breakwaterPatch.oceanWaveForcing.valid = true;

        const std::uint32_t side = breakwaterPatch.gridSideCells;
        for (std::uint32_t row = 0U; row < side; ++row) {
            for (std::uint32_t column = 0U; column < side; ++column) {
                const std::size_t cellIndex = static_cast<std::size_t>(row) * side + column;
                const bool isRockBreakwater = (column >= 26U && column <= 30U && row >= 18U && row <= 45U);
                auto& cell = breakwaterPatch.state.cells[cellIndex];
                if (isRockBreakwater) {
                    cell.bedElevationMeters = 5.0;
                    cell.mobileDepthMeters = 0.0;
                    cell.liquidMassFraction = 0.0;
                } else {
                    cell.bedElevationMeters = -1.2;
                    cell.mobileDepthMeters = 1.2;
                    cell.liquidMassFraction = 1.0;
                }
            }
        }
        auto calmBreakwaterSnapshot = surfaceFlowPatch::publishLocalSurfaceFlowSnapshot(breakwaterPatch);
        const std::size_t windwardCellIndex = static_cast<std::size_t>(32U) * side + 24U;
        const std::size_t leewardShadowCellIndex = static_cast<std::size_t>(32U) * side + 32U;
        const std::size_t openBypassCellIndex = static_cast<std::size_t>(8U) * side + 32U;
        const float calmCliffFoam = calmBreakwaterSnapshot->breakingFoamFraction[windwardCellIndex];

        // Place a steep shallow-water surf bore crest on the windward side to verify wet-only breaking foam onset.
        for (std::uint32_t row = 28U; row <= 36U; ++row) {
            const std::size_t crestIndex = static_cast<std::size_t>(row) * side + 22U;
            breakwaterPatch.state.cells[crestIndex].mobileDepthMeters += 0.65;
        }
        auto boreBreakwaterSnapshot = surfaceFlowPatch::publishLocalSurfaceFlowSnapshot(breakwaterPatch);
        const std::size_t boreCrestIndex = static_cast<std::size_t>(32U) * side + 22U;
        const float boreCrestFoam = boreBreakwaterSnapshot->breakingFoamFraction[boreCrestIndex];
        const float shelteredLeewardFoam = boreBreakwaterSnapshot->breakingFoamFraction[leewardShadowCellIndex];

        if (!calmBreakwaterSnapshot || !boreBreakwaterSnapshot ||
            !(calmBreakwaterSnapshot->waveExposureFraction[windwardCellIndex] > 0.99f) ||
            !(calmBreakwaterSnapshot->waveExposureFraction[leewardShadowCellIndex] < 0.05f) ||
            !(calmBreakwaterSnapshot->waveExposureFraction[openBypassCellIndex] > 0.99f) || calmCliffFoam != 0.0f ||
            !(boreCrestFoam > 0.50f) || shelteredLeewardFoam != 0.0f) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: breakwater shadow or shallow-water breaking foam failed "
                         "(windward=%.4f leeward=%.4f bypass=%.4f calmCliffFoam=%.4f boreFoam=%.4f leewardFoam=%.4f)\n",
                         calmBreakwaterSnapshot->waveExposureFraction[windwardCellIndex],
                         calmBreakwaterSnapshot->waveExposureFraction[leewardShadowCellIndex],
                         calmBreakwaterSnapshot->waveExposureFraction[openBypassCellIndex], calmCliffFoam,
                         boreCrestFoam, shelteredLeewardFoam);
            return false;
        }
    }

    // 5. No swell double-counting under low tide (-0.8 m) or coupled 3x3 transit:
    //    when carriesObstacleAwareWaves is true, SWE owns all resolved swell and analytic overlay adds only sub-grid
    //    chop, so composite wave height never exceeds 1.15 * H_s even when low tide keeps signed peakWaveHeight = 0.
    {
        std::uint32_t oceanHint = surfaceExplorer::invalidDelaunayTriangleHint;
        const auto baseOceanSample =
            surfaceExplorer::sampleSurfaceReliefWithHint(*windyRelief, oceanDirection, oceanHint);
        const double referenceSignificantWaveHeightMeters =
            static_cast<double>(baseOceanSample.oceanSurfaceDecomposition.oceanSignificantWaveHeightMeters);
        if (!(referenceSignificantWaveHeightMeters > 0.5)) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: expected windy ocean H_s > 0.5 m for anti-double-count "
                         "check (got %.4f m)\n",
                         referenceSignificantWaveHeightMeters);
            return false;
        }

        // Case A: Real stepped SWE ocean patch shifted to -0.8 m low tide so signed peakWaveHeightMeters = 0.0 while
        // real Flather open-boundary ocean swells are active across the interior.
        surfaceFlowPatch::LocalSurfaceFlowPatch lowTidePatch{};
        lowTidePatch.enableAstronomicalForcing = false;
        lowTidePatch.enableOpenBoundaryOceanWaves = true;
        surfaceFlowPatch::initializeLocalSurfaceFlowPatch(lowTidePatch, windySnapshot, oceanDirection, baseClock);
        const std::uint32_t lowTideSide = lowTidePatch.gridSideCells;
        const auto lowTideLedger = surfaceFlowPatch::stepLocalSurfaceFlowPatch(lowTidePatch, baseClock, 8.0);
        if (!lowTideLedger || lowTideLedger->relativeVolumeConservationError > 1.0e-10 || !lowTidePatch.snapshot ||
            !lowTidePatch.snapshot->carriesObstacleAwareWaves) {
            std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: low-tide SWE step failed (error=%.3e)\n",
                         lowTideLedger ? lowTideLedger->relativeVolumeConservationError : -1.0);
            return false;
        }
        auto lowTideSnapshot = std::make_shared<surfaceExplorer::LocalSurfaceFlowSnapshot>(*lowTidePatch.snapshot);
        constexpr double lowTideOffsetMeters = -0.8;
        for (double& elevationMeters : lowTideSnapshot->surfaceElevationMeters) {
            elevationMeters += lowTideOffsetMeters;
        }
        lowTideSnapshot->minimumElevationMeters += lowTideOffsetMeters;
        lowTideSnapshot->maximumElevationMeters += lowTideOffsetMeters;
        // Signed elevation - baseElevation <= 0 across -0.8 m low tide drives peakWaveHeightMeters to 0.0.
        lowTideSnapshot->peakWaveHeightMeters = 0.0;
        const auto lowTideRelief = surfaceExplorer::attachLocalSurfaceFlowSnapshot(windyRelief, lowTideSnapshot);

        double minimumLowTideCompositeMeters = 1.0e9;
        double maximumLowTideCompositeMeters = -1.0e9;
        for (std::uint32_t column = 16U; column < lowTideSide - 16U; ++column) {
            const std::size_t cellIndex = static_cast<std::size_t>(lowTideSide / 2U) * lowTideSide + column;
            std::uint32_t sampleHint = surfaceExplorer::invalidDelaunayTriangleHint;
            double compositeElevationMeters = 0.0;
            static_cast<void>(surfaceExplorer::sampleSurfaceReliefWithHint(
                *lowTideRelief, lowTidePatch.cellDirectionsUnit[cellIndex], sampleHint, &compositeElevationMeters));
            minimumLowTideCompositeMeters = std::min(minimumLowTideCompositeMeters, compositeElevationMeters);
            maximumLowTideCompositeMeters = std::max(maximumLowTideCompositeMeters, compositeElevationMeters);
        }
        const double lowTideCompositeWaveHeightMeters = maximumLowTideCompositeMeters - minimumLowTideCompositeMeters;

        // Case B: Coupled 3x3 transit snapshot with an active SWE swell arriving across tiles.
        surfaceFlowPatch::PersistentSurfaceFlowStore transitStore{};
        transitStore.enableAstronomicalForcing = false;
        auto transitSelectedTile = surfaceFlowPatch::selectOrAcquirePersistentSurfaceFlowTile(
            transitStore, windySnapshot, oceanDirection, 0.0, true);
        if (!transitSelectedTile || *transitSelectedTile == nullptr) {
            std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: failed to acquire 3x3 transit ocean store\n");
            return false;
        }
        for (auto& [tileKey, entry] : transitStore.tiles) {
            static_cast<void>(tileKey);
            entry.patch.enableAstronomicalForcing = false;
            entry.patch.enableOpenBoundaryOceanWaves = true;
        }
        const auto transitLedger = surfaceFlowPatch::stepActivePersistentSurfaceFlowTile(transitStore, baseClock, 6.0);
        const auto& transitSnapshot = (*transitSelectedTile)->snapshot;
        if (!transitLedger || transitLedger->relativeVolumeConservationError > 1.0e-10 || !transitSnapshot ||
            !transitSnapshot->carriesObstacleAwareWaves) {
            std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: 3x3 transit ocean step failed\n");
            return false;
        }
        const auto transitRelief = surfaceExplorer::attachLocalSurfaceFlowSnapshot(windyRelief, transitSnapshot);
        double minimumTransitCompositeMeters = 1.0e9;
        double maximumTransitCompositeMeters = -1.0e9;
        const double transitStepMeters = transitSnapshot->cellSpacingMeters;
        const double transitHalfExtentMeters = transitSnapshot->halfExtentMeters;
        const double transitRadiusMeters = transitSnapshot->planetRadiusMeters;
        for (std::uint32_t column = 16U; column + 16U < transitSnapshot->gridSideCells; column += 2U) {
            const double eastMeters = (static_cast<double>(column) + 0.5) * transitStepMeters - transitHalfExtentMeters;
            const glm::dvec3 probeDirection =
                glm::normalize(transitSnapshot->centerDirectionUnit +
                               transitSnapshot->eastAxisUnit * (eastMeters / transitRadiusMeters));
            std::uint32_t sampleHint = surfaceExplorer::invalidDelaunayTriangleHint;
            double compositeElevationMeters = 0.0;
            static_cast<void>(surfaceExplorer::sampleSurfaceReliefWithHint(*transitRelief, probeDirection, sampleHint,
                                                                           &compositeElevationMeters));
            minimumTransitCompositeMeters = std::min(minimumTransitCompositeMeters, compositeElevationMeters);
            maximumTransitCompositeMeters = std::max(maximumTransitCompositeMeters, compositeElevationMeters);
        }
        const double transitCompositeWaveHeightMeters = maximumTransitCompositeMeters - minimumTransitCompositeMeters;
        const double maximumAllowedCompositeWaveHeightMeters = 1.15 * referenceSignificantWaveHeightMeters;
        if (!(lowTideCompositeWaveHeightMeters > 0.10) || !(transitCompositeWaveHeightMeters > 0.10) ||
            !(lowTideCompositeWaveHeightMeters <= maximumAllowedCompositeWaveHeightMeters) ||
            !(transitCompositeWaveHeightMeters <= maximumAllowedCompositeWaveHeightMeters)) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: SWE + analytic wave double-counting detected "
                         "(H_s=%.4f m limit=%.4f m lowTideHeight=%.4f m transitHeight=%.4f m)\n",
                         referenceSignificantWaveHeightMeters, maximumAllowedCompositeWaveHeightMeters,
                         lowTideCompositeWaveHeightMeters, transitCompositeWaveHeightMeters);
            return false;
        }
    }

    if (!verifyPureShallowWaterOceanPhysicsContracts(windySnapshot, oceanDirection, baseClock)) {
        return false;
    }

    return true;
}

bool checkSurfaceProcessReliefAndGeologicalOptics(const planetRun::Snapshot& baseSnapshot) {
    // 1. Cold wet polar/alpine flat snowpack vs steep cliff snow shedding vs cold dry waterless planet (zero snow).
    {
        surfaceExplorer::GeologicalSurfaceOpticsQuery coldWetFlat{};
        coldWetFlat.surfaceDirectionUnit = glm::normalize(glm::dvec3{0.2, 0.95, 0.24});
        coldWetFlat.planetSeed = 42U;
        coldWetFlat.surfaceTemperatureKelvin = 251.0;
        coldWetFlat.hasAtmosphere = true;
        coldWetFlat.hasSurfaceHydrosphere = true;
        coldWetFlat.environmentalLapseRateKelvinPerMeter = 0.0061;
        coldWetFlat.localSlopeMagnitudeOverride = 0.05;
        coldWetFlat.process.felsicSilicateFraction = 0.65f;
        coldWetFlat.process.grossPrecipitationMetersPerSecond = 2.0e-8f;
        coldWetFlat.process.budykoAridityIndex = 0.6f;
        coldWetFlat.process.equilibriumSnowIceFraction = 0.92f;
        coldWetFlat.process.equilibriumGlacierFraction = 0.20f;

        const auto flatSnow = surfaceExplorer::evaluateGeologicalSurfaceOptics(coldWetFlat);
        auto coldWetCliff = coldWetFlat;
        coldWetCliff.localSlopeMagnitudeOverride = 1.6;
        const auto cliffRock = surfaceExplorer::evaluateGeologicalSurfaceOptics(coldWetCliff);

        auto coldDryPlanet = coldWetFlat;
        coldDryPlanet.hasSurfaceHydrosphere = false;
        coldDryPlanet.process.grossPrecipitationMetersPerSecond = 0.0f;
        coldDryPlanet.process.equilibriumSnowIceFraction = 0.0f;
        coldDryPlanet.process.equilibriumGlacierFraction = 0.0f;
        const auto dryColdRock = surfaceExplorer::evaluateGeologicalSurfaceOptics(coldDryPlanet);

        if (!flatSnow.applied || !(flatSnow.matteAlbedoRgb.b > 0.65f) ||
            !(flatSnow.opticalProperties.snowIceCover > 0.7f) || !cliffRock.applied ||
            !(cliffRock.opticalProperties.snowIceCover < 0.1f) ||
            !(cliffRock.opticalProperties.exposedBedrockStrata > 0.6f) || !dryColdRock.applied ||
            dryColdRock.opticalProperties.snowIceCover != 0.0f) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: cryosphere/cliff/dry-cold optics failed "
                         "(flatB=%.3f flatSnow=%.3f cliffSnow=%.3f cliffStrata=%.3f drySnow=%.3f)\n",
                         flatSnow.matteAlbedoRgb.b, flatSnow.opticalProperties.snowIceCover,
                         cliffRock.opticalProperties.snowIceCover, cliffRock.opticalProperties.exposedBedrockStrata,
                         dryColdRock.opticalProperties.snowIceCover);
            return false;
        }
    }

    // 2. Basalt-dominated (62% basalt -> felsic=0.38) dark volcanic rock vs bright felsic granite/sand.
    {
        surfaceExplorer::GeologicalSurfaceOpticsQuery basaltQuery{};
        basaltQuery.surfaceDirectionUnit = glm::normalize(glm::dvec3{0.8, 0.3, 0.5});
        basaltQuery.planetSeed = 42U;
        basaltQuery.surfaceTemperatureKelvin = 290.0;
        basaltQuery.hasAtmosphere = true;
        basaltQuery.hasSurfaceHydrosphere = true;
        basaltQuery.localSlopeMagnitudeOverride = 0.08;
        basaltQuery.process.felsicSilicateFraction = 0.38f;
        basaltQuery.process.grossPrecipitationMetersPerSecond = 1.2e-8f;
        basaltQuery.process.budykoAridityIndex = 1.6f;

        auto felsicQuery = basaltQuery;
        felsicQuery.process.felsicSilicateFraction = 0.92f;
        felsicQuery.process.budykoAridityIndex = 2.8f;

        const auto basaltSample = surfaceExplorer::evaluateGeologicalSurfaceOptics(basaltQuery);
        const auto felsicSample = surfaceExplorer::evaluateGeologicalSurfaceOptics(felsicQuery);
        if (!basaltSample.applied || !felsicSample.applied || !(basaltSample.matteAlbedoRgb.r < 0.18f) ||
            !(felsicSample.matteAlbedoRgb.r > 0.25f) ||
            !(felsicSample.matteAlbedoRgb.r > basaltSample.matteAlbedoRgb.r + 0.08f)) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: basalt vs felsic contrast failed "
                         "(basaltR=%.3f felsicR=%.3f)\n",
                         basaltSample.matteAlbedoRgb.r, felsicSample.matteAlbedoRgb.r);
            return false;
        }
    }

    // 3. Arid evaporite playa, humid high-runoff damp loam, mafic vs felsic sandy beaches, and hot magma guard.
    {
        surfaceExplorer::GeologicalSurfaceOpticsQuery evaporiteQuery{};
        evaporiteQuery.surfaceDirectionUnit = glm::normalize(glm::dvec3{-0.5, 0.6, 0.6});
        evaporiteQuery.planetSeed = 42U;
        evaporiteQuery.surfaceTemperatureKelvin = 302.0;
        evaporiteQuery.hasAtmosphere = true;
        evaporiteQuery.hasSurfaceHydrosphere = true;
        evaporiteQuery.localSlopeMagnitudeOverride = 0.01;
        evaporiteQuery.process.felsicSilicateFraction = 0.70f;
        evaporiteQuery.process.grossPrecipitationMetersPerSecond = 2.0e-9f;
        evaporiteQuery.process.budykoAridityIndex = 6.0f;
        evaporiteQuery.process.closedBasinEvaporiteIndex = 0.92f;
        evaporiteQuery.process.evaporiteThicknessMeters = 8.0f;
        const auto evaporite = surfaceExplorer::evaluateGeologicalSurfaceOptics(evaporiteQuery);

        auto unevolvedClosedBasinQuery = evaporiteQuery;
        unevolvedClosedBasinQuery.process.evaporiteThicknessMeters = 0.0f;
        const auto unevolvedClosedBasin = surfaceExplorer::evaluateGeologicalSurfaceOptics(unevolvedClosedBasinQuery);
        if (!(evaporite.matteAlbedoRgb.r > unevolvedClosedBasin.matteAlbedoRgb.r + 0.15f)) {
            std::fprintf(
                stderr,
                "[FAIL] UnifiedSurfaceReliefTests: evaporite optics must require evolved evaporiteThicknessMeters "
                "(evolvedR=%.3f unevolvedR=%.3f)\n",
                evaporite.matteAlbedoRgb.r, unevolvedClosedBasin.matteAlbedoRgb.r);
            return false;
        }

        surfaceExplorer::GeologicalSurfaceOpticsQuery humidQuery{};
        humidQuery.surfaceDirectionUnit = evaporiteQuery.surfaceDirectionUnit;
        humidQuery.planetSeed = 42U;
        humidQuery.surfaceTemperatureKelvin = 292.0;
        humidQuery.hasAtmosphere = true;
        humidQuery.hasSurfaceHydrosphere = true;
        humidQuery.localSlopeMagnitudeOverride = 0.02;
        humidQuery.process.felsicSilicateFraction = 0.80f;
        humidQuery.process.grossPrecipitationMetersPerSecond = 3.5e-8f;
        humidQuery.process.budykoAridityIndex = 0.45f;
        humidQuery.process.runoffDischargeCubicMetersPerSecond = 4000.0f;
        const auto humidLoam = surfaceExplorer::evaluateGeologicalSurfaceOptics(humidQuery);

        surfaceExplorer::GeologicalSurfaceOpticsQuery beachBase{};
        beachBase.surfaceDirectionUnit = glm::normalize(glm::dvec3{0.4, -0.5, 0.75});
        beachBase.planetSeed = 42U;
        beachBase.surfaceTemperatureKelvin = 290.0;
        beachBase.hasAtmosphere = true;
        beachBase.hasSurfaceHydrosphere = true;
        beachBase.hasNearbyWetBasin = true;
        beachBase.isSubmerged = false;
        beachBase.heightAboveWaterlineMeters = 1.5;
        beachBase.wetDomainWeight = 1.0;
        beachBase.localSlopeMagnitudeOverride = 0.03;
        beachBase.process.grossPrecipitationMetersPerSecond = 1.5e-8f;
        beachBase.process.budykoAridityIndex = 1.1f;

        auto felsicBeachQuery = beachBase;
        felsicBeachQuery.process.felsicSilicateFraction = 0.95f;
        auto maficBeachQuery = beachBase;
        maficBeachQuery.process.felsicSilicateFraction = 0.02f;
        const auto felsicBeach = surfaceExplorer::evaluateGeologicalSurfaceOptics(felsicBeachQuery);
        const auto maficBeach = surfaceExplorer::evaluateGeologicalSurfaceOptics(maficBeachQuery);

        auto hotMagmaQuery = humidQuery;
        hotMagmaQuery.surfaceTemperatureKelvin = 1800.0;
        hotMagmaQuery.liquidMassFraction = 0.85;
        const auto hotMagma = surfaceExplorer::evaluateGeologicalSurfaceOptics(hotMagmaQuery);

        const float minimumEvaporiteChannel =
            std::min({evaporite.matteAlbedoRgb.r, evaporite.matteAlbedoRgb.g, evaporite.matteAlbedoRgb.b});
        if (!evaporite.applied || !(minimumEvaporiteChannel > 0.55f) || !humidLoam.applied ||
            !(humidLoam.opticalProperties.wetness > 0.1f) || !felsicBeach.applied || !maficBeach.applied ||
            !(felsicBeach.matteAlbedoRgb.r > maficBeach.matteAlbedoRgb.r + 0.22f) ||
            !(felsicBeach.matteAlbedoRgb.r > felsicBeach.matteAlbedoRgb.b + 0.10f) || hotMagma.applied ||
            hotMagma.opticalProperties.snowIceCover != 0.0f || hotMagma.opticalProperties.wetness != 0.0f) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: evaporite/humid/beach/magma optics failed "
                         "(evapMin=%.3f humidWet=%.3f felsicBeachR=%.3f maficBeachR=%.3f hotApplied=%d)\n",
                         minimumEvaporiteChannel, humidLoam.opticalProperties.wetness, felsicBeach.matteAlbedoRgb.r,
                         maficBeach.matteAlbedoRgb.r, hotMagma.applied ? 1 : 0);
            return false;
        }
    }

    // 4. End-to-end Slice T1C wiring on a cooled planetary snapshot: processFields populated, lapse rate > 0 with
    //    atmosphere and == 0 in vacuum, and exact parity with UnifiedAuthoritativeElevationSampler.
    if (baseSnapshot.sample && baseSnapshot.sample->columns) {
        auto cooledColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*baseSnapshot.sample->columns);
        cooledColumns->revision += 211U;
        cooledColumns->parameters.enableAtmosphere = true;
        cooledColumns->atmosphere.surfacePressurePascals = 101'325.0;
        cooledColumns->atmosphere.atmosphericNitrogenMassKilograms = 4.0e18;
        cooledColumns->atmosphere.meanMolarMassKilogramsPerMole = 0.028;
        cooledColumns->atmosphere.infraredOpticalDepth = 1.0;
        const auto& grid = *cooledColumns->grid;
        for (std::uint32_t cellIndex = 0U; cellIndex < cooledColumns->columnCount(); ++cellIndex) {
            const double latitudeSine = grid.cellDirections[cellIndex].coordinateY;
            const bool oceanCell = grid.cellDirections[cellIndex].coordinateX < 0.0;
            cooledColumns->elevationMeters[cellIndex] = oceanCell ? -1500.0 : (300.0 + 1800.0 * std::abs(latitudeSine));
            cooledColumns->surfaceTemperatureKelvin[cellIndex] = 294.0 - 45.0 * latitudeSine * latitudeSine;
            cooledColumns->crustTemperatureKelvin[cellIndex] = cooledColumns->surfaceTemperatureKelvin[cellIndex];
            cooledColumns->surfaceLiquidFraction[cellIndex] = 0.0;
            cooledColumns->waterMassKilograms[cellIndex] =
                oceanCell ? (1500.0 * grid.cellAreasSquareMeters[cellIndex] *
                             simulation::planetColumns::referenceWaterDensityKilogramsPerCubicMeter)
                          : 0.0;
            cooledColumns->felsicMassKilograms[cellIndex] =
                oceanCell ? 0.0 : (2.0 * cooledColumns->basaltMassKilograms[cellIndex]);
        }
        auto cooledSample = std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
        cooledSample->columns = cooledColumns;
        planetRun::Snapshot cooledSnapshot = baseSnapshot;
        cooledSnapshot.sample = cooledSample;

        const auto cooledRelief = surfaceExplorer::prepareSurfaceRelief(cooledSnapshot);
        const auto unifiedSampler = surfaceExplorer::UnifiedAuthoritativeElevationSampler::create(cooledSnapshot);
        if (!cooledRelief || !cooledRelief->planetaryCells || !cooledRelief->planetaryCells->processFields.valid ||
            !cooledRelief->planetaryCells->processFields.hasAtmosphere ||
            !cooledRelief->planetaryCells->processFields.hasSurfaceHydrosphere ||
            !(cooledRelief->planetaryCells->processFields.environmentalLapseRateKelvinPerMeter > 0.004) ||
            !(cooledRelief->planetaryCells->processFields.environmentalLapseRateKelvinPerMeter < 0.010)) {
            std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: Slice T1C processFields wiring invalid\n");
            return false;
        }
        const glm::dvec3 polarLandDirection = glm::normalize(glm::dvec3{0.25, 0.96, 0.12});
        std::uint32_t hintRelief = surfaceExplorer::invalidDelaunayTriangleHint;
        std::uint32_t hintUnified = surfaceExplorer::invalidDelaunayTriangleHint;
        const auto reliefSample = surfaceExplorer::samplePlanetarySurfaceWithHint(*cooledRelief->planetaryCells,
                                                                                  polarLandDirection, hintRelief);
        glm::vec3 unifiedAlbedo{0.0f};
        static_cast<void>(
            unifiedSampler.sampleElevationMeters(polarLandDirection, hintUnified, nullptr, &unifiedAlbedo));
        if (glm::length(reliefSample.matteAlbedoRgb - unifiedAlbedo) > 1.0e-5f ||
            !(reliefSample.opticalProperties.snowIceCover > 0.5f)) {
            std::fprintf(
                stderr, "[FAIL] UnifiedSurfaceReliefTests: Slice T1C polar snow parity failed (diff=%.6f snow=%.3f)\n",
                glm::length(reliefSample.matteAlbedoRgb - unifiedAlbedo), reliefSample.opticalProperties.snowIceCover);
            return false;
        }

        // Vacuum world must strictly zero environmentalLapseRateKelvinPerMeter and snowIceCover.
        auto vacuumColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*cooledColumns);
        vacuumColumns->revision += 1U;
        vacuumColumns->parameters.enableAtmosphere = false;
        vacuumColumns->atmosphere.surfacePressurePascals = 0.0;
        std::fill(vacuumColumns->waterMassKilograms.begin(), vacuumColumns->waterMassKilograms.end(), 0.0);
        auto vacuumSample = std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
        vacuumSample->columns = vacuumColumns;
        planetRun::Snapshot vacuumSnapshot = baseSnapshot;
        vacuumSnapshot.sample = vacuumSample;
        const auto vacuumRelief = surfaceExplorer::prepareSurfaceRelief(vacuumSnapshot);
        std::uint32_t hintVacuum = surfaceExplorer::invalidDelaunayTriangleHint;
        const auto vacuumPoint = surfaceExplorer::samplePlanetarySurfaceWithHint(*vacuumRelief->planetaryCells,
                                                                                 polarLandDirection, hintVacuum);
        if (!vacuumRelief || !vacuumRelief->planetaryCells ||
            vacuumRelief->planetaryCells->processFields.hasAtmosphere ||
            vacuumRelief->planetaryCells->processFields.hasSurfaceHydrosphere ||
            vacuumRelief->planetaryCells->processFields.environmentalLapseRateKelvinPerMeter != 0.0 ||
            vacuumPoint.opticalProperties.snowIceCover != 0.0f) {
            std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: vacuum lapse/snow zero guard failed\n");
            return false;
        }

        // SingleDelaunayTriangleRegion process-field fast path must match general Delaunay path bit-identically.
        const auto triangleExplorer = surfaceExplorer::placeSurfaceExplorer(polarLandDirection);
        simulation::crustalImpacts::RegionalImpactCraterSet regionCraters{};
        surfaceExplorer::SingleDelaunayTriangleRegion singleTriangle{};
        std::uint32_t hintRegion = surfaceExplorer::invalidDelaunayTriangleHint;
        surfaceExplorer::prepareChartRegionImpactCraters(
            *cooledRelief->planetaryCells, triangleExplorer, cooledRelief->planetaryCells->referenceRadiusMeters,
            glm::dvec2{-16.0, -16.0}, glm::dvec2{16.0, 16.0}, regionCraters, &hintRegion, &singleTriangle);
        if (!singleTriangle.valid || !singleTriangle.hasProcessSamples) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: SingleDelaunayTriangleRegion process cache invalid\n");
            return false;
        }
        std::uint32_t hintFast = singleTriangle.triangleIndex;
        const auto fastSample =
            surfaceExplorer::samplePlanetarySurfaceWithHint(*cooledRelief->planetaryCells, polarLandDirection, hintFast,
                                                            nullptr, nullptr, nullptr, false, &singleTriangle);
        if (fastSample.matteAlbedoRgb != reliefSample.matteAlbedoRgb ||
            !surfaceExplorer::surfaceOpticalPropertiesEqual(fastSample.opticalProperties,
                                                            reliefSample.opticalProperties)) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: SingleDelaunayTriangleRegion process parity drift\n");
            return false;
        }

        // Fix 4 [T2 P2-2] (a): Exact single-blend parity at T = 860 K (blendWeight = 0.5) between orbital
        // cellMatteAlbedoRgb and 3D samplePlanetarySurfaceWithHint (zero double-blending).
        auto transitionColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*cooledColumns);
        transitionColumns->revision += 1U;
        for (std::uint32_t cellIndex = 0U; cellIndex < transitionColumns->columnCount(); ++cellIndex) {
            transitionColumns->surfaceTemperatureKelvin[cellIndex] = 860.0;
            transitionColumns->crustTemperatureKelvin[cellIndex] = 860.0;
            transitionColumns->surfaceLiquidFraction[cellIndex] = 0.0;
            transitionColumns->waterMassKilograms[cellIndex] = 0.0;
            transitionColumns->felsicMassKilograms[cellIndex] = 4.0 * transitionColumns->basaltMassKilograms[cellIndex];
        }
        auto transitionSample =
            std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
        transitionSample->columns = transitionColumns;
        planetRun::Snapshot transitionSnapshot = baseSnapshot;
        transitionSnapshot.sample = transitionSample;
        const auto transitionRelief = surfaceExplorer::prepareSurfaceRelief(transitionSnapshot);
        const auto transitionExtracted = surfaceExplorer::acquireAuthoritativeCrustalReliefData(transitionSnapshot);
        if (!transitionRelief || !transitionRelief->planetaryCells || !transitionExtracted) {
            std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: transition 860 K relief preparation failed\n");
            return false;
        }
        const auto& transitionVertexDirection = transitionColumns->grid->cellDirections[0U];
        const glm::dvec3 vertexDirectionGlm{transitionVertexDirection.coordinateX,
                                            transitionVertexDirection.coordinateY,
                                            transitionVertexDirection.coordinateZ};
        std::uint32_t transitionHint = surfaceExplorer::invalidDelaunayTriangleHint;
        const auto transitionPointSample = surfaceExplorer::samplePlanetarySurfaceWithHint(
            *transitionRelief->planetaryCells, vertexDirectionGlm, transitionHint, nullptr, nullptr, nullptr, false,
            nullptr, transitionRelief->planetaryCells->characteristicCellSpacingMeters);
        const glm::vec3 orbitalTransitionAlbedo = transitionExtracted->relief.cellMatteAlbedoRgb[0U];
        if (glm::length(transitionPointSample.matteAlbedoRgb - orbitalTransitionAlbedo) > 1.0e-5f) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: 860 K single-blend parity mismatch "
                         "(orbital=(%.4f,%.4f,%.4f) sampled=(%.4f,%.4f,%.4f) diff=%.6f)\n",
                         orbitalTransitionAlbedo.r, orbitalTransitionAlbedo.g, orbitalTransitionAlbedo.b,
                         transitionPointSample.matteAlbedoRgb.r, transitionPointSample.matteAlbedoRgb.g,
                         transitionPointSample.matteAlbedoRgb.b,
                         glm::length(transitionPointSample.matteAlbedoRgb - orbitalTransitionAlbedo));
            return false;
        }

        // Fix 4 [T2 P2-2] (b): Zero snow-albedo halo bleed at T = 950 K on a triangle spanning a 250 K snowy vertex
        // and a 1400 K basalt vertex.
        auto hotColdBoundaryColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*cooledColumns);
        hotColdBoundaryColumns->revision += 1U;
        const auto& boundaryGrid = *hotColdBoundaryColumns->grid;
        std::uint32_t coldVertexIndex = 0U;
        std::uint32_t hotVertexIndex = 0U;
        bool foundBoundaryEdge = false;
        for (std::uint32_t cellIndex = 0U; cellIndex < hotColdBoundaryColumns->columnCount() && !foundBoundaryEdge;
             ++cellIndex) {
            if (hotColdBoundaryColumns->waterMassKilograms[cellIndex] > 0.0 ||
                boundaryGrid.cellDirections[cellIndex].coordinateY < 0.70) {
                continue;
            }
            const std::uint8_t neighborCount = boundaryGrid.cellPolygonVertexCounts[cellIndex];
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t neighbor = boundaryGrid.cellNeighborIndices[cellIndex][slot];
                if (neighbor < hotColdBoundaryColumns->columnCount() &&
                    hotColdBoundaryColumns->waterMassKilograms[neighbor] == 0.0) {
                    coldVertexIndex = cellIndex;
                    hotVertexIndex = neighbor;
                    foundBoundaryEdge = true;
                    break;
                }
            }
        }
        if (!foundBoundaryEdge) {
            std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: failed to locate polar land edge for halo test\n");
            return false;
        }
        hotColdBoundaryColumns->surfaceTemperatureKelvin[coldVertexIndex] = 250.0;
        hotColdBoundaryColumns->crustTemperatureKelvin[coldVertexIndex] = 250.0;
        hotColdBoundaryColumns->surfaceLiquidFraction[coldVertexIndex] = 0.0;
        hotColdBoundaryColumns->felsicMassKilograms[coldVertexIndex] = 0.0;
        hotColdBoundaryColumns->surfaceIronMassKilograms[coldVertexIndex] = 0.0;
        hotColdBoundaryColumns->surfaceTemperatureKelvin[hotVertexIndex] = 1400.0;
        hotColdBoundaryColumns->crustTemperatureKelvin[hotVertexIndex] = 1400.0;
        hotColdBoundaryColumns->surfaceLiquidFraction[hotVertexIndex] = 0.0;
        hotColdBoundaryColumns->felsicMassKilograms[hotVertexIndex] = 0.0;
        hotColdBoundaryColumns->surfaceIronMassKilograms[hotVertexIndex] = 0.0;
        for (std::uint8_t slot = 0U; slot < boundaryGrid.cellPolygonVertexCounts[hotVertexIndex]; ++slot) {
            const std::uint32_t neighbor = boundaryGrid.cellNeighborIndices[hotVertexIndex][slot];
            if (neighbor < hotColdBoundaryColumns->columnCount() && neighbor != coldVertexIndex &&
                hotColdBoundaryColumns->waterMassKilograms[neighbor] == 0.0) {
                hotColdBoundaryColumns->surfaceTemperatureKelvin[neighbor] = 1400.0;
                hotColdBoundaryColumns->crustTemperatureKelvin[neighbor] = 1400.0;
                hotColdBoundaryColumns->surfaceLiquidFraction[neighbor] = 0.0;
                hotColdBoundaryColumns->felsicMassKilograms[neighbor] = 0.0;
                hotColdBoundaryColumns->surfaceIronMassKilograms[neighbor] = 0.0;
            }
        }
        auto hotColdSample =
            std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
        hotColdSample->columns = hotColdBoundaryColumns;
        planetRun::Snapshot hotColdSnapshot = baseSnapshot;
        hotColdSnapshot.sample = hotColdSample;
        const auto hotColdRelief = surfaceExplorer::prepareSurfaceRelief(hotColdSnapshot);
        const auto hotColdExtracted = surfaceExplorer::acquireAuthoritativeCrustalReliefData(hotColdSnapshot);
        if (!hotColdRelief || !hotColdRelief->planetaryCells || !hotColdExtracted) {
            std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: hot-cold halo relief preparation failed\n");
            return false;
        }
        // Interpolate along the edge from cold (250 K) to hot (1400 K) at fraction t = (950 - 250) / (1400 - 250) so
        // interpolated skin temperature is ~950 K (> 900 K hot guard) despite coldVertexIndex carrying bright snow.
        const double hotWeight = (950.0 - 250.0) / (1400.0 - 250.0);
        const auto& coldDirection = boundaryGrid.cellDirections[coldVertexIndex];
        const auto& hotDirection = boundaryGrid.cellDirections[hotVertexIndex];
        const glm::dvec3 boundaryProbeDirection = glm::normalize(
            (1.0 - hotWeight) *
                glm::dvec3{coldDirection.coordinateX, coldDirection.coordinateY, coldDirection.coordinateZ} +
            hotWeight * glm::dvec3{hotDirection.coordinateX, hotDirection.coordinateY, hotDirection.coordinateZ});
        std::uint32_t boundaryHint = surfaceExplorer::invalidDelaunayTriangleHint;
        const auto boundaryPoint = surfaceExplorer::samplePlanetarySurfaceWithHint(
            *hotColdRelief->planetaryCells, boundaryProbeDirection, boundaryHint);
        auto hotControlColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*hotColdBoundaryColumns);
        hotControlColumns->revision += 1U;
        hotControlColumns->surfaceTemperatureKelvin[coldVertexIndex] = 950.0;
        hotControlColumns->crustTemperatureKelvin[coldVertexIndex] = 950.0;
        auto hotControlSample =
            std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
        hotControlSample->columns = hotControlColumns;
        planetRun::Snapshot hotControlSnapshot = baseSnapshot;
        hotControlSnapshot.sample = hotControlSample;
        const auto hotControlRelief = surfaceExplorer::prepareSurfaceRelief(hotControlSnapshot);
        if (!hotControlRelief || !hotControlRelief->planetaryCells) {
            std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: hot-control relief preparation failed\n");
            return false;
        }
        std::uint32_t controlHint = surfaceExplorer::invalidDelaunayTriangleHint;
        const auto controlPoint = surfaceExplorer::samplePlanetarySurfaceWithHint(*hotControlRelief->planetaryCells,
                                                                                  boundaryProbeDirection, controlHint);
        if (!(hotColdExtracted->relief.cellMatteAlbedoRgb[coldVertexIndex].b > 0.65f) ||
            !(boundaryPoint.surfaceTemperatureKelvin > 910.0f && boundaryPoint.surfaceTemperatureKelvin < 1050.0f) ||
            glm::length(boundaryPoint.matteAlbedoRgb - controlPoint.matteAlbedoRgb) > 1.0e-5f ||
            boundaryPoint.matteAlbedoRgb.b > 0.10f || boundaryPoint.opticalProperties.snowIceCover != 0.0f) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: 950 K snow-albedo halo bleed check failed "
                         "(coldB=%.3f probeT=%.1f K probeAlbedo=(%.3f,%.3f,%.3f) control=(%.3f,%.3f,%.3f) snow=%.3f)\n",
                         hotColdExtracted->relief.cellMatteAlbedoRgb[coldVertexIndex].b,
                         boundaryPoint.surfaceTemperatureKelvin, boundaryPoint.matteAlbedoRgb.r,
                         boundaryPoint.matteAlbedoRgb.g, boundaryPoint.matteAlbedoRgb.b, controlPoint.matteAlbedoRgb.r,
                         controlPoint.matteAlbedoRgb.g, controlPoint.matteAlbedoRgb.b,
                         boundaryPoint.opticalProperties.snowIceCover);
            return false;
        }

        // Fix 4 (c) [T2 Advisory 3]: Direct altitude lapse-rate snowline cooling when localElevationMeters >
        // macroBaseElevationMeters.
        surfaceExplorer::GeologicalSurfaceOpticsQuery lapseBaseQuery{};
        lapseBaseQuery.surfaceDirectionUnit = glm::normalize(glm::dvec3{0.35, 0.72, 0.60});
        lapseBaseQuery.planetSeed = 42U;
        lapseBaseQuery.macroBaseElevationMeters = 1000.0;
        lapseBaseQuery.localElevationMeters = 1000.0;
        lapseBaseQuery.surfaceTemperatureKelvin = 276.5;
        lapseBaseQuery.hasAtmosphere = true;
        lapseBaseQuery.hasSurfaceHydrosphere = true;
        lapseBaseQuery.environmentalLapseRateKelvinPerMeter = 0.0065;
        lapseBaseQuery.localSlopeMagnitudeOverride = 0.08;
        lapseBaseQuery.process.felsicSilicateFraction = 0.75f;
        lapseBaseQuery.process.grossPrecipitationMetersPerSecond = 2.0e-8f;
        lapseBaseQuery.process.budykoAridityIndex = 0.8f;
        lapseBaseQuery.process.equilibriumSnowIceFraction = 0.0f;
        auto lapseSummitQuery = lapseBaseQuery;
        lapseSummitQuery.localElevationMeters = 2800.0;
        const auto lapseValley = surfaceExplorer::evaluateGeologicalSurfaceOptics(lapseBaseQuery);
        const auto lapseSummit = surfaceExplorer::evaluateGeologicalSurfaceOptics(lapseSummitQuery);
        if (!lapseValley.applied || !lapseSummit.applied || !(lapseValley.opticalProperties.snowIceCover < 0.05f) ||
            !(lapseSummit.opticalProperties.snowIceCover > 0.70f)) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: altitude lapse-rate snowline cooling failed "
                         "(valleySnow=%.3f summitSnow=%.3f)\n",
                         lapseValley.opticalProperties.snowIceCover, lapseSummit.opticalProperties.snowIceCover);
            return false;
        }

        // Verify applyGeologicalSurfaceOpticsOverlay honors an explicit caller-supplied finite macroBaseElevationMeters
        // without silently shadowing it with processFields.referenceBaseElevationMeters.
        {
            surfaceExplorer::SurfaceProcessReliefFields syntheticProcessFields{};
            syntheticProcessFields.valid = true;
            syntheticProcessFields.hasAtmosphere = true;
            syntheticProcessFields.hasSurfaceHydrosphere = true;
            syntheticProcessFields.environmentalLapseRateKelvinPerMeter = 0.0065;
            syntheticProcessFields.referenceBaseElevationMeters = 0.0;
            syntheticProcessFields.deformation.signedConvergencePerSecond.assign(3U, 0.0f);
            syntheticProcessFields.deformation.topographicGradientEast.assign(3U, 0.0f);
            syntheticProcessFields.deformation.topographicGradientNorth.assign(3U, 0.0f);
            syntheticProcessFields.deformation.felsicSilicateFraction.assign(3U, 0.75f);
            syntheticProcessFields.drainage.grossPrecipitationMetersPerSecond.assign(3U, 2.0e-8f);
            syntheticProcessFields.drainage.budykoAridityIndex.assign(3U, 0.8f);
            syntheticProcessFields.drainage.equilibriumSnowIceFraction.assign(3U, 0.0f);
            const std::array<float, 3U> zeroDamages{0.0f, 0.0f, 0.0f};
            const std::array<float, 3U> zeroLiquids{0.0f, 0.0f, 0.0f};
            const std::array<std::uint32_t, 3U> triangleVertices{0U, 1U, 2U};
            const std::array<double, 3U> equalWeights{1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0};
            glm::vec3 explicitBaseAlbedo{0.18f, 0.16f, 0.14f};
            surfaceExplorer::SurfaceOpticalProperties explicitBaseOptics{};
            surfaceExplorer::applyGeologicalSurfaceOpticsOverlay(
                syntheticProcessFields, zeroDamages, zeroLiquids, nullptr, false, triangleVertices, equalWeights,
                lapseBaseQuery.surfaceDirectionUnit, 6'371'000.0, 42U, 2'800.0, 2'800.0, 276.5, 0.25,
                explicitBaseAlbedo, &explicitBaseOptics, nullptr, 0.08);
            glm::vec3 fallbackBaseAlbedo{0.18f, 0.16f, 0.14f};
            surfaceExplorer::SurfaceOpticalProperties fallbackBaseOptics{};
            surfaceExplorer::applyGeologicalSurfaceOpticsOverlay(
                syntheticProcessFields, zeroDamages, zeroLiquids, nullptr, false, triangleVertices, equalWeights,
                lapseBaseQuery.surfaceDirectionUnit, 6'371'000.0, 42U, 2'800.0,
                std::numeric_limits<double>::quiet_NaN(), 276.5, 0.25, fallbackBaseAlbedo, &fallbackBaseOptics, nullptr,
                0.08);
            if (!(explicitBaseOptics.snowIceCover < 0.05f) || !(fallbackBaseOptics.snowIceCover > 0.70f)) {
                std::fprintf(stderr,
                             "[FAIL] UnifiedSurfaceReliefTests: applyGeologicalSurfaceOpticsOverlay shadowed explicit "
                             "macroBaseElevationMeters (explicitSnow=%.3f fallbackSnow=%.3f)\n",
                             explicitBaseOptics.snowIceCover, fallbackBaseOptics.snowIceCover);
                return false;
            }
        }

        // Kolo A checks: (1) macro elevation lapse alpine snowline on BOTH orbital & 3D terrain without sub-datum
        // overheating, (2) fresh dark volcanic basalt from crustAgeSeconds, (3) desert ochre widening & quartz erg
        // preservation against deflationIronLag overwrite, (4) coastal neighbor beach & flat glacier blue-ice tint,
        // and (5) strictly resolution-independent magma crust elevation across LOD filter widths.
        {
            auto diversityColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*cooledColumns);
            diversityColumns->revision += 17U;
            const auto& diversityGrid = *diversityColumns->grid;
            std::uint32_t alpineMountainCell = 0U;
            std::uint32_t warmLowlandCell = 0U;
            std::uint32_t subDatumBasinCell = 0U;
            std::uint32_t youngBasaltCell = 0U;
            std::uint32_t ancientBasaltCell = 0U;
            std::uint32_t coastalBeachCell = 0U;
            std::uint32_t inlandControlCell = 0U;
            bool foundAlpine = false, foundLowland = false, foundSubDatum = false;
            bool foundYoung = false, foundAncient = false, foundCoastal = false, foundInland = false;
            for (std::uint32_t cellIndex = 0U; cellIndex < diversityColumns->columnCount(); ++cellIndex) {
                const bool oceanCell = diversityGrid.cellDirections[cellIndex].coordinateX < 0.0;
                diversityColumns->surfaceTemperatureKelvin[cellIndex] = 289.0;
                diversityColumns->crustTemperatureKelvin[cellIndex] = 289.0;
                diversityColumns->surfaceLiquidFraction[cellIndex] = 0.0;
                diversityColumns->crustAgeSeconds[cellIndex] = 1'000.0e6 * simulation::chronology::secondsPerJulianYear;
                diversityColumns->elevationMeters[cellIndex] = oceanCell ? -1'500.0 : 200.0;
                diversityColumns->waterMassKilograms[cellIndex] =
                    oceanCell ? (1'500.0 * diversityGrid.cellAreasSquareMeters[cellIndex] *
                                 simulation::planetColumns::referenceWaterDensityKilogramsPerCubicMeter)
                              : 0.0;
                diversityColumns->felsicMassKilograms[cellIndex] =
                    oceanCell ? 0.0 : (2.0 * diversityColumns->basaltMassKilograms[cellIndex]);
                if (oceanCell) {
                    continue;
                }
                bool bordersOcean = false;
                const std::uint8_t neighborCount = diversityGrid.cellPolygonVertexCounts[cellIndex];
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t neighbor = diversityGrid.cellNeighborIndices[cellIndex][slot];
                    if (neighbor < diversityColumns->columnCount() &&
                        diversityGrid.cellDirections[neighbor].coordinateX < 0.0) {
                        bordersOcean = true;
                        break;
                    }
                }
                const double sineLatitude = diversityGrid.cellDirections[cellIndex].coordinateY;
                const bool equatorialHumidBelt = std::abs(sineLatitude) < 0.25;
                // Place the humid coastal beach on the Northern Hemisphere windward eastern coast (onshore NE trades)
                // and the 5,200 m alpine massif in the Southern Hemisphere mid-latitudes so its Foehn rain shadow does
                // not overlap the equatorial beach control cell.
                if (bordersOcean && !foundCoastal && equatorialHumidBelt && sineLatitude > 0.0 &&
                    diversityGrid.cellDirections[cellIndex].coordinateZ < 0.0) {
                    coastalBeachCell = cellIndex;
                    foundCoastal = true;
                } else if (!bordersOcean) {
                    if (!foundAlpine && sineLatitude <= -0.55 && sineLatitude >= -0.82) {
                        alpineMountainCell = cellIndex;
                        foundAlpine = true;
                    } else if (!foundInland && equatorialHumidBelt) {
                        inlandControlCell = cellIndex;
                        foundInland = true;
                    } else if (!foundLowland) {
                        warmLowlandCell = cellIndex;
                        foundLowland = true;
                    } else if (!foundSubDatum) {
                        subDatumBasinCell = cellIndex;
                        foundSubDatum = true;
                    } else if (!foundYoung) {
                        youngBasaltCell = cellIndex;
                        foundYoung = true;
                    } else if (!foundAncient) {
                        ancientBasaltCell = cellIndex;
                        foundAncient = true;
                    }
                }
            }
            if (!foundAlpine || !foundLowland || !foundSubDatum || !foundYoung || !foundAncient || !foundCoastal ||
                !foundInland) {
                std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: failed to assign Kolo A test cells\n");
                return false;
            }
            // Supply authoritative macro elevation lapse cooling directly in surfaceTemperatureKelvin on the 5,200 m
            // alpine massif (~6.45 K/km below 289 K lowland -> ~256.8 K) so engine optics applies sub-cell lapse only.
            constexpr double alpineLapsedTemperatureKelvin = 289.0 - 0.00645 * 5'000.0;
            diversityColumns->elevationMeters[alpineMountainCell] = 5'200.0;
            diversityColumns->surfaceTemperatureKelvin[alpineMountainCell] = alpineLapsedTemperatureKelvin;
            diversityColumns->crustTemperatureKelvin[alpineMountainCell] = alpineLapsedTemperatureKelvin;
            const std::uint8_t alpineNeighborCount = diversityGrid.cellPolygonVertexCounts[alpineMountainCell];
            for (std::uint8_t slot = 0U; slot < alpineNeighborCount; ++slot) {
                const std::uint32_t neighbor = diversityGrid.cellNeighborIndices[alpineMountainCell][slot];
                if (neighbor < diversityColumns->columnCount() && neighbor != warmLowlandCell &&
                    neighbor != subDatumBasinCell && neighbor != youngBasaltCell && neighbor != ancientBasaltCell &&
                    neighbor != coastalBeachCell && neighbor != inlandControlCell &&
                    diversityColumns->waterMassKilograms[neighbor] == 0.0) {
                    diversityColumns->elevationMeters[neighbor] = 5'200.0;
                    diversityColumns->surfaceTemperatureKelvin[neighbor] = alpineLapsedTemperatureKelvin;
                    diversityColumns->crustTemperatureKelvin[neighbor] = alpineLapsedTemperatureKelvin;
                }
            }
            diversityColumns->elevationMeters[subDatumBasinCell] = -180.0;
            diversityColumns->elevationMeters[coastalBeachCell] = 1.5;
            diversityColumns->elevationMeters[inlandControlCell] = 200.0;
            diversityColumns->felsicMassKilograms[youngBasaltCell] = 0.0;
            diversityColumns->crustAgeSeconds[youngBasaltCell] = 4.0e6 * simulation::chronology::secondsPerJulianYear;
            diversityColumns->felsicMassKilograms[ancientBasaltCell] = 0.0;
            diversityColumns->crustAgeSeconds[ancientBasaltCell] =
                1'500.0e6 * simulation::chronology::secondsPerJulianYear;

            auto diversitySample =
                std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
            diversitySample->columns = diversityColumns;
            planetRun::Snapshot diversitySnapshot = baseSnapshot;
            diversitySnapshot.sample = diversitySample;
            const auto diversityRelief = surfaceExplorer::prepareSurfaceRelief(diversitySnapshot);
            const auto diversityData = surfaceExplorer::acquireAuthoritativeCrustalReliefData(diversitySnapshot);
            if (!diversityRelief || !diversityRelief->planetaryCells || !diversityData) {
                std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: Kolo A relief preparation failed\n");
                return false;
            }
            if (!diversityData->relief.processFields.oceanCirculation ||
                !diversityData->relief.processFields.oceanCirculation->hasActiveOceanCirculation) {
                std::fprintf(stderr,
                             "[FAIL] UnifiedSurfaceReliefTests: oceanCirculation was not populated on ocean world\n");
                return false;
            }

            const auto& mountainDirection = diversityGrid.cellDirections[alpineMountainCell];
            const glm::dvec3 mountainUnit{mountainDirection.coordinateX, mountainDirection.coordinateY,
                                          mountainDirection.coordinateZ};
            std::uint32_t mountainHint = surfaceExplorer::invalidDelaunayTriangleHint;
            const auto mountainSample3d = surfaceExplorer::samplePlanetarySurfaceWithHint(
                *diversityRelief->planetaryCells, mountainUnit, mountainHint);
            const float orbitalMountainSnow =
                diversityData->relief.cellOpticalProperties[alpineMountainCell].snowIceCover;
            const float orbitalLowlandSnow = diversityData->relief.cellOpticalProperties[warmLowlandCell].snowIceCover;
            const float orbitalSubDatumSnow =
                diversityData->relief.cellOpticalProperties[subDatumBasinCell].snowIceCover;
            if (!(orbitalMountainSnow > 0.55f) || !(mountainSample3d.opticalProperties.snowIceCover > 0.55f) ||
                !(orbitalLowlandSnow < 0.05f) || !(orbitalSubDatumSnow < 0.05f)) {
                std::fprintf(stderr,
                             "[FAIL] UnifiedSurfaceReliefTests: macro lapse alpine snowline failed "
                             "(orbMtn=%.3f 3dMtn=%.3f low=%.3f sub=%.3f)\n",
                             orbitalMountainSnow, mountainSample3d.opticalProperties.snowIceCover, orbitalLowlandSnow,
                             orbitalSubDatumSnow);
                return false;
            }

            // No-double-lapse regression test: a 3,000 m plateau whose authoritative surfaceTemperatureKelvin is 276 K
            // (already lapsed in simulation) must remain snow-free (< 0.10) when macroBaseElevationMeters == 3,000 m,
            // while a +1,200 m sub-cell summit peak at 4,200 m above that plateau cools by ~7.7 K and develops alpine
            // snow (> 0.55). Also verify seaLevelElevationMeters gates alpine glacier blue tint on cold high plateaus.
            {
                surfaceExplorer::GeologicalSurfaceOpticsQuery plateauQuery{};
                plateauQuery.surfaceDirectionUnit = glm::normalize(glm::dvec3{0.42, 0.55, 0.72});
                plateauQuery.planetSeed = 42U;
                plateauQuery.localElevationMeters = 3'000.0;
                plateauQuery.macroBaseElevationMeters = 3'000.0;
                plateauQuery.seaLevelElevationMeters = 0.0;
                plateauQuery.surfaceTemperatureKelvin = 276.0;
                plateauQuery.hasAtmosphere = true;
                plateauQuery.hasSurfaceHydrosphere = true;
                plateauQuery.environmentalLapseRateKelvinPerMeter = 0.00645;
                plateauQuery.localSlopeMagnitudeOverride = 0.08;
                plateauQuery.process.felsicSilicateFraction = 0.70f;
                plateauQuery.process.grossPrecipitationMetersPerSecond = 2.0e-8f;
                plateauQuery.process.budykoAridityIndex = 0.8f;
                plateauQuery.process.equilibriumSnowIceFraction = 0.0f;
                plateauQuery.process.equilibriumGlacierFraction = 0.0f;

                auto subCellSummitQuery = plateauQuery;
                subCellSummitQuery.localElevationMeters = 4'200.0;

                auto coldHighPlateauQuery = plateauQuery;
                coldHighPlateauQuery.surfaceTemperatureKelvin = 252.0;
                coldHighPlateauQuery.process.equilibriumSnowIceFraction = 1.0f;
                coldHighPlateauQuery.localSlopeMagnitudeOverride = 0.25;
                auto coldLowlandQuery = coldHighPlateauQuery;
                coldLowlandQuery.localElevationMeters = 200.0;
                coldLowlandQuery.macroBaseElevationMeters = 200.0;

                const auto plateauOptics = surfaceExplorer::evaluateGeologicalSurfaceOptics(plateauQuery);
                const auto subCellSummitOptics = surfaceExplorer::evaluateGeologicalSurfaceOptics(subCellSummitQuery);
                const auto coldHighPlateauOptics =
                    surfaceExplorer::evaluateGeologicalSurfaceOptics(coldHighPlateauQuery);
                const auto coldLowlandOptics = surfaceExplorer::evaluateGeologicalSurfaceOptics(coldLowlandQuery);
                const float highPlateauBlueShift =
                    coldHighPlateauOptics.matteAlbedoRgb.b - coldHighPlateauOptics.matteAlbedoRgb.r;
                const float lowlandBlueShift = coldLowlandOptics.matteAlbedoRgb.b - coldLowlandOptics.matteAlbedoRgb.r;

                // End-to-end column check: raising warmLowlandCell to a 3,000 m plateau at 276 K must keep orbital cell
                // snow < 0.10 (zero double-lapse against sea-level referenceBaseElevationMeters).
                auto plateauColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*diversityColumns);
                plateauColumns->revision += 1U;
                plateauColumns->elevationMeters[warmLowlandCell] = 3'000.0;
                plateauColumns->surfaceTemperatureKelvin[warmLowlandCell] = 276.0;
                plateauColumns->crustTemperatureKelvin[warmLowlandCell] = 276.0;
                auto plateauSample =
                    std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
                plateauSample->columns = plateauColumns;
                planetRun::Snapshot plateauSnapshot = baseSnapshot;
                plateauSnapshot.sample = plateauSample;
                const auto plateauData = surfaceExplorer::acquireAuthoritativeCrustalReliefData(plateauSnapshot);
                const float orbitalPlateauSnow =
                    plateauData ? plateauData->relief.cellOpticalProperties[warmLowlandCell].snowIceCover : 1.0f;

                if (!plateauOptics.applied || !subCellSummitOptics.applied || !coldHighPlateauOptics.applied ||
                    !coldLowlandOptics.applied || !(plateauOptics.opticalProperties.snowIceCover < 0.10f) ||
                    !(subCellSummitOptics.opticalProperties.snowIceCover > 0.55f) || !(orbitalPlateauSnow < 0.10f) ||
                    !(highPlateauBlueShift > lowlandBlueShift + 0.03f)) {
                    std::fprintf(stderr,
                                 "[FAIL] UnifiedSurfaceReliefTests: no-double-lapse or sea-level glacier gate failed "
                                 "(plateauSnow=%.3f summitSnow=%.3f orbPlateauSnow=%.3f highBlueShift=%.3f "
                                 "lowBlueShift=%.3f)\n",
                                 plateauOptics.opticalProperties.snowIceCover,
                                 subCellSummitOptics.opticalProperties.snowIceCover, orbitalPlateauSnow,
                                 highPlateauBlueShift, lowlandBlueShift);
                    return false;
                }
            }

            const float youngFreshness = diversityData->relief.processFields.cellBasaltFreshness[youngBasaltCell];
            const float ancientFreshness = diversityData->relief.processFields.cellBasaltFreshness[ancientBasaltCell];
            const glm::vec3 youngAlbedo = diversityData->relief.cellMatteAlbedoRgb[youngBasaltCell];
            const glm::vec3 ancientAlbedo = diversityData->relief.cellMatteAlbedoRgb[ancientBasaltCell];
            if (!(youngFreshness > 0.99f) || !(ancientFreshness < 0.01f) || !(youngAlbedo.r < 0.095f) ||
                !(ancientAlbedo.r > youngAlbedo.r + 0.020f)) {
                std::fprintf(stderr,
                             "[FAIL] UnifiedSurfaceReliefTests: fresh dark volcanic basalt failed "
                             "(youngF=%.3f ancF=%.3f youngR=%.3f ancR=%.3f)\n",
                             youngFreshness, ancientFreshness, youngAlbedo.r, ancientAlbedo.r);
                return false;
            }

            // Mature weathered atmosphere+water basalt (> 500 Myr) must weather/bury polygonal Voronoi cooling joints
            // toward 0.0 while young volcanic basalt (< 150 Myr) and airless basalt retain full cooling-plate fabric.
            const float youngSolidifiedWeight = diversityData->relief.cellSolidifiedBasaltCrustWeight[youngBasaltCell];
            const float ancientWeatheredWeight =
                diversityData->relief.cellSolidifiedBasaltCrustWeight[ancientBasaltCell];
            auto airlessAncientColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*diversityColumns);
            airlessAncientColumns->revision += 1U;
            airlessAncientColumns->parameters.enableAtmosphere = false;
            airlessAncientColumns->atmosphere.surfacePressurePascals = 0.0;
            std::fill(airlessAncientColumns->waterMassKilograms.begin(),
                      airlessAncientColumns->waterMassKilograms.end(), 0.0);
            auto airlessAncientSample =
                std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
            airlessAncientSample->columns = airlessAncientColumns;
            planetRun::Snapshot airlessAncientSnapshot = baseSnapshot;
            airlessAncientSnapshot.sample = airlessAncientSample;
            const auto airlessAncientData =
                surfaceExplorer::acquireAuthoritativeCrustalReliefData(airlessAncientSnapshot);
            const float ancientAirlessWeight =
                airlessAncientData ? airlessAncientData->relief.cellSolidifiedBasaltCrustWeight[ancientBasaltCell]
                                   : 0.0f;
            if (!airlessAncientData || !(youngSolidifiedWeight > 0.90f) || !(ancientWeatheredWeight < 0.01f) ||
                !(ancientAirlessWeight > 0.90f)) {
                std::fprintf(stderr,
                             "[FAIL] UnifiedSurfaceReliefTests: weathered vs young/airless basalt cooling-joint "
                             "retention failed (young=%.3f ancientWeathered=%.3f ancientAirless=%.3f)\n",
                             youngSolidifiedWeight, ancientWeatheredWeight, ancientAirlessWeight);
                return false;
            }

            // Controlled perturbation on the exact same coastal cell: +1.5 m low-lying coast receives adjacent-ocean
            // beach sand brightening relative to the exact same cell raised to +50 m above the 8 m beach zone.
            auto raisedCoastColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*diversityColumns);
            raisedCoastColumns->revision += 1U;
            raisedCoastColumns->elevationMeters[coastalBeachCell] = 50.0;
            auto raisedCoastSample =
                std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
            raisedCoastSample->columns = raisedCoastColumns;
            planetRun::Snapshot raisedCoastSnapshot = baseSnapshot;
            raisedCoastSnapshot.sample = raisedCoastSample;
            const auto raisedCoastData = surfaceExplorer::acquireAuthoritativeCrustalReliefData(raisedCoastSnapshot);
            const glm::vec3 coastalOrbitalAlbedo = diversityData->relief.cellMatteAlbedoRgb[coastalBeachCell];
            const glm::vec3 raisedCoastAlbedo =
                raisedCoastData ? raisedCoastData->relief.cellMatteAlbedoRgb[coastalBeachCell] : glm::vec3{0.0f};
            if (!raisedCoastData || !(coastalOrbitalAlbedo.r > raisedCoastAlbedo.r + 0.04f)) {
                std::fprintf(stderr,
                             "[FAIL] UnifiedSurfaceReliefTests: orbital coastal beach sand failed "
                             "(coastalR=%.3f raisedCoastR=%.3f)\n",
                             coastalOrbitalAlbedo.r, raisedCoastAlbedo.r);
                return false;
            }

            // Desert ochre widening on mixed crust + deflationIronLag attenuation on active quartz sand ergs.
            surfaceExplorer::GeologicalSurfaceOpticsQuery mixedAridQuery{};
            mixedAridQuery.surfaceDirectionUnit = glm::normalize(glm::dvec3{0.6, 0.45, 0.66});
            mixedAridQuery.planetSeed = 42U;
            mixedAridQuery.surfaceTemperatureKelvin = 298.0;
            mixedAridQuery.hasAtmosphere = true;
            mixedAridQuery.hasSurfaceHydrosphere = true;
            mixedAridQuery.localSlopeMagnitudeOverride = 0.02;
            mixedAridQuery.process.felsicSilicateFraction = 0.45f;
            mixedAridQuery.process.grossPrecipitationMetersPerSecond = 2.0e-9f;
            mixedAridQuery.process.budykoAridityIndex = 5.0f;
            mixedAridQuery.process.oxygenPartialPressurePascals = 21'223.0f;
            const auto mixedAridOchre = surfaceExplorer::evaluateGeologicalSurfaceOptics(mixedAridQuery);

            auto quartzErgQuery = mixedAridQuery;
            quartzErgQuery.process.felsicSilicateFraction = 0.85f;
            quartzErgQuery.process.sandAccumulationPotential = 0.85f;
            quartzErgQuery.process.deflationLagPotential = 0.70f;
            auto rockyHamadaQuery = quartzErgQuery;
            rockyHamadaQuery.process.sandAccumulationPotential = 0.0f;
            const auto quartzErg = surfaceExplorer::evaluateGeologicalSurfaceOptics(quartzErgQuery);
            const auto rockyHamada = surfaceExplorer::evaluateGeologicalSurfaceOptics(rockyHamadaQuery);

            // Flat heavy continental glacier cyan-blue tint vs non-glacial snowpack.
            surfaceExplorer::GeologicalSurfaceOpticsQuery flatGlacierQuery{};
            flatGlacierQuery.surfaceDirectionUnit = glm::normalize(glm::dvec3{0.1, 0.98, 0.15});
            flatGlacierQuery.planetSeed = 42U;
            flatGlacierQuery.surfaceTemperatureKelvin = 248.0;
            flatGlacierQuery.hasAtmosphere = true;
            flatGlacierQuery.hasSurfaceHydrosphere = true;
            flatGlacierQuery.localSlopeMagnitudeOverride = 0.02;
            flatGlacierQuery.process.felsicSilicateFraction = 0.65f;
            flatGlacierQuery.process.grossPrecipitationMetersPerSecond = 2.0e-8f;
            flatGlacierQuery.process.budykoAridityIndex = 0.6f;
            flatGlacierQuery.process.equilibriumSnowIceFraction = 1.0f;
            flatGlacierQuery.process.equilibriumGlacierFraction = 0.90f;
            auto flatPureSnowQuery = flatGlacierQuery;
            flatPureSnowQuery.process.equilibriumGlacierFraction = 0.0f;
            const auto flatGlacier = surfaceExplorer::evaluateGeologicalSurfaceOptics(flatGlacierQuery);
            const auto flatPureSnow = surfaceExplorer::evaluateGeologicalSurfaceOptics(flatPureSnowQuery);

            if (!(mixedAridOchre.matteAlbedoRgb.r > mixedAridOchre.matteAlbedoRgb.b + 0.06f) ||
                !(quartzErg.matteAlbedoRgb.r > 0.36f) || !(rockyHamada.matteAlbedoRgb.r < 0.28f) ||
                !(quartzErg.matteAlbedoRgb.r > rockyHamada.matteAlbedoRgb.r + 0.10f) ||
                !(flatGlacier.matteAlbedoRgb.b > flatGlacier.matteAlbedoRgb.r + 0.08f) ||
                !(flatGlacier.matteAlbedoRgb.r < flatPureSnow.matteAlbedoRgb.r - 0.05f)) {
                std::fprintf(stderr,
                             "[FAIL] UnifiedSurfaceReliefTests: desert ochre/erg or flat glacier optics failed "
                             "(ochreR=%.3f ochreB=%.3f ergR=%.3f hamadaR=%.3f glacR=%.3f glacB=%.3f snowR=%.3f)\n",
                             mixedAridOchre.matteAlbedoRgb.r, mixedAridOchre.matteAlbedoRgb.b,
                             quartzErg.matteAlbedoRgb.r, rockyHamada.matteAlbedoRgb.r, flatGlacier.matteAlbedoRgb.r,
                             flatGlacier.matteAlbedoRgb.b, flatPureSnow.matteAlbedoRgb.r);
                return false;
            }

            // Magma crust elevation LOD invariance across filter widths [0.25..600.0] m while optical temperature
            // remains band-limited.
            const glm::dvec3 magmaDirection = glm::normalize(glm::dvec3{0.23, 0.41, 0.88});
            constexpr double magmaRadiusMeters = 6'371'000.0;
            constexpr std::uint64_t magmaSeed = 0x123456789ABCDEF0ULL;
            const glm::vec3 baseBasalt{0.18f, 0.14f, 0.12f};
            const auto makeMagmaQuery = [&](double filterWidthMeters) {
                return surfaceExplorer::MagmaOceanCrustQuery{
                    .surfaceDirectionUnit = magmaDirection,
                    .planetRadiusMeters = magmaRadiusMeters,
                    .bulkTemperatureKelvin = 1'950.0,
                    .solidusTemperatureKelvin = 1'350.0,
                    .liquidusTemperatureKelvin = 1'850.0,
                    .mobileDepthMeters = 6.0,
                    .liquidMassFraction = 0.92,
                    .meltPercolationThreshold = 0.40,
                    .elapsedSeconds = 37.5,
                    .filterWidthMeters = filterWidthMeters,
                    .worldCrustSeed = magmaSeed,
                    .hasNearbyMoltenFluid = false,
                };
            };
            const auto referenceFineMagma = surfaceExplorer::evaluateMagmaOceanCrust(makeMagmaQuery(0.25), baseBasalt);
            double maximumMagmaElevationDrift = 0.0;
            for (const double filterWidth : {0.25, 0.50, 1.0, 2.0, 4.0, 32.0, 600.0}) {
                const auto sample = surfaceExplorer::evaluateMagmaOceanCrust(makeMagmaQuery(filterWidth), baseBasalt);
                const auto cachedHits = surfaceExplorer::precomputeMagmaCrustVoronoiHits(
                    magmaDirection, magmaRadiusMeters, magmaSeed, filterWidth);
                const double cachedElevation = surfaceExplorer::evaluateCachedMagmaCrustElevationDelta(
                    cachedHits, 1'950.0, 1'350.0, 1'850.0, 6.0, 0.92, 0.40, 37.5, filterWidth, false);
                double appliedElevation = 0.0;
                float appliedTemperature = 1'950.0f;
                glm::vec3 appliedAlbedo = baseBasalt;
                static_cast<void>(surfaceExplorer::applyCachedMagmaCrustToSurfaceValues(
                    cachedHits, magmaDirection, magmaRadiusMeters, magmaSeed, filterWidth, 1'950.0, 1'350.0, 1'850.0,
                    6.0, 0.92, 0.40, 37.5, false, appliedElevation, appliedTemperature, appliedAlbedo));
                maximumMagmaElevationDrift =
                    std::max({maximumMagmaElevationDrift,
                              std::abs(sample.elevationDeltaMeters - referenceFineMagma.elevationDeltaMeters),
                              std::abs(cachedElevation - referenceFineMagma.elevationDeltaMeters),
                              std::abs(appliedElevation - referenceFineMagma.elevationDeltaMeters)});
                if (filterWidth >= 600.0 &&
                    ((cachedHits.validScaleMask & 0b0011U) != 0b0011U || (cachedHits.validScaleMask & 0b1100U) != 0U)) {
                    std::fprintf(stderr,
                                 "[FAIL] UnifiedSurfaceReliefTests: far magma cachedHits validScaleMask mismatch "
                                 "(mask=0x%02x expected=0x03)\n",
                                 static_cast<unsigned int>(cachedHits.validScaleMask));
                    return false;
                }
            }
            // Empty/uninitialized cachedHits (baseSeed == 0U) must fall back cleanly to exact evaluateMagmaOceanCrust.
            const surfaceExplorer::CachedMagmaCrustVoronoiHits uninitializedHits{};
            double emptyCacheElevation = 0.0;
            float emptyCacheTemperature = 1'950.0f;
            glm::vec3 emptyCacheAlbedo = baseBasalt;
            float emptyCacheActivity = 0.0f;
            const bool emptyCacheApplied = surfaceExplorer::applyCachedMagmaCrustToSurfaceValues(
                uninitializedHits, magmaDirection, magmaRadiusMeters, magmaSeed, 0.25, 1'950.0, 1'350.0, 1'850.0, 6.0,
                0.92, 0.40, 37.5, false, emptyCacheElevation, emptyCacheTemperature, emptyCacheAlbedo,
                &emptyCacheActivity);
            if (!emptyCacheApplied ||
                std::abs(emptyCacheElevation - referenceFineMagma.elevationDeltaMeters) > 1.0e-12 ||
                emptyCacheTemperature != referenceFineMagma.surfaceTemperatureKelvin ||
                glm::length(emptyCacheAlbedo - referenceFineMagma.matteAlbedoRgb) > 1.0e-6f ||
                emptyCacheActivity != referenceFineMagma.crustActivityWeight) {
                std::fprintf(stderr,
                             "[FAIL] UnifiedSurfaceReliefTests: uninitialized magma cache fallback mismatch "
                             "(applied=%d elev=%.6f vs %.6f temp=%.3f vs %.3f)\n",
                             static_cast<int>(emptyCacheApplied), emptyCacheElevation,
                             referenceFineMagma.elevationDeltaMeters, emptyCacheTemperature,
                             referenceFineMagma.surfaceTemperatureKelvin);
                return false;
            }
            if (!(std::abs(referenceFineMagma.elevationDeltaMeters) > 1.0e-3) ||
                !(maximumMagmaElevationDrift <= 1.0e-12)) {
                std::fprintf(stderr,
                             "[FAIL] UnifiedSurfaceReliefTests: magma crust elevation LOD drift detected "
                             "(ref=%.6f m maxDrift=%.3e m)\n",
                             referenceFineMagma.elevationDeltaMeters, maximumMagmaElevationDrift);
                return false;
            }
        }

        // Measure BuildAuthoritativeCrustalReliefData latency on L4 (2,562 cells) and L5 (10,242 cells).
        core::WorkQueue benchmarkQueue(4U);
        for (const std::uint32_t subdivisionLevel : {4U, 5U}) {
            planetRun::Configuration levelConfiguration{};
            levelConfiguration.seed = 42U;
            levelConfiguration.surfaceRefinements = subdivisionLevel;
            levelConfiguration.stepCount = 4568U;
            levelConfiguration.targetStep = 0U;
            const auto levelSnapshot =
                planetRun::PlanetModel::initialize(levelConfiguration, 1U, std::stop_token{}, benchmarkQueue);
            if (!levelSnapshot || !*levelSnapshot || !(*levelSnapshot)->sample || !(*levelSnapshot)->sample->columns) {
                std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: failed to initialize L%u benchmark snapshot\n",
                             subdivisionLevel);
                return false;
            }
            auto cooledLevelColumns =
                std::make_shared<simulation::planetColumns::PlanetColumns>(*(*levelSnapshot)->sample->columns);
            cooledLevelColumns->revision += 1U;
            cooledLevelColumns->parameters.enableAtmosphere = true;
            cooledLevelColumns->atmosphere.surfacePressurePascals = 101'325.0;
            cooledLevelColumns->atmosphere.atmosphericNitrogenMassKilograms = 4.0e18;
            cooledLevelColumns->atmosphere.meanMolarMassKilogramsPerMole = 0.028;
            const auto& levelGrid = *cooledLevelColumns->grid;
            for (std::uint32_t cellIndex = 0U; cellIndex < cooledLevelColumns->columnCount(); ++cellIndex) {
                const bool oceanCell = levelGrid.cellDirections[cellIndex].coordinateX < 0.0;
                const double latitudeSine = levelGrid.cellDirections[cellIndex].coordinateY;
                cooledLevelColumns->elevationMeters[cellIndex] = oceanCell ? -1500.0 : 500.0;
                cooledLevelColumns->surfaceTemperatureKelvin[cellIndex] = 288.0 - 40.0 * latitudeSine * latitudeSine;
                cooledLevelColumns->crustTemperatureKelvin[cellIndex] =
                    cooledLevelColumns->surfaceTemperatureKelvin[cellIndex];
                cooledLevelColumns->surfaceLiquidFraction[cellIndex] = 0.0;
                cooledLevelColumns->waterMassKilograms[cellIndex] =
                    oceanCell ? (1500.0 * levelGrid.cellAreasSquareMeters[cellIndex] *
                                 simulation::planetColumns::referenceWaterDensityKilogramsPerCubicMeter)
                              : 0.0;
            }
            auto cooledLevelSample =
                std::make_shared<std::remove_cvref_t<decltype(*(*levelSnapshot)->sample)>>(*(*levelSnapshot)->sample);
            cooledLevelSample->columns = cooledLevelColumns;
            planetRun::Snapshot cooledLevelSnapshot = **levelSnapshot;
            cooledLevelSnapshot.sample = cooledLevelSample;

            static_cast<void>(
                surfaceExplorer::buildAuthoritativeCrustalReliefData(cooledLevelSnapshot, &benchmarkQueue, true));
            const auto startTime = std::chrono::steady_clock::now();
            const auto builtReliefData =
                surfaceExplorer::buildAuthoritativeCrustalReliefData(cooledLevelSnapshot, &benchmarkQueue, true);
            const double elapsedMilliseconds =
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - startTime).count();
            std::printf("[surface-relief-bench] L%u (%u cells) buildAuthoritativeCrustalReliefData=%.2f ms\n",
                        subdivisionLevel, cooledLevelColumns->columnCount(), elapsedMilliseconds);
            if (!builtReliefData.relief.processFields.valid ||
                builtReliefData.relief.cellOpticalProperties.size() != cooledLevelColumns->columnCount()) {
                std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: L%u process fields missing\n",
                             subdivisionLevel);
                return false;
            }
        }
    }

    return true;
}

[[nodiscard]] bool checkSeismicFissureMeanderPinchAndLipFeathering() {
    constexpr double radiusMeters = 6'371'000.0;
    const glm::dvec3 centerUnit{0.0, 1.0, 0.0};
    const glm::dvec3 strikeUnit{1.0, 0.0, 0.0};
    const glm::dvec3 crossUnit{0.0, 0.0, 1.0};
    const glm::vec3 hostRockAlbedoRgb{0.34f, 0.27f, 0.20f};
    seismicMechanics::LocalCrustalElasticProperties elasticProperties{};
    elasticProperties.surfaceMatteAlbedoRgb = hostRockAlbedoRgb;
    seismicMechanics::AuthoritativeMeltAvailabilitySample dryMelt{};
    dryMelt.surfaceSkinTemperatureKelvin = 285.0;
    seismicMechanics::PersistentSeismicFissureEdit fissure = seismicMechanics::buildBrittleSeismicFissureEdit(
        12'345U, liveSurfaceTime::ExactLiveSurfaceTimestamp{1'000, 0.0}, centerUnit, strikeUnit, radiusMeters, 5.8,
        elasticProperties, dryMelt);
    fissure.branchHalfLengthMeters = 0.0;
    seismicMechanics::LiveSeismicLedger ledger{};
    ledger.currentTimestamp = liveSurfaceTime::ExactLiveSurfaceTimestamp{1'005, 0.0};
    if (!ledger.fissures.append(fissure).has_value()) {
        std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: failed to append seismic fissure\n");
        return false;
    }

    const auto probeFissure = [&](double alongMeters, double crossMeters, double& carvedDepthOut,
                                  glm::vec3& albedoOut) noexcept -> bool {
        const glm::dvec3 direction = glm::normalize(centerUnit + strikeUnit * (alongMeters / radiusMeters) +
                                                    crossUnit * (crossMeters / radiusMeters));
        double elevationMeters = 100.0;
        float temperatureKelvin = 285.0f;
        albedoOut = hostRockAlbedoRgb;
        const bool modified = seismicMechanics::applyLiveSeismicLedgerOverlay(ledger, direction, elevationMeters,
                                                                              temperatureKelvin, albedoOut, false);
        carvedDepthOut = 100.0 - elevationMeters;
        return modified;
    };

    // 1. Multi-octave irregular centerline meander over ~50 m (not a ruler-straight trench).
    double minimumCenterlineCrossMeters = 1.0e9;
    double maximumCenterlineCrossMeters = -1.0e9;
    double midCenterlineCrossMeters = 0.0;
    for (int alongStep = -20; alongStep <= 20; ++alongStep) {
        const double alongMeters = static_cast<double>(alongStep) * (0.90 * fissure.halfLengthMeters / 20.0);
        double deepestMeters = 0.0;
        double deepestCrossMeters = 0.0;
        for (int crossStep = -100; crossStep <= 100; ++crossStep) {
            const double crossMeters = static_cast<double>(crossStep) * 0.05;
            double depthMeters = 0.0;
            glm::vec3 albedoRgb{};
            if (probeFissure(alongMeters, crossMeters, depthMeters, albedoRgb) && depthMeters > deepestMeters) {
                deepestMeters = depthMeters;
                deepestCrossMeters = crossMeters;
            }
        }
        if (deepestMeters > 0.25) {
            minimumCenterlineCrossMeters = std::min(minimumCenterlineCrossMeters, deepestCrossMeters);
            maximumCenterlineCrossMeters = std::max(maximumCenterlineCrossMeters, deepestCrossMeters);
            if (alongStep == 0) {
                midCenterlineCrossMeters = deepestCrossMeters;
            }
        }
    }
    const double centerlineMeanderSpanMeters = maximumCenterlineCrossMeters - minimumCenterlineCrossMeters;

    // 2. Smooth tip pinch to 0.0 m (no hard 0.26 m minimum width floor near fissure endpoints).
    const double nearTipAlongMeters = 0.996 * fissure.halfLengthMeters;
    double tipMinimumCrossMeters = 1.0e9;
    double tipMaximumCrossMeters = -1.0e9;
    for (int crossStep = -120; crossStep <= 120; ++crossStep) {
        const double crossMeters = static_cast<double>(crossStep) * 0.02;
        double depthMeters = 0.0;
        glm::vec3 albedoRgb{};
        if (probeFissure(nearTipAlongMeters, crossMeters, depthMeters, albedoRgb)) {
            tipMinimumCrossMeters = std::min(tipMinimumCrossMeters, crossMeters);
            tipMaximumCrossMeters = std::max(tipMaximumCrossMeters, crossMeters);
        }
    }
    const double nearTipHalfWidthMeters =
        tipMaximumCrossMeters >= tipMinimumCrossMeters ? 0.5 * (tipMaximumCrossMeters - tipMinimumCrossMeters) : 0.0;

    // 3. Smooth albedo darkening feathering across the fissure lip (no hard binary cliff-edge jump).
    double floorDepthMeters = 0.0;
    glm::vec3 floorAlbedoRgb{};
    static_cast<void>(probeFissure(0.0, midCenterlineCrossMeters, floorDepthMeters, floorAlbedoRgb));
    const float floorAlbedoDrop = hostRockAlbedoRgb.r - floorAlbedoRgb.r;
    float outermostLipAlbedoDrop = floorAlbedoDrop;
    for (int offsetStep = 1; offsetStep <= 300; ++offsetStep) {
        const double crossMeters = midCenterlineCrossMeters + static_cast<double>(offsetStep) * 0.01;
        double depthMeters = 0.0;
        glm::vec3 albedoRgb{};
        if (!probeFissure(0.0, crossMeters, depthMeters, albedoRgb)) {
            break;
        }
        outermostLipAlbedoDrop = hostRockAlbedoRgb.r - albedoRgb.r;
    }

    if (!(centerlineMeanderSpanMeters >= 1.5) || !(nearTipHalfWidthMeters < 0.22) || !(floorAlbedoDrop > 0.05f) ||
        !(outermostLipAlbedoDrop < 0.35f * floorAlbedoDrop)) {
        std::fprintf(stderr,
                     "[FAIL] UnifiedSurfaceReliefTests: seismic fissure natural geometry/feathering failed "
                     "(meanderSpan=%.3f m tipHalfWidth=%.3f m floorDrop=%.4f lipDrop=%.4f)\n",
                     centerlineMeanderSpanMeters, nearTipHalfWidthMeters, static_cast<double>(floorAlbedoDrop),
                     static_cast<double>(outermostLipAlbedoDrop));
        return false;
    }
    return true;
}

[[nodiscard]] bool checkCoastalPondedLakeBackwaterContinuity() {
    using namespace surfaceExplorer;
    constexpr double safeRadiusMeters = 6'371'000.0;
    const std::array<std::uint32_t, 3U> triangleVertices{0U, 1U, 2U};

    SurfaceHydrosphereReliefFields coastalFields{};
    coastalFields.cellWaterDepthMeters = {40.0f, 0.0f, 0.0f};
    coastalFields.cellWaterSurfaceElevationMeters = {0.0, 25.0, 25.0};

    // 1. Dry Delaunay edge continuity: nearbyWaterWeight must remain strictly 0.0 for wetWeightSum <= 0.08 so a
    //    ponded lake straddling a dry triangle edge has an exact 0.000 m seam.
    for (const double dryEdgeWetWeight : {0.01, 0.075, 0.08}) {
        const std::array<double, 3U> edgeWeights{dryEdgeWetWeight, 0.50, 0.50 - dryEdgeWetWeight};
        double bedElevationMeters = 1.0;
        OceanAndSeaIceSurfaceDecomposition decomposition{};
        applyOceanAndSeaIceSurfaceOverlay(coastalFields, triangleVertices, edgeWeights, glm::dvec3{1.0, 0.0, 0.0},
                                          safeRadiusMeters, 42U, 288.0, bedElevationMeters, nullptr, 0.25,
                                          &decomposition);
        if (decomposition.nearbyWaterWeight != 0.0) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: nearbyWaterWeight leaked at dry Delaunay edge "
                         "(wetWeightSum=%.4f nearbyWaterWeight=%.6f)\n",
                         dryEdgeWetWeight, decomposition.nearbyWaterWeight);
            return false;
        }
        applyRegionalPondedWaterSurfaceOverlay(2.5, 288.0, bedElevationMeters, nullptr, &decomposition, nullptr);
        if (std::abs(bedElevationMeters - 3.5) > 1.0e-12) {
            std::fprintf(stderr,
                         "[FAIL] UnifiedSurfaceReliefTests: regional lake distorted at dry Delaunay edge "
                         "(wetWeightSum=%.4f elevation=%.6f expected=3.5)\n",
                         dryEdgeWetWeight, bedElevationMeters);
            return false;
        }
    }

    // 2. Smooth interior ramp and flat horizontal ponded lake level regardless of local bed depth (zero concave bowl).
    const std::array<double, 3U> coastalWeights{0.35, 0.35, 0.30};
    const auto evaluateCoastalLakeSurfaceMeters = [&](double solidBedMeters, double naturalLakeSurfaceMeters,
                                                      bool& hasWaterOut, double& nearbyWeightOut) noexcept {
        double surfaceElevationMeters = solidBedMeters;
        OceanAndSeaIceSurfaceDecomposition decomposition{};
        applyOceanAndSeaIceSurfaceOverlay(coastalFields, triangleVertices, coastalWeights, glm::dvec3{1.0, 0.0, 0.0},
                                          safeRadiusMeters, 42U, 288.0, surfaceElevationMeters, nullptr, 0.25,
                                          &decomposition);
        nearbyWeightOut = decomposition.nearbyWaterWeight;
        const double regionalWaterDepthMeters = std::max(0.0, naturalLakeSurfaceMeters - surfaceElevationMeters);
        applyRegionalPondedWaterSurfaceOverlay(regionalWaterDepthMeters, 288.0, surfaceElevationMeters, nullptr,
                                               &decomposition, nullptr);
        hasWaterOut = decomposition.hasWater;
        return surfaceElevationMeters;
    };

    bool deepHasWater = false;
    bool midHasWater = false;
    bool shallowHasWater = false;
    bool dryRimHasWater = false;
    double deepNearbyWeight = 0.0;
    double midNearbyWeight = 0.0;
    double shallowNearbyWeight = 0.0;
    double dryRimNearbyWeight = 0.0;
    const double deepLakeLevel = evaluateCoastalLakeSurfaceMeters(0.5, 3.5, deepHasWater, deepNearbyWeight);
    const double midLakeLevel = evaluateCoastalLakeSurfaceMeters(1.5, 3.5, midHasWater, midNearbyWeight);
    const double shallowLakeLevel = evaluateCoastalLakeSurfaceMeters(2.2, 3.5, shallowHasWater, shallowNearbyWeight);
    const double dryRimLevel = evaluateCoastalLakeSurfaceMeters(3.3, 3.5, dryRimHasWater, dryRimNearbyWeight);

    double perchedLakeElevation = 450.0;
    OceanAndSeaIceSurfaceDecomposition perchedDecomposition{};
    applyOceanAndSeaIceSurfaceOverlay(coastalFields, triangleVertices, {0.50, 0.25, 0.25}, glm::dvec3{1.0, 0.0, 0.0},
                                      safeRadiusMeters, 42U, 288.0, perchedLakeElevation, nullptr, 0.25,
                                      &perchedDecomposition);
    const double fullNearbyWeight = perchedDecomposition.nearbyWaterWeight;
    applyRegionalPondedWaterSurfaceOverlay(25.0, 288.0, perchedLakeElevation, nullptr, &perchedDecomposition, nullptr);

    if (!(deepNearbyWeight > 0.70 && deepNearbyWeight < 0.95) || std::abs(fullNearbyWeight - 1.0) > 1.0e-12 ||
        !deepHasWater || !midHasWater || !shallowHasWater || dryRimHasWater ||
        !(deepLakeLevel > 2.2 && deepLakeLevel < 3.5) || std::abs(deepLakeLevel - midLakeLevel) > 1.0e-12 ||
        std::abs(midLakeLevel - shallowLakeLevel) > 1.0e-12 || std::abs(dryRimLevel - 3.3) > 1.0e-12 ||
        std::abs(perchedLakeElevation - 475.0) > 1.0e-12) {
        std::fprintf(
            stderr,
            "[FAIL] UnifiedSurfaceReliefTests: coastal ponded lake horizontal level / ramp check failed "
            "(nearby=%.4f fullNearby=%.4f deep=%.6f mid=%.6f shallow=%.6f rim=%.6f rimWater=%d perched=%.3f)\n",
            deepNearbyWeight, fullNearbyWeight, deepLakeLevel, midLakeLevel, shallowLakeLevel, dryRimLevel,
            dryRimHasWater ? 1 : 0, perchedLakeElevation);
        return false;
    }
    return true;
}

} // namespace

bool checkUnifiedSurfaceRelief() {
    core::WorkQueue workQueue(2U);
    planetRun::Configuration configuration{};
    configuration.seed = 42U;
    configuration.surfaceRefinements = 2U;
    configuration.stepCount = 4568U;
    configuration.targetStep = 0U;

    const auto snapshot = planetRun::PlanetModel::initialize(configuration, 1U, std::stop_token{}, workQueue);
    if (!snapshot || !*snapshot) {
        std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: PlanetModel::initialize failed\n");
        return false;
    }

    const auto relief = surfaceExplorer::prepareSurfaceRelief(**snapshot);
    if (!relief || !relief->planetaryCells ||
        !surfaceExplorer::hasValidPlanetarySurfaceRelief(*relief->planetaryCells)) {
        std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: prepareSurfaceRelief produced invalid relief\n");
        return false;
    }
    if (relief->planetaryCells->cellColumns.size() != 162U) {
        std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: expected 162 Voronoi relief columns\n");
        return false;
    }

    // Reusing the same snapshot must hit the immutable cache cleanly.
    const auto cachedRelief = surfaceExplorer::prepareSurfaceRelief(**snapshot, relief);
    if (cachedRelief.get() != relief.get()) {
        std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: prepareSurfaceRelief did not reuse cached relief\n");
        return false;
    }

    const double sampleA = surfaceExplorer::sampleSurfaceReliefElevationMeters(*relief, glm::dvec3{1.0, 0.0, 0.0});
    const double sampleB = surfaceExplorer::sampleSurfaceReliefElevationMeters(*relief, glm::dvec3{1.0, 0.0, 0.0});
    if (!std::isfinite(sampleA) || sampleA != sampleB) {
        std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: non-deterministic elevation sampling\n");
        return false;
    }
    if (!checkSeismicFissureMeanderPinchAndLipFeathering() || !checkCoastalPondedLakeBackwaterContinuity()) {
        return false;
    }
    return checkImpactCraterSamplerParityAndReconciliation(**snapshot) &&
           checkSolidifiedBasaltCrustInheritanceAndParity(**snapshot) && checkLiquidSeismicAndHotWorldBolidePhysics() &&
           checkBulkCrustPhaseAndRadiativeParity(**snapshot) && checkOceanAndSeaIceReliefAndLayerParity(**snapshot) &&
           checkSurfaceReliefOverlayAndNearestSeaIceParity(**snapshot) &&
           checkTwoPassOceanWaterlineAndSeaIceDraft(**snapshot) &&
           checkObstacleAwareCoastalShallowWaterWaves(**snapshot) &&
           checkSurfaceProcessReliefAndGeologicalOptics(**snapshot) && runCoastalAndAeolianTests() &&
           runMultiscaleLandformIntegrationTests(**snapshot) && runSurfaceAccessibleMeltGateTests(**snapshot) &&
           runRealEarthGeomorphologyTests();
}

} // namespace derivean::engine::test
