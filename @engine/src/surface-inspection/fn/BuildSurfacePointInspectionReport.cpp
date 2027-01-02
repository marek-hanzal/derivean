// Cohesive read-only provenance report builder (561 lines): combines ray hit, camera pose, multiscale fields,
// regional archetypes, SurfaceAnchorSlot (#666), live Meso tile provenance, 28-row material classification, and
// @catalog/@sandbox isolation keys into one deterministic SurfacePointInspectionReport.
#include "surface-inspection/fn/BuildSurfacePointInspectionReport.hpp"

#include "geography/fn/GeographicCoordinates.hpp"
#include "multiscale-field/fn/BuildPlanetaryTruthSample.hpp"
#include "multiscale-field/fn/EvaluateMultiscaleFieldContext.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "surface-anchor-slot/fn/EvaluateSurfaceAnchorSlots.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-inspection/constant/SurfaceInspectionConstants.hpp"
#include "surface-inspection/constant/SurfaceMatterClassLabels.hpp"
#include "surface-inspection/fn/InspectSurfaceRay.hpp"
#include "surface-inspection/fn/SurfaceInspectionCamera.hpp"
#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-relief/constant/SurfaceMatterClassConstants.hpp"
#include "surface-relief/constant/SurfaceMatterOpticalTable.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "surface-relief/schema/SurfaceTerrainCacheRevision.hpp"
#include "surface-thermal-cycle/fn/EvaluateSurfaceThermalCycleFromRelief.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/ClassifyGeochemicalSurfaceMaterial.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalDetail.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/SampleWorldArchetypeContext.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <format>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::engine::surfaceInspection {
namespace {

constexpr double degreesPerRadian = 180.0 / std::numbers::pi;
constexpr double snowpackReferenceDensityKilogramsPerCubicMeter = 350.0;

[[nodiscard]] double sanitizeFinite(double value, double fallback = 0.0) noexcept {
    return std::isfinite(value) ? value : fallback;
}

[[nodiscard]] double sanitizeUnit(double value) noexcept {
    return std::clamp(sanitizeFinite(value, 0.0), 0.0, 1.0);
}

[[nodiscard]] SurfaceMeshLevelOfDetailBand classifyMeshLevelOfDetailBand(SurfaceInspectionHitSource hitSource,
                                                                         double hitDistanceMeters) noexcept {
    if (hitSource == SurfaceInspectionHitSource::BandASparseSdf ||
        hitDistanceMeters <= surfaceInspectionBandAMaximumDistanceMeters) {
        return SurfaceMeshLevelOfDetailBand::BandAThreeDimensionalSdf;
    }
    if (hitDistanceMeters <= surfaceInspectionBandBMaximumDistanceMeters) {
        return SurfaceMeshLevelOfDetailBand::BandBClipmap;
    }
    return SurfaceMeshLevelOfDetailBand::BandCFar;
}

[[nodiscard]] SurfaceInspectionCameraState buildCameraState(const SurfacePointInspectionQuery& query,
                                                            const surfaceExplorer::SurfaceRelief* relief) noexcept {
    const surfaceExplorer::SurfaceExplorerView view =
        surfaceExplorer::readSurfaceExplorerView(query.explorer, query.planetRadiusMeters, relief);
    const glm::dvec3 eyeWorldMeters =
        convertSurfaceChartPointToWorld(query.explorer, query.planetRadiusMeters, view.eyeMeters);
    const double eyeRadialMeters = glm::length(eyeWorldMeters);
    const glm::dvec3 eyeDirection =
        eyeRadialMeters > 1.0e-8 ? (eyeWorldMeters / eyeRadialMeters)
                                 : surfaceExplorer::surfaceExplorerDirection(query.explorer, query.planetRadiusMeters);
    const auto geographic =
        simulation::sphere::computeGeographicCoordinatesDegrees({eyeDirection.x, eyeDirection.y, eyeDirection.z});
    return SurfaceInspectionCameraState{
        .latitudeDegrees = geographic.latitudeDegrees,
        .longitudeDegrees = geographic.longitudeDegrees,
        .altitudeMeters = sanitizeFinite(query.explorer.altitudeMeters),
        .eyeElevationMeters = sanitizeFinite(eyeRadialMeters - query.planetRadiusMeters),
        .yawDegrees = sanitizeFinite(query.explorer.yawRadians) * degreesPerRadian,
        .pitchDegrees = sanitizeFinite(query.explorer.pitchRadians) * degreesPerRadian,
        .yawRadians = sanitizeFinite(query.explorer.yawRadians),
        .pitchRadians = sanitizeFinite(query.explorer.pitchRadians),
        .verticalFieldOfViewDegrees = sanitizeFinite(query.verticalFieldOfViewRadians) * degreesPerRadian,
        .chartEastMeters = sanitizeFinite(query.explorer.chartMeters.x),
        .chartSouthMeters = sanitizeFinite(query.explorer.chartMeters.y),
        .flying = query.explorer.flying,
    };
}

[[nodiscard]] double computeAtmosphericPressureBar(const surfaceExplorer::SurfaceRelief* relief,
                                                   double elevationAboveReferenceMeters) noexcept {
    if (relief == nullptr || !relief->planetaryCells || !relief->planetaryCells->processFields.sourceColumns) {
        return 0.0;
    }
    const auto& columns = *relief->planetaryCells->processFields.sourceColumns;
    if (!columns.parameters.enableAtmosphere || !(columns.atmosphere.surfacePressurePascals > 0.0)) {
        return 0.0;
    }
    const double scaleHeightMeters = std::max(columns.atmosphere.scaleHeightMeters, 1'000.0);
    const double exponent = std::clamp(-elevationAboveReferenceMeters / scaleHeightMeters, -40.0, 20.0);
    return columns.atmosphere.surfacePressurePascals * std::exp(exponent) * 1.0e-5;
}

[[nodiscard]] SurfaceInspectionAnchorSlot evaluateInspectionAnchorSlot(
    const multiscaleField::PlanetaryTruthSample& truthSample,
    const multiscaleField::MultiscaleFieldContext& multiscaleContext, const glm::dvec3& hitWorldPositionMeters,
    const glm::dvec3& surfaceNormalWorldUnit, double slopeTangent, double curvaturePerMeter, double bedrockHardness,
    double strataContrast, double wetness, double carbonateFraction, double aridityIndex,
    double runoffCubicMetersPerSecond, double brittleDamage, std::uint64_t planetSeed,
    SurfaceMeshLevelOfDetailBand meshBand) {
    using namespace surfaceAnchorSlot;
    const double humidFactor = 1.0 - std::clamp((aridityIndex - 0.5) / 2.2, 0.0, 1.0);
    const SurfaceAnchorQueryContext anchorContext{
        .planetaryTruthSample = truthSample,
        .regionalFieldSample = multiscaleContext.regional,
        .mesoFieldSample = multiscaleContext.meso,
        .siteFieldSample = multiscaleContext.site,
        .surfacePointMeters = {hitWorldPositionMeters.x, hitWorldPositionMeters.y, hitWorldPositionMeters.z},
        .surfaceNormalUnit = {surfaceNormalWorldUnit.x, surfaceNormalWorldUnit.y, surfaceNormalWorldUnit.z},
        .strikeTangentUnit = multiscaleContext.regional.strikeDirectionTangent,
        .localSlopeTangent = std::max(0.0, slopeTangent),
        .localCurvature = curvaturePerMeter,
        .bedrockHardness = sanitizeUnit(bedrockHardness),
        .strataContrast = sanitizeUnit(strataContrast),
        .wetness = sanitizeUnit(wetness),
        .dissolutionCavityWeight = sanitizeUnit(carbonateFraction * humidFactor),
        .waterFlowAccumulation = sanitizeUnit(std::log1p(std::max(0.0, runoffCubicMetersPerSecond)) / 5.0),
        .fractureProximity =
            sanitizeUnit(std::max(brittleDamage, multiscaleContext.regional.macroStructuralIntensity * 0.65)),
        .planetSeed = planetSeed,
    };

    constexpr std::array<SurfaceAnchorSlotScaleBand, 3U> scaleBands{{
        SurfaceAnchorSlotScaleBand::Medium,
        SurfaceAnchorSlotScaleBand::Micro,
        SurfaceAnchorSlotScaleBand::Macro,
    }};
    const std::array<double, 3U> searchRadiiMeters{{
        surfaceAnchorMediumCellSpacingMeters,
        surfaceAnchorMicroCellSpacingMeters,
        surfaceAnchorMacroCellSpacingMeters,
    }};

    SurfaceAnchorSlot winningSlot =
        evaluateSurfaceAnchorSlotFieldAtPoint(anchorContext, SurfaceAnchorSlotScaleBand::Medium);
    double winningStrength = 0.0;
    for (std::size_t bandIndex = 0U; bandIndex < scaleBands.size(); ++bandIndex) {
        const auto band = scaleBands[bandIndex];
        const std::vector<SurfaceAnchorSlot> nearbySlots =
            evaluateSurfaceAnchorSlotsForRegion(anchorContext, searchRadiiMeters[bandIndex], band, 16U);
        for (const SurfaceAnchorSlot& candidate : nearbySlots) {
            const double overlap = static_cast<double>(
                evaluateSurfaceAnchorSmoothOverlapWeight(candidate, anchorContext.surfacePointMeters));
            const double strength = overlap * (1.0 - static_cast<double>(candidate.naturalRestWeight));
            if (strength > winningStrength) {
                winningStrength = strength;
                winningSlot = candidate;
            }
        }
        if (winningStrength <= 1.0e-4) {
            const SurfaceAnchorSlot pointSlot = evaluateSurfaceAnchorSlotFieldAtPoint(anchorContext, band);
            if (pointSlot.availabilityMask != surfaceAnchorAvailabilityNone) {
                const double pointStrength = 1.0 - static_cast<double>(pointSlot.naturalRestWeight);
                if (pointStrength > winningStrength) {
                    winningStrength = pointStrength;
                    winningSlot = pointSlot;
                }
            }
        }
    }

    constexpr SurfaceAnchorAvailabilityFlags overhangFlags = surfaceAnchorAvailabilityOverhangUndercutAlcove |
                                                             surfaceAnchorAvailabilityNaturalSpanArch |
                                                             surfaceAnchorAvailabilityDissolutionCavityEntrance;
    const bool bandAOverhangActive = (meshBand == SurfaceMeshLevelOfDetailBand::BandAThreeDimensionalSdf) &&
                                     ((winningSlot.availabilityMask & overhangFlags) != 0U) && winningStrength > 0.05;

    return SurfaceInspectionAnchorSlot{
        .mechanismName = formatSurfaceAnchorMechanismName(winningSlot.availabilityMask),
        .availabilityMask = winningSlot.availabilityMask,
        .scaleBand = winningSlot.scaleBand,
        .scaleMeters = static_cast<double>(winningSlot.coreRadiusMeters),
        .influenceRadiusMeters = static_cast<double>(winningSlot.influenceRadiusMeters),
        .slotStrength = sanitizeUnit(winningStrength),
        .featureAmplitudeMeters = static_cast<double>(winningSlot.featureAmplitudeMeters),
        .naturalRestFactor = static_cast<double>(winningSlot.naturalRestWeight),
        .bandAOverhangActive = bandAOverhangActive,
    };
}

} // namespace

SurfacePointInspectionReport buildSurfacePointInspectionReport(const SurfacePointInspectionQuery& query,
                                                               const surfaceExplorer::SurfaceRelief* relief) {
    SurfacePointInspectionReport report{};
    report.worldSeed = (relief != nullptr && relief->planetaryCells) ? relief->planetaryCells->planetSeed : 0U;
    report.planetaryTimeSeconds = sanitizeFinite(query.planetaryTimeSeconds);
    report.planetaryAgeGigayears = report.planetaryTimeSeconds / secondsPerGigayear;
    report.camera = buildCameraState(query, relief);
    report.location.targetKind = query.targetKind;
    report.location.screenNormalizedX = sanitizeFinite(query.screenNormalizedX, 0.5);
    report.location.screenNormalizedY = sanitizeFinite(query.screenNormalizedY, 0.5);
    report.geology.liveMesoSamplerAvailable = query.liveMesoSampler.available();

    const SurfaceRayHit rayHit = inspectSurfaceRay(query, relief);
    report.location.raymarchStepCount = rayHit.raymarchStepCount;
    if (!rayHit.hit) {
        return report;
    }

    report.hit = true;
    report.location.hitSource = rayHit.hitSource;
    report.location.meshLevelOfDetailBand = classifyMeshLevelOfDetailBand(rayHit.hitSource, rayHit.hitDistanceMeters);
    report.location.worldPositionMeters = rayHit.hitWorldPositionMeters;
    report.location.hitDistanceMeters = rayHit.hitDistanceMeters;
    report.location.elevationAboveReferenceMeters = rayHit.hitElevationMeters;
    report.location.surfaceNormalWorldUnit = rayHit.surfaceNormalWorldUnit;

    if (query.targetKind != SurfaceInspectionTargetKind::ScreenRay) {
        if (const auto projected = projectSurfaceInspectionPointToScreen(
                query.explorer, query.planetRadiusMeters, relief, rayHit.hitWorldPositionMeters,
                query.viewportAspectRatio, query.verticalFieldOfViewRadians);
            projected.has_value()) {
            report.location.screenNormalizedX = projected->x;
            report.location.screenNormalizedY = projected->y;
        }
    }

    const core::Vector3Double hitUnitCore{rayHit.hitUnitDirection.x, rayHit.hitUnitDirection.y,
                                          rayHit.hitUnitDirection.z};
    const auto hitGeographic = simulation::sphere::computeGeographicCoordinatesDegrees(hitUnitCore);
    report.location.latitudeDegrees = hitGeographic.latitudeDegrees;
    report.location.longitudeDegrees = hitGeographic.longitudeDegrees;

    const auto chartMeters =
        convertWorldDirectionToChartMeters(query.explorer, query.planetRadiusMeters, rayHit.hitUnitDirection);
    if (chartMeters.has_value()) {
        report.location.localChartEastMeters = chartMeters->x;
        report.location.localChartSouthMeters = chartMeters->y;
    }

    glm::dvec3 eastAxis{};
    glm::dvec3 northAxis{};
    surfaceExplorer::detail::computeSphericalEastNorthAxes(rayHit.hitUnitDirection, eastAxis, northAxis);
    const double upwardCosine = std::clamp(glm::dot(rayHit.surfaceNormalWorldUnit, rayHit.hitUnitDirection), -1.0, 1.0);
    const double eastNormalComponent = glm::dot(rayHit.surfaceNormalWorldUnit, eastAxis);
    const double northNormalComponent = glm::dot(rayHit.surfaceNormalWorldUnit, northAxis);
    const double horizontalNormalMagnitude = std::hypot(eastNormalComponent, northNormalComponent);
    const double slopeRadians = std::atan2(horizontalNormalMagnitude, std::max(upwardCosine, 1.0e-6));
    const double slopeTangent = horizontalNormalMagnitude / std::max(upwardCosine, 1.0e-4);
    double aspectDegrees = std::atan2(eastNormalComponent, northNormalComponent) * degreesPerRadian;
    if (aspectDegrees < 0.0) {
        aspectDegrees += 360.0;
    }
    report.location.slopeDegrees = slopeRadians * degreesPerRadian;
    report.location.aspectDegrees = horizontalNormalMagnitude > 1.0e-5 ? aspectDegrees : 0.0;

    // Sample live GPU Meso tile provenance at the hit chart point (if sampler bound).
    if (query.liveMesoSampler.available() && chartMeters.has_value()) {
        static_cast<void>(query.liveMesoSampler.inspectPoint(query.liveMesoSampler.context, chartMeters->x,
                                                             chartMeters->y, report.geology.liveMeso));
    }

    // Sample authoritative world archetype context, multiscale fields, and surface material state.
    terrainArchetypes::WorldArchetypeContext worldContext{};
    multiscaleField::PlanetaryTruthSample truthSample{};
    multiscaleField::MultiscaleFieldContext multiscaleContext{};
    terrainArchetypes::RegionalArchetypeWeights regionalWeights{};
    terrainArchetypes::ArchetypeThreeDimensionalDetailSample detailSample{};
    surfaceExplorer::SurfaceMaterialSample materialSample{};

    std::uint32_t hintTriangleIndex = surfaceExplorer::invalidDelaunayTriangleHint;
    const bool planetaryEligible = surfaceExplorer::isPlanetarySurfaceTerrainEligible(relief);
    const double filterWidthMeters = terrainArchetypes::canonicalSurfaceBaseElevationFilterWidthMeters;

    if (relief != nullptr) {
        materialSample =
            surfaceExplorer::sampleSurfaceReliefWithHint(*relief, rayHit.hitUnitDirection, hintTriangleIndex, nullptr,
                                                         nullptr, nullptr, false, nullptr, filterWidthMeters);
    }

    if (planetaryEligible && relief != nullptr) {
        worldContext = terrainArchetypes::sampleWorldArchetypeContextDirect(
            *relief, hitUnitCore, query.planetRadiusMeters, hintTriangleIndex);
        truthSample = multiscaleField::buildPlanetaryTruthSampleFromWorldContext(worldContext);
        multiscaleContext = terrainArchetypes::evaluateWorldArchetypeMultiscaleField(worldContext);
        regionalWeights = terrainArchetypes::evaluateRegionalArchetype(worldContext, multiscaleContext, {}, false);

        const auto* stratigraphyState = (relief->planetaryCells->processFields.sourceColumns != nullptr)
                                            ? &relief->planetaryCells->processFields.sourceColumns->stratigraphy
                                            : nullptr;
        terrainArchetypes::ArchetypeCachedPointSample cachedPoint{};
        static_cast<void>(terrainArchetypes::evaluateArchetypeLandCornerElevationSample(
            hitUnitCore, worldContext, regionalWeights, 1.0, filterWidthMeters, &cachedPoint, nullptr,
            stratigraphyState, true, &multiscaleContext));
        const core::Vector3Double hitWorldCore{rayHit.hitWorldPositionMeters.x, rayHit.hitWorldPositionMeters.y,
                                               rayHit.hitWorldPositionMeters.z};
        const core::Vector3Double hitNormalCore{rayHit.surfaceNormalWorldUnit.x, rayHit.surfaceNormalWorldUnit.y,
                                                rayHit.surfaceNormalWorldUnit.z};
        detailSample = terrainArchetypes::evaluateArchetypeThreeDimensionalSurfaceMatterFromCachedPoint(
            hitWorldCore, rayHit.hitElevationMeters, rayHit.solidElevationMeters, hitNormalCore, upwardCosine,
            worldContext, regionalWeights, filterWidthMeters, cachedPoint);

        report.location.seaLevelReferenceMeters = sanitizeFinite(worldContext.seaLevelReferenceMeters);
        report.geology.columnIndex = worldContext.columnIndex;
        report.material.exposedStratigraphyAvailable =
            stratigraphyState != nullptr && worldContext.columnIndex < stratigraphyState->columnCount;
    } else {
        truthSample =
            multiscaleField::buildPlanetaryTruthSampleFromSurfaceMaterial(materialSample, hitUnitCore, 0.0, nullptr);
        multiscaleContext = multiscaleField::evaluateMultiscaleFieldContext(
            truthSample,
            {rayHit.hitWorldPositionMeters.x, rayHit.hitWorldPositionMeters.y, rayHit.hitWorldPositionMeters.z},
            report.worldSeed);
        report.geology.columnIndex = materialSample.nearestColumnIndex;
    }

    report.location.altitudeMeters =
        report.location.elevationAboveReferenceMeters - report.location.seaLevelReferenceMeters;

    // Populate sorted regional archetype blend weights.
    report.geology.archetypeFallback = regionalWeights.isFallback;
    for (const terrainArchetypes::ArchetypeIdentifier identifier : terrainArchetypes::orderedArchetypeIdentifiers) {
        const double weight =
            static_cast<double>(regionalWeights.weights[terrainArchetypes::archetypeIdentifierIndex(identifier)]);
        if (weight >= 0.005) {
            report.geology.archetypeWeights.push_back(SurfaceInspectionArchetypeWeight{
                .identifier = identifier,
                .weight = weight,
            });
        }
    }
    std::ranges::sort(report.geology.archetypeWeights, [](const SurfaceInspectionArchetypeWeight& left,
                                                          const SurfaceInspectionArchetypeWeight& right) noexcept {
        return left.weight > right.weight;
    });
    if (report.geology.archetypeWeights.empty()) {
        report.geology.archetypeWeights.push_back(SurfaceInspectionArchetypeWeight{
            .identifier = regionalWeights.primaryIdentifier,
            .weight = 1.0,
        });
    }

    // Populate Regional / Meso / Site fields.
    double windAzimuthDegrees = std::atan2(multiscaleContext.regional.prevailingWindEastComponent,
                                           multiscaleContext.regional.prevailingWindNorthComponent) *
                                degreesPerRadian;
    if (windAzimuthDegrees < 0.0) {
        windAzimuthDegrees += 360.0;
    }
    const double windSpeed = sanitizeFinite(multiscaleContext.regional.prevailingWindSpeedMetersPerSecond);
    const double windExposure =
        sanitizeUnit(0.45 * std::clamp(windSpeed / 14.0, 0.0, 1.0) + 0.35 * multiscaleContext.meso.ridgeSpineFactor +
                     0.20 * multiscaleContext.site.outcropExposureWeight);
    const double impactMask =
        sanitizeUnit(std::max<double>(multiscaleContext.regional.preservedImpactBasinWeight,
                                      materialSample.impactCraterOptical.active
                                          ? static_cast<double>(materialSample.impactCraterOptical.overlayBlendWeight)
                                          : 0.0));

    report.geology.fields = SurfaceInspectionFieldValues{
        .regionalReliefMeters = sanitizeFinite(truthSample.regionalReliefMeters),
        .signedMesoReliefMeters = sanitizeFinite(multiscaleContext.meso.signedMesoReliefMeters),
        .slopeTangent = slopeTangent,
        .curvaturePerMeter = sanitizeFinite(rayHit.curvaturePerMeter),
        .ridgeCrest = sanitizeUnit(multiscaleContext.meso.ridgeSpineFactor),
        .midslopeGradient = sanitizeUnit(multiscaleContext.meso.midslopeGradientFactor),
        .valleyFloor = sanitizeUnit(multiscaleContext.meso.valleyFloorWeight),
        .plateauEscarpment = sanitizeUnit(multiscaleContext.meso.plateauEscarpmentWeight),
        .drainageAccumulation = sanitizeUnit(multiscaleContext.meso.drainageChannelProximity),
        .enclosedBasin = sanitizeUnit(multiscaleContext.meso.enclosedBasinWeight),
        .prevailingWindAzimuthDegrees = windSpeed > 1.0e-4 ? windAzimuthDegrees : 0.0,
        .prevailingWindSpeedMetersPerSecond = windSpeed,
        .windExposure = windExposure,
        .aridityIndex = sanitizeFinite(planetaryEligible ? worldContext.budykoAridityIndex : 1.0),
        .runoffCubicMetersPerSecond =
            sanitizeFinite(planetaryEligible ? worldContext.runoffDischargeCubicMetersPerSecond : 0.0),
        .impactCraterMask = impactMask,
        .faultShearStrainRatePerSecond = sanitizeFinite(truthSample.tectonicStrainRate),
        .brittleDamage = sanitizeUnit(truthSample.brittleDamageFraction),
        .orogenicBeltEnvelope = sanitizeUnit(multiscaleContext.regional.orogenicBeltEnvelope),
        .watershedConvergence = sanitizeUnit(multiscaleContext.regional.watershedConvergenceFactor),
        .macroStructuralIntensity = sanitizeUnit(multiscaleContext.regional.macroStructuralIntensity),
        .outcropExposure = sanitizeUnit(multiscaleContext.site.outcropExposureWeight),
        .escarpmentRim = sanitizeUnit(multiscaleContext.site.escarpmentRimWeight),
        .footslopeApron = sanitizeUnit(multiscaleContext.site.footslopeApronWeight),
        .channelBench = sanitizeUnit(multiscaleContext.site.channelBenchWeight),
        .coastalPromontory = sanitizeUnit(multiscaleContext.site.coastalPromontoryWeight),
    };

    // Material row classification, geochemistry, and physical state.
    const double clasticThicknessMeters = std::max(0.0, worldContext.coarseSiliciclasticThicknessMeters) +
                                          std::max(0.0, worldContext.fineSiliciclasticThicknessMeters);
    const double sedimentThicknessMeters = clasticThicknessMeters +
                                           std::max(0.0, worldContext.carbonateThicknessMeters) +
                                           std::max(0.0, worldContext.evaporiteThicknessMeters);
    const double crystallineShare = sanitizeUnit(worldContext.basaltFraction + worldContext.felsicFraction);
    const double bedrockHardness =
        std::clamp(0.42 + 0.30 * crystallineShare + 0.18 * sanitizeUnit(worldContext.sedimentLithificationFraction) -
                       0.22 * sanitizeUnit(worldContext.brittleDamage),
                   0.10, 0.96);
    const double strataContrast = std::clamp(0.14 + 0.28 * std::clamp(sedimentThicknessMeters / 16.0, 0.0, 1.0) +
                                                 0.14 * sanitizeUnit(worldContext.carbonateFraction),
                                             0.08, 0.65);

    std::uint8_t primaryMaterialRow = surfaceExplorer::surfaceMatterClassIgneousGranite;
    std::uint8_t secondaryMaterialRow = surfaceExplorer::surfaceMatterClassIgneousGranite;
    double secondaryBlendWeight = 0.0;
    double roughness = 0.84;
    double wetness = 0.0;

    if (detailSample.hasMaterialOverride) {
        primaryMaterialRow = detailSample.primaryMatterClass;
        secondaryMaterialRow = detailSample.secondaryMatterClass;
        secondaryBlendWeight = sanitizeUnit(static_cast<double>(detailSample.secondaryMatterBlend));
        roughness = sanitizeUnit(static_cast<double>(detailSample.roughness));
        wetness = sanitizeUnit(static_cast<double>(detailSample.wetnessFraction));
    } else if (planetaryEligible) {
        const terrainArchetypes::GeochemicalMaterialClassificationResult coverResult =
            terrainArchetypes::classifySurficialCoverMaterial(worldContext, multiscaleContext,
                                                              worldContext.basaltFraction > worldContext.felsicFraction
                                                                  ? surfaceExplorer::surfaceMatterClassMaficCrystalline
                                                                  : surfaceExplorer::surfaceMatterClassIgneousGranite);
        primaryMaterialRow = coverResult.primaryMatterClass;
        secondaryMaterialRow = coverResult.secondaryMatterClass;
        secondaryBlendWeight = sanitizeUnit(static_cast<double>(coverResult.secondaryMatterBlend));
        roughness = sanitizeUnit(static_cast<double>(coverResult.roughness));
        wetness = sanitizeUnit(worldContext.poreMoistureFraction);
    } else {
        roughness = sanitizeUnit(static_cast<double>(materialSample.opticalProperties.roughness));
    }

    const auto& primaryOpticalRow = surfaceExplorer::lookupSurfaceMatterOpticalPropertyRow(primaryMaterialRow);
    const auto& secondaryOpticalRow = surfaceExplorer::lookupSurfaceMatterOpticalPropertyRow(secondaryMaterialRow);
    const auto& primaryLabelDescriptor = lookupSurfaceMatterClassDescriptor(primaryMaterialRow);
    const auto& secondaryLabelDescriptor = lookupSurfaceMatterClassDescriptor(secondaryMaterialRow);
    const double primaryBlendWeight = 1.0 - secondaryBlendWeight;
    const double metallic = std::lerp(static_cast<double>(primaryOpticalRow.metallic),
                                      static_cast<double>(secondaryOpticalRow.metallic), secondaryBlendWeight);
    const double porosity = std::lerp(primaryLabelDescriptor.nominalPorosity, secondaryLabelDescriptor.nominalPorosity,
                                      secondaryBlendWeight);

    const double clasticFraction = sedimentThicknessMeters > 1.0e-4
                                       ? sanitizeUnit(clasticThicknessMeters / std::max(sedimentThicknessMeters, 1.0) *
                                                      std::clamp(sedimentThicknessMeters / 25.0, 0.0, 1.0))
                                       : 0.0;
    const double evaporiteFraction = sedimentThicknessMeters > 1.0e-4
                                         ? sanitizeUnit(std::max(0.0, worldContext.evaporiteThicknessMeters) /
                                                        std::max(sedimentThicknessMeters, 1.0))
                                         : 0.0;

    const double baselineTemperatureKelvin =
        sanitizeFinite(planetaryEligible ? worldContext.surfaceTemperatureKelvin
                                         : static_cast<double>(materialSample.surfaceTemperatureKelvin),
                       288.15);
    const double waterDepthMeters =
        std::max(0.0, planetaryEligible ? worldContext.waterDepthMeters
                                        : static_cast<double>(materialSample.mobileFluidDepthMeters));
    double resolvedTemperatureKelvin = baselineTemperatureKelvin;
    double annualMeanTemperatureKelvin = baselineTemperatureKelvin;
    double seasonalTemperatureOffsetKelvin = 0.0;
    double diurnalTemperatureOffsetKelvin = 0.0;
    double precipitationSolidFraction = 0.0;
    double surfaceFrostPotential = 0.0;
    bool thermalCycleActive = false;
    if (query.thermalCycleContext.has_value() && relief != nullptr) {
        const double lapseRateKelvinPerMeter =
            (planetaryEligible && relief->planetaryCells->processFields.valid)
                ? surfaceExplorer::resolveSurfaceEnvironmentalLapseRateKelvinPerMeter(
                      relief->planetaryCells->processFields.hasAtmosphere,
                      relief->planetaryCells->processFields.environmentalLapseRateKelvinPerMeter)
                : 0.0;
        const double elevationDeltaMeters =
            planetaryEligible ? (rayHit.hitElevationMeters - worldContext.elevationMeters) : 0.0;
        annualMeanTemperatureKelvin =
            std::max(baselineTemperatureKelvin - lapseRateKelvinPerMeter * elevationDeltaMeters, 50.0);
        const auto thermalCycle = surfaceThermalCycle::evaluateSurfaceThermalCycleFromRelief(
            *relief, hitUnitCore, *query.thermalCycleContext, annualMeanTemperatureKelvin, waterDepthMeters,
            planetaryEligible ? worldContext.surfaceIceFraction : 0.0,
            planetaryEligible ? worldContext.surfaceLiquidFraction : 0.0);
        resolvedTemperatureKelvin = thermalCycle.instantaneousSurfaceTemperatureKelvin;
        seasonalTemperatureOffsetKelvin = thermalCycle.seasonalTemperatureOffsetKelvin;
        diurnalTemperatureOffsetKelvin =
            thermalCycle.diurnalTemperatureOffsetKelvin + thermalCycle.eclipseTemperatureOffsetKelvin;
        precipitationSolidFraction = thermalCycle.precipitationSolidFraction;
        surfaceFrostPotential = thermalCycle.surfaceFrostPotential;
        thermalCycleActive = true;
    }

    report.material = SurfaceInspectionMaterial{
        .primaryMaterialRowIndex = primaryMaterialRow,
        .secondaryMaterialRowIndex = secondaryMaterialRow,
        .primaryBlendWeight = primaryBlendWeight,
        .secondaryBlendWeight = secondaryBlendWeight,
        .roughness = roughness,
        .metallic = sanitizeUnit(metallic),
        .porosity = sanitizeUnit(porosity),
        .temperatureKelvin = resolvedTemperatureKelvin,
        .annualMeanTemperatureKelvin = annualMeanTemperatureKelvin,
        .seasonalTemperatureOffsetKelvin = seasonalTemperatureOffsetKelvin,
        .diurnalTemperatureOffsetKelvin = diurnalTemperatureOffsetKelvin,
        .precipitationSolidFraction = precipitationSolidFraction,
        .surfaceFrostPotential = surfaceFrostPotential,
        .thermalCycleActive = thermalCycleActive,
        .pressureBar = computeAtmosphericPressureBar(relief, rayHit.hitElevationMeters),
        .wetness = sanitizeUnit(std::max(wetness, worldContext.poreMoistureFraction)),
        .poreMoisture = sanitizeUnit(worldContext.poreMoistureFraction),
        .waterDepthMeters = waterDepthMeters,
        .snowIceDepthMeters = std::max(0.0, worldContext.snowMassKilogramsPerSquareMeter /
                                                snowpackReferenceDensityKilogramsPerCubicMeter),
        .sedimentThicknessMeters = sedimentThicknessMeters,
        .soilThicknessMeters = std::max(0.0, worldContext.soilThicknessMeters),
        .bedrockHardness = bedrockHardness,
        .maficSilicateFraction = sanitizeUnit(worldContext.basaltFraction),
        .felsicSilicateFraction = sanitizeUnit(worldContext.felsicFraction),
        .clasticFraction = clasticFraction,
        .carbonateFraction = sanitizeUnit(worldContext.carbonateFraction),
        .evaporiteFraction = evaporiteFraction,
        .surfaceIronFraction = sanitizeUnit(worldContext.surfaceIronFraction),
        .exposedStratigraphyAvailable = report.material.exposedStratigraphyAvailable,
    };

    // Evaluate SurfaceAnchorSlot (#666) at hit point.
    report.geology.anchorSlot = evaluateInspectionAnchorSlot(
        truthSample, multiscaleContext, rayHit.hitWorldPositionMeters, rayHit.surfaceNormalWorldUnit, slopeTangent,
        rayHit.curvaturePerMeter, bedrockHardness, strataContrast, report.material.wetness,
        report.material.carbonateFraction, report.geology.fields.aridityIndex,
        report.geology.fields.runoffCubicMetersPerSecond, report.geology.fields.brittleDamage, report.worldSeed,
        report.location.meshLevelOfDetailBand);

    // Populate Section 4: @catalog / @sandbox isolation and reproduction keys.
    const terrainArchetypes::ArchetypeIdentifier dominantArchetype = report.geology.archetypeWeights.front().identifier;
    report.isolation.mesoRecipeName =
        !report.geology.liveMeso.nearestCatalogRecipeName.empty()
            ? report.geology.liveMeso.nearestCatalogRecipeName
            : (!report.geology.liveMeso.recipeLabel.empty()
                   ? report.geology.liveMeso.recipeLabel
                   : std::string(terrainArchetypes::archetypeIdentifierStableKey(dominantArchetype)));
    report.isolation.catalogSpecimenIdentifier = !report.geology.liveMeso.catalogSpecimenIdentifier.empty()
                                                     ? report.geology.liveMeso.catalogSpecimenIdentifier
                                                     : std::string(defaultCatalogSpecimenForArchetypeAndMaterial(
                                                           dominantArchetype, report.material.primaryMaterialRowIndex,
                                                           report.geology.anchorSlot.bandAOverhangActive));
    report.isolation.sandboxSceneIdentifier =
        !query.activeSandboxSceneIdentifier.empty()
            ? std::string(query.activeSandboxSceneIdentifier)
            : std::string(defaultSandboxSceneIdentifierForArchetype(dominantArchetype));
    report.isolation.catalogMatterClassArgument =
        std::format("--matter-class {}", static_cast<unsigned>(report.material.primaryMaterialRowIndex));
    report.isolation.reproduction =
        std::format("seed={} lat={:.4f} lon={:.4f} alt={:.1f} yaw={:.3f} pitch={:.3f}", report.worldSeed,
                    report.camera.latitudeDegrees, report.camera.longitudeDegrees, report.camera.altitudeMeters,
                    report.camera.yawRadians, report.camera.pitchRadians);

    return report;
}

} // namespace derivean::engine::surfaceInspection
