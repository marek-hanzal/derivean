#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "terrain-archetypes/TerrainArchetypeTestHelpers.hpp"
#include "terrain-archetypes/fn/BuildPlanetArchetypeCatalog.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeHierarchy.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalDetail.hpp"
#include "terrain-archetypes/fn/EvaluateLocalFeatureArchetype.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/InternalBolideAndAreniteProjections.hpp"
#include "terrain-archetypes/fn/InternalBolideImpactField.hpp"
#include "vector/fn/SphericalGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <memory>

namespace derivean::engine::test::detail {

[[nodiscard]] inline bool verifyBolideImpactFieldArchetype(const simulation::planetColumns::PlanetColumns& baseColumns,
                                                           core::WorkQueue& fourThreadQueue) {
    using namespace terrainArchetypes;

    // 1. Classification contract: dry brittle-damaged crust -> BolideImpactField; low-damage dry plain -> Fallback;
    //    never steals alpine fold belts, glaciers, canyons, or forested lowlands.
    WorldArchetypeContext impactContext{.unitDirection = core::normalizeVector(core::Vector3Double{0.58, -0.47, 0.66}),
                                        .planetRadiusMeters = defaultPlanetRadiusMeters,
                                        .elevationMeters = 420.0,
                                        .solidSeabedElevationMeters = 420.0,
                                        .surfaceTemperatureKelvin = 284.0,
                                        .soilThicknessMeters = 1.25,
                                        .crustalTotalThicknessMeters = 29'500.0,
                                        .basaltFraction = 0.52,
                                        .felsicFraction = 0.48,
                                        .brittleDamage = 0.82,
                                        .localSlopeGradient = 0.04,
                                        .budykoAridityIndex = 7.5,
                                        .planetSeed = 202604U,
                                        .columnIndex = 104U};
    impactContext.worldPositionMeters = makeRadialQueryPosition(impactContext, 0.0);

    const RegionalArchetypeWeights impactWeights = evaluateRegionalArchetype(impactContext);
    auto classifyWithEdits = [&](auto mutator) {
        WorldArchetypeContext copy = impactContext;
        mutator(copy);
        return evaluateRegionalArchetype(copy).primaryIdentifier;
    };
    if (impactWeights.primaryIdentifier != ArchetypeIdentifier::BolideImpactField || impactWeights.isFallback ||
        classifyWithEdits([](auto& context) {
            context.brittleDamage = 0.05;
        }) != ArchetypeIdentifier::Fallback ||
        classifyWithEdits([](auto& context) {
            context.elevationMeters = 2'150.0;
            context.crustalTotalThicknessMeters = 46'000.0;
            context.vegetationCarbonKilogramsPerSquareMeter = 0.40;
        }) != ArchetypeIdentifier::OrogenicFoldBelt ||
        classifyWithEdits([](auto& context) {
            context.surfaceTemperatureKelvin = 258.0;
            context.surfaceIceFraction = 0.85;
            context.glacialErosionDepthMeters = 180.0;
        }) != ArchetypeIdentifier::GlacialCryosphereTrough ||
        classifyWithEdits([](auto& context) {
            context.coarseSiliciclasticThicknessMeters = 140.0;
            context.fineSiliciclasticThicknessMeters = 140.0;
            context.sedimentLithificationFraction = 0.88;
        }) != ArchetypeIdentifier::StratifiedFluvialIncision) {
        std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: BolideImpactField regional classification failed\n");
        return false;
    }

    // 2. Macro crater relief span, raised rims, central uplift, radial slump roughness, zero-NaN bounds, determinism.
    core::Vector3Double eastTangent{}, northTangent{};
    core::computeLocalEastNorthTangents(impactContext.unitDirection, eastTangent, northTangent);
    const auto& frames = terrainArchetypes::detail::buildGlobalIcosahedralAxisFrames(
        impactContext.planetSeed ^ terrainArchetypes::detail::bolideImpactFrameSeedSalt);

    double minimumReliefMeters = std::numeric_limits<double>::infinity();
    double maximumReliefMeters = -std::numeric_limits<double>::infinity();
    double horizonMinimumMeters = std::numeric_limits<double>::infinity();
    double horizonMaximumMeters = -std::numeric_limits<double>::infinity();
    double maximumCentralUpliftMask = 0.0, maximumRadialRidgeMask = 0.0, maximumSlumpChuteMask = 0.0;
    double maximumTerraceBenchMask = 0.0, highestRimScarpMask = 0.0;
    core::Vector3Double steepestRimDirection = impactContext.unitDirection;
    const ArchetypeLodContext fineLod{.lodLevel = 0U, .tileEdgeMeters = 16.0, .horizontalFilterWidthMeters = 0.5};

    for (int offsetNorth = -4'800; offsetNorth <= 4'800; offsetNorth += 192) {
        for (int offsetEast = -4'800; offsetEast <= 4'800; offsetEast += 192) {
            const core::Vector3Double shiftedDirection = core::normalizeVector(core::addVectors(
                impactContext.unitDirection,
                core::addVectors(
                    core::scaleVector(eastTangent, static_cast<double>(offsetEast) / impactContext.planetRadiusMeters),
                    core::scaleVector(northTangent,
                                      static_cast<double>(offsetNorth) / impactContext.planetRadiusMeters))));
            const core::Vector3Double queryPoint =
                core::scaleVector(shiftedDirection, impactContext.planetRadiusMeters + impactContext.elevationMeters);
            const LocalFeatureArchetypeResult firstSample =
                evaluateLocalFeatureArchetype(queryPoint, impactContext, impactWeights, fineLod);
            if (firstSample != evaluateLocalFeatureArchetype(queryPoint, impactContext, impactWeights, fineLod) ||
                !std::isfinite(firstSample.volume.signedDistanceMeters) ||
                !std::isfinite(firstSample.volume.roughness)) {
                std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: BolideImpactField determinism/finite failed\n");
                return false;
            }
            const double reliefDeltaMeters = -firstSample.volume.signedDistanceMeters;
            minimumReliefMeters = std::min(minimumReliefMeters, reliefDeltaMeters);
            maximumReliefMeters = std::max(maximumReliefMeters, reliefDeltaMeters);

            const auto pointSample =
                terrainArchetypes::detail::evaluateBolideImpactPoint(shiftedDirection, impactContext, 1.0, frames);
            maximumCentralUpliftMask = std::max(maximumCentralUpliftMask, pointSample.centralUpliftMask);
            maximumRadialRidgeMask = std::max(maximumRadialRidgeMask, pointSample.radialRidgeCrestMask);
            maximumSlumpChuteMask = std::max(maximumSlumpChuteMask, pointSample.slumpChuteTalusMask);
            maximumTerraceBenchMask = std::max(maximumTerraceBenchMask, pointSample.terraceBenchMask);
            if (pointSample.rimScarpMask > highestRimScarpMask && pointSample.craterFloorMask < 0.05) {
                highestRimScarpMask = pointSample.rimScarpMask;
                steepestRimDirection = shiftedDirection;
            }
            const auto horizonSample =
                terrainArchetypes::detail::evaluateBolideImpactPoint(shiftedDirection, impactContext, 4'096.0, frames);
            if (!std::isfinite(horizonSample.reliefMeters)) {
                return false;
            }
            horizonMinimumMeters = std::min(horizonMinimumMeters, horizonSample.reliefMeters);
            horizonMaximumMeters = std::max(horizonMaximumMeters, horizonSample.reliefMeters);
        }
    }

    const double fineSpanMeters = maximumReliefMeters - minimumReliefMeters;
    const double horizonSpanMeters = horizonMaximumMeters - horizonMinimumMeters;
    if (!(fineSpanMeters >= 280.0 && horizonSpanMeters >= 180.0 && maximumCentralUpliftMask > 0.65 &&
          maximumRadialRidgeMask > 0.50 && maximumSlumpChuteMask > 0.50 && maximumTerraceBenchMask > 0.25 &&
          highestRimScarpMask > 0.55)) {
        std::fprintf(stderr,
                     "[FAIL] TerrainArchetypeTests: BolideImpactField morphology/relief invalid "
                     "(fineSpan=%.1fm horizonSpan=%.1fm peak=%.2f ridge=%.2f chute=%.2f terrace=%.2f rim=%.2f)\n",
                     fineSpanMeters, horizonSpanMeters, maximumCentralUpliftMask, maximumRadialRidgeMask,
                     maximumSlumpChuteMask, maximumTerraceBenchMask, highestRimScarpMask);
        return false;
    }

    // 3. ArchetypeLodContext self-gating: 3D overhangs active near rim at LOD 0, strictly 0 at LOD 3 & 524 km;
    //    zero micro-clutter allocations beyond cutoff.
    const auto rimPointSample =
        terrainArchetypes::detail::evaluateBolideImpactPoint(steepestRimDirection, impactContext, 0.5, frames);
    const double rimElevationMeters = impactContext.elevationMeters + rimPointSample.reliefMeters;
    const core::Vector3Double rimWorldPosition =
        core::scaleVector(steepestRimDirection, impactContext.planetRadiusMeters + rimElevationMeters);
    const LocalFeatureArchetypeResult nearRimSample = evaluateLocalFeatureArchetype(
        rimWorldPosition, impactContext, impactWeights,
        ArchetypeLodContext{.lodLevel = 0U, .tileEdgeMeters = 16.0, .horizontalFilterWidthMeters = 0.25});
    const LocalFeatureArchetypeResult lodThreeRimSample = evaluateLocalFeatureArchetype(
        rimWorldPosition, impactContext, impactWeights,
        ArchetypeLodContext{.lodLevel = 3U, .tileEdgeMeters = 128.0, .horizontalFilterWidthMeters = 2.0});
    const ArchetypeCompositeSample farComposite =
        evaluateArchetypeHierarchy(rimWorldPosition, impactContext, LiveArchetypeEvents{},
                                   ArchetypeLodContext{.lodLevel = 14U,
                                                       .tileEdgeMeters = 262'144.0,
                                                       .distanceToObserverMeters = 524'288.0,
                                                       .horizontalFilterWidthMeters = 4'096.0,
                                                       .metersPerPixel = 480.0});
    const double nearThreeDimensionalDelta = evaluateArchetypeThreeDimensionalSignedDistanceDelta(
        rimWorldPosition, rimElevationMeters, rimElevationMeters, impactContext, impactWeights, 0.25);
    const double farThreeDimensionalDelta = evaluateArchetypeThreeDimensionalSignedDistanceDelta(
        rimWorldPosition, rimElevationMeters, rimElevationMeters, impactContext, impactWeights, 4.0);
    if (!(nearRimSample.volume.threeDimensionalDetailAmplitudeMeters > 0.10f &&
          lodThreeRimSample.volume.threeDimensionalDetailAmplitudeMeters == 0.0f &&
          farComposite.volume.threeDimensionalDetailAmplitudeMeters == 0.0f && farComposite.instances.empty() &&
          std::abs(nearThreeDimensionalDelta) <= 1.85 && std::abs(farThreeDimensionalDelta) < 1.0e-6)) {
        std::fprintf(stderr,
                     "[FAIL] TerrainArchetypeTests: BolideImpactField LOD self-gating failed "
                     "(nearAmp=%.2f lod3Amp=%.2f farDelta=%.4f)\n",
                     nearRimSample.volume.threeDimensionalDetailAmplitudeMeters,
                     lodThreeRimSample.volume.threeDimensionalDetailAmplitudeMeters, farThreeDimensionalDelta);
        return false;
    }

    // 4. Authoritative mineralogy responsiveness: steep shock-excavated bedrock > crater-floor regolith brightness,
    //    and carbonate > felsic > mafic bedrock albedo ordering.
    auto makeCompositionContext = [&](double basalt, double felsic, double carbonate) {
        WorldArchetypeContext copy = impactContext;
        copy.basaltFraction = basalt;
        copy.felsicFraction = felsic;
        copy.carbonateFraction = carbonate;
        return copy;
    };
    const auto rimBedrock = terrainArchetypes::detail::projectBolideImpactSurfaceMatter(
        rimWorldPosition, rimElevationMeters, 0.55, {.rimScarpMask = 0.95}, impactContext);
    const auto floorRegolith = terrainArchetypes::detail::projectBolideImpactSurfaceMatter(
        rimWorldPosition, rimElevationMeters - 120.0, 0.98, {.craterFloorMask = 0.95}, impactContext);
    const auto chuteTalus = terrainArchetypes::detail::projectBolideImpactSurfaceMatter(
        rimWorldPosition, rimElevationMeters - 40.0, 0.80, {.slumpChuteTalusMask = 0.95}, impactContext);
    const auto maficBedrock = terrainArchetypes::detail::projectBolideImpactSurfaceMatter(
        rimWorldPosition, rimElevationMeters, 0.55, {.rimScarpMask = 0.95}, makeCompositionContext(0.94, 0.06, 0.0));
    const auto felsicBedrock = terrainArchetypes::detail::projectBolideImpactSurfaceMatter(
        rimWorldPosition, rimElevationMeters, 0.55, {.rimScarpMask = 0.95}, makeCompositionContext(0.06, 0.94, 0.0));
    const auto carbonateBedrock = terrainArchetypes::detail::projectBolideImpactSurfaceMatter(
        rimWorldPosition, rimElevationMeters, 0.55, {.rimScarpMask = 0.95}, makeCompositionContext(0.04, 0.06, 0.90));

    if (!(rimBedrock.linearAlbedoRgb.r > floorRegolith.linearAlbedoRgb.r &&
          chuteTalus.primaryMatterClass == surfaceVolumetricTerrain::volumetricMatterTalusScree &&
          carbonateBedrock.linearAlbedoRgb.r > felsicBedrock.linearAlbedoRgb.r &&
          felsicBedrock.linearAlbedoRgb.r > maficBedrock.linearAlbedoRgb.r)) {
        std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: BolideImpactField mineralogy optics ordering failed\n");
        return false;
    }

    // 5. Planet catalog pin selection lands BolideImpactField pins on highest-damage dry highland columns (1T == 4T).
    auto impactColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(baseColumns);
    impactColumns->revision = baseColumns.revision + 88U;
    impactColumns->surfaceTemperatureKelvin.assign(impactColumns->columnCount(), 282.0);
    impactColumns->surfaceLiquidFraction.assign(impactColumns->columnCount(), 0.0);
    impactColumns->waterMassKilograms.assign(impactColumns->columnCount(), 0.0);
    impactColumns->crustalTotalThicknessMeters.assign(impactColumns->columnCount(), 29'500.0);
    std::uint32_t expectedBestColumn = 0U;
    double highestDamage = -1.0;
    for (std::uint32_t columnIndex = 0U; columnIndex < impactColumns->columnCount(); ++columnIndex) {
        const auto& direction = impactColumns->grid->cellDirections[columnIndex];
        const bool isHighland = direction.coordinateY < -0.20;
        impactColumns->elevationMeters[columnIndex] = isHighland ? 420.0 : -400.0;
        const double damage =
            isHighland ? std::clamp(0.45 + 0.45 * std::max(0.0, direction.coordinateX), 0.0, 0.95) : 0.0;
        impactColumns->brittleDamage[columnIndex] = damage;
        if (isHighland && damage > highestDamage) {
            highestDamage = damage;
            expectedBestColumn = columnIndex;
        }
    }
    const PlanetArchetypeCatalog catalogSingle = buildPlanetArchetypeCatalog(*impactColumns, {}, {}, nullptr);
    const PlanetArchetypeCatalog catalogFour = buildPlanetArchetypeCatalog(*impactColumns, {}, {}, &fourThreadQueue);
    const auto& impactSummary =
        catalogSingle.summaries[archetypeIdentifierIndex(ArchetypeIdentifier::BolideImpactField)];
    const bool sawBestPin = std::any_of(catalogSingle.pins.begin(), catalogSingle.pins.end(), [&](const auto& pin) {
        return pin.identifier == ArchetypeIdentifier::BolideImpactField && pin.columnIndex == expectedBestColumn;
    });
    if (!(catalogSingle == catalogFour && impactSummary.columnCount > 0U && impactSummary.pinCount >= 1U &&
          sawBestPin)) {
        std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: BolideImpactField catalog pin selection failed\n");
        return false;
    }
    return true;
}

} // namespace derivean::engine::test::detail
