#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "terrain-archetypes/TerrainArchetypeTestHelpers.hpp"
#include "terrain-archetypes/fn/BuildPlanetArchetypeCatalog.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalDetail.hpp"
#include "terrain-archetypes/fn/EvaluateLocalFeatureArchetype.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/InternalHumusCanopyFloorDetail.hpp"
#include "terrain-archetypes/fn/InternalHumusCanopyFloorField.hpp"
#include "terrain-archetypes/fn/InternalHumusCanopyFloorProjection.hpp"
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

[[nodiscard]] inline bool verifyHumusCanopyFloorArchetype(const simulation::planetColumns::PlanetColumns& baseColumns,
                                                          core::WorkQueue& fourThreadQueue) {
    using namespace terrainArchetypes;

    // 1. Regional classification: moist vegetated foothills vs arid, bare, alpine, glacial, and karst sites.
    WorldArchetypeContext forestContext{};
    forestContext.unitDirection = core::normalizeVector(core::Vector3Double{0.60, 0.48, 0.64});
    forestContext.planetRadiusMeters = defaultPlanetRadiusMeters;
    forestContext.elevationMeters = forestContext.solidSeabedElevationMeters = 240.0;
    forestContext.surfaceTemperatureKelvin = 287.5;
    forestContext.soilThicknessMeters = 1.15;
    forestContext.poreMoistureFraction = 0.45;
    forestContext.crustalTotalThicknessMeters = 33'500.0;
    forestContext.basaltFraction = 0.24;
    forestContext.felsicFraction = 0.72;
    forestContext.carbonateFraction = 0.04;
    forestContext.brittleDamage = 0.04;
    forestContext.localSlopeGradient = 0.03;
    forestContext.coarseSiliciclasticThicknessMeters = forestContext.fineSiliciclasticThicknessMeters = 6.0;
    forestContext.carbonateThicknessMeters = 2.0;
    forestContext.sedimentLithificationFraction = 0.30;
    forestContext.vegetationCarbonKilogramsPerSquareMeter = 4.2;
    forestContext.budykoAridityIndex = 0.62;
    forestContext.runoffDischargeCubicMetersPerSecond = 52.0;
    forestContext.planetSeed = 202604U;
    forestContext.columnIndex = 88U;
    forestContext.worldPositionMeters = makeRadialQueryPosition(forestContext, 0.0);

    const RegionalArchetypeWeights forestWeights = evaluateRegionalArchetype(forestContext);
    const ArchetypeCompositeSample farCompositeSample =
        evaluateArchetypeHierarchy(forestContext.worldPositionMeters, forestContext, {}, {2U, 64.0, 200.0, 0.5, 0.05});
    const auto withEdits = [&](auto mutator) {
        WorldArchetypeContext copy = forestContext;
        mutator(copy);
        return evaluateRegionalArchetype(copy).primaryIdentifier;
    };
    const bool classificationValid = forestWeights.primaryIdentifier == ArchetypeIdentifier::HumusCanopyFloor &&
                                     !forestWeights.isFallback && farCompositeSample.instances.empty() &&
                                     withEdits([](auto& context) {
                                         context.budykoAridityIndex = 2.35;
                                     }) == ArchetypeIdentifier::Fallback &&
                                     withEdits([](auto& context) {
                                         context.vegetationCarbonKilogramsPerSquareMeter = 0.05;
                                     }) == ArchetypeIdentifier::Fallback &&
                                     withEdits([](auto& context) {
                                         context.carbonateThicknessMeters = 140.0;
                                         context.carbonateFraction = 0.78;
                                         context.sedimentLithificationFraction = 0.85;
                                     }) == ArchetypeIdentifier::CarbonateCascadeTerrace &&
                                     withEdits([](auto& context) {
                                         context.elevationMeters = 2'150.0;
                                         context.crustalTotalThicknessMeters = 46'000.0;
                                         context.brittleDamage = 0.42;
                                     }) == ArchetypeIdentifier::OrogenicFoldBelt &&
                                     withEdits([](auto& context) {
                                         context.surfaceTemperatureKelvin = 258.0;
                                         context.surfaceIceFraction = 0.85;
                                         context.glacialErosionDepthMeters = 180.0;
                                     }) == ArchetypeIdentifier::GlacialCryosphereTrough;
    if (!classificationValid) {
        return false;
    }

    // 2. Rolling hills + incised drainage + pit-and-mound field >= 65 m relief anchored >= +6.5 m, replay, invariants.
    WorldArchetypeContext snowyCheckContext = forestContext;
    snowyCheckContext.surfaceTemperatureKelvin = 271.5;
    snowyCheckContext.snowMassKilogramsPerSquareMeter = 320.0;
    core::Vector3Double eastTangent{}, northTangent{};
    core::computeLocalEastNorthTangents(forestContext.unitDirection, eastTangent, northTangent);
    double minimumReliefMeters = std::numeric_limits<double>::infinity();
    double maximumReliefMeters = -std::numeric_limits<double>::infinity();
    core::Vector3Double foundCutBankDirection = forestContext.unitDirection;
    core::Vector3Double foundStreamDirection = forestContext.unitDirection;
    double highestCutBankMask = 0.0, highestStreamMask = 0.0, highestGravelBarMask = 0.0;
    double highestMoundMask = 0.0, highestPitMask = 0.0;
    const auto basis = terrainArchetypes::detail::buildGlobalSeededRotationBasis(
        forestContext.planetSeed ^ terrainArchetypes::detail::humusCanopyFloorBasisSeedSalt);
    const auto frames = terrainArchetypes::detail::buildGlobalIcosahedralAxisFrames(
        forestContext.planetSeed ^ terrainArchetypes::detail::humusCanopyFloorFrameSeedSalt);

    const auto offsetDirection = [&](int eastMeters, int northMeters) noexcept {
        return core::normalizeVector(core::addVectors(
            forestContext.unitDirection,
            core::addVectors(
                core::scaleVector(eastTangent, static_cast<double>(eastMeters) / forestContext.planetRadiusMeters),
                core::scaleVector(northTangent, static_cast<double>(northMeters) / forestContext.planetRadiusMeters))));
    };
    const ArchetypeLodContext fineBudget{.horizontalFilterWidthMeters = 1.0};
    for (int offsetNorth = -1'050; offsetNorth <= 1'050; offsetNorth += 30) {
        for (int offsetEast = -1'050; offsetEast <= 1'050; offsetEast += 30) {
            const core::Vector3Double shiftedDirection = offsetDirection(offsetEast, offsetNorth);
            const core::Vector3Double queryPoint =
                core::scaleVector(shiftedDirection, forestContext.planetRadiusMeters + forestContext.elevationMeters);
            const LocalFeatureArchetypeResult firstSample =
                evaluateLocalFeatureArchetype(queryPoint, snowyCheckContext, forestWeights, fineBudget);
            if (firstSample !=
                    evaluateLocalFeatureArchetype(queryPoint, snowyCheckContext, forestWeights, fineBudget) ||
                firstSample.volume.bareBedrockExposure != 0.0f || firstSample.volume.snowCapThicknessMeters != 0.0f ||
                firstSample.volume.threeDimensionalDetailAmplitudeMeters > 1.8f) {
                std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: HumusCanopyFloor invariants failed\n");
                return false;
            }
            const double reliefDeltaMeters = -firstSample.volume.signedDistanceMeters;
            minimumReliefMeters = std::min(minimumReliefMeters, reliefDeltaMeters);
            maximumReliefMeters = std::max(maximumReliefMeters, reliefDeltaMeters);
            const auto pointSample = terrainArchetypes::detail::evaluateHumusCanopyFloorPoint(
                shiftedDirection, forestContext, 0.5, basis, frames);
            if (pointSample.cutBankWallMask > highestCutBankMask && pointSample.streamWaterMask < 0.05) {
                highestCutBankMask = pointSample.cutBankWallMask;
                foundCutBankDirection = shiftedDirection;
            }
            if (pointSample.streamWaterMask > highestStreamMask) {
                highestStreamMask = pointSample.streamWaterMask;
                foundStreamDirection = shiftedDirection;
            }
            highestGravelBarMask = std::max(highestGravelBarMask, pointSample.gravelBarMask);
            highestMoundMask = std::max(highestMoundMask, pointSample.moundKnollMask);
            highestPitMask = std::max(highestPitMask, pointSample.cradlePitMask);
        }
    }
    if (!(minimumReliefMeters >= 6.5 && (maximumReliefMeters - minimumReliefMeters) >= 65.0 &&
          highestCutBankMask > 0.55 && highestStreamMask > 0.85 && highestGravelBarMask > 0.55 &&
          highestMoundMask > 0.55 && highestPitMask > 0.55)) {
        return false;
    }

    // 3. Band A 3D detail Nyquist & derivative gates: |delta| <= 1.25 m, |d/dy| <= 0.35, zero on stream & Band B.
    const double cutBankMacroElevation =
        forestContext.elevationMeters + terrainArchetypes::detail::evaluateHumusCanopyFloorPoint(
                                            foundCutBankDirection, forestContext, 0.5, basis, frames)
                                            .reliefMeters;
    double maximumDetailMagnitude = 0.0, maximumVerticalDerivative = 0.0;
    for (int offsetStep = -12; offsetStep <= 12; ++offsetStep) {
        const double queryElevation = cutBankMacroElevation + 0.5 * static_cast<double>(offsetStep);
        const double deltaCenter = evaluateArchetypeThreeDimensionalSignedDistanceDelta(
            core::scaleVector(foundCutBankDirection, forestContext.planetRadiusMeters + queryElevation), queryElevation,
            cutBankMacroElevation, forestContext, forestWeights, 0.5);
        const double deltaAbove = evaluateArchetypeThreeDimensionalSignedDistanceDelta(
            core::scaleVector(foundCutBankDirection, forestContext.planetRadiusMeters + queryElevation + 0.25),
            queryElevation + 0.25, cutBankMacroElevation, forestContext, forestWeights, 0.5);
        maximumDetailMagnitude = std::max(maximumDetailMagnitude, std::abs(deltaCenter));
        maximumVerticalDerivative = std::max(maximumVerticalDerivative, std::abs(deltaAbove - deltaCenter) / 0.25);
    }
    const double streamElevation =
        forestContext.elevationMeters + terrainArchetypes::detail::evaluateHumusCanopyFloorPoint(
                                            foundStreamDirection, forestContext, 0.5, basis, frames)
                                            .reliefMeters;
    if (!(maximumDetailMagnitude > 0.08 && maximumDetailMagnitude <= 1.25 && maximumVerticalDerivative <= 0.35 &&
          std::abs(evaluateArchetypeThreeDimensionalSignedDistanceDelta(
              core::scaleVector(foundStreamDirection, forestContext.planetRadiusMeters + streamElevation),
              streamElevation, streamElevation, forestContext, forestWeights, 0.5)) < 1.0e-6 &&
          std::abs(evaluateArchetypeThreeDimensionalSignedDistanceDelta(
              core::scaleVector(foundCutBankDirection, forestContext.planetRadiusMeters + cutBankMacroElevation),
              cutBankMacroElevation, cutBankMacroElevation, forestContext, forestWeights, 6.5)) < 1.0e-6)) {
        return false;
    }

    // 4. Optics: matte moss mounds, russet-humus pits, O -> B soil cut-bank contrast, damp gravel bar, mirror brook.
    const auto sampleMatter = [&](double offsetMeters, double upwardCosine,
                                  terrainArchetypes::detail::HumusCanopyFloorPointSample pointSample) {
        return terrainArchetypes::detail::projectHumusCanopyFloorSurfaceMatter(
            makeRadialQueryPosition(forestContext, offsetMeters), forestContext.elevationMeters + offsetMeters,
            upwardCosine, pointSample, forestContext);
    };
    const auto mound = sampleMatter(35.0, 0.96, {.moundKnollMask = 1.0});
    const auto pit = sampleMatter(32.0, 0.96, {.cradlePitMask = 1.0});
    const auto horizonO = sampleMatter(
        21.6, 0.72, {.gullyRimElevationOffsetMeters = 22.0, .cutBankWallMask = 1.0, .gullyBankZoneMask = 1.0});
    const auto horizonB = sampleMatter(
        16.0, 0.72, {.gullyRimElevationOffsetMeters = 22.0, .cutBankWallMask = 1.0, .gullyBankZoneMask = 1.0});
    const auto gravel = sampleMatter(10.0, 0.94, {.gravelBarMask = 1.0});
    const auto stream = sampleMatter(9.0, 0.99, {.streamWaterMask = 1.0, .streamShallowFactor = 0.20});
    if (!(mound.linearAlbedoRgb.g > mound.linearAlbedoRgb.r && mound.roughness >= 0.88f &&
          mound.wetnessFraction == 0.0f &&
          mound.primaryMatterClass == surfaceVolumetricTerrain::volumetricMatterOrganicTurfMoss &&
          pit.linearAlbedoRgb.r > pit.linearAlbedoRgb.g && pit.roughness >= 0.86f &&
          horizonB.linearAlbedoRgb.r > horizonO.linearAlbedoRgb.r * 1.8f &&
          horizonB.linearAlbedoRgb.r > horizonB.linearAlbedoRgb.g && gravel.roughness <= 0.38f &&
          gravel.wetnessFraction >= 0.65f && stream.roughness <= 0.08f && stream.wetnessFraction >= 0.95f &&
          stream.primaryMatterClass != surfaceVolumetricTerrain::volumetricMatterOrganicTurfMoss &&
          mound.bareBedrockExposure == 0.0f)) {
        return false;
    }

    // 5. Planet catalog pin selection lands HumusCanopyFloor pins on lushest moist deep-soil lowlands (1T == NT).
    auto forestColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(baseColumns);
    forestColumns->revision = baseColumns.revision + 75U;
    forestColumns->surfaceTemperatureKelvin.assign(forestColumns->columnCount(), 287.0);
    forestColumns->surfaceLiquidFraction.assign(forestColumns->columnCount(), 0.0);
    forestColumns->waterMassKilograms.assign(forestColumns->columnCount(), 0.0);
    forestColumns->crustalTotalThicknessMeters.assign(forestColumns->columnCount(), 33'500.0);
    std::uint32_t expectedBestColumn = 0U;
    double highestBiomass = -1.0;
    for (std::uint32_t columnIndex = 0U; columnIndex < forestColumns->columnCount(); ++columnIndex) {
        const double areaSquareMeters = std::max(forestColumns->grid->cellAreasSquareMeters[columnIndex], 1.0);
        const auto& direction = forestColumns->grid->cellDirections[columnIndex];
        const bool isWoodlandBelt = direction.coordinateY > -0.35 && direction.coordinateY < 0.35;
        forestColumns->elevationMeters[columnIndex] = isWoodlandBelt ? 240.0 : -400.0;
        const double vegetationDensity =
            isWoodlandBelt
                ? (1.2 + 2.4 * (0.35 - std::abs(direction.coordinateY)) + 1.8 * std::max(0.0, direction.coordinateX))
                : 0.0;
        forestColumns->vegetationCarbonMassKilograms[columnIndex] = areaSquareMeters * vegetationDensity;
        forestColumns->soilRegolithMassKilograms[columnIndex] =
            isWoodlandBelt
                ? areaSquareMeters * simulation::planetColumns::soilRegolithDensityKilogramsPerCubicMeter * 1.1
                : 0.0;
        if (isWoodlandBelt && vegetationDensity > highestBiomass) {
            highestBiomass = vegetationDensity;
            expectedBestColumn = columnIndex;
        }
    }
    const PlanetArchetypeCatalog catalogSingle = buildPlanetArchetypeCatalog(*forestColumns, {}, {}, nullptr);
    const PlanetArchetypeCatalog catalogFour = buildPlanetArchetypeCatalog(*forestColumns, {}, {}, &fourThreadQueue);
    const auto& forestSummary =
        catalogSingle.summaries[archetypeIdentifierIndex(ArchetypeIdentifier::HumusCanopyFloor)];
    const bool sawTopForestPin =
        std::any_of(catalogSingle.pins.begin(), catalogSingle.pins.end(), [&](const auto& pin) {
            return pin.identifier == ArchetypeIdentifier::HumusCanopyFloor && pin.columnIndex == expectedBestColumn;
        });
    return catalogSingle == catalogFour && forestSummary.columnCount > 0U && forestSummary.pinCount >= 1U &&
           sawTopForestPin;
}

} // namespace derivean::engine::test::detail
