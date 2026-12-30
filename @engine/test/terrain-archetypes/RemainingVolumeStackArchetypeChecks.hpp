#pragma once

#include "terrain-archetypes/FlagshipVolumeStackArchetypeChecks.hpp"
#include "terrain-archetypes/constant/GeologicalVolumeStackConstants.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"
#include "terrain-archetypes/fn/EvaluateGeologicalVolumeStack.hpp"
#include "terrain-archetypes/fn/InternalGeologicalBandBProjection.hpp"
#include "terrain-archetypes/fn/InternalGeologicalColumnMacroCoupling.hpp"
#include "terrain-archetypes/fn/PrepareGeologicalColumnStack.hpp"
#include "terrain-archetypes/fn/ResolveArchetypeGeologicalStackRecipe.hpp"
#include "terrain-archetypes/fn/WarpStratigraphicSpace3D.hpp"
#include "terrain-archetypes/schema/ArchetypeCachedPointSample.hpp"
#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/fn/SphericalGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::engine::test::detail {

[[nodiscard]] inline terrainArchetypes::WorldArchetypeContext makeRemainingMigratedContext(
    terrainArchetypes::ArchetypeIdentifier identifier) noexcept {
    using namespace terrainArchetypes;
    WorldArchetypeContext context = makeFlagshipWorldContext(ArchetypeIdentifier::OrogenicFoldBelt);
    context.planetSeed = 6032026ULL;
    context.glacialErosionDepthMeters = 0.0;
    context.surfaceIceFraction = 0.0;
    context.snowMassKilogramsPerSquareMeter = 0.0;
    if (identifier == ArchetypeIdentifier::BolideImpactField) {
        context.elevationMeters = context.solidSeabedElevationMeters = 460.0;
        context.crustalTotalThicknessMeters = 30'000.0;
        context.surfaceTemperatureKelvin = 285.0;
        context.brittleDamage = 0.84;
        context.localSlopeGradient = 0.14;
        context.budykoAridityIndex = 7.5;
        context.vegetationCarbonKilogramsPerSquareMeter = 0.0;
    } else if (identifier == ArchetypeIdentifier::GlacialCryosphereTrough) {
        context.elevationMeters = context.solidSeabedElevationMeters = 780.0;
        context.surfaceTemperatureKelvin = 254.0;
        context.surfaceIceFraction = 0.94;
        context.snowMassKilogramsPerSquareMeter = 650.0;
        context.glacialErosionDepthMeters = 280.0;
        context.brittleDamage = 0.34;
        context.localSlopeGradient = 0.18;
        context.vegetationCarbonKilogramsPerSquareMeter = 0.0;
    } else if (identifier == ArchetypeIdentifier::CarbonateCascadeTerrace) {
        context.elevationMeters = context.solidSeabedElevationMeters = 360.0;
        context.surfaceTemperatureKelvin = 291.5;
        context.carbonateThicknessMeters = 150.0;
        context.carbonateFraction = 0.80;
        context.coarseSiliciclasticThicknessMeters = 16.0;
        context.fineSiliciclasticThicknessMeters = 12.0;
        context.poreMoistureFraction = 0.62;
        context.runoffDischargeCubicMetersPerSecond = 210.0;
        context.budykoAridityIndex = 0.85;
        context.localSlopeGradient = 0.06;
    } else {
        context.elevationMeters = context.solidSeabedElevationMeters = 240.0;
        context.surfaceTemperatureKelvin = 287.0;
        context.soilThicknessMeters = 1.20;
        context.poreMoistureFraction = 0.52;
        context.vegetationCarbonKilogramsPerSquareMeter = 4.1;
        context.budykoAridityIndex = 0.70;
        context.runoffDischargeCubicMetersPerSecond = 88.0;
        context.localSlopeGradient = 0.05;
    }
    context.worldPositionMeters =
        core::scaleVector(context.unitDirection, context.planetRadiusMeters + context.elevationMeters);
    return context;
}

[[nodiscard]] inline bool verifyRemainingArchetypePhysicalMechanisms() noexcept {
    using namespace terrainArchetypes;
    const ArchetypeLodContext fineLod{0U, 16.0, 0.0, 0.25, 0.04};

    // 1. Bolide overturned crater-rim stratigraphic uplift bending (uplifted rim exposes deeper/older strata).
    const WorldArchetypeContext impactContext = makeRemainingMigratedContext(ArchetypeIdentifier::BolideImpactField);
    const ResolvedGeologicalStackRecipe impactRecipe =
        resolveArchetypeGeologicalStackRecipe(ArchetypeIdentifier::BolideImpactField, impactContext,
                                              makeSingleArchetypeWeight(ArchetypeIdentifier::BolideImpactField));
    OwnedGeologicalColumnStack rimColumn = prepareGeologicalColumnStack(impactContext);
    OwnedGeologicalColumnStack plainColumn = rimColumn;
    rimColumn.columnStack.localMacroReliefMeters = 95.0f;
    plainColumn.columnStack.localMacroReliefMeters = 45.0f;
    if (!(warpStratigraphicSpace3D(impactContext.worldPositionMeters, plainColumn, impactRecipe.recipe)
                  .stratigraphicHeightMeters -
              warpStratigraphicSpace3D(impactContext.worldPositionMeters, rimColumn, impactRecipe.recipe)
                  .stratigraphicHeightMeters >
          40.0)) {
        std::fprintf(stderr, "[FAIL] RemainingVolumeStack: Bolide rim uplift bending failed\n");
        return false;
    }

    // 2. Glacial 3D ice mantle + crevasse blue-ice fracture + dark moraine exposure.
    const WorldArchetypeContext glacierContext =
        makeRemainingMigratedContext(ArchetypeIdentifier::GlacialCryosphereTrough);
    const ResolvedGeologicalStackRecipe glacierRecipe =
        resolveArchetypeGeologicalStackRecipe(ArchetypeIdentifier::GlacialCryosphereTrough, glacierContext,
                                              makeSingleArchetypeWeight(ArchetypeIdentifier::GlacialCryosphereTrough));
    OwnedGeologicalColumnStack iceColumn = prepareGeologicalColumnStack(glacierContext);
    iceColumn.columnStack.localCryosphereIceMask = 1.0f;
    iceColumn.columnStack.localCryosphereCrevasseStrain = 0.85f;
    const GeologicalFieldSample crevasseSample =
        evaluateGeologicalVolumeStack3D(glacierContext.worldPositionMeters, 0.0, iceColumn.columnStack.radialUpUnit,
                                        iceColumn, glacierRecipe.recipe, fineLod);
    OwnedGeologicalColumnStack moraineColumn = iceColumn;
    moraineColumn.columnStack.localCryosphereIceMask = 0.0f;
    moraineColumn.columnStack.localSurfaceDebrisCoverFraction = 1.0f;
    const GeologicalFieldSample moraineSample =
        evaluateGeologicalVolumeStack3D(glacierContext.worldPositionMeters, 0.0, moraineColumn.columnStack.radialUpUnit,
                                        moraineColumn, glacierRecipe.recipe, fineLod);
    if (crevasseSample.surficialDepositKind != surficialDepositKindGlacialIce || !(crevasseSample.roughness < 0.45f) ||
        moraineSample.surficialDepositKind != surficialDepositKindTalus) {
        return false;
    }

    // 3. Carbonate cascade pool water containment (zero solid elevation disturbance in pools).
    const WorldArchetypeContext cascadeContext =
        makeRemainingMigratedContext(ArchetypeIdentifier::CarbonateCascadeTerrace);
    const ResolvedGeologicalStackRecipe cascadeRecipe =
        resolveArchetypeGeologicalStackRecipe(ArchetypeIdentifier::CarbonateCascadeTerrace, cascadeContext,
                                              makeSingleArchetypeWeight(ArchetypeIdentifier::CarbonateCascadeTerrace));
    OwnedGeologicalColumnStack poolColumn = prepareGeologicalColumnStack(cascadeContext);
    poolColumn.columnStack.localSurfaceFluidMask = 1.0f;
    poolColumn.columnStack.localSurfaceFluidWetness = 1.0f;
    if (!(std::abs(evaluateGeologicalSurfaceProjection(cascadeContext.worldPositionMeters,
                                                       poolColumn.columnStack.radialUpUnit, poolColumn,
                                                       cascadeRecipe.recipe, fineLod)
                       .signedDistanceMeters) < 1.0e-6)) {
        return false;
    }

    // 4. HumusCanopyFloor 3D soil cap + overhanging turf lip + zero elevation disturbance in woodland brook.
    const WorldArchetypeContext forestContext = makeRemainingMigratedContext(ArchetypeIdentifier::HumusCanopyFloor);
    const ResolvedGeologicalStackRecipe forestRecipe =
        resolveArchetypeGeologicalStackRecipe(ArchetypeIdentifier::HumusCanopyFloor, forestContext,
                                              makeSingleArchetypeWeight(ArchetypeIdentifier::HumusCanopyFloor));
    OwnedGeologicalColumnStack bankColumn = prepareGeologicalColumnStack(forestContext);
    const core::Vector3Double bankNormal =
        core::normalizeVector(core::addVectors(core::scaleVector(bankColumn.columnStack.radialUpUnit, 0.92),
                                               core::scaleVector(bankColumn.columnStack.dipAxisUnit, 0.39)));
    const GeologicalFieldSample bankProjection = evaluateGeologicalSurfaceProjection(
        forestContext.worldPositionMeters, bankNormal, bankColumn, forestRecipe.recipe, fineLod);
    OwnedGeologicalColumnStack brookColumn = bankColumn;
    brookColumn.columnStack.localSurfaceFluidMask = 1.0f;
    brookColumn.columnStack.localSurfaceFluidWetness = 1.0f;
    const GeologicalFieldSample brookProjection =
        evaluateGeologicalSurfaceProjection(forestContext.worldPositionMeters, brookColumn.columnStack.radialUpUnit,
                                            brookColumn, forestRecipe.recipe, fineLod);
    return bankProjection.surficialDepositKind == surficialDepositKindSoilMantle &&
           bankProjection.mantleCoverWeight > 0.5f && std::abs(brookProjection.signedDistanceMeters) < 1.0e-6;
}

[[nodiscard]] inline bool verifyRemainingArchetypesVolumeStackMigration(core::WorkQueue& fourThreadQueue) {
    using namespace terrainArchetypes;
    double maximumBandParityErrorMeters = 0.0;
    for (const ArchetypeIdentifier identifier :
         {ArchetypeIdentifier::BolideImpactField, ArchetypeIdentifier::GlacialCryosphereTrough,
          ArchetypeIdentifier::CarbonateCascadeTerrace, ArchetypeIdentifier::HumusCanopyFloor}) {
        const WorldArchetypeContext baseContext = makeRemainingMigratedContext(identifier);
        const RegionalArchetypeWeights weights = makeSingleArchetypeWeight(identifier);
        const ResolvedGeologicalStackRecipe resolved =
            resolveArchetypeGeologicalStackRecipe(identifier, baseContext, weights);
        if (!resolved.active || !(resolved.activeWeight > 0.99f)) {
            return false;
        }
        core::Vector3Double eastTangent{};
        core::Vector3Double northTangent{};
        core::computeLocalEastNorthTangents(baseContext.unitDirection, eastTangent, northTangent);
        constexpr std::size_t probeCount = 20U;
        std::vector<double> singleElevations(probeCount);
        std::vector<double> parallelElevations(probeCount);
        const auto evaluateProbe = [&](std::size_t index) noexcept -> double {
            WorldArchetypeContext local = baseContext;
            const double offsetMeters = static_cast<double>(index) * 22.0 - 220.0;
            local.unitDirection = core::normalizeVector(
                core::addVectors(baseContext.unitDirection,
                                 core::scaleVector(eastTangent, offsetMeters / baseContext.planetRadiusMeters)));
            local.worldPositionMeters =
                core::scaleVector(local.unitDirection, local.planetRadiusMeters + local.elevationMeters);
            const auto bandB =
                evaluateArchetypeLandCornerElevationSample(local.unitDirection, local, weights, 1.0, 2.0);
            if (index == 10U) {
                ArchetypeCachedPointSample cachedPoint{};
                const auto rawBase = evaluateArchetypeLandCornerElevationSample(
                    local.unitDirection, local, weights, 1.0, 2.0, &cachedPoint, nullptr, nullptr, false);
                OwnedGeologicalColumnStack ownedColumn = prepareGeologicalColumnStack(local);
                PreparedGeologicalColumnStack& column = ownedColumn.columnStack;
                terrainArchetypes::detail::applyGeologicalColumnMacroCoupling(
                    terrainArchetypes::detail::extractGeologicalColumnMacroCoupling(
                        cachedPoint, rawBase.solidBedElevationMeters, local.elevationMeters),
                    column);
                const double cosineSlope = 1.0 / std::sqrt(1.0 + local.localSlopeGradient * local.localSlopeGradient);
                const core::Vector3Double macroNormal = core::normalizeVector(
                    core::addVectors(core::scaleVector(column.radialUpUnit, cosineSlope),
                                     core::scaleVector(column.dipAxisUnit, local.localSlopeGradient * cosineSlope)));
                const core::Vector3Double surfaceWorld =
                    core::scaleVector(local.unitDirection, local.planetRadiusMeters + rawBase.solidBedElevationMeters);
                const GeologicalFieldSample projected =
                    evaluateGeologicalSurfaceProjection(surfaceWorld, macroNormal, column, resolved.recipe,
                                                        terrainArchetypes::detail::makeBandBGeologicalLodContext(2.0));
                const double expected =
                    rawBase.solidBedElevationMeters - projected.signedDistanceMeters / std::max(cosineSlope, 0.35);
                maximumBandParityErrorMeters =
                    std::max(maximumBandParityErrorMeters, std::abs(bandB.solidBedElevationMeters - expected));
            }
            return bandB.solidBedElevationMeters;
        };
        for (std::size_t index = 0U; index < probeCount; ++index) {
            singleElevations[index] = evaluateProbe(index);
        }
        fourThreadQueue.runBatch(probeCount, [&](std::size_t index) {
            parallelElevations[index] = evaluateProbe(index);
        });
        for (std::size_t index = 0U; index < probeCount; ++index) {
            if (std::bit_cast<std::uint64_t>(singleElevations[index]) !=
                std::bit_cast<std::uint64_t>(parallelElevations[index])) {
                return false;
            }
        }
    }
    std::fprintf(stdout, "[INFO] RemainingVolumeStack (#603): 4 archetypes live, bandABMaxErr=%.6f m (1T==4T)\n",
                 maximumBandParityErrorMeters);
    return maximumBandParityErrorMeters < 1.0e-4 && verifyRemainingArchetypePhysicalMechanisms();
}

} // namespace derivean::engine::test::detail
