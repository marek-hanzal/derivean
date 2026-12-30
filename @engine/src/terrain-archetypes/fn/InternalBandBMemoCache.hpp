#pragma once

#include "column-stratigraphy/schema/ColumnStratigraphyState.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalGeologicalColumnInvariants.hpp"
#include "terrain-archetypes/fn/InternalGeologicalDomainWarp3D.hpp"
#include "terrain-archetypes/fn/InternalGeologicalRecipeConstants.hpp"
#include "terrain-archetypes/fn/PrepareGeologicalColumnStack.hpp"
#include "terrain-archetypes/schema/ArchetypeLodContext.hpp"
#include "terrain-archetypes/schema/GeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/PreparedGeologicalColumnStack.hpp"
#include "terrain-archetypes/schema/SharedColumnHorizonProfile.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"

#include <algorithm>
#include <cstdint>

namespace derivean::engine::terrainArchetypes::detail {

[[nodiscard]] inline ArchetypeLodContext makeBandBGeologicalLodContext(double horizontalFilterWidthMeters) noexcept {
    const double safeFilter = std::max(sanitizeNonNegativeDouble(horizontalFilterWidthMeters), 0.25);
    const std::uint32_t level = safeFilter <= 0.5 ? 0U : (safeFilter <= 1.0 ? 1U : (safeFilter <= 2.0 ? 2U : 3U));
    return ArchetypeLodContext{
        .lodLevel = level,
        .tileEdgeMeters = safeFilter * 64.0,
        .distanceToObserverMeters = 0.0,
        .horizontalFilterWidthMeters = safeFilter,
        .metersPerPixel = 0.05,
    };
}

// Pure thread-local memoization cache keyed by exact value equality so Band B tile sweeps avoid rebuilding identical
// SharedColumnHorizonProfile, PreparedGeologicalColumnStack, PreparedGeologicalRecipeConstants, and 3D lattice cells
// across neighboring vertices while preserving 100% bitwise 1T == NT determinism.
struct BandBThreadLocalMemoCache {
    bool hasHorizon = false;
    const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyPointer = nullptr;
    std::uint32_t stratigraphyLayerCount = 0U;
    std::uint32_t columnIndex = 0U;
    double evaporiteMeters = 0.0;
    double carbonateMeters = 0.0;
    double coarseMeters = 0.0;
    double fineMeters = 0.0;
    double lithification = 0.0;
    double brittleDamage = 0.0;
    double budykoAridity = 0.0;
    double basaltFraction = 0.0;
    double felsicFraction = 0.0;
    double carbonateFraction = 0.0;
    double crustalThickness = 0.0;
    double extrusiveThickness = 0.0;
    SharedColumnHorizonProfile horizonProfile{};

    bool hasColumnStack = false;
    WorldArchetypeContext cachedColumnContext{};
    PreparedGeologicalColumnStack cachedColumnStack{};

    bool hasRecipeConstants = false;
    GeologicalStackRecipe cachedRecipe{};
    double cachedFilterWidthMeters = -1.0;
    ArchetypeLodContext cachedLodContext{};
    PreparedGeologicalRecipeConstants cachedRecipeConstants{};

    bool hasInvariants = false;
    PreparedGeologicalColumnStack cachedInvariantsStack{};
    PreparedColumnVolumeStackInvariants cachedInvariants{};

    GeologicalDomainWarpLatticeCache latticeCache{};

    [[nodiscard]] const SharedColumnHorizonProfile& acquireHorizonProfile(
        const WorldArchetypeContext& worldContext,
        const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyState) noexcept {
        const std::uint32_t layerCount =
            stratigraphyState != nullptr ? static_cast<std::uint32_t>(stratigraphyState->layers.size()) : 0U;
        if (hasHorizon && stratigraphyPointer == stratigraphyState && stratigraphyLayerCount == layerCount &&
            columnIndex == worldContext.columnIndex && evaporiteMeters == worldContext.evaporiteThicknessMeters &&
            carbonateMeters == worldContext.carbonateThicknessMeters &&
            coarseMeters == worldContext.coarseSiliciclasticThicknessMeters &&
            fineMeters == worldContext.fineSiliciclasticThicknessMeters &&
            lithification == worldContext.sedimentLithificationFraction &&
            brittleDamage == worldContext.brittleDamage && budykoAridity == worldContext.budykoAridityIndex &&
            basaltFraction == worldContext.basaltFraction && felsicFraction == worldContext.felsicFraction &&
            carbonateFraction == worldContext.carbonateFraction &&
            crustalThickness == worldContext.crustalTotalThicknessMeters &&
            extrusiveThickness == worldContext.extrusiveEdificeThicknessMeters) {
            return horizonProfile;
        }
        horizonProfile = prepareColumnHorizonProfile(worldContext, stratigraphyState);
        hasHorizon = true;
        stratigraphyPointer = stratigraphyState;
        stratigraphyLayerCount = layerCount;
        columnIndex = worldContext.columnIndex;
        evaporiteMeters = worldContext.evaporiteThicknessMeters;
        carbonateMeters = worldContext.carbonateThicknessMeters;
        coarseMeters = worldContext.coarseSiliciclasticThicknessMeters;
        fineMeters = worldContext.fineSiliciclasticThicknessMeters;
        lithification = worldContext.sedimentLithificationFraction;
        brittleDamage = worldContext.brittleDamage;
        budykoAridity = worldContext.budykoAridityIndex;
        basaltFraction = worldContext.basaltFraction;
        felsicFraction = worldContext.felsicFraction;
        carbonateFraction = worldContext.carbonateFraction;
        crustalThickness = worldContext.crustalTotalThicknessMeters;
        extrusiveThickness = worldContext.extrusiveEdificeThicknessMeters;
        return horizonProfile;
    }

    [[nodiscard]] PreparedGeologicalColumnStack acquireBaseColumnStack(
        const WorldArchetypeContext& worldContext, const SharedColumnHorizonProfile& sharedProfile) noexcept {
        if (hasColumnStack && cachedColumnStack.horizonProfile == &sharedProfile &&
            cachedColumnContext.unitDirection == worldContext.unitDirection &&
            cachedColumnContext.tectonicStrikeWorldUnit == worldContext.tectonicStrikeWorldUnit &&
            cachedColumnContext.prevailingWindWorldVectorMetersPerSecond ==
                worldContext.prevailingWindWorldVectorMetersPerSecond &&
            cachedColumnContext.planetRadiusMeters == worldContext.planetRadiusMeters &&
            cachedColumnContext.elevationMeters == worldContext.elevationMeters &&
            cachedColumnContext.strainRatePerSecond == worldContext.strainRatePerSecond &&
            cachedColumnContext.signedConvergencePerSecond == worldContext.signedConvergencePerSecond &&
            cachedColumnContext.brittleDamage == worldContext.brittleDamage &&
            cachedColumnContext.localSlopeGradient == worldContext.localSlopeGradient &&
            cachedColumnContext.soilThicknessMeters == worldContext.soilThicknessMeters &&
            cachedColumnContext.poreMoistureFraction == worldContext.poreMoistureFraction &&
            cachedColumnContext.snowMassKilogramsPerSquareMeter == worldContext.snowMassKilogramsPerSquareMeter &&
            cachedColumnContext.waterDepthMeters == worldContext.waterDepthMeters &&
            cachedColumnContext.surfaceIceFraction == worldContext.surfaceIceFraction &&
            cachedColumnContext.glacialErosionDepthMeters == worldContext.glacialErosionDepthMeters &&
            cachedColumnContext.vegetationCarbonKilogramsPerSquareMeter ==
                worldContext.vegetationCarbonKilogramsPerSquareMeter &&
            cachedColumnContext.surfaceTemperatureKelvin == worldContext.surfaceTemperatureKelvin &&
            cachedColumnContext.runoffDischargeCubicMetersPerSecond ==
                worldContext.runoffDischargeCubicMetersPerSecond &&
            cachedColumnContext.lithosphereFabricStrength == worldContext.lithosphereFabricStrength &&
            cachedColumnContext.planetSeed == worldContext.planetSeed &&
            cachedColumnContext.livePrecipitationRateMetersPerSecond ==
                worldContext.livePrecipitationRateMetersPerSecond) {
            return cachedColumnStack;
        }
        cachedColumnContext = worldContext;
        cachedColumnStack = prepareGeologicalColumnStackWithHorizons(worldContext, &sharedProfile);
        hasColumnStack = true;
        return cachedColumnStack;
    }

    [[nodiscard]] const PreparedGeologicalRecipeConstants& acquireRecipeConstants(
        const GeologicalStackRecipe& recipe, double safeFilterWidthMeters,
        ArchetypeLodContext& lodContextOut) noexcept {
        if (!hasRecipeConstants || cachedFilterWidthMeters != safeFilterWidthMeters || !(cachedRecipe == recipe)) {
            cachedRecipe = recipe;
            cachedFilterWidthMeters = safeFilterWidthMeters;
            cachedLodContext = makeBandBGeologicalLodContext(safeFilterWidthMeters);
            cachedRecipeConstants = prepareGeologicalRecipeConstants(recipe, cachedLodContext);
            hasRecipeConstants = true;
            hasInvariants = false;
        }
        lodContextOut = cachedLodContext;
        return cachedRecipeConstants;
    }

    [[nodiscard]] const PreparedColumnVolumeStackInvariants& acquireInvariants(
        const PreparedGeologicalColumnStack& preparedColumn,
        const PreparedGeologicalRecipeConstants& constants) noexcept {
        if (hasInvariants && cachedInvariantsStack == preparedColumn) {
            return cachedInvariants;
        }
        cachedInvariantsStack = preparedColumn;
        cachedInvariants = prepareColumnVolumeStackInvariants(preparedColumn, constants, nullptr);
        hasInvariants = true;
        return cachedInvariants;
    }
};

[[nodiscard]] inline BandBThreadLocalMemoCache& acquireBandBMemoCache() noexcept {
    thread_local BandBThreadLocalMemoCache cache{};
    return cache;
}

} // namespace derivean::engine::terrainArchetypes::detail
