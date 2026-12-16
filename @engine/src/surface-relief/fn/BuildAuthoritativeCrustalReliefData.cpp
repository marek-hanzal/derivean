#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"

#include "crustal-impacts/fn/BuildImpactCraterSpatialIndex.hpp"
#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "surface-relief/fn/EvaluateCrustalStratigraphyOptical.hpp"
#include "surface-relief/fn/EvaluateUnifiedCrustalPoint.hpp"
#include "surface-relief/fn/ReadSurfaceColumnProperties.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <numbers>

namespace derivean::engine::surfaceExplorer {
namespace {

[[nodiscard]] double computeCharacteristicCellSpacingMeters(double planetRadiusMeters,
                                                            std::uint32_t cellCount) noexcept {
    if (!(planetRadiusMeters > 0.0) || cellCount == 0U) {
        return 0.0;
    }
    return planetRadiusMeters * std::sqrt((4.0 * std::numbers::pi) / static_cast<double>(cellCount));
}

} // namespace

const simulation::crustalSurface::CrustalSurfaceState* findAuthoritativeCrustalSurfaceState(
    const planetRun::Snapshot& snapshot) noexcept {
    if (snapshot.crustalSurface) {
        return snapshot.crustalSurface.get();
    }
    if (snapshot.sample && snapshot.sample->continuation.crustalSurface) {
        return snapshot.sample->continuation.crustalSurface.get();
    }
    return nullptr;
}

bool hasUsableCrustalSurfaceState(const planetRun::Snapshot& snapshot) noexcept {
    if (!hasValidSurfaceSnapshot(snapshot)) {
        return false;
    }
    const auto* crustalSurface = findAuthoritativeCrustalSurfaceState(snapshot);
    if (crustalSurface == nullptr || crustalSurface->cellCount == 0U || crustalSurface->subdivisionLevel == 0U) {
        return false;
    }
    const auto& mantleGrid = *snapshot.sample->matter->grid;
    if (crustalSurface->mantleSubdivisionLevel != mantleGrid.subdivisionLevel) {
        return false;
    }
    const std::size_t cellCount = crustalSurface->cellCount;
    if (crustalSurface->surfaceElevationMeters.size() != cellCount ||
        crustalSurface->surfaceSkinTemperatureKelvin.size() != cellCount ||
        crustalSurface->plasticDamage.size() != cellCount) {
        return false;
    }
    for (std::uint32_t layerIndex = 0U; layerIndex < simulation::crustalSurface::crustalStratigraphyLayerCount;
         ++layerIndex) {
        if (crustalSurface->layerThicknessMeters[layerIndex].size() != cellCount ||
            crustalSurface->layerPrimarySpeciesKeys[layerIndex].size() != cellCount ||
            crustalSurface->layerSecondarySpeciesKeys[layerIndex].size() != cellCount ||
            crustalSurface->layerSecondaryFractionBytes[layerIndex].size() != cellCount) {
            return false;
        }
    }
    return true;
}

AuthoritativeCrustalReliefData buildAuthoritativeCrustalReliefData(const planetRun::Snapshot& snapshot) {
    AuthoritativeCrustalReliefData data{};
    if (!hasValidSurfaceSnapshot(snapshot)) {
        return data;
    }
    const auto& matter = *snapshot.sample->matter;
    const auto& mantleGrid = *matter.grid;
    const double meanRadiusMeters = matter.reference.meanSurfaceRadiusMeters;
    data.meanSurfaceRadiusMeters = meanRadiusMeters;

    if (hasUsableCrustalSurfaceState(snapshot)) {
        const auto& sharedCrustalOwner =
            snapshot.crustalSurface ? snapshot.crustalSurface : snapshot.sample->continuation.crustalSurface;
        const auto& crustalSurface = *sharedCrustalOwner;
        const auto hierarchy =
            simulation::sphericalMultigrid::acquireSphericalGridHierarchy(crustalSurface.subdivisionLevel);
        const auto mapping = simulation::sphericalMultigrid::acquireMantleToSurfaceGridMapping(
            crustalSurface.mantleSubdivisionLevel, crustalSurface.subdivisionLevel);
        if (hierarchy && mapping && !hierarchy->gridsByLevel.empty() &&
            hierarchy->gridsByLevel.back()->totalCellCount == crustalSurface.cellCount &&
            mapping->surfaceCellCount == crustalSurface.cellCount &&
            mapping->mantleColumnCount == mantleGrid.totalCellCount) {
            const auto& surfaceGrid = hierarchy->gridsByLevel.back();
            const std::uint32_t cellCount = crustalSurface.cellCount;
            const auto componentLaws = simulation::thermodynamics::defaultComponentLaws();
            const SpeciesOpticalLookup opticalLookup = buildSpeciesOpticalLookup(componentLaws);
            const auto speciesLookup = simulation::crustalSurface::buildSpeciesPropertyLookup(componentLaws);

            data.surfaceGrid = surfaceGrid;
            data.mantleMapping = mapping;
            data.crustalSurface = sharedCrustalOwner;
            data.characteristicCellSpacingMeters = computeCharacteristicCellSpacingMeters(meanRadiusMeters, cellCount);
            data.sourceCrustalSurfaceRevision = crustalSurface.revision;
            data.usesCrustalSurfaceGrid = true;
            data.cellElevationsMeters.resize(cellCount, 0.0);
            data.cellHorizonElevationsMeters.resize(cellCount, 0.0);
            data.cellSurfaceTemperaturesKelvin.resize(cellCount, 0.0);
            data.cellPlasticDamages.resize(cellCount, 0.0f);
            data.cellSlopeMagnitudes.resize(cellCount, 0.0f);
            data.cellTopMatteAlbedosRgb.resize(cellCount, opticalLookup.fallbackMatteAlbedoRgb);
            data.cellStratigraphy.resize(cellCount);

            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                const auto summary = extractSingleCrustalCellReliefSummary(crustalSurface, *surfaceGrid, speciesLookup,
                                                                           opticalLookup, meanRadiusMeters, cellIndex);
                data.cellElevationsMeters[cellIndex] = summary.elevationMeters;
                data.cellHorizonElevationsMeters[cellIndex] = summary.horizonElevationMeters;
                data.cellSurfaceTemperaturesKelvin[cellIndex] = summary.skinTemperatureKelvin;
                data.cellPlasticDamages[cellIndex] = summary.plasticDamage;
                data.cellSlopeMagnitudes[cellIndex] = summary.slopeMagnitude;
                data.cellStratigraphy[cellIndex] = summary.stratigraphy;
                data.cellTopMatteAlbedosRgb[cellIndex] = summary.topMatteAlbedoRgb;
            }

            // Alias authoritative ImpactCraterCatalog via shared_ptr aliasing constructor (zero copy!) and build
            // derived spatial acceleration index once for all views and queries.
            auto spatialIndex = std::make_shared<const simulation::crustalImpacts::ImpactCraterSpatialIndex>(
                simulation::crustalImpacts::buildImpactCraterSpatialIndex(*surfaceGrid, meanRadiusMeters,
                                                                          crustalSurface.impactCatalog));
            if (spatialIndex->hasAnyActiveCraters) {
                data.impactCatalog = std::shared_ptr<const simulation::crustalImpacts::ImpactCraterCatalog>(
                    sharedCrustalOwner, &crustalSurface.impactCatalog);
                data.impactSpatialIndex = std::move(spatialIndex);
            }
            return data;
        }
    }

    // Fallback for minimal synthetic test fixtures that lack CrustalSurfaceState.
    const std::uint32_t columnCount = mantleGrid.totalCellCount;
    data.surfaceGrid = matter.grid;
    data.characteristicCellSpacingMeters = computeCharacteristicCellSpacingMeters(meanRadiusMeters, columnCount);
    data.cellElevationsMeters.resize(columnCount, 0.0);
    data.cellSurfaceTemperaturesKelvin.resize(columnCount, 0.0);
    data.cellTopMatteAlbedosRgb.resize(columnCount);
    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const auto properties = readSurfaceColumnProperties(snapshot, columnIndex);
        data.cellElevationsMeters[columnIndex] = properties.elevationMeters;
        data.cellSurfaceTemperaturesKelvin[columnIndex] = properties.temperatureKelvin;
        data.cellTopMatteAlbedosRgb[columnIndex] = properties.matteAlbedoRgb;
    }
    return data;
}

} // namespace derivean::engine::surfaceExplorer
