#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "surface-relief/fn/EvaluateCrustalStratigraphyOptical.hpp"
#include "surface-relief/fn/ReadSurfaceColumnProperties.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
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

void computeOneRingHorizonElevations(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                     const std::vector<double>& cellElevationsMeters,
                                     std::vector<double>& horizonElevationsOut) {
    const std::size_t cellCount = grid.totalCellCount;
    horizonElevationsOut.resize(cellCount);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        double horizon = cellElevationsMeters[cellIndex];
        const std::uint8_t neighborCount = std::min<std::uint8_t>(grid.cellPolygonVertexCounts[cellIndex], 6U);
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t neighborIndex = grid.cellNeighborIndices[cellIndex][slot];
            if (neighborIndex < cellCount) {
                horizon = std::max(horizon, cellElevationsMeters[neighborIndex]);
            }
        }
        horizonElevationsOut[cellIndex] = horizon;
    }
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
    const auto& fields = *matter.fields;
    const auto& mantleGrid = *matter.grid;
    const double meanRadiusMeters = matter.reference.meanSurfaceRadiusMeters;
    data.meanSurfaceRadiusMeters = meanRadiusMeters;

    if (hasUsableCrustalSurfaceState(snapshot)) {
        const auto& crustalSurface = *findAuthoritativeCrustalSurfaceState(snapshot);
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
            const double referenceMantleDensity =
                std::max(speciesLookup.defaultMantleDensityKilogramsPerCubicMeter, 1.0);

            data.surfaceGrid = surfaceGrid;
            data.mantleMapping = mapping;
            data.characteristicCellSpacingMeters = computeCharacteristicCellSpacingMeters(meanRadiusMeters, cellCount);
            data.sourceCrustalSurfaceRevision = crustalSurface.revision;
            data.usesCrustalSurfaceGrid = true;
            data.cellElevationsMeters.resize(cellCount, 0.0);
            data.cellSurfaceTemperaturesKelvin.resize(cellCount, 0.0);
            data.cellPlasticDamages.resize(cellCount, 0.0f);
            data.cellTopMatteAlbedosRgb.resize(cellCount, opticalLookup.fallbackMatteAlbedoRgb);
            data.cellStratigraphy.resize(cellCount);

            const bool usePureCrustalElevation = crustalSurface.revision > 0U;
            std::vector<double> mantleColumnAnomaliesMeters;
            if (!usePureCrustalElevation) {
                mantleColumnAnomaliesMeters.resize(mantleGrid.totalCellCount, 0.0);
                for (std::uint32_t columnIndex = 0U; columnIndex < mantleGrid.totalCellCount; ++columnIndex) {
                    const double anomaly = fields.surfaceRadiusMeters[columnIndex] - meanRadiusMeters;
                    mantleColumnAnomaliesMeters[columnIndex] = std::isfinite(anomaly) ? anomaly : 0.0;
                }
            }

            using namespace simulation::crustalSurface;
            constexpr std::array<std::uint32_t, surfaceStratigraphyLayerCount> topDownLayerOrder{
                surfaceCapLayerIndex,
                upperCrustLayerIndex,
                lowerCrustLayerIndex,
                basementLayerIndex,
            };

            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                const double crustalAiryMeters =
                    std::isfinite(crustalSurface.surfaceElevationMeters[cellIndex])
                        ? static_cast<double>(crustalSurface.surfaceElevationMeters[cellIndex])
                        : 0.0;
                if (usePureCrustalElevation) {
                    data.cellElevationsMeters[cellIndex] = crustalAiryMeters;
                } else {
                    const auto& stencilColumns = mapping->barycentricMantleColumns[cellIndex];
                    const auto& stencilWeights = mapping->barycentricMantleWeights[cellIndex];
                    const double mantleAnomalyMeters =
                        stencilWeights[0] * mantleColumnAnomaliesMeters[stencilColumns[0]] +
                        stencilWeights[1] * mantleColumnAnomaliesMeters[stencilColumns[1]] +
                        stencilWeights[2] * mantleColumnAnomaliesMeters[stencilColumns[2]];
                    data.cellElevationsMeters[cellIndex] = mantleAnomalyMeters + crustalAiryMeters;
                }

                const double skinKelvin =
                    std::isfinite(crustalSurface.surfaceSkinTemperatureKelvin[cellIndex]) &&
                            crustalSurface.surfaceSkinTemperatureKelvin[cellIndex] > 0.0F
                        ? static_cast<double>(crustalSurface.surfaceSkinTemperatureKelvin[cellIndex])
                        : 0.0;
                data.cellSurfaceTemperaturesKelvin[cellIndex] = skinKelvin;

                const float damage = std::isfinite(crustalSurface.plasticDamage[cellIndex])
                                         ? std::clamp(crustalSurface.plasticDamage[cellIndex], 0.0F, 1.0F)
                                         : 0.0F;
                data.cellPlasticDamages[cellIndex] = damage;

                CellStratigraphySummary summary{};
                for (std::size_t slot = 0U; slot < 3U; ++slot) {
                    const std::uint32_t layerIndex = topDownLayerOrder[slot];
                    const float rawThickness = crustalSurface.layerThicknessMeters[layerIndex][cellIndex];
                    double exposedThickness =
                        (std::isfinite(rawThickness) && rawThickness > 0.0F) ? static_cast<double>(rawThickness) : 0.0;
                    // Deep crustal layers (Upper/Lower Crust) are Airy-compensated beneath the surface: ~80% of their
                    // total column thickness sits submerged as an isostatic root, so subaerial escarpments expose the
                    // Airy buoyancy-projected fraction (rho_mantle - rho_layer) / rho_mantle while surface caps sit
                    // directly on top at full physical thickness.
                    if (slot > 0U && exposedThickness > 0.0) {
                        const double layerDensity =
                            simulation::crustalSurface::computeLayerDensityKilogramsPerCubicMeter(
                                crustalSurface, speciesLookup, layerIndex, cellIndex);
                        const double subaerialFraction =
                            std::clamp((referenceMantleDensity - layerDensity) / referenceMantleDensity, 0.08, 1.0);
                        exposedThickness *= subaerialFraction;
                    }
                    summary.upperLayerThicknessesMeters[slot] = static_cast<float>(exposedThickness);
                }
                for (std::size_t slot = 0U; slot < surfaceStratigraphyLayerCount; ++slot) {
                    const std::uint32_t layerIndex = topDownLayerOrder[slot];
                    summary.layerMatteAlbedosRgb[slot] = evaluateMixedSpeciesMatteAlbedoRgb(
                        opticalLookup, crustalSurface.layerPrimarySpeciesKeys[layerIndex][cellIndex],
                        crustalSurface.layerSecondarySpeciesKeys[layerIndex][cellIndex],
                        crustalSurface.layerSecondaryFractionBytes[layerIndex][cellIndex]);
                }
                data.cellStratigraphy[cellIndex] = summary;

                std::array<glm::vec3, surfaceStratigraphyLayerCount> modulatedBands{};
                const float skinFloat = static_cast<float>(skinKelvin);
                for (std::size_t slot = 0U; slot < surfaceStratigraphyLayerCount; ++slot) {
                    modulatedBands[slot] =
                        modulateStratumMatteAlbedoRgb(summary.layerMatteAlbedosRgb[slot], damage, skinFloat);
                }
                data.cellTopMatteAlbedosRgb[cellIndex] = evaluateStratigraphicAlbedoAtExhumationDepth(
                    summary.upperLayerThicknessesMeters, modulatedBands, 0.0);
            }

            computeOneRingHorizonElevations(*surfaceGrid, data.cellElevationsMeters, data.cellHorizonElevationsMeters);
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
