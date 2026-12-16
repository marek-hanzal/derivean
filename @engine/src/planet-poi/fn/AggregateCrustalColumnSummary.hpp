#pragma once

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cstdint>
#include <limits>

namespace derivean::engine::planetPointOfInterest {

struct AggregatedCrustalColumnFields {
    double peakElevationMeters = 0.0;
    double meanCrustalThicknessMeters = 0.0;
    double maximumEmplacedFluidThicknessMeters = 0.0;
    double maximumSkinTemperatureKelvin = 0.0;
    double maximumFluidHeatFluxWattsPerSquareMeter = 0.0;
    double maximumActiveConduitTemperatureKelvin = 0.0;
    core::Vector3Double activeConduitDirectionUnit{};
    std::uint8_t dominantCrustalSpeciesKey = 0U;
    bool valid = false;
};

[[nodiscard]] inline std::uint8_t readExposedCrustalSpeciesKey(
    const simulation::crustalSurface::CrustalSurfaceState& crustalSurface, std::uint32_t cell) noexcept {
    using namespace simulation::crustalSurface;
    for (std::uint32_t layer : {surfaceCapLayerIndex, upperCrustLayerIndex, lowerCrustLayerIndex}) {
        if (crustalSurface.layerThicknessMeters[layer][cell] > 1.0F) {
            return crustalSurface.layerPrimarySpeciesKeys[layer][cell];
        }
    }
    return crustalSurface.layerPrimarySpeciesKeys[basementLayerIndex][cell];
}

// Aggregates authoritative CrustalSurfaceState properties for one mantle column, including Stefan-Boltzmann localized
// radiant temperature strictly from surfaceFluidHeatFluxWattsPerSquareMeter > 0.05 W/m^2 (never legacy vent decay).
[[nodiscard]] inline AggregatedCrustalColumnFields aggregateCrustalColumnSummary(
    const simulation::crustalSurface::CrustalSurfaceState& crustalSurface,
    const simulation::sphericalMultigrid::MantleToSurfaceGridMapping& surfaceMapping,
    const world::voronoiSphere::VoronoiSphereGrid* surfaceGrid,
    const simulation::crustalSurface::SpeciesPropertyLookup& speciesPropertyLookup, std::uint32_t column,
    double fallbackSkinTemperatureKelvin, const core::Vector3Double& fallbackDirectionUnit) noexcept {
    AggregatedCrustalColumnFields fields{};
    fields.activeConduitDirectionUnit = fallbackDirectionUnit;
    const std::uint32_t childBegin = surfaceMapping.surfaceChildrenOffsetsByMantleColumn[column];
    const std::uint32_t childEnd = surfaceMapping.surfaceChildrenOffsetsByMantleColumn[column + 1U];
    if (childEnd <= childBegin) {
        return fields;
    }

    double peakChildElevation = -std::numeric_limits<double>::infinity();
    double thicknessAccumulator = 0.0;
    double maximumEmplacedFluid = 0.0;
    double maximumSkinTemperature = 0.0;
    double maximumFluidHeatFlux = 0.0;
    double maximumActiveConduitTemperature = 0.0;
    double bestThickness = -1.0;
    const bool hasFluidFlux = crustalSurface.surfaceFluidHeatFluxWattsPerSquareMeter.size() == crustalSurface.cellCount;
    const bool hasSkinTemperature = crustalSurface.surfaceSkinTemperatureKelvin.size() == crustalSurface.cellCount;

    for (std::uint32_t slot = childBegin; slot < childEnd; ++slot) {
        const std::uint32_t childCell = surfaceMapping.surfaceChildrenByMantleColumn[slot];
        peakChildElevation =
            std::max(peakChildElevation, static_cast<double>(crustalSurface.surfaceElevationMeters[childCell]));
        maximumEmplacedFluid = std::max(
            maximumEmplacedFluid, static_cast<double>(crustalSurface.emplacedSurfaceFluidThicknessMeters[childCell]));
        const double childSkinTemperature =
            hasSkinTemperature ? static_cast<double>(crustalSurface.surfaceSkinTemperatureKelvin[childCell])
                               : fallbackSkinTemperatureKelvin;
        maximumSkinTemperature = std::max(maximumSkinTemperature, childSkinTemperature);

        const double childFlux =
            hasFluidFlux
                ? std::max(0.0, static_cast<double>(crustalSurface.surfaceFluidHeatFluxWattsPerSquareMeter[childCell]))
                : 0.0;
        if (childFlux > maximumFluidHeatFlux) {
            maximumFluidHeatFlux = childFlux;
            if (childFlux > 0.05) {
                double meltTemperatureKelvin = 1'350.0;
                const std::uint8_t speciesKey = readExposedCrustalSpeciesKey(crustalSurface, childCell);
                if (speciesKey < simulation::crustalSurface::maximumIndexedSpeciesKey &&
                    speciesPropertyLookup.equations[speciesKey] != nullptr) {
                    const auto& equation = *speciesPropertyLookup.equations[speciesKey];
                    if (equation.solidus.referenceTemperatureKelvin > 100.0) {
                        meltTemperatureKelvin = equation.solidus.referenceTemperatureKelvin +
                                                0.35 * std::max(equation.meltingBandKelvin, 20.0);
                    }
                }
                maximumActiveConduitTemperature = std::max(childSkinTemperature, meltTemperatureKelvin);
                if (surfaceGrid != nullptr && childCell < surfaceGrid->cellDirections.size()) {
                    fields.activeConduitDirectionUnit = surfaceGrid->cellDirections[childCell];
                }
            }
        }
        const double childCrust = static_cast<double>(crustalSurface.layerThicknessMeters[1][childCell]) +
                                  static_cast<double>(crustalSurface.layerThicknessMeters[2][childCell]) +
                                  static_cast<double>(crustalSurface.layerThicknessMeters[3][childCell]);
        thicknessAccumulator += childCrust;
        if (childCrust > bestThickness) {
            bestThickness = childCrust;
            fields.dominantCrustalSpeciesKey = readExposedCrustalSpeciesKey(crustalSurface, childCell);
        }
    }

    fields.peakElevationMeters = peakChildElevation;
    fields.meanCrustalThicknessMeters = thicknessAccumulator / static_cast<double>(childEnd - childBegin);
    fields.maximumEmplacedFluidThicknessMeters = maximumEmplacedFluid;
    fields.maximumSkinTemperatureKelvin = maximumSkinTemperature;
    fields.maximumFluidHeatFluxWattsPerSquareMeter = maximumFluidHeatFlux;
    fields.maximumActiveConduitTemperatureKelvin = maximumActiveConduitTemperature;
    fields.valid = true;
    return fields;
}

} // namespace derivean::engine::planetPointOfInterest
