#include "seismic-mechanics/fn/EvaluateCrustalElasticProperties.hpp"

#include "matter/fn/ColumnGeometry.hpp"
#include "surface-flow/fn/EvaluateSurfaceFlowMixture.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::seismicMechanics {

AuthoritativeMeltAvailabilitySample sampleAuthoritativeShallowMeltAvailability(
    const planetRun::Snapshot* snapshot, const surfaceExplorer::SurfaceRelief* relief,
    const glm::dvec3& unitDirection) noexcept {
    AuthoritativeMeltAvailabilitySample result{};
    const double length = glm::length(unitDirection);
    const glm::dvec3 normalized =
        (std::isfinite(length) && length > 1.0e-9) ? (unitDirection / length) : glm::dvec3{0.0, 1.0, 0.0};
    const core::Vector3Double directionCore{normalized.x, normalized.y, normalized.z};

    // 1. Check active local surface flow snapshot for genuine liquid mobile depth.
    if (relief != nullptr && relief->localFlow &&
        surfaceExplorer::hasValidLocalSurfaceFlowSnapshot(*relief->localFlow) && !relief->localFlow->ambientOnly) {
        double flowElevation = 0.0;
        float flowTemperature = 0.0f;
        glm::vec3 flowAlbedo = result.meltMatteAlbedoRgb;
        if (surfaceExplorer::sampleLocalSurfaceFlowOverlay(*relief->localFlow, normalized, 0.0, 0.0f, flowAlbedo,
                                                           flowElevation, flowTemperature, flowAlbedo) &&
            static_cast<double>(flowTemperature) > std::max(relief->localFlow->ambientSkinSolidusKelvin, 900.0)) {
            result.hasAuthoritativeShallowMelt = true;
            result.meltTemperatureKelvin =
                std::max(static_cast<double>(flowTemperature), relief->localFlow->ambientSkinReferenceBulkKelvin);
            result.solidusTemperatureKelvin = relief->localFlow->ambientSkinSolidusKelvin;
            result.liquidusTemperatureKelvin = relief->localFlow->ambientSkinLiquidusKelvin;
            result.availableMeltThicknessMeters = 1.5;
            result.surfaceSkinTemperatureKelvin = static_cast<double>(flowTemperature);
            return result;
        }
    }

    // 2. Check authoritative L_surface crustal state and 3D radial mantle column EOS partial melt.
    double skinKelvin = 290.0;
    double solidusKelvin = 1320.0;
    double liquidusKelvin = 1580.0;
    double activeCrustalHeatFlux = 0.0;
    double pendingFluidDepthMeters = 0.0;
    double pendingFluidTemperatureKelvin = 0.0;

    if (relief != nullptr && relief->planetaryCells && relief->planetaryCells->grid &&
        relief->planetaryCells->grid->totalCellCount > 0U) {
        const auto& planetary = *relief->planetaryCells;
        const std::uint32_t cellIndex = world::voronoiSphere::locateVoronoiCell(*planetary.grid, directionCore);
        if (cellIndex < planetary.cellSurfaceTemperaturesKelvin.size()) {
            skinKelvin = std::max(0.0, static_cast<double>(planetary.cellSurfaceTemperaturesKelvin[cellIndex]));
        }
        if (planetary.crustalSurface != nullptr) {
            const auto& crustal = *planetary.crustalSurface;
            if (cellIndex < crustal.surfaceFluidHeatFluxWattsPerSquareMeter.size()) {
                activeCrustalHeatFlux =
                    std::max(0.0, static_cast<double>(crustal.surfaceFluidHeatFluxWattsPerSquareMeter[cellIndex]));
            }
            for (const auto& pendingCell : crustal.pendingMobileSurfaceFluid.cells) {
                if (pendingCell.cellIndex == cellIndex && pendingCell.thicknessMeters > 0.01 &&
                    pendingCell.temperatureKelvin >= pendingCell.solidusTemperatureKelvin) {
                    pendingFluidDepthMeters = pendingCell.thicknessMeters;
                    pendingFluidTemperatureKelvin = pendingCell.temperatureKelvin;
                    solidusKelvin = pendingCell.solidusTemperatureKelvin;
                    liquidusKelvin = pendingCell.liquidusTemperatureKelvin;
                    break;
                }
            }
        }
    }

    double topColumnLiquidFraction = 0.0;
    double topColumnTemperatureKelvin = 0.0;
    double underlyingLiquidFraction = 0.0;
    double underlyingTemperatureKelvin = 0.0;
    double density = 2950.0;
    double specificHeat = 1200.0;
    double liquidViscosity = 100.0;
    double emissivity = 0.90;

    if (snapshot != nullptr && snapshot->sample && snapshot->sample->matter && snapshot->sample->matter->grid &&
        snapshot->sample->matter->fields && snapshot->sample->matter->grid->totalCellCount > 0U) {
        const auto& matter = *snapshot->sample->matter;
        const auto& fields = *matter.fields;
        const std::uint32_t columnIndex = world::voronoiSphere::locateVoronoiCell(*matter.grid, directionCore);
        const double snapshotSkin = snapshot->surfaceSkinTemperatureKelvin(columnIndex);
        if (std::isfinite(snapshotSkin) && snapshotSkin > 0.0 && skinKelvin <= 290.0) {
            skinKelvin = snapshotSkin;
        }
        const auto laws = simulation::thermodynamics::defaultComponentLaws();
        const std::uint32_t topCell = world::surfaceCellIndex(columnIndex, fields.radialLayerCount);
        if (topCell < snapshot->material.size()) {
            const auto& topState = snapshot->material[topCell];
            topColumnTemperatureKelvin = topState.temperatureKelvin;
            if (const auto mixture = simulation::surfaceFlow::evaluateSurfaceFlowMixture(topState, laws); mixture) {
                topColumnLiquidFraction = mixture->totalMassKilograms > 0.0
                                              ? (mixture->liquidMassKilograms / mixture->totalMassKilograms)
                                              : 0.0;
                solidusKelvin = mixture->firstMeltSolidusTemperatureKelvin;
                liquidusKelvin = mixture->liquidusTemperatureKelvin;
                density = mixture->densityKilogramsPerCubicMeter;
                specificHeat = mixture->specificHeatCapacityJoulesPerKilogramKelvin;
                liquidViscosity = std::max(mixture->liquidViscosityPascalSeconds, 1.0);
                emissivity = mixture->surfaceEmissivity;
            }
        }
        if (fields.radialLayerCount >= 2U) {
            const std::uint32_t underCell =
                world::columnCellIndex(columnIndex, fields.radialLayerCount - 2U, fields.radialLayerCount);
            if (underCell < snapshot->material.size()) {
                const auto& underState = snapshot->material[underCell];
                underlyingTemperatureKelvin = underState.temperatureKelvin;
                if (const auto underlyingMixture =
                        simulation::surfaceFlow::evaluateSurfaceFlowMixture(underState, laws);
                    underlyingMixture && underlyingMixture->totalMassKilograms > 0.0) {
                    underlyingLiquidFraction =
                        underlyingMixture->liquidMassKilograms / underlyingMixture->totalMassKilograms;
                }
            }
        }
    }

    result.surfaceSkinTemperatureKelvin = skinKelvin;
    result.solidusTemperatureKelvin = solidusKelvin;
    result.liquidusTemperatureKelvin = liquidusKelvin;
    result.densityKilogramsPerCubicMeter = density;
    result.specificHeatJoulesPerKilogramKelvin = specificHeat;
    result.liquidViscosityPascalSeconds = liquidViscosity;
    result.thermalEmissivity = emissivity;

    // Strictly material-first gate: cold dry rock returns hasAuthoritativeShallowMelt == false with 0.000000 heat.
    const bool hasPendingSurfaceMelt = pendingFluidDepthMeters > 0.01;
    const bool hasTopPartialMelt = topColumnLiquidFraction > 0.01 && topColumnTemperatureKelvin >= solidusKelvin;
    const bool hasPressurizedSubsurfaceMelt = underlyingLiquidFraction > 0.05 &&
                                              underlyingTemperatureKelvin >= solidusKelvin &&
                                              (skinKelvin >= 750.0 || activeCrustalHeatFlux > 1.0);

    if (!hasPendingSurfaceMelt && !hasTopPartialMelt && !hasPressurizedSubsurfaceMelt) {
        return result;
    }

    const double sourceMeltTemperature = std::max({
        pendingFluidTemperatureKelvin,
        hasTopPartialMelt ? topColumnTemperatureKelvin : 0.0,
        hasPressurizedSubsurfaceMelt ? underlyingTemperatureKelvin : 0.0,
    });
    if (!(sourceMeltTemperature >= solidusKelvin)) {
        return result;
    }

    result.hasAuthoritativeShallowMelt = true;
    result.meltTemperatureKelvin =
        std::clamp(sourceMeltTemperature, solidusKelvin, std::max(liquidusKelvin + 220.0, 2200.0));
    result.availableMeltThicknessMeters = std::clamp(
        std::max(pendingFluidDepthMeters, 0.45 + 1.2 * std::max(topColumnLiquidFraction, underlyingLiquidFraction)),
        0.35, 2.0);
    return result;
}

} // namespace derivean::engine::seismicMechanics
