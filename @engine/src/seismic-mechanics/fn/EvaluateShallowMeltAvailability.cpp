// Cohesive shallow crustal melt availability & donor reservoir withdrawal evaluator (297 lines): queries
// authoritative mantle/crustal melt columns and enforces monotonic finite donor inventory exhaustion.
#include "seismic-mechanics/fn/EvaluateCrustalElasticProperties.hpp"

#include "matter/fn/ColumnGeometry.hpp"
#include "seismic-mechanics/constant/SeismicMechanicsConstants.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-flow/fn/EvaluateSurfaceFlowMixture.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::engine::seismicMechanics {
namespace {

[[nodiscard]] double computePiecewiseMeltLiquidFraction(double temperatureKelvin, double solidusTemperatureKelvin,
                                                        double liquidusTemperatureKelvin) noexcept {
    if (!(temperatureKelvin > solidusTemperatureKelvin)) {
        return 0.0;
    }
    if (!(liquidusTemperatureKelvin > solidusTemperatureKelvin) || temperatureKelvin >= liquidusTemperatureKelvin) {
        return 1.0;
    }
    return std::clamp((temperatureKelvin - solidusTemperatureKelvin) /
                          (liquidusTemperatureKelvin - solidusTemperatureKelvin),
                      0.0, 1.0);
}

[[nodiscard]] double computeSpecificMeltEnthalpyJoulesPerKilogram(double temperatureKelvin, double specificHeat,
                                                                  double latentHeat,
                                                                  double liquidMassFraction) noexcept {
    return std::max(specificHeat, 1.0) * std::max(temperatureKelvin, 0.0) +
           std::max(latentHeat, 0.0) * std::clamp(liquidMassFraction, 0.0, 1.0);
}

} // namespace

AuthoritativeMeltAvailabilitySample sampleAuthoritativeShallowMeltAvailability(
    const planetRun::Snapshot* snapshot, const surfaceExplorer::SurfaceRelief* relief,
    const glm::dvec3& unitDirection) noexcept {
    AuthoritativeMeltAvailabilitySample result{};
    const double length = glm::length(unitDirection);
    const glm::dvec3 normalized =
        (std::isfinite(length) && length > 1.0e-9) ? (unitDirection / length) : glm::dvec3{0.0, 1.0, 0.0};
    const core::Vector3Double directionCore{normalized.x, normalized.y, normalized.z};

    double donorCellAreaSquareMeters = maximumFissureMeltCatchmentAreaSquareMeters;
    if (relief != nullptr && relief->planetaryCells && relief->planetaryCells->grid &&
        relief->planetaryCells->grid->totalCellCount > 0U) {
        const auto& planetary = *relief->planetaryCells;
        const std::uint32_t cellIndex = world::voronoiSphere::locateVoronoiCell(*planetary.grid, directionCore);
        result.donorCellIndex = cellIndex;
        result.hasValidDonorCellIndex = true;
        const double radiusMeters =
            planetary.referenceRadiusMeters > 10'000.0
                ? planetary.referenceRadiusMeters
                : (planetary.grid->planetRadiusMeters > 10'000.0 ? planetary.grid->planetRadiusMeters : 6.371e6);
        if (cellIndex < planetary.grid->cellSolidAnglesSteradians.size() &&
            planetary.grid->cellSolidAnglesSteradians[cellIndex] > 0.0) {
            donorCellAreaSquareMeters =
                radiusMeters * radiusMeters * planetary.grid->cellSolidAnglesSteradians[cellIndex];
        } else {
            donorCellAreaSquareMeters = (4.0 * std::numbers::pi * radiusMeters * radiusMeters) /
                                        static_cast<double>(planetary.grid->totalCellCount);
        }
    } else if (snapshot != nullptr && snapshot->sample && snapshot->sample->matter && snapshot->sample->matter->grid &&
               snapshot->sample->matter->grid->totalCellCount > 0U) {
        const auto& matterGrid = *snapshot->sample->matter->grid;
        const std::uint32_t columnIndex = world::voronoiSphere::locateVoronoiCell(matterGrid, directionCore);
        result.donorCellIndex = columnIndex;
        result.hasValidDonorCellIndex = true;
        const double radiusMeters = std::max(snapshot->reference.meanSurfaceRadiusMeters, 10'000.0);
        if (columnIndex < matterGrid.cellSolidAnglesSteradians.size() &&
            matterGrid.cellSolidAnglesSteradians[columnIndex] > 0.0) {
            donorCellAreaSquareMeters = radiusMeters * radiusMeters * matterGrid.cellSolidAnglesSteradians[columnIndex];
        }
    }
    const double catchmentAreaSquareMeters =
        std::clamp(donorCellAreaSquareMeters, 1.0, maximumFissureMeltCatchmentAreaSquareMeters);

    // 1. Check active local surface flow snapshot for genuine mobile liquid depth.
    if (relief != nullptr && relief->localFlow &&
        surfaceExplorer::hasValidLocalSurfaceFlowSnapshot(*relief->localFlow) && !relief->localFlow->ambientOnly) {
        const double sampledMobileDepthMeters =
            surfaceExplorer::sampleLocalSurfaceFlowMobileDepthMeters(*relief->localFlow, normalized);
        double flowElevation = 0.0;
        float flowTemperature = 0.0f;
        glm::vec3 flowAlbedo = result.meltMatteAlbedoRgb;
        if (sampledMobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters &&
            surfaceExplorer::sampleLocalSurfaceFlowOverlay(*relief->localFlow, normalized, 0.0, 0.0f, flowAlbedo,
                                                           flowElevation, flowTemperature, flowAlbedo) &&
            static_cast<double>(flowTemperature) > std::max(relief->localFlow->ambientSkinSolidusKelvin, 900.0)) {
            const double solidusKelvin = relief->localFlow->ambientSkinSolidusKelvin;
            const double liquidusKelvin = std::max(relief->localFlow->ambientSkinLiquidusKelvin, solidusKelvin + 50.0);
            const double meltKelvin =
                std::max(static_cast<double>(flowTemperature), relief->localFlow->ambientSkinReferenceBulkKelvin);
            const double liquidFraction = computePiecewiseMeltLiquidFraction(meltKelvin, solidusKelvin, liquidusKelvin);
            const double transferableThicknessMeters = std::min(sampledMobileDepthMeters, 1.5);
            const double volumeCubicMeters = transferableThicknessMeters * catchmentAreaSquareMeters;
            const double massKilograms = volumeCubicMeters * result.densityKilogramsPerCubicMeter;
            result.hasAuthoritativeShallowMelt = true;
            result.donorCatchmentAreaSquareMeters = catchmentAreaSquareMeters;
            result.meltTemperatureKelvin = meltKelvin;
            result.solidusTemperatureKelvin = solidusKelvin;
            result.liquidusTemperatureKelvin = liquidusKelvin;
            result.availableMeltThicknessMeters = transferableThicknessMeters;
            result.initialTransferableMeltVolumeCubicMeters = volumeCubicMeters;
            result.initialTransferableMeltMassKilograms = massKilograms;
            result.liquidMassFraction = liquidFraction;
            result.initialTransferableMeltEnthalpyJoules =
                massKilograms * computeSpecificMeltEnthalpyJoulesPerKilogram(
                                    meltKelvin, result.specificHeatJoulesPerKilogramKelvin,
                                    result.latentHeatOfFusionJoulesPerKilogram, liquidFraction);
            result.surfaceSkinTemperatureKelvin = static_cast<double>(flowTemperature);
            return result;
        }
    }

    // 2. Check authoritative L_surface crustal state and 3D radial mantle column equation-of-state partial melt.
    double skinKelvin = 290.0;
    double solidusKelvin = 1320.0;
    double liquidusKelvin = 1580.0;
    double activeCrustalHeatFlux = 0.0;
    double pendingFluidDepthMeters = 0.0;
    double pendingFluidTemperatureKelvin = 0.0;
    double density = 2950.0;
    double specificHeat = 1200.0;
    double latentHeat = 4.0e5;
    double liquidViscosity = 100.0;
    double emissivity = 0.90;

    if (relief != nullptr && relief->planetaryCells && relief->planetaryCells->grid &&
        relief->planetaryCells->grid->totalCellCount > 0U) {
        const auto& planetary = *relief->planetaryCells;
        const std::uint32_t cellIndex = result.donorCellIndex;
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
                    if (pendingCell.fluidDensityKilogramsPerCubicMeter > 500.0) {
                        density = pendingCell.fluidDensityKilogramsPerCubicMeter;
                    }
                    if (pendingCell.specificHeatCapacityJoulesPerKilogramKelvin > 100.0) {
                        specificHeat = pendingCell.specificHeatCapacityJoulesPerKilogramKelvin;
                    }
                    if (pendingCell.latentHeatOfFusionJoulesPerKilogram >= 0.0) {
                        latentHeat = pendingCell.latentHeatOfFusionJoulesPerKilogram;
                    }
                    if (pendingCell.thermalEmissivity > 0.1) {
                        emissivity = pendingCell.thermalEmissivity;
                    }
                    break;
                }
            }
        }
    }

    double topColumnLiquidFraction = 0.0;
    double topColumnTemperatureKelvin = 0.0;
    double topColumnLiquidVolumeCubicMeters = 0.0;
    double underlyingLiquidFraction = 0.0;
    double underlyingTemperatureKelvin = 0.0;
    double underlyingLiquidVolumeCubicMeters = 0.0;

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
                topColumnLiquidVolumeCubicMeters = std::max(0.0, mixture->liquidVolumeCubicMeters);
                solidusKelvin = mixture->firstMeltSolidusTemperatureKelvin;
                liquidusKelvin = mixture->liquidusTemperatureKelvin;
                density = mixture->densityKilogramsPerCubicMeter;
                specificHeat = mixture->specificHeatCapacityJoulesPerKilogramKelvin;
                latentHeat = std::max(0.0, mixture->latentHeatOfFusionJoulesPerKilogram);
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
                    underlyingLiquidVolumeCubicMeters = std::max(0.0, underlyingMixture->liquidVolumeCubicMeters);
                }
            }
        }
    }

    result.surfaceSkinTemperatureKelvin = skinKelvin;
    result.solidusTemperatureKelvin = solidusKelvin;
    result.liquidusTemperatureKelvin = std::max(liquidusKelvin, solidusKelvin + 50.0);
    result.densityKilogramsPerCubicMeter = std::max(density, 500.0);
    result.specificHeatJoulesPerKilogramKelvin = std::max(specificHeat, 100.0);
    result.latentHeatOfFusionJoulesPerKilogram = std::max(latentHeat, 0.0);
    result.liquidViscosityPascalSeconds = liquidViscosity;
    result.thermalEmissivity = emissivity;

    // Strictly material-first gate: cold dry rock returns hasAuthoritativeShallowMelt == false with 0.000000 donor
    // budget.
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

    const double clampedMeltTemperature =
        std::clamp(sourceMeltTemperature, solidusKelvin, std::max(result.liquidusTemperatureKelvin + 220.0, 2200.0));
    const double authoritativeColumnLiquidVolume =
        (hasTopPartialMelt ? topColumnLiquidVolumeCubicMeters : 0.0) +
        (hasPressurizedSubsurfaceMelt ? underlyingLiquidVolumeCubicMeters : 0.0);
    const double pendingTransferableVolume =
        hasPendingSurfaceMelt ? (pendingFluidDepthMeters * catchmentAreaSquareMeters) : 0.0;
    const double columnTransferableVolume =
        (hasTopPartialMelt || hasPressurizedSubsurfaceMelt)
            ? std::min(authoritativeColumnLiquidVolume,
                       std::clamp(0.45 + 1.2 * std::max(topColumnLiquidFraction, underlyingLiquidFraction), 0.35, 2.0) *
                           catchmentAreaSquareMeters)
            : 0.0;
    const double transferableVolumeCubicMeters = std::max(pendingTransferableVolume, columnTransferableVolume);
    if (!(transferableVolumeCubicMeters > 1.0e-6)) {
        return result;
    }

    const double effectiveLiquidFraction =
        std::max({computePiecewiseMeltLiquidFraction(clampedMeltTemperature, result.solidusTemperatureKelvin,
                                                     result.liquidusTemperatureKelvin),
                  hasTopPartialMelt ? topColumnLiquidFraction : 0.0,
                  hasPressurizedSubsurfaceMelt ? underlyingLiquidFraction : 0.0});
    const double transferableMassKilograms = transferableVolumeCubicMeters * result.densityKilogramsPerCubicMeter;

    result.hasAuthoritativeShallowMelt = true;
    result.donorCatchmentAreaSquareMeters = catchmentAreaSquareMeters;
    result.meltTemperatureKelvin = clampedMeltTemperature;
    result.availableMeltThicknessMeters =
        std::clamp(transferableVolumeCubicMeters / catchmentAreaSquareMeters, 0.0, 2.0);
    result.initialTransferableMeltVolumeCubicMeters = transferableVolumeCubicMeters;
    result.initialTransferableMeltMassKilograms = transferableMassKilograms;
    result.liquidMassFraction = std::clamp(effectiveLiquidFraction, 0.0, 1.0);
    result.initialTransferableMeltEnthalpyJoules =
        transferableMassKilograms * computeSpecificMeltEnthalpyJoulesPerKilogram(
                                        result.meltTemperatureKelvin, result.specificHeatJoulesPerKilogramKelvin,
                                        result.latentHeatOfFusionJoulesPerKilogram, result.liquidMassFraction);
    return result;
}

} // namespace derivean::engine::seismicMechanics
