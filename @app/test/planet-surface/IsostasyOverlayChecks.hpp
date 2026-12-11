#pragma once

#include "planet-generation-inspector/fn/BuildSecularThermalDiagnosticsReading.hpp"
#include "planet-generation-inspector/schema/PlanetGenerationDiagnosticsReading.hpp"
#include "planet-surface-map/fn/AttachSecularThermalLayers.hpp"
#include "planet-surface-map/fn/SurfaceMapPalette.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "secular-thermal/schema/SecularThermalPlanetState.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Context.h>
#include <RmlUi/Core/Element.h>
#include <cmath>
#include <cstddef>
#include <glm/vec4.hpp>
#include <memory>
#include <string>
#include <vector>

namespace derivean::application::test {

template <typename ElementLookup, typename ClickElement>
[[nodiscard]] inline bool verifyIsostasyMapLayersAndHudDiagnostics(
    ui::DiagnosticHud& diagnosticHud, Rml::Context* context, const simulation::sphere::VoronoiSphereGrid& fineGrid,
    const simulation::secularThermal::SecularThermalPlanetState& secularSample,
    const render::world::PlanetSurfaceMap& baseSecularMap, const render::world::PlanetSurfaceMap& highDetailSecularMap,
    const PlanetGenerationDiagnosticsReading& baseReading, std::size_t probedFineGridCellIndex, ElementLookup&& element,
    ClickElement&& clickElement) {
    using enum engine::camera::OrbitalDiagnosticOverlayMode;

    auto isostasySample = secularSample;
    isostasySample.tectonicPlates.activePlateCount = 2U;
    for (std::size_t cellIndex = 0U; cellIndex < fineGrid.totalCellCount; ++cellIndex) {
        const bool northern = fineGrid.cellDirections[cellIndex].coordinateY >= 0.0;
        isostasySample.tectonicPlates.cells[cellIndex].plateIdentifier = northern ? 1U : 2U;
        isostasySample.tectonicPlates.cells[cellIndex].plateVelocityMetersPerSecond = {0.0, 0.0,
                                                                                       northern ? 1.0e-9 : -1.0e-9};
        isostasySample.tectonicPlates.cells[cellIndex].plateSpeedMetersPerSecond = 1.0e-9;
        auto& cell = isostasySample.isostasy.cells[cellIndex];
        cell.surfaceElevationMeters = northern ? 4200.0 : -3500.0;
        cell.equilibriumElevationMeters = northern ? 4210.0 : -3490.0;
        cell.airyCrustalBuoyancyMeters = northern ? 4100.0 : -1800.0;
        cell.thermalPrattSubsidenceMeters = northern ? 200.0 : -1100.0;
        cell.dynamicTopographyMeters = northern ? -100.0 : -200.0;
        cell.trenchFlexureMeters = northern ? 0.0 : -400.0;
        cell.mohoDepthMeters = northern ? 44'000.0 : 10'000.0;
    }
    for (std::size_t edgeIndex = 0U; edgeIndex < fineGrid.edges.size(); ++edgeIndex) {
        const auto& edge = fineGrid.edges[edgeIndex];
        const bool crossesEquator = (fineGrid.cellDirections[edge.firstCellIndex].coordinateY >= 0.0) !=
                                    (fineGrid.cellDirections[edge.secondCellIndex].coordinateY >= 0.0);
        isostasySample.crust.edges[edgeIndex].boundaryRole =
            crossesEquator ? simulation::crustEvolution::CrustBoundaryRole::OceanicSubduction
                           : simulation::crustEvolution::CrustBoundaryRole::Interior;
    }

    auto hasStrongOverlay = [](const std::vector<glm::vec4>& entries, float threshold) {
        for (const auto& entry : entries) {
            if (entry.w > threshold) {
                return true;
            }
        }
        return false;
    };

    auto nativeMap = baseSecularMap;
    render::world::attachSecularThermalLayers(isostasySample, Elevation, nativeMap);
    const bool elevationClicked = clickElement("overlay-elevation");
    const auto elevationSelected = diagnosticHud.consumePendingOrbitalDiagnosticOverlayMode();
    diagnosticHud.publishPlanetMap(true, Elevation, nativeMap, probedFineGridCellIndex, true);
    context->Update();
    Rml::Element* rampElement = element("surface-map-ramp");
    const auto swatchZero = rampElement->GetChild(0)->GetProperty<Rml::Colourb>("background-color");
    const auto swatchLast =
        rampElement->GetChild(rampElement->GetNumChildren() - 1)->GetProperty<Rml::Colourb>("background-color");
    const bool elevationValid = elevationClicked && elevationSelected == Elevation &&
                                element("surface-map-scale-title")->GetInnerRML() == "Elevation" &&
                                element("surface-map-minimum")->GetInnerRML() == "-3500 m" &&
                                element("surface-map-maximum")->GetInnerRML() == "+4200 m" &&
                                element("surface-map-range")->GetInnerRML() == "Δ 7700 m" &&
                                element("surface-map-here")->GetInnerRML().find("Here ") == 0U &&
                                element("planet-grid-toggle-vectors")->GetInnerRML() == "Plate velocity [V]" &&
                                swatchZero.blue > swatchZero.red && swatchLast.red > 210U && swatchLast.green > 210U &&
                                hasStrongOverlay(nativeMap.tangentVectorsAndStrengths, 0.2f) &&
                                hasStrongOverlay(nativeMap.edgeOverlayColorsAndWeights, 1.8f);

    const bool mohoClicked = clickElement("overlay-moho-depth");
    const auto mohoSelected = diagnosticHud.consumePendingOrbitalDiagnosticOverlayMode();
    render::world::refreshPlanetSurfaceMapGradientOverlays(MohoDepth, nativeMap);
    diagnosticHud.publishPlanetMap(true, MohoDepth, nativeMap, probedFineGridCellIndex, true);
    context->Update();
    const bool mohoValid = mohoClicked && mohoSelected == MohoDepth &&
                           element("surface-map-scale-title")->GetInnerRML() == "Moho depth" &&
                           element("surface-map-minimum")->GetInnerRML() == "10.0 km" &&
                           element("surface-map-maximum")->GetInnerRML() == "44.0 km" &&
                           element("surface-map-range")->GetInnerRML() == "Δ 34.0 km" &&
                           element("planet-grid-toggle-vectors")->GetInnerRML() == "Plate velocity [V]" &&
                           hasStrongOverlay(nativeMap.edgeOverlayColorsAndWeights, 1.8f);

    // High-detail L=5 barycentric resampling preserves elevation and Moho bounds and displays Interpolated label.
    auto highDetailMap = highDetailSecularMap;
    render::world::attachSecularThermalLayers(isostasySample, Elevation, highDetailMap);
    diagnosticHud.publishPlanetMap(true, Elevation, highDetailMap, 0U, true);
    context->Update();
    const bool highDetailValid = highDetailMap.secularLayersInterpolated &&
                                 highDetailMap.elevation.minimum <= -3499.0 &&
                                 highDetailMap.elevation.maximum >= 4199.0 && highDetailMap.mohoDepth.minimum <= 10.1 &&
                                 highDetailMap.mohoDepth.maximum >= 43.9 &&
                                 element("surface-map-here")->GetInnerRML().find("Interpolated ") == 0U;

    // Zero-cell grid clears elevation and Moho depth layers without stale values.
    render::world::PlanetSurfaceMap zeroCellMap{};
    zeroCellMap.grid = std::make_shared<simulation::sphere::VoronoiSphereGrid>();
    zeroCellMap.elevation.values.push_back(123.0);
    zeroCellMap.mohoDepth.values.push_back(25.0);
    render::world::attachSecularThermalLayers(isostasySample, Elevation, zeroCellMap);
    const bool zeroCellSafe = zeroCellMap.elevation.values.empty() && zeroCellMap.mohoDepth.values.empty();

    // Cell Probe & Simulation tab isostasy readouts.
    auto isostasyReading = baseReading;
    isostasyReading.secularThermal->minimumElevationMeters = -4459.0;
    isostasyReading.secularThermal->maximumElevationMeters = 5374.0;
    isostasyReading.secularThermal->meanOceanicElevationMeters = -2344.0;
    isostasyReading.secularThermal->meanContinentalElevationMeters = 3001.0;
    isostasyReading.secularThermal->hypsometricBimodalitySeparationMeters = 7000.0;
    isostasyReading.secularThermal->meanMohoDepthMeters = 21'700.0;
    isostasyReading.secularThermal->maximumMohoDepthMeters = 49'500.0;
    isostasyReading.secularThermal->probedAiryCrustalBuoyancyMeters = 4100.0;
    isostasyReading.secularThermal->probedThermalPrattSubsidenceMeters = 200.0;
    isostasyReading.secularThermal->probedDynamicTopographyMeters = -100.0;
    isostasyReading.secularThermal->probedTrenchFlexureMeters = 0.0;
    isostasyReading.secularThermal->probedMohoDepthMeters = 44'000.0;
    isostasyReading.secularThermal->probedEquilibriumElevationMeters = 4210.0;
    diagnosticHud.publishPlanetGenerationDiagnostics(isostasyReading);
    context->Update();
    const bool hudReadoutsValid = element("secular-elevation-range")->GetInnerRML() == "-4459 .. +5374 m" &&
                                  element("secular-hypsometry-means")->GetInnerRML() == "-2344 / +3001 m" &&
                                  element("secular-hypsometry-moho")->GetInnerRML() == "Δ7000 m · 21.7/49.5 km" &&
                                  element("probe-cell-isostasy")->GetInnerRML() == "+4100/+200/-100/+0 m" &&
                                  element("probe-cell-moho-depth")->GetInnerRML() == "44.0 km · target +4210 m";

    diagnosticHud.publishPlanetGenerationDiagnostics(baseReading);
    context->Update();
    return elevationValid && mohoValid && highDetailValid && zeroCellSafe && hudReadoutsValid;
}

} // namespace derivean::application::test
