#pragma once

#include "CrustOverlayChecks.hpp"
#include "IsostasyOverlayChecks.hpp"
#include "SecularDiagnosticsContractChecks.hpp"
#include "TectonicOverlayChecks.hpp"
#include "planet-generation-inspector/schema/PlanetGenerationDiagnosticsReading.hpp"
#include "planet-surface-map/fn/AttachSecularThermalLayers.hpp"
#include "planet-surface-map/fn/SurfaceMapPalette.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Context.h>
#include <RmlUi/Core/Element.h>
#include <cmath>
#include <glm/geometric.hpp>
#include <limits>
#include <string>

namespace derivean::application::test {

[[nodiscard]] inline bool verifyConvectionPaletteVectorsAndZeroBoundary(
    const simulation::sphere::VoronoiSphereGrid& fineGrid, const render::world::PlanetSurfaceMap& nativeFineMap,
    Rml::Element* rampElement) {
    const auto nanSequentialColor = render::world::surfaceMapColor(std::numeric_limits<double>::quiet_NaN());
    const auto nanDivergingColor = render::world::divergingConvectionColor(std::numeric_limits<double>::quiet_NaN());
    const bool vikPaletteEndpointsMatch =
        std::isfinite(nanSequentialColor.r) && std::isfinite(nanSequentialColor.g) &&
        std::isfinite(nanSequentialColor.b) && std::isfinite(nanDivergingColor.r) &&
        std::isfinite(nanDivergingColor.g) && std::isfinite(nanDivergingColor.b) && rampElement &&
        rampElement->GetNumChildren() == 9 &&
        rampElement->GetChild(0)->GetProperty<Rml::Colourb>("background-color") == Rml::Colourb(2, 10, 39, 255) &&
        rampElement->GetChild(4)->GetProperty<Rml::Colourb>("background-color") == Rml::Colourb(246, 245, 244, 255) &&
        rampElement->GetChild(8)->GetProperty<Rml::Colourb>("background-color") == Rml::Colourb(39, 4, 8, 255);

    bool flowVectorsAlignedWithVelocity = false;
    for (std::size_t cellIndex = 0U; cellIndex < nativeFineMap.tangentVectorsAndStrengths.size(); ++cellIndex) {
        const glm::vec4 arrow = nativeFineMap.tangentVectorsAndStrengths[cellIndex];
        const glm::vec3 velocity = nativeFineMap.mantleHorizontalVelocitiesMetersPerSecond[cellIndex];
        const float speed = glm::length(velocity);
        if (arrow.w > 0.1f && speed > 1.0e-18f) {
            const auto& direction = fineGrid.cellDirections[cellIndex];
            const float normalDot = std::abs(arrow.x * static_cast<float>(direction.coordinateX) +
                                             arrow.y * static_cast<float>(direction.coordinateY) +
                                             arrow.z * static_cast<float>(direction.coordinateZ));
            if (normalDot < 1.0e-3f && glm::dot(glm::vec3{arrow.x, arrow.y, arrow.z}, velocity / speed) > 0.999f) {
                flowVectorsAlignedWithVelocity = true;
                break;
            }
        }
    }

    bool zeroDivergenceBoundaryHighlighted = false;
    for (std::size_t edgeIndex = 0U; edgeIndex < fineGrid.edges.size(); ++edgeIndex) {
        const auto& edge = fineGrid.edges[edgeIndex];
        const double firstValue = nativeFineMap.mantleConvection.values[edge.firstCellIndex];
        const double secondValue = nativeFineMap.mantleConvection.values[edge.secondCellIndex];
        if (((firstValue > 0.0 && secondValue <= 0.0) || (firstValue <= 0.0 && secondValue > 0.0)) &&
            nativeFineMap.edgeOverlayColorsAndWeights[edgeIndex].w > 0.5f) {
            zeroDivergenceBoundaryHighlighted = true;
            break;
        }
    }

    return vikPaletteEndpointsMatch && flowVectorsAlignedWithVelocity && zeroDivergenceBoundaryHighlighted &&
           nativeFineMap.mantleConvection.minimum < 0.0 && nativeFineMap.mantleConvection.maximum > 0.0 &&
           nativeFineMap.mantleConvection.minimum == -nativeFineMap.mantleConvection.maximum &&
           !nativeFineMap.mantleHorizontalVelocitiesMetersPerSecond.empty();
}

template <typename ElementLookup, typename ClickElement>
[[nodiscard]] inline bool verifySecularOverlayAndSimulationTabHud(
    ui::DiagnosticHud& hud, Rml::Context* context, const simulation::sphere::VoronoiSphereGrid& fineGrid,
    const simulation::secularThermal::SecularThermalPlanetState& secularSample,
    render::world::PlanetSurfaceMap& nativeFineMap, const render::world::PlanetSurfaceMap& highDetailSecularMap,
    const PlanetGenerationDiagnosticsReading& reading, std::size_t probedFineGridCellIndex, ElementLookup&& element,
    ClickElement&& clickElement) {
    const bool secularOverlayClicked = clickElement("overlay-geothermal-heat-flux");
    const auto secularOverlaySelected = hud.consumePendingOrbitalDiagnosticOverlayMode();
    hud.publishPlanetMap(true, engine::camera::OrbitalDiagnosticOverlayMode::GeothermalHeatFlux, nativeFineMap,
                         probedFineGridCellIndex, true);
    context->Update();
    const bool locationOnlyShowsProbeOnGlobe =
        element("surface-cell-probe")->IsVisible(true) && !element("surface-explorer-readings")->IsVisible(true) &&
        element("surface-map-scale-title")->GetInnerRML() == "Geothermal heat flux" &&
        element("planet-grid-toggle-vectors")->GetInnerRML() == "Heat flux gradient [V]" &&
        element("probe-cell-secular-index")->GetInnerRML() == "718 / 2562" &&
        element("probe-cell-mantle-temperature")->GetInnerRML() == "1584.2 K" &&
        element("probe-cell-mantle-flow")->GetInnerRML().find("cm/yr") != std::string::npos &&
        element("probe-cell-mantle-viscosity")->GetInnerRML().find("Pa·s") != std::string::npos;

    hud.publishPlanetMap(true, engine::camera::OrbitalDiagnosticOverlayMode::ThermalState, nativeFineMap,
                         probedFineGridCellIndex, true);
    context->Update();
    const bool nativeThermalHereLabelValid =
        element("surface-map-scale-title")->GetInnerRML() == "Surface temperature" &&
        element("surface-map-here")->GetInnerRML().find("Here ") == 0U &&
        element("planet-grid-toggle-vectors")->GetInnerRML() == "Surface thermal gradient [V]";

    hud.publishPlanetMap(true, engine::camera::OrbitalDiagnosticOverlayMode::ThermalState, highDetailSecularMap, 0U,
                         true);
    context->Update();
    const bool interpolatedThermalHereLabelValid =
        element("surface-map-here")->GetInnerRML().find("Interpolated ") == 0U;

    const bool convectionOverlayClicked = clickElement("overlay-mantle-convection");
    const auto convectionOverlaySelected = hud.consumePendingOrbitalDiagnosticOverlayMode();
    render::world::refreshPlanetSurfaceMapGradientOverlays(
        engine::camera::OrbitalDiagnosticOverlayMode::MantleConvection, nativeFineMap);
    hud.publishPlanetMap(true, engine::camera::OrbitalDiagnosticOverlayMode::MantleConvection, nativeFineMap,
                         probedFineGridCellIndex, true);
    context->Update();
    const bool paletteAndVectorsValid =
        verifyConvectionPaletteVectorsAndZeroBoundary(fineGrid, nativeFineMap, element("surface-map-ramp"));
    const bool exactHereLabel =
        !nativeFineMap.secularLayersInterpolated && element("surface-map-here")->GetInnerRML().find("Here ") == 0U;
    hud.publishPlanetMap(true, engine::camera::OrbitalDiagnosticOverlayMode::MantleConvection, highDetailSecularMap, 0U,
                         true);
    context->Update();
    const bool interpolatedHereLabel = highDetailSecularMap.secularLayersInterpolated &&
                                       element("surface-map-here")->GetInnerRML().find("Interpolated ") == 0U;
    const bool convectionOverlayValid =
        convectionOverlayClicked &&
        convectionOverlaySelected == engine::camera::OrbitalDiagnosticOverlayMode::MantleConvection &&
        element("surface-map-scale-title")->GetInnerRML() == "Mantle upwelling / downwelling" && exactHereLabel &&
        interpolatedHereLabel && element("planet-grid-toggle-vectors")->GetInnerRML() == "Mantle flow [V]" &&
        paletteAndVectorsValid;

    const bool simulationTabClicked = clickElement("surface-inspect-simulation");
    context->Update();
    const bool contractsValid = verifySecularDiagnosticsAndFallbackContracts(hud, context, secularSample, nativeFineMap,
                                                                             reading, probedFineGridCellIndex, element);
    const bool tectonicOverlaysValid =
        verifyTectonicPlateAndStressOverlays(hud, context, fineGrid, secularSample, nativeFineMap, highDetailSecularMap,
                                             probedFineGridCellIndex, element, clickElement);
    const bool crustOverlaysValid = verifyCrustMapLayersAndHudDiagnostics(
        hud, context, fineGrid, secularSample, nativeFineMap, highDetailSecularMap, reading, probedFineGridCellIndex,
        element, clickElement);
    const bool isostasyOverlaysValid = verifyIsostasyMapLayersAndHudDiagnostics(
        hud, context, fineGrid, secularSample, nativeFineMap, highDetailSecularMap, reading, probedFineGridCellIndex,
        element, clickElement);

    const bool simulationTabReadoutsValid =
        simulationTabClicked && contractsValid && tectonicOverlaysValid && crustOverlaysValid &&
        isostasyOverlaysValid && element("surface-secular-thermal")->IsVisible(true) &&
        element("secular-geological-eon")->GetInnerRML() == "Phanerozoic" &&
        element("secular-thermal-regime")->GetInnerRML() == "Solid mantle (lockup 0.91 Myr)" &&
        element("secular-mantle-temperature")->GetInnerRML() == "1580.1 K" &&
        element("secular-lower-mantle-contrast")->GetInnerRML() == "1625.0 K · Δ221.4 K" &&
        element("secular-mantle-convection")->GetInnerRML().find("· 14") != std::string::npos &&
        element("secular-tectonic-plates")->GetInnerRML() == "Molten (0 plates)" &&
        element("secular-plate-boundaries")->GetInnerRML().find("MPa") != std::string::npos &&
        element("secular-step-energy-drift")->GetInnerRML() == "3.00e-15 · 9.00e-15";
    const bool backToLocationTab = clickElement("surface-inspect-location");
    context->Update();
    return secularOverlayClicked &&
           secularOverlaySelected == engine::camera::OrbitalDiagnosticOverlayMode::GeothermalHeatFlux &&
           locationOnlyShowsProbeOnGlobe && nativeThermalHereLabelValid && interpolatedThermalHereLabelValid &&
           convectionOverlayValid && simulationTabReadoutsValid && backToLocationTab;
}

} // namespace derivean::application::test
