#pragma once

#include "planet-generation-inspector/schema/PlanetGenerationDiagnosticsReading.hpp"
#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "planet-surface-map/fn/SelectPlanetSurfaceMapLayer.hpp"
#include "planet-surface/fn/PublishPlanetSurfaceFrame.hpp"
#include "planet-surface/schema/PlanetSurfaceSessionState.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Core.h>
#include <algorithm>
#include <cstdio>
#include <format>

namespace derivean::application::test {

template <typename ElementLookup, typename ClickElement>
bool verifyHydrostaticInspector(ui::DiagnosticHud& inspector, Rml::Context& context,
                                const simulation::planet::PlanetState& planet, render::world::PlanetSurfaceMap map,
                                std::size_t selectedCell, const ElementLookup& element, const ClickElement& click) {
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    PlanetSurfaceSessionState session;
    session.navigation.opened = true;
    session.launchMode = PlanetLaunchMode::GenerationInspector;
    session.planetState = planet;
    session.surfaceMap = std::move(map);
    const auto& slice = session.surfaceMap;
    const auto& grid = *planet.grid;
    const auto& direction = grid.cellDirections[selectedCell];
    session.navigation.pickedSurfaceDirection =
        glm::dvec3{direction.coordinateX, direction.coordinateY, direction.coordinateZ};
    const auto text = [&](const char* name) {
        return element(name)->GetInnerRML();
    };
    const auto publish = [&](double depthMeters, Mode mode) {
        if (!render::world::setVolumeDepth(session.surfaceMap, depthMeters)) {
            return false;
        }
        const auto probe = resolveCurrentProbedPlanetCell(session, PlanetSessionStage::GenerationInspector);
        if (!probe || !probe->hydrostatics || probe->gridCellIndex != selectedCell ||
            probe->volumeDepthMeters != depthMeters) {
            return false;
        }
        PlanetGenerationDiagnosticsReading reading{};
        reading.launchMode = session.launchMode;
        reading.navigationOpen = true;
        reading.sessionStage = PlanetSessionStage::GenerationInspector;
        reading.probedCell = *probe;
        inspector.publishPlanetGenerationDiagnostics(reading);
        inspector.publishPlanetMap(true, mode, slice, selectedCell);
        context.Update();
        const auto& sample = *probe->hydrostatics;
        if (render::world::isSilicateLayer(mode)) {
            const auto& silicate = probe->material.silicate;
            const auto here = text("surface-map-here");
            if (!silicate) {
                return !element("silicate-reading")->IsVisible(true) && !element("surface-map-ramp")->IsVisible(true) &&
                       text("material-legend").contains("No silicate reading") &&
                       here.contains(text("probe-material")) && !here.contains(" K") && !here.contains("%");
            }
            const auto interval = text("silicate-reading");
            return element("silicate-reading")->IsVisible(true) && element("surface-map-ramp")->IsVisible(true) &&
                   element("volume-depth-controls")->IsVisible(true) && !element("voxel-reading")->IsVisible(true) &&
                   here == std::format("Cell {} · {:.1f} K · {:.2f}% melt", selectedCell, silicate->temperatureKelvin,
                                       100. * silicate->meltMassFraction) &&
                   interval.contains(text("probe-pressure")) &&
                   interval.contains(std::format("Melting starts {:.1f} K · Ends {:.1f} K", silicate->solidusKelvin,
                                                 silicate->liquidusKelvin));
        }
        const auto value = mode == Mode::Gravity ? text("probe-gravity") : text("probe-pressure");
        return element("volume-depth-controls")->IsVisible(true) && element("hydrostatic-reading")->IsVisible(true) &&
               !element("voxel-reading")->IsVisible(true) && text("surface-map-here") == "All cells · " + value &&
               text("probe-gravity") == std::format("{:.6g} m/s²", sample.gravityMetersPerSecondSquared) &&
               text("probe-reference-density") ==
                   std::format("{:.6g} kg/m³", sample.referenceDensityKilogramsPerCubicMeter) &&
               text("hydrostatic-reading").contains(text("probe-reference-density"));
    };
    if (!click("overlay-gravity") || inspector.consumePendingOrbitalDiagnosticOverlayMode() != Mode::Gravity ||
        !publish(0., Mode::Gravity) || text("probe-pressure") != "0 GPa" ||
        text("probe-reference-density") != "0 kg/m³" || text("probe-gravity") == "0 m/s²" ||
        !click("overlay-pressure") || inspector.consumePendingOrbitalDiagnosticOverlayMode() != Mode::Pressure ||
        !publish(.001, Mode::Pressure) || !text("probe-pressure").ends_with(" Pa") || !publish(1., Mode::Pressure) ||
        !text("probe-pressure").ends_with(" kPa") || !publish(750., Mode::Pressure) ||
        !text("probe-pressure").ends_with(" MPa") || text("probe-reference-density") != text("probe-density") ||
        !click("surface-inspect-planet")) {
        return false;
    }

    inspector.resizeViewport(1600, 1200, 2.f);
    context.Update();
    const auto bottom = [](Rml::Element& panel) {
        return panel.GetAbsoluteOffset(Rml::BoxArea::Border).y + panel.GetBox().GetSize(Rml::BoxArea::Border).y;
    };
    const auto legendTop = element("surface-map-scale")->GetAbsoluteOffset(Rml::BoxArea::Border).y;
    const auto fits = [](Rml::Element& panel) {
        return panel.GetClientWidth() > 0.f && panel.GetScrollWidth() <= panel.GetClientWidth() + 1.f;
    };
    bool readable = element("surface-hydrostatic-profile")->IsVisible(true) &&
                    bottom(*element("surface-inspector")) <= legendTop &&
                    bottom(*element("surface-map-panels")) <= legendTop && text("profile-probe").contains("0.75") &&
                    text("profile-boundary").contains("2891") && text("profile-center").contains("6371") &&
                    fits(*element("surface-map-scale"));
    for (const char* identifier : {"profile-surface", "profile-boundary", "profile-center", "profile-probe"}) {
        const auto& row = *element(identifier);
        readable &= row.GetNumChildren() == 5 && bottom(*element(identifier)) <= bottom(*element("surface-inspector"));
        for (int index = 0; index < row.GetNumChildren(); ++index) {
            readable &= fits(*row.GetChild(index));
        }
    }
    auto* controls = element("surface-map-panels");
    controls->SetScrollTop(controls->GetScrollHeight());
    context.Update();
    const auto pressed = click("volume-center") ? inspector.takePlanetGridControlAction() : std::nullopt;
    readable &= pressed && pressed->depth == ui::PlanetGridControlAction::Depth::Center;
    controls->SetScrollTop(0.f);
    std::printf("[hydrostatic-inspector] 800x600, inspector %.0f, layers %.0f, legend %.0f, profile %s\n",
                bottom(*element("surface-inspector")), bottom(*element("surface-map-panels")), legendTop,
                readable ? "PASS" : "FAIL");
    inspector.resizeViewport(2880, 1800, 2.f);
    const bool center = publish(grid.planetRadiusMeters, Mode::Pressure) && text("probe-gravity") == "0 m/s²" &&
                        text("probe-pressure").ends_with(" GPa") && text("probe-pressure") != "0 GPa" &&
                        text("profile-probe").contains("6371");
    if (!readable || !center || !click("surface-inspect-location") || !click("overlay-temperature") ||
        inspector.consumePendingOrbitalDiagnosticOverlayMode() != Mode::Temperature ||
        !publish(0., Mode::Temperature) || !text("surface-map-here").contains("Empty") ||
        !publish(750., Mode::Temperature) || !text("surface-map-here").contains("100.00% melt") ||
        text("surface-map-minimum") != std::format("{:.1f} K", slice.temperature.minimum) ||
        text("surface-map-maximum") != std::format("{:.1f} K", slice.temperature.maximum)) {
        return false;
    }

    // Tens of kelvin of variation must use the visible ramp even around 3600 K.
    const auto& temperatures = slice.temperature;
    const auto [cold, hot] = std::ranges::minmax_element(temperatures.values);
    const auto red = [&](auto iterator) {
        return temperatures.colors.at(static_cast<std::size_t>(iterator - temperatures.values.begin())).r;
    };
    if (red(hot) - red(cold) < .5f) {
        std::fprintf(stderr,
                     "750 m temperature scale %.1f to %.1f K spans %.3f of red, expected at least half the channel\n",
                     *cold, *hot, red(hot) - red(cold));
        return false;
    }
    inspector.resizeViewport(1600, 1200, 2.f);
    context.Update();
    const auto fitsLegend = [&] {
        const auto top = element("surface-map-scale")->GetAbsoluteOffset(Rml::BoxArea::Border).y;
        return bottom(*element("surface-inspector")) <= top && bottom(*element("surface-map-panels")) <= top &&
               fits(*element("surface-map-scale")) && fits(*element("silicate-reading")) &&
               fits(*element("overlay-temperature")) && fits(*element("overlay-melt-fraction"));
    };
    const bool silicateReadable = fitsLegend() && click("overlay-melt-fraction") &&
                                  inspector.consumePendingOrbitalDiagnosticOverlayMode() == Mode::MeltFraction &&
                                  publish(1'400'000., Mode::MeltFraction) && fitsLegend() &&
                                  text("surface-map-minimum") == "0.00%" && text("surface-map-maximum") == "100.00%" &&
                                  !text("surface-map-here").contains("100.00% melt") &&
                                  publish(grid.planetRadiusMeters, Mode::MeltFraction) && fitsLegend() &&
                                  text("surface-map-here").contains("metal v1");
    std::printf("[silicate-inspector] 800x600, temperature, melt mass fraction and melting interval %s\n",
                silicateReadable ? "PASS" : "FAIL");
    inspector.resizeViewport(2880, 1800, 2.f);
    context.Update();
    return silicateReadable;
}

} // namespace derivean::application::test
