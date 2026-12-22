// Cohesive planetary inspector UI formatter (299 lines): formats active planetary state, atmosphere composition and
// greenhouse diagnostics, bolide activity, selected column readout, and layer-legend text for RmlUi.
#include "ui/planet/fn/Inspector.hpp"

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "mcp/constant/PlanetLayers.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "planet/fn/SurfaceDayTimeJumpPresets.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/planet/fn/InspectionRows.hpp"
#include "ui/planet/fn/PlanetForm.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <optional>
#include <string>

namespace derivean::application::ui {
namespace {

using engine::planetView::Layer;

std::string formatPercent(double fraction) {
    return std::format("{:.2f}%", std::clamp(fraction, 0.0, 1.0) * 100.0);
}

std::string formatAtmosphericPressure(double pressurePascals) {
    if (!(pressurePascals > 0.0)) {
        return "Vacuum";
    }
    if (pressurePascals >= 1.0e4) {
        return std::format("{:.2f} bar", pressurePascals * 1.0e-5);
    }
    if (pressurePascals >= 100.0) {
        return std::format("{:.2f} kPa", pressurePascals * 1.0e-3);
    }
    return std::format("{:.2f} Pa", pressurePascals);
}

std::string formatMaterialPressure(double pressurePascals) {
    if (pressurePascals >= 1.0e8) {
        return std::format("{:.3f} GPa", pressurePascals * 1.0e-9);
    }
    if (pressurePascals >= 1.0e6) {
        return std::format("{:.2f} MPa", pressurePascals * 1.0e-6);
    }
    return formatAtmosphericPressure(pressurePascals);
}

[[nodiscard]] std::optional<std::uint32_t> locateSelectedSurfaceCell(const PlanetFrame& frame) noexcept {
    if (!frame.selection || !frame.surfaceMap || !frame.surfaceMap->grid ||
        frame.surfaceMap->grid->totalCellCount == 0U) {
        return std::nullopt;
    }
    const std::uint32_t surfaceCellIndex =
        world::voronoiSphere::locateVoronoiCell(*frame.surfaceMap->grid, frame.selection->unitDirection);
    return surfaceCellIndex < frame.surfaceMap->grid->totalCellCount ? std::optional<std::uint32_t>{surfaceCellIndex}
                                                                     : std::nullopt;
}

} // namespace

void displayScale(Rml::ElementDocument& document, const PlanetFrame& frame) {
    const auto* layer = frame.surfaceMap ? render::world::selectPlanetSurfaceMapLayer(
                                               *frame.surfaceMap, engine::planetView::toOverlayMode(frame.view.layer))
                                         : nullptr;
    show(document, "legend", layer != nullptr);
    if (!layer) {
        return;
    }
    const std::string title = layer->unit.empty() ? layer->label : std::format("{} ({})", layer->label, layer->unit);
    label(document, "legendTitle", title);
    label(document, "low", std::format("{:.4g}", layer->minimumValue));
    label(document, "middle", std::format("{:.4g}", 0.5 * (layer->minimumValue + layer->maximumValue)));
    label(document, "high", std::format("{:.4g}", layer->maximumValue));

    std::string selectedValue;
    if (frame.selection && frame.selection->occupied) {
        const auto& reading = *frame.selection;
        const auto surfaceCellIndex = locateSelectedSurfaceCell(frame);
        switch (frame.view.layer) {
        case Layer::temperature:
            selectedValue = std::format("Selected: {:.1f} K", reading.temperatureKelvin);
            break;
        case Layer::iron:
            selectedValue = std::format("Selected: {}", formatPercent(reading.ironMassFraction));
            break;
        case Layer::pressure:
            selectedValue = std::format("Selected: {}", formatAtmosphericPressure(reading.pressurePascals));
            break;
        case Layer::density:
            selectedValue = std::format("Selected: {:.1f} kg/m³", reading.densityKilogramsPerCubicMeter);
            break;
        case Layer::liquid:
            selectedValue = std::format("Selected: {}", formatPercent(reading.liquidMassFraction));
            break;
        case Layer::gravity:
            selectedValue = std::format("Selected: {:.3f} m/s²", reading.gravityMetersPerSecondSquared);
            break;
        case Layer::elevation: {
            const double elevationMeters = (surfaceCellIndex && *surfaceCellIndex < layer->colorsAndScalars.size())
                                               ? static_cast<double>(layer->colorsAndScalars[*surfaceCellIndex].w)
                                               : reading.signedHeightMeters;
            selectedValue = std::format("Selected: {:+.0f} m", elevationMeters);
            break;
        }
        case Layer::crustalMotion:
        case Layer::mantleFlow:
            if (surfaceCellIndex && *surfaceCellIndex < layer->colorsAndScalars.size()) {
                selectedValue = std::format("Selected: {:.2f} cm/yr",
                                            static_cast<double>(layer->colorsAndScalars[*surfaceCellIndex].w));
            }
            break;
        case Layer::crustalStrain:
            if (surfaceCellIndex && *surfaceCellIndex < layer->colorsAndScalars.size()) {
                const double logStrainRate = static_cast<double>(layer->colorsAndScalars[*surfaceCellIndex].w);
                const auto* columns = frame.status.snapshot ? frame.status.snapshot->columns() : nullptr;
                if (columns != nullptr && *surfaceCellIndex < columns->brittleDamage.size()) {
                    const double damagePercent =
                        std::clamp(columns->brittleDamage[*surfaceCellIndex], 0.0, 1.0) * 100.0;
                    selectedValue = std::format("Selected: {:.2f} log10(1/s) · {:.0f}%", logStrainRate, damagePercent);
                } else {
                    selectedValue = std::format("Selected: {:.2f} log10(1/s)", logStrainRate);
                }
            }
            break;
        case Layer::heatFlux:
            if (surfaceCellIndex && *surfaceCellIndex < layer->colorsAndScalars.size()) {
                selectedValue = std::format("Selected: {:.3g} W/m²",
                                            static_cast<double>(layer->colorsAndScalars[*surfaceCellIndex].w));
            }
            break;
        case Layer::lowerCrustBasalt:
        case Layer::upperCrustFelsic:
            if (surfaceCellIndex && *surfaceCellIndex < layer->colorsAndScalars.size()) {
                selectedValue = std::format("Selected: {:.2f} km",
                                            static_cast<double>(layer->colorsAndScalars[*surfaceCellIndex].w));
            }
            break;
        case Layer::thermalLithosphere:
        case Layer::cratonicKeel:
            if (surfaceCellIndex && *surfaceCellIndex < layer->colorsAndScalars.size()) {
                selectedValue = std::format("Selected: {:.1f} km",
                                            static_cast<double>(layer->colorsAndScalars[*surfaceCellIndex].w));
            }
            break;
        case Layer::plasticDamage:
            if (surfaceCellIndex && *surfaceCellIndex < layer->colorsAndScalars.size()) {
                selectedValue = std::format(
                    "Selected: {}", formatPercent(static_cast<double>(layer->colorsAndScalars[*surfaceCellIndex].w)));
            }
            break;
        case Layer::slabPull:
            if (surfaceCellIndex && *surfaceCellIndex < layer->colorsAndScalars.size()) {
                selectedValue = std::format("Selected: {:.3g} t/m²",
                                            static_cast<double>(layer->colorsAndScalars[*surfaceCellIndex].w));
            }
            break;
        case Layer::natural:
            break;
        }
    }
    label(document, "layerValue", selectedValue);

    std::string swatches;
    for (const glm::vec3& swatchColor : layer->legendSwatchColors) {
        const auto redByte = static_cast<int>(std::lround(std::clamp(swatchColor.r, 0.0f, 1.0f) * 255.0f));
        const auto greenByte = static_cast<int>(std::lround(std::clamp(swatchColor.g, 0.0f, 1.0f) * 255.0f));
        const auto blueByte = static_cast<int>(std::lround(std::clamp(swatchColor.b, 0.0f, 1.0f) * 255.0f));
        swatches += std::format("<div style='background-color: rgb({},{},{});'></div>", redByte, greenByte, blueByte);
    }
    markup(document, "colors", swatches);
}

void displayInspector(Rml::ElementDocument& document, const PlanetFrame& frame, bool interactive) {
    const auto& snapshot = *frame.status.snapshot;
    const auto* columns = snapshot.columns();

    const bool inThreeDimensionalSurface = frame.surface.active && !frame.surface.mapOverlayOpen;
    show(document, "surfaceControls", interactive);
    show(document, "layerControls", interactive && !inThreeDimensionalSurface);
    show(document, "depthControls", interactive && !inThreeDimensionalSurface && frame.selection.has_value());
    updateDepthButtonState(document);
    element(document, "globeMode")
        .SetClass("chosen", frame.surface.active ? !frame.surface.mapOverlayOpen : !frame.view.flatMap);
    element(document, "mapMode")
        .SetClass("chosen", frame.surface.active ? frame.surface.mapOverlayOpen : frame.view.flatMap);
    label(document, "globeMode", frame.surface.active ? "3D Surface" : "Globe");
    label(document, "mapMode", frame.surface.active ? (frame.view.flatMap ? "Flat map" : "Globe") : "Flat map");
    for (const auto& [layer, layerKey] : planetLayers) {
        element(document, std::string{layerKey}).SetClass("chosen", frame.view.layer == layer);
    }
    for (const auto& [vectorMode, vectorKey] : planetVectorOverlays) {
        element(document, std::string{"inspectorVector_"} + std::string{vectorKey})
            .SetClass("chosen", frame.view.vectorOverlay == vectorMode);
    }

    std::string report;
    if (frame.surface.active) {
        std::string surfaceRows;
        surfaceRows += row("Mode", frame.surface.explorer.flying ? "Flying" : "Walking (Jolt)");
        surfaceRows += row("Altitude", std::format("{:.2f} m", frame.surface.explorer.altitudeMeters));
        surfaceRows += row("Ground elevation", std::format("{:.2f} m", frame.surface.groundElevationMeters));
        surfaceRows += row("Cruise speed", std::format("{:.1f} m/s", frame.surface.cruiseMetersPerSecond));
        surfaceRows +=
            row("Day Time jump", std::format("+{}", surfaceDayTimeJumpLabel(frame.surface.dayTimeJumpPresetIndex)));
        surfaceRows += row("Streamed chunks", std::to_string(frame.surface.chunkStream.chunks.size()));
        report += group("Surface Explorer", surfaceRows);
    }
    if (frame.selection) {
        const auto& reading = *frame.selection;
        std::string locationRows;
        locationRows += row("Latitude / Longitude",
                            std::format("{:.2f}° / {:.2f}°", reading.latitudeDegrees, reading.longitudeDegrees));
        locationRows += row("Region", reading.isCentralCore ? "Central inner core"
                                                            : std::format("Column {} · Layer {}", reading.columnIndex,
                                                                          reading.layerIndex));
        locationRows += row("Radius", std::format("{:.3f} km", reading.radiusMeters * 1.0e-3));
        locationRows += row("Depth", std::format("{:.3f} km", reading.depthBelowSurfaceMeters * 1.0e-3));
        locationRows += row("Gravity", std::format("{:.3f} m/s²", reading.gravityMetersPerSecondSquared));
        report += group("Location", locationRows);

        if (reading.occupied) {
            std::string materialRows;
            materialRows += row("Temperature", std::format("{:.1f} K", reading.temperatureKelvin));
            materialRows += row("Pressure", formatMaterialPressure(reading.pressurePascals));
            materialRows += row("Density", std::format("{:.1f} kg/m³", reading.densityKilogramsPerCubicMeter));
            materialRows += row("Liquid melt", formatPercent(reading.liquidMassFraction));
            for (const auto& component : reading.components) {
                const double mass = component.solidMassKilograms + component.liquidMassKilograms;
                materialRows += row(componentName(component.component),
                                    reading.massKilograms > 0.0 ? formatPercent(mass / reading.massKilograms) : "0%");
            }
            report += group("Material", materialRows);
        } else {
            report += group("Material", "<div class='note'>Vacuum outside the planetary surface.</div>");
        }
    } else {
        report = interactive ? "<div class='note'>Click the planet to inspect any Voronoi column. Drag to orbit.</div>"
                             : "<div class='note'>No column selected.</div>";
    }
    markup(document, "readings", report);

    const std::uint32_t columnCount = columns != nullptr ? columns->columnCount() : 0U;
    std::string planetDetails =
        row("Seed", std::to_string(frame.status.configuration.seed)) +
        row("Voronoi columns", std::to_string(columnCount)) +
        row("Mean radius", std::format("{:.2f} km", snapshot.reference.meanSurfaceRadiusMeters * 1.0e-3)) +
        row("Mean surface T", std::format("{:.1f} K", snapshot.balance.meanSurfaceTemperatureKelvin)) +
        row("Mean mantle T", std::format("{:.1f} K", snapshot.balance.meanMantleTemperatureKelvin)) +
        row("Core T", columns != nullptr ? std::format("{:.1f} K", columns->core.temperatureKelvin) : "—") +
        row("Mixing amplitude", std::format("{:g}", frame.status.configuration.mixingAmplitude)) +
        row("Run / Revision", std::format("{} · {}", frame.status.runIdentity, snapshot.revision()));
    if (frame.status.origin) {
        planetDetails += row("Loaded from", std::format("Run {} · Rev {}", frame.status.origin->runIdentity,
                                                        frame.status.origin->revision));
    }
    std::string runDetailsMarkup = group("Planet", planetDetails);
    if (columns != nullptr) {
        const auto& atmosphere = columns->atmosphere;
        std::string atmosphereRows;
        if (columns->parameters.enableAtmosphere && atmosphere.surfacePressurePascals > 0.0) {
            const double totalPressure = atmosphere.surfacePressurePascals;
            atmosphereRows += row("Surface pressure", formatAtmosphericPressure(totalPressure));
            atmosphereRows += row("CO₂ / H₂O / N₂",
                                  std::format("{:.1f}% / {:.1f}% / {:.1f}%",
                                              (atmosphere.carbonDioxidePartialPressurePascals / totalPressure) * 100.0,
                                              (atmosphere.waterVaporPartialPressurePascals / totalPressure) * 100.0,
                                              (atmosphere.nitrogenPartialPressurePascals / totalPressure) * 100.0));
            if (atmosphere.silicateVaporPartialPressurePascals > 1.0) {
                atmosphereRows +=
                    row("Silicate vapor",
                        std::format("{} ({:.3f}%)",
                                    formatAtmosphericPressure(atmosphere.silicateVaporPartialPressurePascals),
                                    (atmosphere.silicateVaporPartialPressurePascals / totalPressure) * 100.0));
            }
            atmosphereRows +=
                row("Scale height · μ", std::format("{:.1f} km · {:.1f} g/mol", atmosphere.scaleHeightMeters * 1.0e-3,
                                                    atmosphere.meanMolarMassKilogramsPerMole * 1.0e3));
            atmosphereRows += row("Greenhouse (τ / G)", std::format("{:.2f} · {:.2f}×", atmosphere.infraredOpticalDepth,
                                                                    atmosphere.greenhouseBlanketingFactor));
            atmosphereRows +=
                row("Condensed H₂O", std::format("{:.2f} Earth oceans",
                                                 atmosphere.condensedSurfaceWaterMassKilograms /
                                                     simulation::columnAtmosphere::earthReferenceOceanMassKilograms));
            atmosphereRows +=
                row("Carbonate CO₂", std::format("{:.2e} kg", atmosphere.crustCarbonateCarbonDioxideMassKilograms));
        } else {
            atmosphereRows += row("Surface pressure", "Vacuum");
        }
        runDetailsMarkup += group("Atmosphere", atmosphereRows);
    }
    markup(document, "runDetails", runDetailsMarkup);
}

} // namespace derivean::application::ui
