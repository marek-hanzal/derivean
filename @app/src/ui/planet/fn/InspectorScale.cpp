#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/planet/fn/Inspector.hpp"
#include "ui/planet/fn/InspectorFormatting.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <optional>
#include <string>

namespace derivean::application::ui {
namespace {

using engine::planetView::Layer;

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
        case Layer::waterDepth:
            if (surfaceCellIndex && *surfaceCellIndex < layer->colorsAndScalars.size()) {
                const double depthMeters = static_cast<double>(layer->colorsAndScalars[*surfaceCellIndex].w);
                selectedValue = depthMeters >= 1000.0 ? std::format("Selected: {:.2f} km", depthMeters * 1.0e-3)
                                                      : std::format("Selected: {:.1f} m", depthMeters);
            }
            break;
        case Layer::seaIce:
            if (surfaceCellIndex && *surfaceCellIndex < layer->colorsAndScalars.size()) {
                selectedValue =
                    std::format("Selected: {:.1f}%", static_cast<double>(layer->colorsAndScalars[*surfaceCellIndex].w));
            }
            break;
        case Layer::precipitation:
            if (surfaceCellIndex && *surfaceCellIndex < layer->colorsAndScalars.size()) {
                selectedValue = std::format("Selected: {:.0f} mm/yr",
                                            static_cast<double>(layer->colorsAndScalars[*surfaceCellIndex].w));
            }
            break;
        case Layer::aridity:
            if (surfaceCellIndex && *surfaceCellIndex < layer->colorsAndScalars.size()) {
                selectedValue =
                    std::format("Selected: {:.2f}", static_cast<double>(layer->colorsAndScalars[*surfaceCellIndex].w));
            }
            break;
        case Layer::sedimentCover:
        case Layer::volcanicEdifices:
        case Layer::glacialErosion:
        case Layer::biogenicCarbonate:
            if (surfaceCellIndex && *surfaceCellIndex < layer->colorsAndScalars.size()) {
                const double meters = static_cast<double>(layer->colorsAndScalars[*surfaceCellIndex].w);
                selectedValue = meters >= 1000.0 ? std::format("Selected: {:.2f} km", meters * 1.0e-3)
                                                 : std::format("Selected: {:.1f} m", meters);
            }
            break;
        case Layer::soilThickness:
            if (surfaceCellIndex && *surfaceCellIndex < layer->colorsAndScalars.size()) {
                selectedValue = std::format("Selected: {:.2f} m",
                                            static_cast<double>(layer->colorsAndScalars[*surfaceCellIndex].w));
            }
            break;
        case Layer::vegetationBiomass:
            if (surfaceCellIndex && *surfaceCellIndex < layer->colorsAndScalars.size()) {
                selectedValue = std::format("Selected: {:.2f} kg C/m²",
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

} // namespace derivean::application::ui
