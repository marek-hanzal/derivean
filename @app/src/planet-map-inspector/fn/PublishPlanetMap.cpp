#include "ui/service/DiagnosticHud.hpp"
#include "world-archive/schema/BlockReadError.hpp"

#include "planet-map-inspector/fn/FormatMapCell.hpp"
#include "planet-map-inspector/fn/PublishHydrostaticProfile.hpp"
#include "planet-map-inspector/fn/PublishMaterialLegend.hpp"
#include "planet-map-inspector/fn/PublishVoxelReading.hpp"
#include "planet-surface-map/fn/SelectPlanetSurfaceMapLayer.hpp"
#include "planet-surface-map/fn/SurfaceMapPalette.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"
#include "ui/overlay/constant/OrbitalOverlaySelectors.hpp"

#include <RmlUi/Core/StringUtilities.h>
#include <cmath>
#include <format>
#include <string>

namespace derivean::application::ui {

void DiagnosticHud::publishPlanetMap(bool navigationOpen, engine::camera::OrbitalDiagnosticOverlayMode mode,
                                     const render::world::PlanetSurfaceMap& map, std::size_t localCellIndex,
                                     bool hasPlanetEvents,
                                     const std::shared_ptr<const simulation::planet::PlanetMaterials>& materials) {
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    if (!document_) {
        return;
    }
    auto& document = *document_;
    const bool showsRelief = navigationOpen && mode == Mode::Relief && render::world::hasRelief(map);
    const auto* layer = showsRelief ? &map.surfaceHeight : render::world::selectPlanetSurfaceMapLayer(map, mode);
    if (showsRelief) {
        publishReliefReadings(map, localCellIndex, materials);
    } else {
        displayedReliefMaterials_.reset();
    }
    const auto setElementVisibility = [&](const char* identifier, bool visible) {
        if (auto* element = document.GetElementById(identifier)) {
            element->SetProperty("display", visible ? "block" : "none");
        }
    };
    const bool hasProfile = render::world::hasHydrostaticLayers(map);
    setElementVisibility("surface-hydrostatic-profile", hasProfile);
    if (hasProfile &&
        (displayedProfile_.lock() != map.hydrostaticProfile || displayedProfileDepthMeters_ != map.volumeDepthMeters)) {
        publishHydrostaticProfile(document, map);
        displayedProfile_ = map.hydrostaticProfile;
        displayedProfileDepthMeters_ = map.volumeDepthMeters;
    }
    setElementVisibility("surface-map-panels", navigationOpen);
    setElementVisibility("planet-event-panel", navigationOpen && hasPlanetEvents);
    const bool showsFaults = navigationOpen && mode == Mode::Faults && render::world::hasFaultSurvey(map);
    const bool showsPlates = navigationOpen && mode == Mode::Plates && render::world::hasPlateSurvey(map);
    const bool magmaAvailable = navigationOpen && render::world::hasMagmaPaths(map);
    const bool showsMagma = mode == Mode::Magma && magmaAvailable && localCellIndex < map.grid->totalCellCount;
    publishMagmaReadings(map, showsMagma ? std::optional{static_cast<std::uint32_t>(localCellIndex)} : std::nullopt);
    setElementVisibility("magma-legend", showsMagma);
    setElementVisibility("probe-magma", showsMagma);
    setElementVisibility("relief-legend", showsRelief);
    setElementVisibility("probe-relief", showsRelief);
    setElementVisibility("plate-legend", showsPlates);
    setElementVisibility("probe-plates", showsPlates);
    setElementVisibility("fault-legend", showsFaults);
    setElementVisibility("probe-faults", showsFaults);
    setElementVisibility("surface-map-scale", navigationOpen && (layer || showsFaults || showsPlates || showsMagma));
    const bool showsDepth =
        showsFaults || showsPlates || (navigationOpen && render::world::usesVolumeDepth(mode) && layer);
    const bool showsHeight = showsRelief || (navigationOpen && mode == Mode::SurfaceHeight && layer);
    const bool showsShell = navigationOpen && mode == Mode::ShellThickness && layer;
    const bool showsProfile = showsDepth && render::world::isHydrostaticLayer(mode);
    const bool showsDeviation = showsDepth && mode == Mode::EnergyDeviation;
    const bool showsSilicate = showsDepth && render::world::isSilicateLayer(mode);
    const bool showsMantle = showsDepth && render::world::isMantleLayer(mode);
    const bool shortLegend = showsHeight || showsShell || showsProfile || showsDeviation || showsSilicate ||
                             showsMantle || showsFaults || showsPlates || showsMagma;
    const bool showsVoxel = showsDepth && !shortLegend;
    if (auto* header = document.GetElementById("surface-hud")) {
        header->SetClass("has-short-legend", shortLegend);
        header->SetClass("has-tall-legend", showsMantle || showsPlates || showsRelief || showsMagma);
    }
    setElementVisibility("support-read-error", navigationOpen && map.supportReadFailed);
    setElementVisibility("mantle-reading", showsMantle);
    if (showsMantle) {
        setDocumentElementText(document, "mantle-reading", formatMantleReading(map, mode, localCellIndex).c_str());
    }
    const bool hint = navigationOpen && !showsPlates && !showsRelief && !showsMagma && map.mantleFlow &&
                      !render::world::hasMantleLayers(map);
    setElementVisibility("mantle-depth-hint", hint);
    if (hint) {
        const auto* instruction = !showsDepth ? "Select Material and a silicate depth to see mantle flow and mixing."
                                  : map.volumeDepthMeters <= -map.surfaceHeight.maximum
                                      ? "Move inward for mantle flow and mixing."
                                      : "Move outward for mantle flow and mixing.";
        setDocumentElementText(document, "mantle-depth-hint", instruction);
    }
    setElementVisibility("hydrostatic-reading", showsProfile);
    const auto& interval = map.meltingInterval;
    const bool showsInterval = showsSilicate && interval && localCellIndex < layer->values.size() &&
                               std::isfinite(layer->values[localCellIndex]);
    setElementVisibility("silicate-reading", showsInterval);
    if (showsInterval) {
        const auto pressure = formatPressure(map.hydrostatics->selected.pressurePascals);
        const auto summary =
            mode == Mode::ShearStrength
                ? std::format("Pressure {} · {} · {} melt", pressure,
                              formatTemperature(map.temperature.values.at(localCellIndex)),
                              formatMeltFraction(map.meltFraction.values.at(localCellIndex)))
                : std::format("Pressure {} · Melting starts {} · Ends {}", pressure,
                              formatTemperature(interval->solidusKelvin), formatTemperature(interval->liquidusKelvin));
        setDocumentElementText(document, "silicate-reading", summary.c_str());
    }
    setElementVisibility("volume-read-error", showsDepth && map.depthReadFailed);
    setElementVisibility("volume-depth-controls", showsDepth);
    setElementVisibility("voxel-reading", showsVoxel);
    // The document keeps its labels while hidden. A new immutable inventory invalidates
    // them even when the run, depth and probe cell are otherwise indistinguishable.
    try {
        if (showsVoxel &&
            (!map.inventory || displayedInventory_.lock() != map.inventory || displayedVoxelCell_ != localCellIndex ||
             displayedVoxelDepthMeters_ != map.volumeDepthMeters)) {
            if (auto* voxel = document.GetElementById("voxel-reading")) {
                voxel->SetScrollTop(0.f);
            }
            publishVoxelReading(document, map, localCellIndex);
            displayedInventory_ = map.inventory;
            displayedVoxelCell_ = localCellIndex;
            displayedVoxelDepthMeters_ = map.volumeDepthMeters;
        }
    } catch (const world::BlockReadError& failure) {
        displayedInventory_.reset();
        setDocumentElementText(document, "voxel-summary", "Checkpoint read failed");
        setDocumentElementText(document, "voxel-parts", Rml::StringUtilities::EncodeRml(failure.what()).c_str());
        setDocumentElementText(document, "voxel-contacts", "");
        setDocumentElementText(document, "voxel-frames", "");
    }
    setElementVisibility("solar-energy-unavailable", navigationOpen && mode == Mode::SolarEnergy && !layer);
    if (!showsPlates) {
        displayedPlateFlow_.reset();
    }
    if (!showsFaults) {
        displayedFaultSurvey_.reset();
    }
    if (!navigationOpen) {
        return;
    }
    if (planetSurfaceInspectorVisible() && planetInspectorPage() == 0) {
        publishSupportReadings(map, localCellIndex);
    }
    for (const auto& selector : orbitalOverlaySelectors) {
        if (selector.overlayMode == mode) {
            setDocumentElementText(document, "surface-map-scale-title", selector.legendTitle);
        }
        if (auto* button = document.GetElementById(selector.elementIdentifier)) {
            if (selector.overlayMode == Mode::Magma) {
                button->SetProperty("display", magmaAvailable ? "block" : "none");
            } else if (selector.overlayMode == Mode::Relief) {
                button->SetProperty("display", render::world::hasRelief(map) ? "block" : "none");
            } else if (selector.overlayMode == Mode::Plates) {
                button->SetProperty("display", render::world::hasPlateSurvey(map) ? "block" : "none");
            } else if (selector.overlayMode == Mode::Faults) {
                button->SetProperty("display", render::world::hasFaultSurvey(map) ? "block" : "none");
            } else if (render::world::isSupportLayer(selector.overlayMode)) {
                button->SetProperty("display", hasProfile ? "block" : "none");
            } else if (render::world::usesVolumeDepth(selector.overlayMode) ||
                       selector.overlayMode == Mode::SurfaceHeight) {
                const bool available = render::world::selectPlanetSurfaceMapLayer(map, selector.overlayMode) != nullptr;
                button->SetProperty("display", available ? "block" : "none");
            }
            button->SetClass("is-active", mode == selector.overlayMode);
        }
    }
    if (showsFaults || showsPlates || showsMagma) {
        setElementVisibility("surface-map-ramp", false);
        setElementVisibility("material-legend", false);
        if (showsPlates) {
            publishPlateReadings(map, localCellIndex);
        } else if (showsFaults) {
            publishFaultReadings(map, localCellIndex);
        }
        return;
    }
    if (!layer) {
        return;
    }

    const auto [lowerBound, upperBound] = render::world::surfaceMapScaleBounds(mode, layer->minimum, layer->maximum);
    bool showRamp = true;
    if (render::world::isMaterialLayer(mode)) {
        showRamp = publishMaterialLegend(document, mode, map);
    } else {
        setElementVisibility("material-legend", false);
    }
    if (showsProfile) {
        const auto& sample = map.hydrostatics->selected;
        const auto other = mode == Mode::Gravity ? "Pressure " + formatPressure(sample.pressurePascals)
                                                 : "Gravity " + formatGravity(sample.gravityMetersPerSecondSquared);
        const auto summary =
            other + " · Reference density " + formatDensity(sample.referenceDensityKilogramsPerCubicMeter);
        setDocumentElementText(document, "hydrostatic-reading", summary.c_str());
    }
    if (showsDepth || showsHeight || showsShell) {
        const auto depth = showsRelief   ? "Purple low · Amber high"
                           : showsShell  ? "Full column"
                           : showsHeight ? "Blue below · Red above"
                                         : std::format("{} {} m", map.volumeDepthMeters < 0. ? "Height" : "Depth",
                                                       std::abs(map.volumeDepthMeters));
        setDocumentElementText(document, "surface-map-range", depth.c_str());
        setDocumentElementText(document, "surface-map-minimum",
                               showRamp ? formatCellValue(mode, lowerBound).c_str() : "");
        setDocumentElementText(document, "surface-map-maximum",
                               showRamp ? formatCellValue(mode, upperBound).c_str() : "");
    } else if (mode == Mode::SolarEnergy) {
        setDocumentElementText(document, "surface-map-range", formatStepDuration(layer->durationSeconds).c_str());
        setDocumentElementText(document, "surface-map-minimum", formatSolarEnergy(lowerBound).c_str());
        setDocumentElementText(document, "surface-map-maximum", ("Peak " + formatSolarEnergy(upperBound)).c_str());
    } else {
        const bool irradiance = mode == Mode::SolarIrradiance;
        setDocumentElementNumber(document, "surface-map-minimum", irradiance ? "%.0f W/m²" : "%.0f km²", lowerBound);
        setDocumentElementNumber(document, "surface-map-maximum", irradiance ? "%.0f W/m²" : "%.0f km²", upperBound);
        setDocumentElementNumber(document, "surface-map-range", irradiance ? "Peak %.2f W/m²" : "Δ %.0f km²",
                                 irradiance ? layer->maximum : layer->maximum - layer->minimum);
    }
    setDocumentElementText(document, "surface-map-here", selectedCellLabel(map, *layer, mode, localCellIndex).c_str());

    if (auto* ramp = document.GetElementById("surface-map-ramp")) {
        const bool diverging = showsHeight || showsDeviation || showsMantle;
        ramp->SetClass("is-diverging", diverging);
        const auto zero = diverging && showRamp ? formatCellValue(mode, 0.) : std::string{};
        setDocumentElementText(document, "surface-map-zero", zero.c_str());
        ramp->SetProperty("display", showRamp ? "flex" : "none");
        if (!showRamp) {
            return;
        }
        const int swatchCount = ramp->GetNumChildren();
        for (int index = 0; index < swatchCount; ++index) {
            const double fraction = swatchCount > 1 && upperBound > lowerBound
                                        ? static_cast<double>(index) / (swatchCount - 1)
                                        : render::world::constantSurfaceMapFraction(mode, lowerBound);
            const auto color = render::world::surfaceMapColor(fraction, mode);
            ramp->GetChild(index)->SetProperty("background-color", mapColorCode(color));
        }
    }
}

} // namespace derivean::application::ui
