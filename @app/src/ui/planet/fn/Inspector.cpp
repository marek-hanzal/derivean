#include "ui/planet/fn/Inspector.hpp"

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "planet-view/fn/ReadColumnStratigraphyBorehole.hpp"
#include "planet/constant/PlanetLayers.hpp"
#include "planet/fn/SurfaceDayTimeJumpPresets.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/planet/fn/InspectionRows.hpp"
#include "ui/planet/fn/InspectorCausalAttribution.hpp"
#include "ui/planet/fn/InspectorFormatting.hpp"
#include "ui/planet/fn/InspectorStratigraphyBorehole.hpp"
#include "ui/planet/fn/PlanetForm.hpp"
#include "ui/planet/fn/PlanetaryClockHud.hpp"

#include <format>
#include <string>

namespace derivean::application::ui {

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
            if (reading.surfaceAttribution) {
                report += formatCausalAttributionGroups(*reading.surfaceAttribution);
            }
            if (columns != nullptr && !reading.isCentralCore && reading.columnIndex < columns->columnCount()) {
                const auto borehole = engine::planetView::readColumnStratigraphyBorehole(*columns, reading.columnIndex);
                report += formatStratigraphicBoreholeGroup(borehole);
            }
        } else {
            report += group("Material", "<div class='note'>Vacuum outside the planetary surface.</div>");
        }
    } else {
        report = interactive ? "<div class='note'>Click the planet to inspect any Voronoi column. Drag to orbit.</div>"
                             : "<div class='note'>No column selected.</div>";
    }
    markup(document, "readings", report);

    const std::uint32_t columnCount = columns != nullptr ? columns->columnCount() : 0U;
    const auto clockReading = evaluatePlanetaryClockHud(frame);
    std::string planetDetails = row("Seed", std::to_string(frame.status.configuration.seed));
    if (clockReading.calendarActive) {
        planetDetails += row("Calendar", clockReading.inspectorCalendarLabel);
    }
    planetDetails +=
        row("Local time", clockReading.inspectorLocalTimeLabel) +
        row("Solar day", clockReading.inspectorDayLengthLabel) + row("Voronoi columns", std::to_string(columnCount)) +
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
            atmosphereRows += row("CO₂ / H₂O / N₂ / O₂",
                                  std::format("{:.1f}% / {:.1f}% / {:.1f}% / {:.1f}%",
                                              (atmosphere.carbonDioxidePartialPressurePascals / totalPressure) * 100.0,
                                              (atmosphere.waterVaporPartialPressurePascals / totalPressure) * 100.0,
                                              (atmosphere.nitrogenPartialPressurePascals / totalPressure) * 100.0,
                                              (atmosphere.oxygenPartialPressurePascals / totalPressure) * 100.0));
            atmosphereRows += row("Oxygen (O₂) / Ozone (O₃)",
                                  std::format("{} · {:.1f} DU",
                                              atmosphere.oxygenPartialPressurePascals > 0.0
                                                  ? formatAtmosphericPressure(atmosphere.oxygenPartialPressurePascals)
                                                  : std::string{"0 Pa"},
                                              atmosphere.ozoneColumnDobsonUnits));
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
            const double totalSurfaceWaterKilograms =
                snapshot.balance.waterMassKilograms + atmosphere.condensedSurfaceWaterMassKilograms;
            atmosphereRows +=
                row("Surface H₂O", std::format("{:.2f} Earth oceans",
                                               totalSurfaceWaterKilograms /
                                                   simulation::columnAtmosphere::earthReferenceOceanMassKilograms));
            if (snapshot.balance.seaIceAreaFraction > 0.0 || snapshot.balance.surfaceIceMassKilograms > 0.0) {
                atmosphereRows += row("Sea ice cover", formatPercent(snapshot.balance.seaIceAreaFraction));
            }
            atmosphereRows +=
                row("Carbonate CO₂", std::format("{:.2e} kg", atmosphere.crustCarbonateCarbonDioxideMassKilograms));
            if (columns->parameters.enableBiosphere || atmosphere.buriedOrganicCarbonMassKilograms > 0.0 ||
                atmosphere.crustalOxidizedOxygenMassKilograms > 0.0) {
                atmosphereRows += row("Buried C / Oxid. O₂",
                                      std::format("{:.2e} / {:.2e} kg", atmosphere.buriedOrganicCarbonMassKilograms,
                                                  atmosphere.crustalOxidizedOxygenMassKilograms));
            }
        } else {
            atmosphereRows += row("Surface pressure", "Vacuum");
        }
        runDetailsMarkup += group("Atmosphere", atmosphereRows);
    }
    markup(document, "runDetails", runDetailsMarkup);
}

} // namespace derivean::application::ui
