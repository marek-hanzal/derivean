#include "ui/overlay/fn/ApplyOrbitalDiagnosticOverlayToDocument.hpp"

#include "orbit/time/constant/DesktopTimeJumpPresets.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "ui/binding/fn/SetDocumentElementActive.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"
#include "ui/overlay/constant/OrbitalOverlaySelectors.hpp"

#include <algorithm>
#include <cstdio>

namespace derivean::application::ui {

namespace {

void formatAgeDurationCompact(char* buffer, std::size_t bufferCapacity, double ageYears) noexcept {
    if (ageYears >= 1.0e6) {
        std::snprintf(buffer, bufferCapacity, "%.2f My", ageYears * 1.0e-6);
    } else if (ageYears >= 1.0e3) {
        std::snprintf(buffer, bufferCapacity, "%.2f ky", ageYears * 1.0e-3);
    } else {
        std::snprintf(buffer, bufferCapacity, "%.1f y", ageYears);
    }
}

} // namespace

void applyOrbitalDiagnosticOverlayToDocument(
    Rml::ElementDocument& document,
    const engine::world::FrameDiagnosticReport& report
) {
    char formattedText[192]{};
    const bool isOrbitalView = (report.activeViewMode == engine::camera::ViewMode::OrbitalGlobe);

    // Show Orbital Diagnostic Map Overlay selector bar strictly in OrbitalGlobe view.
    if (Rml::Element* overlayBarElement = document.GetElementById("orbital-overlay-bar")) {
        overlayBarElement->SetProperty("display", isOrbitalView ? "flex" : "none");
    }

    using engine::camera::OrbitalDiagnosticOverlayMode;
    for (const auto& selector : orbitalOverlaySelectors) {
        setDocumentElementActive(
            document,
            selector.elementIdentifier,
            report.activeOrbitalDiagnosticOverlayMode == selector.overlayMode
        );
    }

    // Live calibrated legend label and scale/units readout for the active diagnostic overlay.
    const auto& diagnostics = report.planetDiagnostics;
    switch (report.activeOrbitalDiagnosticOverlayMode) {
        case OrbitalDiagnosticOverlayMode::NaturalSurface:
            setDocumentElementText(document, "overlay-legend-label", "Natural Surface");
            setDocumentElementText(document, "overlay-legend-range", "Lithology Albedo + Planck Emission");
            break;
        case OrbitalDiagnosticOverlayMode::CrustAndLithosphereThickness:
            setDocumentElementText(document, "overlay-legend-label", "Crust / Lith (batlow)");
            std::snprintf(
                formattedText,
                sizeof(formattedText),
                "0..%.2f km crust · max %.1f km lith",
                diagnostics.maximumChemicalCrustThicknessMeters * 1.0e-3,
                diagnostics.maximumLithosphereThicknessMeters * 1.0e-3
            );
            setDocumentElementText(document, "overlay-legend-range", formattedText);
            break;
        case OrbitalDiagnosticOverlayMode::ThermalState:
            setDocumentElementText(document, "overlay-legend-label", "Thermal State (inferno)");
            std::snprintf(
                formattedText,
                sizeof(formattedText),
                "Surf %.0f..%.0f K · Upper Mantle %.0f..%.0f K",
                diagnostics.minimumTemperatureKelvin,
                diagnostics.maximumTemperatureKelvin,
                diagnostics.minimumUpperMantleTemperatureKelvin,
                diagnostics.maximumUpperMantleTemperatureKelvin
            );
            setDocumentElementText(document, "overlay-legend-range", formattedText);
            break;
        case OrbitalDiagnosticOverlayMode::BulkDensity:
            setDocumentElementText(document, "overlay-legend-label", "Bulk Density (viridis)");
            std::snprintf(
                formattedText,
                sizeof(formattedText),
                "%.0f..%.0f kg/m^3 (2680..3300)",
                diagnostics.minimumCrustBulkDensityKilogramsPerCubicMeter,
                diagnostics.maximumCrustBulkDensityKilogramsPerCubicMeter
            );
            setDocumentElementText(document, "overlay-legend-range", formattedText);
            break;
        case OrbitalDiagnosticOverlayMode::CrustAge: {
            setDocumentElementText(document, "overlay-legend-label", "Crust Age (plasma)");
            char maximumAgeLabel[48]{};
            char meanAgeLabel[48]{};
            const double maximumAgeYears = std::max(
                simulation::time::toTotalSeconds(report.worldElapsedSimulationClock),
                diagnostics.maximumCrustAgeSeconds
            ) / orbit::secondsPerJulianYear;
            formatAgeDurationCompact(maximumAgeLabel, sizeof(maximumAgeLabel), maximumAgeYears);
            formatAgeDurationCompact(meanAgeLabel, sizeof(meanAgeLabel), diagnostics.meanCrustAgeSeconds / orbit::secondsPerJulianYear);
            std::snprintf(formattedText, sizeof(formattedText), "0..%s (mean %s · log)", maximumAgeLabel, meanAgeLabel);
            setDocumentElementText(document, "overlay-legend-range", formattedText);
            break;
        }
        case OrbitalDiagnosticOverlayMode::GeothermalFlux:
            std::snprintf(
                formattedText,
                sizeof(formattedText),
                "Avg %+.1e max %+.1e",
                diagnostics.meanBasalGeothermalFluxWattsPerSquareMeter,
                diagnostics.maximumBasalGeothermalFluxWattsPerSquareMeter
            );
            setDocumentElementText(document, "overlay-legend-label", formattedText);
            setDocumentElementText(document, "overlay-legend-range", "Blue down · Light 0 · Rust up · log ±1e5 W/m²");
            break;
        case OrbitalDiagnosticOverlayMode::LithosphericStress:
        case OrbitalDiagnosticOverlayMode::PlateVelocity:
        case OrbitalDiagnosticOverlayMode::PlasticStrain:
        case OrbitalDiagnosticOverlayMode::FaultDamage:
            setDocumentElementText(document, "overlay-legend-label", "Slice 5 Reserved");
            setDocumentElementText(document, "overlay-legend-range", "Neutral Zero Baseline (Authoritative)");
            break;
    }
}

} // namespace derivean::application::ui
