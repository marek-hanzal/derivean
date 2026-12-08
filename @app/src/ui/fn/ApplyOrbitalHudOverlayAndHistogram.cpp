#include "ui/fn/ApplyOrbitalHudOverlayAndHistogram.hpp"

#include "camera/type/OrbitalDiagnosticOverlayMode.hpp"
#include "planet/type/ElevationHistogram.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <RmlUi/Core/Element.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>

namespace derivean::application::ui {

namespace {

constexpr double kSecondsPerDay = 86400.0;
constexpr double kSecondsPerJulianYear = 365.25 * 86400.0;

void setElementInnerText(Rml::ElementDocument& document, const char* elementIdentifier, const char* textValue) {
    if (Rml::Element* element = document.GetElementById(elementIdentifier)) {
        element->SetInnerRML(textValue);
    }
}

void setElementActiveState(Rml::ElementDocument& document, const char* elementIdentifier, bool isActive) {
    if (Rml::Element* element = document.GetElementById(elementIdentifier)) {
        element->SetClass("is-active", isActive);
    }
}

void formatElevationMetersCompact(char* buffer, std::size_t bufferCapacity, double elevationMeters) noexcept {
    if (std::abs(elevationMeters) >= 1000.0) {
        std::snprintf(buffer, bufferCapacity, "%+.2f km", elevationMeters * 1.0e-3);
    } else {
        std::snprintf(buffer, bufferCapacity, "%+.0f m", elevationMeters);
    }
}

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

void applyOrbitalControlsOverlayAndHistogramToDocument(
    Rml::ElementDocument& document,
    const engine::world::FrameDiagnosticReport& report
) {
    char formattedText[192]{};
    const bool isOrbitalView = (report.activeViewMode == engine::camera::ViewMode::OrbitalGlobe);

    // Highlight active orbital warp rate button without reflow jitter.
    struct WarpButtonBinding {
        const char* elementIdentifier;
        double rateSecondsPerRealSecond;
    };
    static constexpr std::array<WarpButtonBinding, 9> kWarpButtonBindings = {{
        {"warp-1x", 0.0},
        {"warp-1d", kSecondsPerDay},
        {"warp-1mo", kSecondsPerJulianYear / 12.0},
        {"warp-1y", kSecondsPerJulianYear},
        {"warp-10y", 10.0 * kSecondsPerJulianYear},
        {"warp-100y", 100.0 * kSecondsPerJulianYear},
        {"warp-1ky", 1000.0 * kSecondsPerJulianYear},
        {"warp-100ky", 100000.0 * kSecondsPerJulianYear},
        {"warp-1My", 1000000.0 * kSecondsPerJulianYear},
    }};
    const double activeWarpRate = isOrbitalView ? report.orbitalWarpRateSecondsPerRealSecond : 0.0;
    for (const WarpButtonBinding& binding : kWarpButtonBindings) {
        const bool isActiveRate = (binding.rateSecondsPerRealSecond == 0.0)
            ? (activeWarpRate <= 1.0e-6)
            : (std::abs(activeWarpRate - binding.rateSecondsPerRealSecond) <=
               0.05 * binding.rateSecondsPerRealSecond);
        setElementActiveState(document, binding.elementIdentifier, isActiveRate);
    }

    // Show Orbital Diagnostic Map Overlay selector bar strictly in OrbitalGlobe view.
    if (Rml::Element* overlayBarElement = document.GetElementById("orbital-overlay-bar")) {
        overlayBarElement->SetProperty("display", isOrbitalView ? "flex" : "none");
    }

    using engine::camera::OrbitalDiagnosticOverlayMode;
    struct OverlayButtonBinding {
        const char* elementIdentifier;
        OrbitalDiagnosticOverlayMode overlayMode;
    };
    static constexpr std::array<OverlayButtonBinding, 6> kOverlayButtonBindings = {{
        {"overlay-natural-surface", OrbitalDiagnosticOverlayMode::NaturalSurface},
        {"overlay-crust-lithosphere", OrbitalDiagnosticOverlayMode::CrustAndLithosphereThickness},
        {"overlay-thermal-state", OrbitalDiagnosticOverlayMode::ThermalState},
        {"overlay-bulk-density", OrbitalDiagnosticOverlayMode::BulkDensity},
        {"overlay-crust-age", OrbitalDiagnosticOverlayMode::CrustAge},
        {"overlay-geothermal-flux", OrbitalDiagnosticOverlayMode::GeothermalFlux},
    }};
    for (const OverlayButtonBinding& binding : kOverlayButtonBindings) {
        setElementActiveState(
            document,
            binding.elementIdentifier,
            report.activeOrbitalDiagnosticOverlayMode == binding.overlayMode
        );
    }

    // Live calibrated legend label and scale/units readout for the active diagnostic overlay.
    const auto& diagnostics = report.planetDiagnostics;
    switch (report.activeOrbitalDiagnosticOverlayMode) {
        case OrbitalDiagnosticOverlayMode::NaturalSurface:
            setElementInnerText(document, "overlay-legend-label", "Natural Surface");
            setElementInnerText(document, "overlay-legend-range", "Lithology Albedo + Planck Emission");
            break;
        case OrbitalDiagnosticOverlayMode::CrustAndLithosphereThickness:
            setElementInnerText(document, "overlay-legend-label", "Crust / Lith (batlow)");
            std::snprintf(
                formattedText,
                sizeof(formattedText),
                "0..%.2f km crust · max %.1f km lith",
                diagnostics.maximumChemicalCrustThicknessMeters * 1.0e-3,
                diagnostics.maximumLithosphereThicknessMeters * 1.0e-3
            );
            setElementInnerText(document, "overlay-legend-range", formattedText);
            break;
        case OrbitalDiagnosticOverlayMode::ThermalState:
            setElementInnerText(document, "overlay-legend-label", "Thermal State (inferno)");
            std::snprintf(
                formattedText,
                sizeof(formattedText),
                "Surf %.0f..%.0f K · Upper Mantle %.0f..%.0f K",
                diagnostics.minimumTemperatureKelvin,
                diagnostics.maximumTemperatureKelvin,
                diagnostics.minimumUpperMantleTemperatureKelvin,
                diagnostics.maximumUpperMantleTemperatureKelvin
            );
            setElementInnerText(document, "overlay-legend-range", formattedText);
            break;
        case OrbitalDiagnosticOverlayMode::BulkDensity:
            setElementInnerText(document, "overlay-legend-label", "Bulk Density (viridis)");
            std::snprintf(
                formattedText,
                sizeof(formattedText),
                "%.0f..%.0f kg/m^3 (2680..3300)",
                diagnostics.minimumCrustBulkDensityKilogramsPerCubicMeter,
                diagnostics.maximumCrustBulkDensityKilogramsPerCubicMeter
            );
            setElementInnerText(document, "overlay-legend-range", formattedText);
            break;
        case OrbitalDiagnosticOverlayMode::CrustAge: {
            setElementInnerText(document, "overlay-legend-label", "Crust Age (plasma)");
            char maximumAgeLabel[48]{};
            char meanAgeLabel[48]{};
            const double maximumAgeYears = std::max(
                simulation::time::toTotalSeconds(report.worldElapsedSimulationClock),
                diagnostics.maximumCrustAgeSeconds
            ) / kSecondsPerJulianYear;
            formatAgeDurationCompact(maximumAgeLabel, sizeof(maximumAgeLabel), maximumAgeYears);
            formatAgeDurationCompact(meanAgeLabel, sizeof(meanAgeLabel), diagnostics.meanCrustAgeSeconds / kSecondsPerJulianYear);
            std::snprintf(formattedText, sizeof(formattedText), "0..%s (mean %s · log)", maximumAgeLabel, meanAgeLabel);
            setElementInnerText(document, "overlay-legend-range", formattedText);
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
            setElementInnerText(document, "overlay-legend-label", formattedText);
            setElementInnerText(document, "overlay-legend-range", "Blue down · Light 0 · Rust up · log ±1e5 W/m²");
            break;
        case OrbitalDiagnosticOverlayMode::LithosphericStress:
        case OrbitalDiagnosticOverlayMode::PlateVelocity:
        case OrbitalDiagnosticOverlayMode::PlasticStrain:
        case OrbitalDiagnosticOverlayMode::FaultDamage:
            setElementInnerText(document, "overlay-legend-label", "Slice 5 Reserved");
            setElementInnerText(document, "overlay-legend-range", "Neutral Zero Baseline (Authoritative)");
            break;
    }

    // Update live 16-bin area-weighted hypsometric elevation histogram bars and quantiles.
    const auto& histogram = diagnostics.elevationHistogram;
    double peakBinFraction = 0.0;
    for (std::uint32_t binIndex = 0U; binIndex < simulation::planet::kElevationHistogramBinCount; ++binIndex) {
        peakBinFraction = std::max(peakBinFraction, histogram.binAreaFractions[binIndex]);
    }
    const double inversePeakFraction = (peakBinFraction > 1.0e-12) ? (1.0 / peakBinFraction) : 0.0;
    for (std::uint32_t binIndex = 0U; binIndex < simulation::planet::kElevationHistogramBinCount; ++binIndex) {
        char barIdentifier[48]{};
        std::snprintf(barIdentifier, sizeof(barIdentifier), "elevation-histogram-bar-%u", binIndex);
        if (Rml::Element* barElement = document.GetElementById(barIdentifier)) {
            const double normalizedHeight = std::clamp(
                histogram.binAreaFractions[binIndex] * inversePeakFraction,
                0.0,
                1.0
            );
            const double barHeightDensityPixels = 2.0 + normalizedHeight * 32.0;
            std::snprintf(formattedText, sizeof(formattedText), "%.1fdp", barHeightDensityPixels);
            barElement->SetProperty("height", formattedText);
        }
    }

    char minimumLabel[32]{};
    char medianLabel[32]{};
    char maximumLabel[32]{};
    char percentile10Label[32]{};
    char meanLabel[32]{};
    char percentile90Label[32]{};
    formatElevationMetersCompact(minimumLabel, sizeof(minimumLabel), histogram.minimumElevationMeters);
    formatElevationMetersCompact(medianLabel, sizeof(medianLabel), histogram.percentile50ElevationMeters);
    formatElevationMetersCompact(maximumLabel, sizeof(maximumLabel), histogram.maximumElevationMeters);
    formatElevationMetersCompact(percentile10Label, sizeof(percentile10Label), histogram.percentile10ElevationMeters);
    formatElevationMetersCompact(meanLabel, sizeof(meanLabel), histogram.meanElevationMeters);
    formatElevationMetersCompact(percentile90Label, sizeof(percentile90Label), histogram.percentile90ElevationMeters);

    std::snprintf(formattedText, sizeof(formattedText), "%s / %s / %s", minimumLabel, medianLabel, maximumLabel);
    setElementInnerText(document, "elevation-histogram-extrema", formattedText);
    std::snprintf(formattedText, sizeof(formattedText), "%s / %s / %s", percentile10Label, meanLabel, percentile90Label);
    setElementInnerText(document, "elevation-histogram-spread", formattedText);
}

} // namespace derivean::application::ui
