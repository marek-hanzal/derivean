#include "ui/service/DiagnosticHud.hpp"

#include "planet-chronology/fn/ClassifyGeologicalEon.hpp"
#include "planet-generation-inspector/schema/PlanetGenerationDiagnosticsReading.hpp"
#include "planet-map-inspector/fn/FormatSolarEnergy.hpp"
#include "planet-probe/fn/VaporColumn.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <cmath>
#include <format>
#include <string>

namespace derivean::application::ui {

namespace {

[[nodiscard]] std::string formatElapsedGeologicalAge(double elapsedYears) {
    if (elapsedYears >= 1.0e9) {
        return std::format("{:.3f} billion years", elapsedYears / 1.0e9);
    }
    if (elapsedYears >= 1.0e6) {
        return std::format("{:.2f} million years", elapsedYears / 1.0e6);
    }
    if (elapsedYears >= 1.0e3) {
        return std::format("{:.2f} thousand years", elapsedYears / 1.0e3);
    }
    return std::format("{:.1f} years", elapsedYears);
}

[[nodiscard]] std::string formatLocalSolarClock(double secondOfDay) {
    const int totalSeconds = static_cast<int>(std::floor(secondOfDay));
    const int hours = (totalSeconds / 3600) % 24;
    const int minutes = (totalSeconds / 60) % 60;
    const int seconds = totalSeconds % 60;
    return std::format("{:02}:{:02}:{:02}", hours, minutes, seconds);
}

} // namespace

void DiagnosticHud::publishPlanetGenerationDiagnostics(const PlanetGenerationDiagnosticsReading& reading) {
    if (!document_) {
        return;
    }
    auto& document = *document_;

    const auto seed = std::to_string(reading.seed);
    setDocumentElementText(document, "planet-seed", seed.c_str());
    setDocumentElementText(document, "simulation-input-seed", seed.c_str());
    const bool showGeneratingBanner = reading.sessionStage == PlanetSessionStage::Generating;
    const bool showChooseLandingBanner = reading.sessionStage == PlanetSessionStage::ChooseLanding;
    const bool showBanner = showGeneratingBanner || showChooseLandingBanner;
    if (auto* banner = document.GetElementById("planet-generation-banner")) {
        banner->SetProperty("display", showBanner ? "flex" : "none");
    }
    if (auto* generatingSection = document.GetElementById("generation-loading-section")) {
        generatingSection->SetProperty("display", showGeneratingBanner ? "flex" : "none");
    }
    if (auto* landingSection = document.GetElementById("choose-landing-section")) {
        landingSection->SetProperty("display", showChooseLandingBanner ? "flex" : "none");
    }

    const std::string_view eonName = simulation::chronology::geologicalEonName(reading.geologicalEon);
    const std::string formattedAge = formatElapsedGeologicalAge(reading.elapsedYears);
    if (showGeneratingBanner) {
        const double progressPercent =
            reading.pendingStepProgressFraction.value_or(reading.generationProgressFraction) * 100.0;
        setDocumentElementText(document, "generation-banner-eon", std::string(eonName).c_str());
        setDocumentElementText(document, "generation-banner-age", formattedAge.c_str());
        setDocumentElementNumber(document, "generation-banner-progress",
                                 reading.pendingStepProgressFraction ? "Step %.1f%%" : "Age %.1f%%", progressPercent);
        setDocumentElementText(document, "generation-banner-seed", seed.c_str());
        setDocumentElementNumber(document, "generation-banner-wall-time", "%.1f s",
                                 reading.benchmark.cumulativeGenerationWallMilliseconds / 1000.0);
        if (auto* fill = document.GetElementById("generation-progress-fill")) {
            fill->SetProperty("width", std::format("{:.2f}%", progressPercent));
        }
        if (auto* status = document.GetElementById("generation-banner-status")) {
            status->SetClass("is-warning", reading.failed);
            const char* message = reading.failed ? "Generation step failed · Click Retry generation or press R"
                                  : reading.computing
                                      ? "Drag to orbit · Scroll to zoom · Landing unlocks at 4.568 billion years"
                                      : "Generation paused · Click Retry generation or press R";
            if (status->GetInnerRML() != message) {
                status->SetInnerRML(message);
            }
        }
        if (auto* retryButton = document.GetElementById("retry-planet-generation")) {
            retryButton->SetProperty("display", reading.failed || !reading.computing ? "inline-block" : "none");
        }
    }

    const auto& cell = reading.probedCell;
    const std::string cellCoordinates = std::format("{:+.4f}° / {:+.4f}°", cell.latitudeDegrees, cell.longitudeDegrees);
    const auto localSolarClock =
        cell.hasLocalSolarTime ? formatLocalSolarClock(cell.localSolarSecondOfDay) : "--:--:--";
    if (showChooseLandingBanner) {
        setDocumentElementText(document, "landing-site-coordinates", cellCoordinates.c_str());
        setDocumentElementText(document, "landing-site-cell", std::to_string(cell.gridCellIndex).c_str());
        setDocumentElementNumber(document, "landing-site-area", "%.0f km²", cell.gridCellAreaSquareKilometers);
        setDocumentElementText(document, "landing-site-solar-time", localSolarClock.c_str());
    }

    const bool showInspectorDiagnostics = reading.launchMode == PlanetLaunchMode::GenerationInspector;
    if (auto* simulationTab = document.GetElementById("surface-inspect-simulation")) {
        simulationTab->SetProperty("display", showInspectorDiagnostics ? "inline-block" : "none");
    }
    for (const auto* identifier : {"surface-cell-probe", "surface-contact-probe"}) {
        if (auto* section = document.GetElementById(identifier)) {
            section->SetProperty("display", showInspectorDiagnostics && reading.navigationOpen ? "block" : "none");
        }
    }
    if (auto* explorerReadingsSection = document.GetElementById("surface-explorer-readings")) {
        explorerReadingsSection->SetProperty("display",
                                             showInspectorDiagnostics && reading.navigationOpen ? "none" : "block");
    }
    if (!showInspectorDiagnostics) {
        return;
    }

    const auto gridCellLabel = std::format("{} / {}", cell.gridCellIndex, cell.gridTotalCellCount);
    setDocumentElementText(document, "probe-cell-grid-index", gridCellLabel.c_str());
    setDocumentElementNumber(document, "probe-solar-irradiance", "%.2f W/m²",
                             cell.incidentSolarIrradianceWattsPerSquareMeter);
    const auto energy = cell.incidentSolarEnergyJoulesPerSquareMeter;
    setDocumentElementText(document, "probe-solar-energy", energy ? formatSolarEnergy(*energy).c_str() : "Unavailable");
    setDocumentElementNumber(document, "probe-cell-area", "%.0f km²", cell.gridCellAreaSquareKilometers);
    setDocumentElementNumber(document, "probe-cell-depth", "%.3f m", cell.volumeDepthMeters);
    setDocumentElementNumber(document, "probe-surface-height", "%+.5g m", cell.surfaceDisplacementMeters);
    setDocumentElementNumber(document, "probe-cell-volume", "%.5g km³", cell.gridCellVolumeCubicMeters * 1.0e-9);
    setDocumentElementText(document, "probe-cell-coordinates", cellCoordinates.c_str());
    setDocumentElementText(document, "probe-cell-solar-time", localSolarClock.c_str());

    setDocumentElementNumber(document, "probe-contact-temperature", "%.1f K", cell.contactTemperatureKelvin);
    setDocumentElementNumber(document, "probe-contact-pressure", "%.2f bar", cell.surfacePressurePascals * 1.e-5);
    setDocumentElementNumber(document, "probe-silicate-vapor", "%.4g kg/m²", cell.silicateVaporKilogramsPerSquareMeter);
    setDocumentElementText(document, "probe-vapor-law",
                           simulation::planet::extrapolatedVaporPressure(cell.contactTemperatureKelvin) ? "Extrapolated"
                                                                                                        : "Within fit");
    setDocumentElementNumber(document, "probe-contact-mass", "%+.4g kg/m²", cell.massFromRockKilogramsPerSquareMeter);
    setDocumentElementNumber(document, "probe-contact-energy", "%+.4g GJ/m²",
                             cell.energyFromRockJoulesPerSquareMeter * 1.e-9);

    setDocumentElementText(document, "simulation-geological-eon", std::string(eonName).c_str());
    setDocumentElementText(document, "simulation-elapsed-age", formattedAge.c_str());
    setDocumentElementNumber(document, "benchmark-last-step", "%.1f ms", reading.benchmark.lastStepWallMilliseconds);
    setDocumentElementNumber(document, "benchmark-total-time", "%.1f ms",
                             reading.benchmark.cumulativeGenerationWallMilliseconds);
    setDocumentElementText(document, "benchmark-step-count",
                           std::to_string(reading.benchmark.completedStepCount).c_str());
}

} // namespace derivean::application::ui
