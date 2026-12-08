#include "ui/fn/ApplyHudTelemetry.hpp"

#include "time/fn/SimulationClockOperations.hpp"
#include "ui/histogram/fn/ApplyElevationHistogramToDocument.hpp"
#include "ui/overlay/fn/ApplyOrbitalDiagnosticOverlayToDocument.hpp"
#include "orbit/time/constant/DesktopTimeJumpPresets.hpp"
#include "ui/fn/FormatLocalGameClock.hpp"
#include "ui/binding/fn/NormalizeDisplayedDegrees.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"
#include "ui/inspection/fn/ApplyMaterialInspectorToDocument.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application::ui {

namespace {

void formatSimulationElapsedTime(char* buffer, std::size_t bufferCapacity, double elapsedSeconds) noexcept {
    const double elapsedYears = elapsedSeconds / orbit::secondsPerJulianYear;
    if (elapsedYears >= 1.0e9) {
        std::snprintf(buffer, bufferCapacity, "%.2f Gy", elapsedYears * 1.0e-9);
    } else if (elapsedYears >= 1.0e6) {
        std::snprintf(buffer, bufferCapacity, "%.2f My", elapsedYears * 1.0e-6);
    } else if (elapsedYears >= 1.0e3) {
        std::snprintf(buffer, bufferCapacity, "%.2f ky", elapsedYears * 1.0e-3);
    } else if (elapsedSeconds >= orbit::secondsPerJulianYear) {
        std::snprintf(buffer, bufferCapacity, "%.2f y", elapsedYears);
    } else if (elapsedSeconds >= orbit::secondsPerDay) {
        std::snprintf(buffer, bufferCapacity, "%.2f d", elapsedSeconds / orbit::secondsPerDay);
    } else {
        std::snprintf(buffer, bufferCapacity, "%.1f s", elapsedSeconds);
    }
}

void applyOrbitalTimeControls(
    Rml::ElementDocument& document,
    const engine::world::FrameDiagnosticReport& report,
    std::optional<double> estimatedWaitSeconds
) {
    const auto setDisplay = [&](const char* identifier, const char* display) {
        if (Rml::Element* element = document.GetElementById(identifier)) {
            element->SetProperty("display", display);
        }
    };
    const bool inOrbit = report.activeViewMode == engine::camera::ViewMode::OrbitalGlobe;
    const auto& jump = report.orbitalTimeJump;
    setDisplay("orbital-time-controls", inOrbit ? "flex" : "none");
    setDisplay("time-jump-choices", jump ? "none" : "flex");
    setDisplay("time-jump-progress", jump ? "flex" : "none");
    if (Rml::Element* live = document.GetElementById("live-time")) {
        live->SetClass("is-active", !report.isSimulationPaused);
    }
    if (Rml::Element* pause = document.GetElementById("pause-time")) {
        pause->SetClass("is-active", report.isSimulationPaused);
    }
    if (!inOrbit || !jump) {
        return;
    }
    using simulation::time::computeSimulationClockDifferenceSeconds;
    const double durationSeconds = computeSimulationClockDifferenceSeconds(jump->targetClock, jump->startClock);
    const double remainingSeconds = std::clamp(computeSimulationClockDifferenceSeconds(
        jump->targetClock, report.worldElapsedSimulationClock
    ), 0.0, durationSeconds);
    const double progressPercent = 100.0 * (1.0 - remainingSeconds / durationSeconds);
    char progressWidth[32];
    std::snprintf(progressWidth, sizeof(progressWidth), "%.6f%%", progressPercent);
    if (Rml::Element* fill = document.GetElementById("time-jump-progress-fill")) {
        fill->SetProperty("width", progressWidth);
    }
    char remainingText[48];
    if (remainingSeconds >= orbit::secondsPerJulianYear) {
        std::snprintf(remainingText, sizeof(remainingText), "%.2f y", remainingSeconds / orbit::secondsPerJulianYear);
    } else {
        formatSimulationElapsedTime(remainingText, sizeof(remainingText), remainingSeconds);
    }
    char waitText[48];
    if (estimatedWaitSeconds && std::isfinite(*estimatedWaitSeconds) && *estimatedWaitSeconds >= 0.0) {
        const double seconds = *estimatedWaitSeconds;
        if (seconds >= 3600.0) {
            std::snprintf(waitText, sizeof(waitText), "%.1f h", seconds / 3600.0);
        } else if (seconds >= 60.0) {
            std::snprintf(waitText, sizeof(waitText), "%.1f min", seconds / 60.0);
        } else {
            std::snprintf(waitText, sizeof(waitText), "%.1f s", seconds);
        }
    } else {
        std::snprintf(waitText, sizeof(waitText), "estimating");
    }
    char label[144];
    const double displayedPercent = std::min(progressPercent, 99.9);
    std::snprintf(label, sizeof(label), "%.*f%% · %s left · %s",
        displayedPercent < 1.0 ? 4 : 1, displayedPercent, remainingText, waitText);
    setDocumentElementText(document, "time-jump-progress-label", remainingSeconds > 0.0 ? label : "100% · Complete");
}

} // namespace

void applyTelemetryReportToDocument(
    Rml::ElementDocument& document,
    const engine::world::FrameDiagnosticReport& report,
    std::optional<double> estimatedWaitSeconds
) {
    char formattedText[192]{};

    if (report.isLandingTransitionInProgress && !report.orbitalTimeJump) {
        std::snprintf(
            formattedText,
            sizeof(formattedText),
            "[SYNC] %.0f%%",
            report.landingTransitionProgressFraction * 100.0
        );
    } else {
        const char* clockStatus = report.orbitalTimeJump
            ? "[JUMP]"
            : (report.isSimulationPaused ? "[PAUSED]" : "[LIVE]");
        char worldTime[48]{};
        formatSimulationElapsedTime(
            worldTime, sizeof(worldTime), simulation::time::toTotalSeconds(report.worldElapsedSimulationClock)
        );
        std::snprintf(formattedText, sizeof(formattedText), "%s t = %s", clockStatus, worldTime);
    }
    setDocumentElementText(document, "time-badge", formattedText);

    if (Rml::Element* localGameClock = document.GetElementById("local-game-clock")) {
        const bool showLocalClock = report.activeViewMode == engine::camera::ViewMode::SurfaceVoxels &&
            !report.isLandingTransitionInProgress;
        const auto clockText = showLocalClock
            ? formatLocalGameClock(
                report.worldElapsedMeanSolarDays, report.playerLongitudeDegrees
            )
            : std::string{};
        localGameClock->SetProperty("display", clockText.empty() ? "none" : "inline-block");
        localGameClock->SetInnerRML(clockText);
    }

    std::snprintf(formattedText, sizeof(formattedText), "%3.0f FPS · CPU + wait %5.2f ms",
                  report.frameRateFramesPerSecond, report.framePreparationAndSubmissionMilliseconds);
    setDocumentElementText(document, "performance-badge", formattedText);

    char snapshotTime[48]{};
    formatSimulationElapsedTime(snapshotTime, sizeof(snapshotTime), report.planetDiagnostics.elapsedTimeSeconds);
    std::snprintf(
        formattedText, sizeof(formattedText), "%s · step %llu",
        snapshotTime, static_cast<unsigned long long>(report.planetDiagnostics.completedStepCount)
    );
    setDocumentElementText(document, "planetary-snapshot-time", formattedText);

    std::snprintf(formattedText, sizeof(formattedText), "%.4e kg", report.planetDiagnostics.totalFluidMassKilograms);
    setDocumentElementText(document, "global-mass", formattedText);
    std::snprintf(formattedText, sizeof(formattedText), "%+.2e", report.planetDiagnostics.relativeMassDrift);
    setDocumentElementText(document, "global-mass-drift", formattedText);
    std::snprintf(formattedText, sizeof(formattedText), "%+.2e", report.planetDiagnostics.relativeCrustMantleMassDrift);
    setDocumentElementText(document, "global-crust-mantle-drift", formattedText);

    std::snprintf(formattedText, sizeof(formattedText), "%.4e J", report.planetDiagnostics.totalThermalEnergyJoules);
    setDocumentElementText(document, "global-thermal", formattedText);
    std::snprintf(formattedText, sizeof(formattedText), "%.4e J", report.planetDiagnostics.totalRadiatedEnergyJoules);
    setDocumentElementText(document, "global-radiated-energy", formattedText);
    std::snprintf(formattedText, sizeof(formattedText), "%.4e J", report.planetDiagnostics.totalAbsorbedSolarEnergyJoules);
    setDocumentElementText(document, "global-solar-energy", formattedText);
    std::snprintf(formattedText, sizeof(formattedText), "%.2e / %.2e W",
                  report.planetDiagnostics.instantaneousRadiatedPowerWatts,
                  report.planetDiagnostics.instantaneousAbsorbedSolarPowerWatts);
    setDocumentElementText(document, "global-radiated-power", formattedText);
    std::snprintf(formattedText, sizeof(formattedText), "%+.2e", report.planetDiagnostics.relativeEnergyBudgetDrift);
    setDocumentElementText(document, "global-thermal-drift", formattedText);

    std::snprintf(formattedText, sizeof(formattedText), "%.4e J", report.planetDiagnostics.totalMechanicalEnergyJoules);
    setDocumentElementText(document, "global-mechanical", formattedText);

    std::snprintf(formattedText, sizeof(formattedText), "%.0f W/m^2 · %.2f h",
                  report.planetDiagnostics.solarConstantWattsPerSquareMeter,
                  report.planetDiagnostics.solarDaySeconds / 3600.0);
    setDocumentElementText(document, "global-astronomy-spin", formattedText);
    std::snprintf(formattedText, sizeof(formattedText), "%+.1f deg · %.1f R_E",
                  report.planetDiagnostics.solarDeclinationDegrees,
                  report.planetDiagnostics.earthMoonDistanceMeters / 6371000.0);
    setDocumentElementText(document, "global-astronomy-orbit", formattedText);

    std::snprintf(formattedText, sizeof(formattedText), "%.1f / %.1f / %.1f m",
                  report.planetDiagnostics.minimumDepthMeters,
                  report.planetDiagnostics.meanDepthMeters,
                  report.planetDiagnostics.maximumDepthMeters);
    setDocumentElementText(document, "global-depth-range", formattedText);

    std::snprintf(formattedText, sizeof(formattedText), "%.0f / %.0f / %.0f K",
                  report.planetDiagnostics.minimumTemperatureKelvin,
                  report.planetDiagnostics.meanTemperatureKelvin,
                  report.planetDiagnostics.maximumTemperatureKelvin);
    setDocumentElementText(document, "global-temperature-range", formattedText);

    std::snprintf(formattedText, sizeof(formattedText), "%.1f%%",
                  report.planetDiagnostics.meanSolidFraction * 100.0);
    setDocumentElementText(document, "global-solid-fraction", formattedText);

    std::snprintf(formattedText, sizeof(formattedText), "%.2f / %.2f km",
                  report.planetDiagnostics.meanChemicalCrustThicknessMeters * 1.0e-3,
                  report.planetDiagnostics.meanLithosphereThicknessMeters * 1.0e-3);
    setDocumentElementText(document, "global-crust-lithosphere", formattedText);

    applyOrbitalTimeControls(document, report, estimatedWaitSeconds);
    applyOrbitalDiagnosticOverlayToDocument(document, report);
    applyElevationHistogramToDocument(document, report.planetDiagnostics.elevationHistogram);

    std::snprintf(formattedText, sizeof(formattedText), "%.3f m/s · %.3f",
                  report.planetDiagnostics.maximumFlowSpeedMetersPerSecond,
                  report.planetDiagnostics.courantFriedrichsLewyNumber);
    setDocumentElementText(document, "global-flow-courant", formattedText);

    // Signed East-positive geographic coordinates (+N / +E) matching ENU and orbital flat map.
    std::snprintf(formattedText, sizeof(formattedText), "lat %+.2f, lon %+.2f (cell %u)",
                  normalizeDisplayedDegrees(report.landedAnchor.latitudeDegrees, 0.005),
                  normalizeDisplayedDegrees(report.landedAnchor.longitudeDegrees, 0.005),
                  report.landedAnchor.hostingPlanetCellIndex);
    setDocumentElementText(document, "anchor-coordinates", formattedText);

    std::snprintf(formattedText, sizeof(formattedText), "%u globe + %u surface",
                  report.gpuPlanetCellCount, report.gpuSurfaceCellCount);
    setDocumentElementText(document, "gpu-compute-grid", formattedText);

    std::snprintf(formattedText, sizeof(formattedText), "%u P-core · %u E-core",
                  report.performanceCoreWorkerCount, report.efficiencyCoreWorkerCount);
    setDocumentElementText(document, "cpu-thread-pools", formattedText);

    applyMaterialInspectorToDocument(document, report);
}

} // namespace derivean::application::ui
