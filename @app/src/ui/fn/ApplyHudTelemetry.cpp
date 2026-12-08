// Cohesive RmlUi telemetry formatter for the world and local game clocks, global conservation, geological orbital time-warp, and surface phase inspectors (330 lines).
#include "ui/fn/ApplyHudTelemetry.hpp"

#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "ui/fn/ApplyOrbitalHudOverlayAndHistogram.hpp"
#include "ui/fn/FormatLocalGameClock.hpp"

#include <RmlUi/Core/Element.h>
#include <cmath>
#include <cstdio>

namespace derivean::application::ui {

namespace {

constexpr double kSecondsPerDay = 86400.0;
constexpr double kSecondsPerJulianYear = 365.25 * 86400.0;

void setDocumentElementText(Rml::ElementDocument& document, const char* elementIdentifier, const char* textValue) {
    if (Rml::Element* element = document.GetElementById(elementIdentifier)) {
        element->SetInnerRML(textValue);
    }
}

void formatSimulationElapsedTime(char* buffer, std::size_t bufferCapacity, double elapsedSeconds) noexcept {
    const double elapsedYears = elapsedSeconds / kSecondsPerJulianYear;
    if (elapsedYears >= 1.0e9) {
        std::snprintf(buffer, bufferCapacity, "%.2f Gy", elapsedYears * 1.0e-9);
    } else if (elapsedYears >= 1.0e6) {
        std::snprintf(buffer, bufferCapacity, "%.2f My", elapsedYears * 1.0e-6);
    } else if (elapsedYears >= 1.0e3) {
        std::snprintf(buffer, bufferCapacity, "%.2f ky", elapsedYears * 1.0e-3);
    } else if (elapsedSeconds >= kSecondsPerJulianYear) {
        std::snprintf(buffer, bufferCapacity, "%.2f y", elapsedYears);
    } else if (elapsedSeconds >= kSecondsPerDay) {
        std::snprintf(buffer, bufferCapacity, "%.2f d", elapsedSeconds / kSecondsPerDay);
    } else {
        std::snprintf(buffer, bufferCapacity, "%.1f s", elapsedSeconds);
    }
}

void formatMaterialAndPhaseLabel(
    char* buffer,
    std::size_t bufferCapacity,
    simulation::material::MaterialIdentifier materialIdentifier,
    double solidFraction
) noexcept {
    const auto properties = simulation::material::getMaterialProperties(materialIdentifier);
    if (solidFraction >= 0.995) {
        std::snprintf(
            buffer, bufferCapacity, "%.*s (Solid)",
            static_cast<int>(properties.displayName.size()), properties.displayName.data()
        );
    } else if (solidFraction >= simulation::material::rheologicalLockupSolidFraction) {
        std::snprintf(
            buffer, bufferCapacity, "%.*s (Locked Crust · %.0f%%)",
            static_cast<int>(properties.displayName.size()), properties.displayName.data(), solidFraction * 100.0
        );
    } else if (solidFraction > 0.005) {
        std::snprintf(
            buffer, bufferCapacity, "%.*s (Solidifying · %.0f%%)",
            static_cast<int>(properties.displayName.size()), properties.displayName.data(), solidFraction * 100.0
        );
    } else if (simulation::material::isMoltenMaterial(materialIdentifier)) {
        std::snprintf(
            buffer, bufferCapacity, "%.*s (Molten)",
            static_cast<int>(properties.displayName.size()), properties.displayName.data()
        );
    } else if (properties.phase == simulation::material::MaterialPhase::Liquid) {
        std::snprintf(
            buffer, bufferCapacity, "%.*s (Liquid)",
            static_cast<int>(properties.displayName.size()), properties.displayName.data()
        );
    } else if (properties.phase == simulation::material::MaterialPhase::Granular) {
        std::snprintf(
            buffer, bufferCapacity, "%.*s (Granular)",
            static_cast<int>(properties.displayName.size()), properties.displayName.data()
        );
    } else {
        std::snprintf(
            buffer, bufferCapacity, "%.*s (Solid)",
            static_cast<int>(properties.displayName.size()), properties.displayName.data()
        );
    }
}

double normalizeDisplayedDegrees(double angleDegrees, double halfDisplayStepDegrees) noexcept {
    return (std::abs(angleDegrees) < halfDisplayStepDegrees) ? 0.0 : angleDegrees;
}

void formatViscosityLabel(char* buffer, std::size_t bufferCapacity, double viscosityPascalSeconds) noexcept {
    if (viscosityPascalSeconds >= 1.0e11) {
        std::snprintf(buffer, bufferCapacity, "Locked Solid (>= 1e12 Pa*s)");
    } else if (viscosityPascalSeconds >= 1000.0) {
        std::snprintf(buffer, bufferCapacity, "%.2e Pa*s", viscosityPascalSeconds);
    } else {
        std::snprintf(buffer, bufferCapacity, "%.4f Pa*s", viscosityPascalSeconds);
    }
}

} // namespace

void applyTelemetryReportToDocument(
    Rml::ElementDocument& document,
    const engine::world::FrameDiagnosticReport& report
) {
    char formattedText[192]{};

    if (report.isLandingTransitionInProgress) {
        std::snprintf(
            formattedText,
            sizeof(formattedText),
            "[SYNC] %.0f%%",
            report.landingTransitionProgressFraction * 100.0
        );
    } else {
        const char* clockStatus = report.isSimulationPaused
            ? "[PAUSED]"
            : (report.isOrbitalWarpActive ? "[WARP]" : "[LIVE]");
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

    applyOrbitalControlsOverlayAndHistogramToDocument(document, report);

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

    if (Rml::Element* crosshairElement = document.GetElementById("crosshair")) {
        crosshairElement->SetProperty(
            "display",
            report.activeViewMode == engine::camera::ViewMode::SurfaceVoxels ? "block" : "none"
        );
    }

    if (report.activeViewMode == engine::camera::ViewMode::SurfaceVoxels) {
        setDocumentElementText(document, "inspector-heading", "SURFACE CONTINUUM INSPECTOR (CROSSHAIR)");
        const auto& sample = report.inspectedVoxelColumn;
        if (sample.hasValidHit) {
            if (std::abs(sample.localEastMeters) >= 10000.0 || std::abs(sample.localNorthMeters) >= 10000.0) {
                std::snprintf(formattedText, sizeof(formattedText), "E %+.1f km, N %+.1f km",
                              sample.localEastMeters * 1.0e-3, sample.localNorthMeters * 1.0e-3);
            } else {
                std::snprintf(formattedText, sizeof(formattedText), "E %+.1f m, N %+.1f m",
                              sample.localEastMeters, sample.localNorthMeters);
            }
            setDocumentElementText(document, "inspect-location", formattedText);

            formatMaterialAndPhaseLabel(formattedText, sizeof(formattedText), sample.materialIdentifier, sample.solidFraction);
            setDocumentElementText(document, "inspect-material", formattedText);

            std::snprintf(formattedText, sizeof(formattedText), "voxel %+d + %u/16 (%.2f mm)",
                          sample.integerVoxelTopIndex, sample.surfaceLayerSixteenths, sample.surfaceLayerMillimeters);
            setDocumentElementText(document, "inspect-voxel-layer", formattedText);
            std::snprintf(formattedText, sizeof(formattedText), "%.2f m (%+.3f m)",
                          sample.fluidDepthMeters, sample.continuousSurfaceHeightMeters);
            setDocumentElementText(document, "inspect-depth", formattedText);
            if (sample.depthRateMetersPerSecond) {
                std::snprintf(formattedText, sizeof(formattedText), "%+.4f m/s", *sample.depthRateMetersPerSecond);
            }
            setDocumentElementText(document, "inspect-depth-rate", sample.depthRateMetersPerSecond ? formattedText : "-");
            std::snprintf(formattedText, sizeof(formattedText), "%.2f K", sample.temperatureKelvin);
            setDocumentElementText(document, "inspect-temperature", formattedText);
            if (sample.temperatureRateKelvinPerSecond) {
                std::snprintf(formattedText, sizeof(formattedText), "%+.4e K/s", *sample.temperatureRateKelvinPerSecond);
            }
            setDocumentElementText(
                document, "inspect-temperature-rate", sample.temperatureRateKelvinPerSecond ? formattedText : "-"
            );
            std::snprintf(formattedText, sizeof(formattedText), "%.3e W/m^2", sample.outgoingLongwaveFluxWattsPerSquareMeter);
            setDocumentElementText(document, "inspect-radiative-flux", formattedText);
            std::snprintf(formattedText, sizeof(formattedText), "%.1f kg/m^3", sample.densityKilogramsPerCubicMeter);
            setDocumentElementText(document, "inspect-density", formattedText);
            formatViscosityLabel(formattedText, sizeof(formattedText), sample.viscosityPascalSeconds);
            setDocumentElementText(document, "inspect-viscosity", formattedText);
            std::snprintf(formattedText, sizeof(formattedText), "%+.2f / %+.2f / %.2f m/s",
                          sample.flowEastMetersPerSecond, sample.flowNorthMetersPerSecond, sample.flowSpeedMetersPerSecond);
            setDocumentElementText(document, "inspect-velocity", formattedText);
        } else {
            setDocumentElementText(document, "inspect-location", "Aim crosshair at surface");
            setDocumentElementText(document, "inspect-material", "-");
            setDocumentElementText(document, "inspect-voxel-layer", "-");
            setDocumentElementText(document, "inspect-depth", "-");
            setDocumentElementText(document, "inspect-depth-rate", "-");
            setDocumentElementText(document, "inspect-temperature", "-");
            setDocumentElementText(document, "inspect-temperature-rate", "-");
            setDocumentElementText(document, "inspect-radiative-flux", "-");
            setDocumentElementText(document, "inspect-density", "-");
            setDocumentElementText(document, "inspect-viscosity", "-");
            setDocumentElementText(document, "inspect-velocity", "-");
        }
    } else {
        setDocumentElementText(document, "inspector-heading", "PLANET CELL INSPECTOR (CURSOR · CLICK TO LAND)");
        if (report.hasInspectedPlanetCell) {
            const auto& cell = report.inspectedPlanetCell;
            std::snprintf(formattedText, sizeof(formattedText), "SCVT #%u (%u-gon) · %+.1f, %+.1f deg",
                          cell.cellIndex,
                          static_cast<unsigned int>(cell.polygonVertexCount),
                          normalizeDisplayedDegrees(cell.latitudeDegrees, 0.05),
                          normalizeDisplayedDegrees(cell.longitudeDegrees, 0.05));
            setDocumentElementText(document, "inspect-location", formattedText);
            formatMaterialAndPhaseLabel(formattedText, sizeof(formattedText), cell.materialIdentifier, cell.solidFraction);
            setDocumentElementText(document, "inspect-material", formattedText);
            std::snprintf(formattedText, sizeof(formattedText), "area %.0f km^2", cell.cellAreaSquareMeters * 1.0e-6);
            setDocumentElementText(document, "inspect-voxel-layer", formattedText);
            std::snprintf(formattedText, sizeof(formattedText), "%.2f m (%+.2f m)",
                          cell.fluidDepthMeters, cell.surfaceElevationOffsetMeters);
            setDocumentElementText(document, "inspect-depth", formattedText);
            std::snprintf(formattedText, sizeof(formattedText), "%+.3e m/s", cell.depthRateMetersPerSecond);
            setDocumentElementText(document, "inspect-depth-rate", formattedText);
            std::snprintf(formattedText, sizeof(formattedText), "%.2f K", cell.temperatureKelvin);
            setDocumentElementText(document, "inspect-temperature", formattedText);
            std::snprintf(formattedText, sizeof(formattedText), "%+.3e K/s", cell.temperatureRateKelvinPerSecond);
            setDocumentElementText(document, "inspect-temperature-rate", formattedText);
            std::snprintf(formattedText, sizeof(formattedText), "%.3e W/m^2", cell.outgoingLongwaveFluxWattsPerSquareMeter);
            setDocumentElementText(document, "inspect-radiative-flux", formattedText);
            std::snprintf(formattedText, sizeof(formattedText), "%.1f kg/m^3", cell.densityKilogramsPerCubicMeter);
            setDocumentElementText(document, "inspect-density", formattedText);
            formatViscosityLabel(formattedText, sizeof(formattedText), cell.viscosityPascalSeconds);
            setDocumentElementText(document, "inspect-viscosity", formattedText);
            std::snprintf(formattedText, sizeof(formattedText), "%+.2f / %+.2f / %.2f m/s",
                          cell.flowEastMetersPerSecond, cell.flowNorthMetersPerSecond, cell.flowSpeedMetersPerSecond);
            setDocumentElementText(document, "inspect-velocity", formattedText);
        } else {
            setDocumentElementText(document, "inspect-location", "Hover planet globe to inspect");
        }
    }
}

} // namespace derivean::application::ui
