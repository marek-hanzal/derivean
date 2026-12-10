#include "ui/service/DiagnosticHud.hpp"

#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-chronology/fn/ClassifyGeologicalEon.hpp"
#include "planet-generation-inspector/schema/PlanetGenerationDiagnosticsReading.hpp"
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
    const double progressPercent = reading.generationProgressFraction * 100.0;
    if (showGeneratingBanner) {
        setDocumentElementText(document, "generation-banner-eon", std::string(eonName).c_str());
        setDocumentElementText(document, "generation-banner-age", formattedAge.c_str());
        setDocumentElementNumber(document, "generation-banner-progress", "%.1f%%", progressPercent);
        setDocumentElementText(document, "generation-banner-seed", std::to_string(reading.impactSeed).c_str());
        setDocumentElementNumber(document, "generation-banner-wall-time", "%.1f s",
                                 reading.benchmark.cumulativeGenerationWallMilliseconds / 1000.0);
        if (auto* fill = document.GetElementById("generation-progress-fill")) {
            fill->SetProperty("width", std::format("{:.2f}%", progressPercent));
        }
        if (auto* status = document.GetElementById("generation-banner-status")) {
            status->SetClass("is-warning", reading.failed);
            const char* message = reading.failed ? "Generation step failed · Click Retry generation or press R"
                                  : reading.computing
                                      ? "Drag to orbit · Scroll to zoom · Landing unlocks at 4.50 billion years"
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
    if (showChooseLandingBanner) {
        setDocumentElementText(document, "landing-site-coordinates", cellCoordinates.c_str());
        setDocumentElementNumber(document, "landing-site-elevation", "%+.2f m", cell.elevationMeters);
        setDocumentElementNumber(document, "landing-site-temperature", "%.2f K", cell.surfaceTemperatureKelvin);
        setDocumentElementNumber(document, "landing-site-solid-depth", "%.1f m", cell.solidDepthMeters);
        setDocumentElementText(document, "landing-site-solar-time",
                               cell.hasLocalSolarTime ? formatLocalSolarClock(cell.localSolarSecondOfDay).c_str()
                                                      : "--:--:--");
    }

    const bool showInspectorDiagnostics = reading.launchMode == PlanetLaunchMode::GenerationInspector;
    if (auto* simulationTab = document.GetElementById("surface-inspect-simulation")) {
        simulationTab->SetProperty("display", showInspectorDiagnostics ? "inline-block" : "none");
    }
    if (auto* probeSection = document.GetElementById("surface-cell-probe")) {
        probeSection->SetProperty("display", showInspectorDiagnostics && reading.navigationOpen ? "block" : "none");
    }
    if (auto* explorerReadingsSection = document.GetElementById("surface-explorer-readings")) {
        explorerReadingsSection->SetProperty("display",
                                             showInspectorDiagnostics && reading.navigationOpen ? "none" : "block");
    }
    if (auto* secularSection = document.GetElementById("surface-secular-thermal")) {
        secularSection->SetProperty("display",
                                    showInspectorDiagnostics && reading.secularThermal.has_value() ? "block" : "none");
    }
    if (auto* ledgerSection = document.GetElementById("surface-conservation-ledger")) {
        ledgerSection->SetProperty("display", showInspectorDiagnostics ? "block" : "none");
    }
    if (!showInspectorDiagnostics) {
        return;
    }

    const std::string gridCellLabel =
        cell.gridTotalCellCount > 0U
            ? std::format("{} / {} ({}-gon)", cell.gridCellIndex, cell.gridTotalCellCount, cell.gridPolygonSideCount)
            : std::to_string(cell.regionIndex);
    setDocumentElementText(document, "probe-cell-grid-index", gridCellLabel.c_str());
    setDocumentElementNumber(document, "probe-cell-area", "%.0f km²", cell.gridCellAreaSquareKilometers);
    setDocumentElementText(document, "probe-cell-region", std::to_string(cell.regionIndex).c_str());
    setDocumentElementText(document, "probe-cell-coordinates", cellCoordinates.c_str());
    setDocumentElementNumber(document, "probe-cell-temperature", "%.3f K", cell.surfaceTemperatureKelvin);
    setDocumentElementNumber(document, "probe-cell-solid-depth", "%.2f m", cell.solidDepthMeters);
    setDocumentElementNumber(document, "probe-cell-elevation", "%+.3f m", cell.elevationMeters);

    if (reading.secularThermal) {
        const auto& secular = *reading.secularThermal;
        constexpr double metersPerSecondToCentimetersPerYear = 100.0 * simulation::chronology::secondsPerJulianYear;
        setDocumentElementNumber(document, "probe-cell-mantle-temperature", "%.1f K",
                                 secular.probedMantlePotentialTemperatureKelvin);
        const std::string probedFluxText =
            secular.probedGeothermalHeatFluxWattsPerSquareMeter >= 1.0
                ? std::format("{:.1f} W/m²", secular.probedGeothermalHeatFluxWattsPerSquareMeter)
                : std::format("{:.2f} mW/m²", secular.probedGeothermalHeatFluxWattsPerSquareMeter * 1.0e3);
        setDocumentElementText(document, "probe-cell-geothermal-flux", probedFluxText.c_str());
        const std::string probedMeltText = std::format("{:.0f}% · {:.1f} km", secular.probedMantleMeltFraction * 100.0,
                                                       secular.probedThermalLithosphereThicknessMeters * 1.0e-3);
        setDocumentElementText(document, "probe-cell-melt-lithosphere", probedMeltText.c_str());
        const double probedSpeedCentimetersPerYear =
            secular.probedMantleHorizontalSpeedMetersPerSecond * metersPerSecondToCentimetersPerYear;
        const double probedUpwellingCentimetersPerYear =
            secular.probedMantleUpwellingVelocityMetersPerSecond * metersPerSecondToCentimetersPerYear;
        const std::string probedFlowText =
            std::format("{:.2f} cm/yr · {:+.2f}", probedSpeedCentimetersPerYear, probedUpwellingCentimetersPerYear);
        setDocumentElementText(document, "probe-cell-mantle-flow", probedFlowText.c_str());
        setDocumentElementNumber(document, "probe-cell-mantle-viscosity", "%.2e Pa·s",
                                 secular.probedMantleDynamicViscosityPascalSeconds);

        const std::string regimeText =
            secular.isMagmaOceanLockedUp
                ? (secular.magmaOceanLockupAgeYears
                       ? std::format("Solid mantle ({:.2f} Myr)", *secular.magmaOceanLockupAgeYears * 1.0e-6)
                       : std::string("Solid mantle"))
                : std::format("Magma ocean ({:.0f}% melt)", secular.meanMantleMeltFraction * 100.0);
        setDocumentElementText(document, "secular-thermal-regime", regimeText.c_str());
        setDocumentElementNumber(document, "secular-mantle-temperature", "%.1f K",
                                 secular.meanMantlePotentialTemperatureKelvin);
        const std::string lowerContrastText =
            std::format("{:.1f} K · Δ{:.1f} K", secular.meanLowerMantlePotentialTemperatureKelvin,
                        secular.mantlePotentialTemperatureContrastKelvin);
        setDocumentElementText(document, "secular-lower-mantle-contrast", lowerContrastText.c_str());
        const std::string convectionSummaryText = std::format(
            "{:.2f} / {:.2f} cm/yr · {}",
            secular.rootMeanSquareMantleSpeedMetersPerSecond * metersPerSecondToCentimetersPerYear,
            secular.maximumMantleSpeedMetersPerSecond * metersPerSecondToCentimetersPerYear, secular.activePlumeCount);
        setDocumentElementText(document, "secular-mantle-convection", convectionSummaryText.c_str());
        const std::string meanFluxText =
            secular.meanGeothermalHeatFluxWattsPerSquareMeter >= 1.0
                ? std::format("{:.1f} W/m² · {:.1f} TW", secular.meanGeothermalHeatFluxWattsPerSquareMeter,
                              secular.totalGeothermalPowerWatts * 1.0e-12)
                : std::format("{:.1f} mW/m² · {:.1f} TW", secular.meanGeothermalHeatFluxWattsPerSquareMeter * 1.0e3,
                              secular.totalGeothermalPowerWatts * 1.0e-12);
        setDocumentElementText(document, "secular-geothermal-flux", meanFluxText.c_str());
        setDocumentElementNumber(document, "secular-radiogenic-power", "%.1f TW",
                                 secular.radiogenicPowerWatts * 1.0e-12);
        const std::string coreText = std::format("{:.0f} K · {:.0f} km", secular.coreMantleBoundaryTemperatureKelvin,
                                                 secular.innerCoreRadiusMeters * 1.0e-3);
        setDocumentElementText(document, "secular-core-state", coreText.c_str());
        setDocumentElementNumber(document, "secular-core-boundary-power", "%.1f TW",
                                 secular.coreMantleBoundaryTotalPowerWatts * 1.0e-12);
        setDocumentElementNumber(document, "secular-solar-constant", "%.1f W/m²",
                                 secular.solarConstantWattsPerSquareMeter);
        setDocumentElementNumber(document, "secular-energy-drift", "%+.3e", secular.relativeEnergyBalanceResidual);
        if (auto* secularDrift = document.GetElementById("secular-energy-drift")) {
            secularDrift->SetClass("is-warning", !secular.energyBalanceWithinTolerance);
        }
        const std::string stepDriftText = std::format("{:.2e} · {:.2e}", secular.maximumSubstepRelativeEnergyResidual,
                                                      secular.accumulatedAbsoluteRelativeEnergyResidual);
        setDocumentElementText(document, "secular-step-energy-drift", stepDriftText.c_str());
        if (auto* stepDrift = document.GetElementById("secular-step-energy-drift")) {
            stepDrift->SetClass("is-warning",
                                !secular.allSubstepsWithinEnergyTolerance || !secular.energyBalanceWithinTolerance);
        }
    } else {
        setDocumentElementText(document, "probe-cell-mantle-temperature", "--");
        setDocumentElementText(document, "probe-cell-geothermal-flux", "--");
        setDocumentElementText(document, "probe-cell-melt-lithosphere", "--");
        setDocumentElementText(document, "probe-cell-mantle-flow", "--");
        setDocumentElementText(document, "probe-cell-mantle-viscosity", "--");
    }

    const auto& ledger = reading.conservationLedger;
    setDocumentElementText(document, "ledger-geological-eon", std::string(eonName).c_str());
    setDocumentElementNumber(document, "ledger-radiated-energy", "%.4e J", ledger.radiatedEnergyJoules);
    setDocumentElementNumber(document, "ledger-absorbed-energy", "%.4e J", ledger.absorbedSolarEnergyJoules);
    setDocumentElementNumber(document, "ledger-stored-loss", "%.4e J", ledger.storedEnergyLossJoules);
    setDocumentElementNumber(document, "ledger-relative-residual", "%+.3e", ledger.relativeEnergyBalanceResidual);
    if (auto* residualElement = document.GetElementById("ledger-relative-residual")) {
        residualElement->SetClass("is-warning", !ledger.energyBalanceWithinTolerance);
    }
    setDocumentElementText(document, "ledger-temperature-range",
                           std::format("{:.1f} / {:.1f} / {:.1f} K", ledger.minimumSurfaceTemperatureKelvin,
                                       ledger.areaWeightedMeanSurfaceTemperatureKelvin,
                                       ledger.maximumSurfaceTemperatureKelvin)
                               .c_str());
    setDocumentElementNumber(document, "ledger-solid-volume-change", "%+.3e m³",
                             ledger.solidLidVolumeChangeCubicMeters);
    setDocumentElementNumber(document, "benchmark-last-step", "%.1f ms", reading.benchmark.lastStepWallMilliseconds);
    setDocumentElementNumber(document, "benchmark-total-time", "%.1f ms",
                             reading.benchmark.cumulativeGenerationWallMilliseconds);
    setDocumentElementText(document, "benchmark-step-count",
                           std::to_string(reading.benchmark.completedStepCount).c_str());
}

} // namespace derivean::application::ui
