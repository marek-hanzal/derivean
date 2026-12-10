#pragma once

#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-generation-inspector/schema/SecularThermalDiagnosticsReading.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <RmlUi/Core/ElementDocument.h>

#include <cmath>
#include <format>
#include <optional>
#include <string>

namespace derivean::application::ui {

inline void clearSecularCellProbe(Rml::ElementDocument& document) {
    setDocumentElementText(document, "probe-cell-secular-index", "--");
    setDocumentElementText(document, "probe-cell-mantle-temperature", "--");
    setDocumentElementText(document, "probe-cell-geothermal-flux", "--");
    setDocumentElementText(document, "probe-cell-melt-lithosphere", "--");
    setDocumentElementText(document, "probe-cell-mantle-flow", "--");
    setDocumentElementText(document, "probe-cell-mantle-viscosity", "--");
    setDocumentElementText(document, "probe-cell-tectonic-plate", "--");
    setDocumentElementText(document, "probe-cell-lithosphere-stress", "--");
}

[[nodiscard]] inline std::string formatSecularThermalRegime(const SecularThermalDiagnosticsReading& secular) {
    if (!std::isfinite(secular.meanMantleMeltFraction)) {
        return "--";
    }
    if (!secular.isMagmaOceanLockedUp) {
        return std::format("Magma ocean ({:.0f}% melt)", secular.meanMantleMeltFraction * 100.0);
    }
    const bool hasLockupAge =
        secular.magmaOceanLockupAgeYears.has_value() && std::isfinite(*secular.magmaOceanLockupAgeYears);
    const long roundedMeltPercent = std::lround(secular.meanMantleMeltFraction * 100.0);
    if (roundedMeltPercent >= 1L) {
        return hasLockupAge ? std::format("Locked mush ({}% melt · lockup {:.2f} Myr)", roundedMeltPercent,
                                          *secular.magmaOceanLockupAgeYears * 1.0e-6)
                            : std::format("Locked mush ({}% melt)", roundedMeltPercent);
    }
    if (secular.meanMantleMeltFraction > 0.0) {
        return hasLockupAge ? std::format("Locked mush (trace melt · lockup {:.2f} Myr)",
                                          *secular.magmaOceanLockupAgeYears * 1.0e-6)
                            : std::string("Locked mush (trace melt)");
    }
    return hasLockupAge ? std::format("Solid mantle (lockup {:.2f} Myr)", *secular.magmaOceanLockupAgeYears * 1.0e-6)
                        : std::string("Solid mantle");
}

inline void publishSecularThermalDiagnostics(Rml::ElementDocument& document,
                                             const std::optional<SecularThermalDiagnosticsReading>& secularReading) {
    if (!secularReading) {
        clearSecularCellProbe(document);
        return;
    }

    const auto& secular = *secularReading;
    constexpr double metersPerSecondToCentimetersPerYear = 100.0 * simulation::chronology::secondsPerJulianYear;
    if (secular.probedSecularCellIndex && secular.secularTotalCellCount > 0U) {
        const std::string secularCellText =
            std::format("{} / {}", *secular.probedSecularCellIndex, secular.secularTotalCellCount);
        setDocumentElementText(document, "probe-cell-secular-index", secularCellText.c_str());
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
        const std::string probedPlateText =
            secular.probedPlateIdentifier == 0U
                ? std::string("Molten (0 plates)")
                : (secular.activePlateCount == 1U
                       ? std::string("Stagnant lid · 0.00 cm/yr")
                       : std::format("Plate #{} · {:.2f} cm/yr", secular.probedPlateIdentifier,
                                     secular.probedPlateSpeedMetersPerSecond * metersPerSecondToCentimetersPerYear));
        setDocumentElementText(document, "probe-cell-tectonic-plate", probedPlateText.c_str());
        const std::string probedStressText =
            secular.probedLithosphereYieldStrengthPascals > 0.0
                ? std::format("{:.1f} / {:.1f} MPa · {:.0f}%", secular.probedLithosphereStressPascals * 1.0e-6,
                              secular.probedLithosphereYieldStrengthPascals * 1.0e-6,
                              secular.probedLithosphereDamage * 100.0)
                : std::string("0.0 MPa (molten)");
        setDocumentElementText(document, "probe-cell-lithosphere-stress", probedStressText.c_str());
    } else {
        clearSecularCellProbe(document);
    }

    const std::string regimeText = formatSecularThermalRegime(secular);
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
    const std::string tectonicSummaryText =
        secular.activePlateCount == 0U
            ? std::string("Molten (0 plates)")
            : (secular.activePlateCount == 1U
                   ? std::format("Stagnant lid · {:.0f}% ruptured", secular.rupturedEdgeFraction * 100.0)
                   : std::format("{} plates · {:.2f} / {:.2f} cm/yr", secular.activePlateCount,
                                 secular.rootMeanSquarePlateSpeedMetersPerSecond * metersPerSecondToCentimetersPerYear,
                                 secular.maximumPlateSpeedMetersPerSecond * metersPerSecondToCentimetersPerYear));
    setDocumentElementText(document, "secular-tectonic-plates", tectonicSummaryText.c_str());
    const std::string boundariesSummaryText =
        secular.activePlateCount >= 2U
            ? std::format("D {:.0f}k · C {:.0f}k · T {:.0f}k km", secular.divergentBoundaryLengthMeters * 1.0e-6,
                          secular.convergentBoundaryLengthMeters * 1.0e-6,
                          secular.transformBoundaryLengthMeters * 1.0e-6)
            : std::format("{:.1f} MPa · {:.0f}% damage", secular.meanLithosphereStressPascals * 1.0e-6,
                          secular.meanLithosphereDamage * 100.0);
    setDocumentElementText(document, "secular-plate-boundaries", boundariesSummaryText.c_str());
    const std::string meanFluxText =
        secular.meanGeothermalHeatFluxWattsPerSquareMeter >= 1.0
            ? std::format("{:.1f} W/m² · {:.1f} TW", secular.meanGeothermalHeatFluxWattsPerSquareMeter,
                          secular.totalGeothermalPowerWatts * 1.0e-12)
            : std::format("{:.1f} mW/m² · {:.1f} TW", secular.meanGeothermalHeatFluxWattsPerSquareMeter * 1.0e3,
                          secular.totalGeothermalPowerWatts * 1.0e-12);
    setDocumentElementText(document, "secular-geothermal-flux", meanFluxText.c_str());
    setDocumentElementNumber(document, "secular-radiogenic-power", "%.1f TW", secular.radiogenicPowerWatts * 1.0e-12);
    const std::string coreText = std::format("{:.0f} K · {:.0f} km", secular.coreMantleBoundaryTemperatureKelvin,
                                             secular.innerCoreRadiusMeters * 1.0e-3);
    setDocumentElementText(document, "secular-core-state", coreText.c_str());
    setDocumentElementNumber(document, "secular-core-boundary-power", "%.1f TW",
                             secular.coreMantleBoundaryTotalPowerWatts * 1.0e-12);
    setDocumentElementNumber(document, "secular-solar-constant", "%.1f W/m²", secular.solarConstantWattsPerSquareMeter);
    setDocumentElementText(document, "secular-temperature-range",
                           std::format("{:.1f} / {:.1f} / {:.1f} K", secular.minimumSurfaceTemperatureKelvin,
                                       secular.meanSurfaceTemperatureKelvin, secular.maximumSurfaceTemperatureKelvin)
                               .c_str());
    setDocumentElementNumber(document, "secular-radiated-energy", "%.4e J", secular.cumulativeRadiatedEnergyJoules);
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
}

} // namespace derivean::application::ui
