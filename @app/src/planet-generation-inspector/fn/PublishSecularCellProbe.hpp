#pragma once

#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-generation-inspector/schema/SecularThermalDiagnosticsReading.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <RmlUi/Core/ElementDocument.h>

#include <cmath>
#include <format>
#include <string>

namespace derivean::application::ui {

[[nodiscard]] inline std::string formatHeatFluxValue(double heatFluxWattsPerSquareMeter) {
    return std::abs(heatFluxWattsPerSquareMeter) >= 1.0
               ? std::format("{:.1f} W/m²", heatFluxWattsPerSquareMeter)
               : std::format("{:.2f} mW/m²", heatFluxWattsPerSquareMeter * 1.0e3);
}

inline void clearSecularCellProbe(Rml::ElementDocument& document) {
    setDocumentElementText(document, "probe-cell-secular-index", "--");
    setDocumentElementText(document, "probe-cell-mantle-temperature", "--");
    setDocumentElementText(document, "probe-cell-geothermal-flux", "--");
    setDocumentElementText(document, "probe-cell-melt-lithosphere", "--");
    setDocumentElementText(document, "probe-cell-mantle-flow", "--");
    setDocumentElementText(document, "probe-cell-mantle-viscosity", "--");
    setDocumentElementText(document, "probe-cell-tectonic-plate", "--");
    setDocumentElementText(document, "probe-cell-lithosphere-stress", "--");
    setDocumentElementText(document, "probe-cell-crust-composition", "--");
    setDocumentElementText(document, "probe-cell-crust-age-density", "--");
    setDocumentElementText(document, "probe-cell-crust-thermal", "--");
    setDocumentElementText(document, "probe-cell-mantle-basal-flux", "--");
    setDocumentElementText(document, "probe-cell-isostasy", "--");
    setDocumentElementText(document, "probe-cell-moho-depth", "--");
}

inline void publishSecularCellProbe(Rml::ElementDocument& document, const SecularThermalDiagnosticsReading& secular) {
    if (!secular.probedSecularCellIndex || secular.secularTotalCellCount == 0U) {
        clearSecularCellProbe(document);
        return;
    }

    constexpr double metersPerSecondToCentimetersPerYear = 100.0 * simulation::chronology::secondsPerJulianYear;
    const std::string secularCellText =
        std::format("{} / {}", *secular.probedSecularCellIndex, secular.secularTotalCellCount);
    setDocumentElementText(document, "probe-cell-secular-index", secularCellText.c_str());
    setDocumentElementNumber(document, "probe-cell-mantle-temperature", "%.1f K",
                             secular.probedMantlePotentialTemperatureKelvin);
    const std::string probedFluxText = formatHeatFluxValue(secular.probedGeothermalHeatFluxWattsPerSquareMeter);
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
            ? (secular.activePlateCount == 0U ? std::string("Molten (0 plates)") : std::string("Molten"))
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
    const bool hasSolidCrust = secular.probedCrustThicknessMeters >= 1.0;
    const std::string probedCrustCompositionText =
        !hasSolidCrust
            ? std::string("Molten · 0.0 km")
            : std::format("{} · {:.1f} km ({:.0f}%)",
                          secular.probedIsContinentalCrust
                              ? "Continental"
                              : (secular.probedContinentalCrustFraction >= 0.20 ? "Arc / shelf" : "Oceanic"),
                          secular.probedCrustThicknessMeters * 1.0e-3, secular.probedContinentalCrustFraction * 100.0);
    setDocumentElementText(document, "probe-cell-crust-composition", probedCrustCompositionText.c_str());
    const std::string probedCrustAgeDensityText =
        !hasSolidCrust ? std::string("0.0 Myr · molten")
                       : std::format("{:.1f} Myr · {:.0f} kg/m³", secular.probedLithosphereAgeYears * 1.0e-6,
                                     secular.probedMeanCrustDensityKilogramsPerCubicMeter);
    setDocumentElementText(document, "probe-cell-crust-age-density", probedCrustAgeDensityText.c_str());
    const std::string probedCrustThermalText =
        !hasSolidCrust ? std::string("Molten · 0.0 mW/m²")
                       : std::format("{:.1f} K · {:.1f} mW/m²", secular.probedCrustMeanTemperatureKelvin,
                                     secular.probedCrustRadiogenicHeatFluxWattsPerSquareMeter * 1.0e3);
    setDocumentElementText(document, "probe-cell-crust-thermal", probedCrustThermalText.c_str());
    const std::string basalFluxBase = formatHeatFluxValue(secular.probedMantleToCrustHeatFluxWattsPerSquareMeter);
    const double slabFlux = secular.probedSlabCoolingHeatFluxWattsPerSquareMeter;
    const std::string slabFluxText = std::abs(slabFlux) >= 1.0 ? std::format("{:+.1f} W/m²", slabFlux)
                                                               : std::format("{:+.2f} mW/m²", slabFlux * 1.0e3);
    const std::string probedBasalFluxText =
        std::abs(slabFlux) > 1.0e-6 ? std::format("{} · slab {}", basalFluxBase, slabFluxText) : basalFluxBase;
    setDocumentElementText(document, "probe-cell-mantle-basal-flux", probedBasalFluxText.c_str());
    const std::string probedIsostasyText =
        std::format("{:+.0f}/{:+.0f}/{:+.0f}/{:+.0f} m", secular.probedAiryCrustalBuoyancyMeters,
                    secular.probedThermalPrattSubsidenceMeters, secular.probedDynamicTopographyMeters,
                    secular.probedTrenchFlexureMeters);
    setDocumentElementText(document, "probe-cell-isostasy", probedIsostasyText.c_str());
    const std::string probedMohoText =
        std::format("{:.1f} km · target {:+.0f} m", secular.probedMohoDepthMeters * 1.0e-3,
                    secular.probedEquilibriumElevationMeters);
    setDocumentElementText(document, "probe-cell-moho-depth", probedMohoText.c_str());
}

} // namespace derivean::application::ui
