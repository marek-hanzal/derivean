#pragma once

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/fn/EvaluateCrustBuoyancyAndMelting.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-generation-inspector/fn/BuildSecularThermalDiagnosticsReading.hpp"
#include "planet-generation-inspector/schema/PlanetGenerationDiagnosticsReading.hpp"
#include "planet-surface-map/fn/AttachSecularThermalLayers.hpp"
#include "planet-surface-map/fn/ColorCrustSurfaceMapLayers.hpp"
#include "planet-surface-map/fn/SurfaceMapPalette.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "secular-thermal/schema/SecularThermalPlanetState.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Context.h>
#include <RmlUi/Core/Element.h>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/vec4.hpp>
#include <memory>
#include <string>
#include <vector>

namespace derivean::application::test {

template <typename ElementLookup, typename ClickElement>
[[nodiscard]] inline bool verifyCrustMapLayersAndHudDiagnostics(
    ui::DiagnosticHud& diagnosticHud, Rml::Context* context, const simulation::sphere::VoronoiSphereGrid& fineGrid,
    const simulation::secularThermal::SecularThermalPlanetState& secularSample,
    const render::world::PlanetSurfaceMap& baseSecularMap, const render::world::PlanetSurfaceMap& highDetailSecularMap,
    const PlanetGenerationDiagnosticsReading& baseReading, std::size_t probedFineGridCellIndex, ElementLookup&& element,
    ClickElement&& clickElement) {
    using enum engine::camera::OrbitalDiagnosticOverlayMode;
    using namespace simulation::crustEvolution;
    constexpr double millionYearsSeconds = 1.0e6 * simulation::chronology::secondsPerJulianYear;

    auto crustSample = secularSample;
    crustSample.tectonicPlates.activePlateCount = 2U;
    crustSample.tectonicPlates.plates = {
        {.plateIdentifier = 1U, .eulerPoleAngularVelocityRadiansPerSecond = {0.0, 2.0e-16, 0.0}},
        {.plateIdentifier = 2U, .eulerPoleAngularVelocityRadiansPerSecond = {0.0, -2.0e-16, 0.0}},
    };
    for (std::size_t cellIndex = 0U; cellIndex < fineGrid.totalCellCount; ++cellIndex) {
        const bool northern = fineGrid.cellDirections[cellIndex].coordinateY >= 0.0;
        const auto& angularVelocity =
            crustSample.tectonicPlates.plates[northern ? 0U : 1U].eulerPoleAngularVelocityRadiansPerSecond;
        const auto position =
            simulation::math::scaleVector(fineGrid.cellDirections[cellIndex], fineGrid.planetRadiusMeters);
        const auto velocity = simulation::math::computeCrossProduct(angularVelocity, position);
        crustSample.tectonicPlates.cells[cellIndex] = {
            .plateIdentifier = northern ? 1U : 2U,
            .plateVelocityMetersPerSecond = velocity,
            .plateSpeedMetersPerSecond = simulation::math::computeVectorLength(velocity),
        };
        auto& crustCell = crustSample.crust.cells[cellIndex];
        auto& secularCell = crustSample.cells[cellIndex];
        if (northern) {
            crustCell.oceanicBasaltMassPerSquareMeter = 3'000.0 * oceanicBasaltDensityKilogramsPerCubicMeter;
            crustCell.continentalFelsicMassPerSquareMeter = 35'000.0 * continentalFelsicDensityKilogramsPerCubicMeter;
            crustCell.lithosphereAgeSeconds = 900.0 * millionYearsSeconds;
            crustCell.crustMeanTemperatureKelvin = 620.0;
            crustCell.crustRadiogenicHeatFluxWattsPerSquareMeter = 42.0e-3;
            crustCell.slabCoolingHeatFluxWattsPerSquareMeter = 0.0;
            secularCell.mantleToCrustHeatFluxWattsPerSquareMeter = 35.0e-3;
        } else {
            crustCell.oceanicBasaltMassPerSquareMeter = 8'000.0 * oceanicBasaltDensityKilogramsPerCubicMeter;
            crustCell.continentalFelsicMassPerSquareMeter = 0.0;
            crustCell.lithosphereAgeSeconds = 80.0 * millionYearsSeconds;
            crustCell.crustMeanTemperatureKelvin = 340.0;
            crustCell.crustRadiogenicHeatFluxWattsPerSquareMeter = 1.2e-3;
            crustCell.slabCoolingHeatFluxWattsPerSquareMeter = -28.5e-3;
            secularCell.mantleToCrustHeatFluxWattsPerSquareMeter = 78.0e-3;
        }
        refreshDerivedCrustCellProperties(crustCell);
    }
    crustSample.crust.continentalAreaFraction = 0.50;
    for (std::size_t edgeIndex = 0U; edgeIndex < fineGrid.edges.size(); ++edgeIndex) {
        const auto& edge = fineGrid.edges[edgeIndex];
        const bool crossesEquator = (fineGrid.cellDirections[edge.firstCellIndex].coordinateY >= 0.0) !=
                                    (fineGrid.cellDirections[edge.secondCellIndex].coordinateY >= 0.0);
        if (!crossesEquator) {
            crustSample.crust.edges[edgeIndex].boundaryRole = CrustBoundaryRole::Interior;
        } else if (edgeIndex % 3U == 0U) {
            crustSample.crust.edges[edgeIndex].boundaryRole = CrustBoundaryRole::DivergentRidge;
        } else if (edgeIndex % 3U == 1U) {
            crustSample.crust.edges[edgeIndex].boundaryRole = CrustBoundaryRole::OceanicSubduction;
        } else {
            crustSample.crust.edges[edgeIndex].boundaryRole = CrustBoundaryRole::ContinentalCollision;
        }
    }

    auto hasStrongOverlay = [](const std::vector<glm::vec4>& entries, float threshold) {
        for (const auto& entry : entries) {
            if (entry.w > threshold) {
                return true;
            }
        }
        return false;
    };

    // 1. Native L=4 Crust type, Crust thickness, and Crust age layers, button clicks, legends, and boundary roles.
    auto nativeCrustMap = baseSecularMap;
    render::world::attachSecularThermalLayers(crustSample, CrustType, nativeCrustMap);
    const bool typeClicked = clickElement("overlay-crust-type");
    const auto typeSelected = diagnosticHud.consumePendingOrbitalDiagnosticOverlayMode();
    diagnosticHud.publishPlanetMap(true, CrustType, nativeCrustMap, probedFineGridCellIndex, true);
    context->Update();
    const bool crustTypeValid = typeClicked && typeSelected == CrustType &&
                                element("surface-map-scale-title")->GetInnerRML() == "Crust type" &&
                                element("surface-map-minimum")->GetInnerRML() == "0% oceanic" &&
                                element("surface-map-maximum")->GetInnerRML() == "100% continental" &&
                                element("surface-map-range")->GetInnerRML() == "Continental 50.0%" &&
                                element("planet-grid-toggle-vectors")->GetInnerRML() == "Plate velocity [V]" &&
                                hasStrongOverlay(nativeCrustMap.tangentVectorsAndStrengths, 0.2f) &&
                                hasStrongOverlay(nativeCrustMap.edgeOverlayColorsAndWeights, 1.8f);

    const bool thicknessClicked = clickElement("overlay-crust-thickness");
    const auto thicknessSelected = diagnosticHud.consumePendingOrbitalDiagnosticOverlayMode();
    render::world::refreshPlanetSurfaceMapGradientOverlays(CrustThickness, nativeCrustMap);
    diagnosticHud.publishPlanetMap(true, CrustThickness, nativeCrustMap, probedFineGridCellIndex, true);
    context->Update();
    const bool crustThicknessValid = thicknessClicked && thicknessSelected == CrustThickness &&
                                     element("surface-map-scale-title")->GetInnerRML() == "Crust thickness" &&
                                     element("surface-map-minimum")->GetInnerRML() == "8.0 km" &&
                                     element("surface-map-maximum")->GetInnerRML() == "38.0 km" &&
                                     element("planet-grid-toggle-vectors")->GetInnerRML() == "Plate velocity [V]" &&
                                     hasStrongOverlay(nativeCrustMap.edgeOverlayColorsAndWeights, 1.8f);

    const bool ageClicked = clickElement("overlay-crust-age");
    const auto ageSelected = diagnosticHud.consumePendingOrbitalDiagnosticOverlayMode();
    render::world::refreshPlanetSurfaceMapGradientOverlays(CrustAge, nativeCrustMap);
    diagnosticHud.publishPlanetMap(true, CrustAge, nativeCrustMap, probedFineGridCellIndex, true);
    context->Update();
    Rml::Element* rampElement = element("surface-map-ramp");
    const glm::vec3 expectedFirstAgeColor = render::world::crustAgeRampColor(0.0) * 255.0f;
    const Rml::Colourb expectedAgeSwatchZero(static_cast<unsigned char>(std::lround(expectedFirstAgeColor.r)),
                                             static_cast<unsigned char>(std::lround(expectedFirstAgeColor.g)),
                                             static_cast<unsigned char>(std::lround(expectedFirstAgeColor.b)), 255);
    const bool crustAgeValid =
        ageClicked && ageSelected == CrustAge &&
        element("surface-map-scale-title")->GetInnerRML() == "Crust age (log)" &&
        element("surface-map-minimum")->GetInnerRML() == "0.0 Myr" &&
        element("surface-map-maximum")->GetInnerRML() == "900.0 Myr" &&
        element("surface-map-range")->GetInnerRML() == "Observed 80.0–900.0 Myr" &&
        rampElement->GetChild(0)->GetProperty<Rml::Colourb>("background-color") == expectedAgeSwatchZero &&
        element("planet-grid-toggle-vectors")->GetInnerRML() == "Plate velocity [V]" &&
        hasStrongOverlay(nativeCrustMap.edgeOverlayColorsAndWeights, 1.8f);

    const bool temperatureClicked = clickElement("overlay-crust-temperature");
    const auto temperatureSelected = diagnosticHud.consumePendingOrbitalDiagnosticOverlayMode();
    render::world::refreshPlanetSurfaceMapGradientOverlays(CrustTemperature, nativeCrustMap);
    diagnosticHud.publishPlanetMap(true, CrustTemperature, nativeCrustMap, probedFineGridCellIndex, true);
    context->Update();
    const bool crustTemperatureValid = temperatureClicked && temperatureSelected == CrustTemperature &&
                                       element("surface-map-scale-title")->GetInnerRML() == "Crust mean temperature" &&
                                       element("surface-map-minimum")->GetInnerRML() == "340.0 K" &&
                                       element("surface-map-maximum")->GetInnerRML() == "620.0 K" &&
                                       element("surface-map-range")->GetInnerRML() == "Δ 280.0 K" &&
                                       element("planet-grid-toggle-vectors")->GetInnerRML() == "Plate velocity [V]" &&
                                       hasStrongOverlay(nativeCrustMap.edgeOverlayColorsAndWeights, 1.8f);

    const bool radiogenicClicked = clickElement("overlay-crust-radiogenic-heat");
    const auto radiogenicSelected = diagnosticHud.consumePendingOrbitalDiagnosticOverlayMode();
    render::world::refreshPlanetSurfaceMapGradientOverlays(CrustRadiogenicHeat, nativeCrustMap);
    diagnosticHud.publishPlanetMap(true, CrustRadiogenicHeat, nativeCrustMap, probedFineGridCellIndex, true);
    context->Update();
    const bool crustRadiogenicValid = radiogenicClicked && radiogenicSelected == CrustRadiogenicHeat &&
                                      element("surface-map-scale-title")->GetInnerRML() == "Crust radiogenic heat" &&
                                      element("surface-map-minimum")->GetInnerRML() == "0.0 mW/m²" &&
                                      element("surface-map-maximum")->GetInnerRML() == "42.0 mW/m²" &&
                                      element("surface-map-range")->GetInnerRML() == "Observed 1.2–42.0 mW/m²" &&
                                      element("planet-grid-toggle-vectors")->GetInnerRML() == "Plate velocity [V]" &&
                                      hasStrongOverlay(nativeCrustMap.edgeOverlayColorsAndWeights, 1.8f);

    // Molten planet (0 km crust) must show "No solid crust", molten local text, and dark placeholder swatches across
    // CrustAge, CrustTemperature, and CrustRadiogenicHeat.
    auto moltenCrustMap = baseSecularMap;
    render::world::attachSecularThermalLayers(secularSample, CrustAge, moltenCrustMap);
    diagnosticHud.publishPlanetMap(true, CrustAge, moltenCrustMap, 0U, true);
    context->Update();
    bool moltenCrustLegendValid =
        element("surface-map-range")->GetInnerRML() == "No solid crust" &&
        element("surface-map-here")->GetInnerRML() == "Molten · 0.0 Myr" &&
        rampElement->GetChild(0)->GetProperty<Rml::Colourb>("background-color") == Rml::Colourb(46, 41, 51, 255);
    diagnosticHud.publishPlanetMap(true, CrustTemperature, moltenCrustMap, 0U, true);
    context->Update();
    moltenCrustLegendValid =
        moltenCrustLegendValid && element("surface-map-range")->GetInnerRML() == "No solid crust" &&
        element("surface-map-here")->GetInnerRML() == "Molten · 0 K" &&
        rampElement->GetChild(0)->GetProperty<Rml::Colourb>("background-color") == Rml::Colourb(46, 41, 51, 255);
    diagnosticHud.publishPlanetMap(true, CrustRadiogenicHeat, moltenCrustMap, 0U, true);
    context->Update();
    moltenCrustLegendValid =
        moltenCrustLegendValid && element("surface-map-range")->GetInnerRML() == "No solid crust" &&
        element("surface-map-here")->GetInnerRML() == "Molten · 0.0 mW/m²" &&
        rampElement->GetChild(0)->GetProperty<Rml::Colourb>("background-color") == Rml::Colourb(46, 41, 51, 255);

    // Freshly quenched 0.0 Myr solid crust must use crimson crustAgeRampColor(0.0) legend swatches, AND a mixed
    // column (7 km felsic + 5 km basalt = 12 km total, 56% felsic < 10 km felsic threshold) must classify as
    // "Arc / shelf" (not "Continental") consistently across both the CrustType legend and the Cell Probe.
    auto quenchedMixedSample = secularSample;
    for (std::size_t cellIndex = 0U; cellIndex < fineGrid.totalCellCount; ++cellIndex) {
        auto& crustCell = quenchedMixedSample.crust.cells[cellIndex];
        crustCell.continentalFelsicMassPerSquareMeter = 7'000.0 * continentalFelsicDensityKilogramsPerCubicMeter;
        crustCell.oceanicBasaltMassPerSquareMeter = 5'000.0 * oceanicBasaltDensityKilogramsPerCubicMeter;
        crustCell.lithosphereAgeSeconds = 0.0;
        crustCell.plateThermalAgeSeconds = 0.0;
        refreshDerivedCrustCellProperties(crustCell);
    }
    auto quenchedMixedMap = baseSecularMap;
    render::world::attachSecularThermalLayers(quenchedMixedSample, CrustAge, quenchedMixedMap);
    diagnosticHud.publishPlanetMap(true, CrustAge, quenchedMixedMap, probedFineGridCellIndex, true);
    context->Update();
    const bool quenchedAgeSwatchValid =
        rampElement->GetChild(0)->GetProperty<Rml::Colourb>("background-color") == expectedAgeSwatchZero &&
        rampElement->GetChild(rampElement->GetNumChildren() - 1)->GetProperty<Rml::Colourb>("background-color") ==
            expectedAgeSwatchZero;
    diagnosticHud.publishPlanetMap(true, CrustType, quenchedMixedMap, probedFineGridCellIndex, true);
    context->Update();
    const bool mixedArcLegendValid =
        element("surface-map-here")->GetInnerRML().find("Arc / shelf") != std::string::npos &&
        element("surface-map-here")->GetInnerRML().find("Continental") == std::string::npos;
    auto mixedProbeReading = baseReading;
    const auto& probeDirection = fineGrid.cellDirections[probedFineGridCellIndex];
    mixedProbeReading.secularThermal = buildSecularThermalDiagnosticsReading(
        quenchedMixedSample,
        glm::dvec3{probeDirection.coordinateX, probeDirection.coordinateY, probeDirection.coordinateZ});
    diagnosticHud.publishPlanetGenerationDiagnostics(mixedProbeReading);
    context->Update();
    const bool mixedArcProbeValid =
        element("probe-cell-crust-composition")->GetInnerRML().find("Arc / shelf") != std::string::npos &&
        element("probe-cell-crust-composition")->GetInnerRML().find("Continental") == std::string::npos;

    // 2. High-detail L=5 projection: barycentric cell fields, sharp seam CrustBoundaryRole projection, Interpolated
    // legend.
    auto highDetailCrustMap = highDetailSecularMap;
    render::world::attachSecularThermalLayers(crustSample, CrustType, highDetailCrustMap);
    bool projectedSawSubduction = false;
    bool projectedSawCollision = false;
    bool projectedSawRidge = false;
    for (const auto role : highDetailCrustMap.crustEdgeBoundaryRoles) {
        projectedSawSubduction = projectedSawSubduction || role == CrustBoundaryRole::OceanicSubduction;
        projectedSawCollision = projectedSawCollision || role == CrustBoundaryRole::ContinentalCollision;
        projectedSawRidge = projectedSawRidge || role == CrustBoundaryRole::DivergentRidge;
    }
    diagnosticHud.publishPlanetMap(true, CrustTemperature, highDetailCrustMap, 0U, true);
    context->Update();
    const bool highDetailCrustValid = highDetailCrustMap.secularLayersInterpolated && projectedSawSubduction &&
                                      projectedSawCollision && projectedSawRidge &&
                                      highDetailCrustMap.crustTemperature.maximum >= 619.0 &&
                                      highDetailCrustMap.crustRadiogenicHeat.maximum >= 41.9 &&
                                      hasStrongOverlay(highDetailCrustMap.edgeOverlayColorsAndWeights, 1.8f) &&
                                      element("surface-map-here")->GetInnerRML().find("Interpolated ") == 0U;

    // 3. Zero-cell target grid clears crust layers cleanly without stale values or UB.
    render::world::PlanetSurfaceMap zeroCellMap{};
    zeroCellMap.grid = std::make_shared<simulation::sphere::VoronoiSphereGrid>();
    zeroCellMap.continentalAreaFraction = 0.42;
    zeroCellMap.cellIsContinentalCrust.push_back(1U);
    render::world::attachSecularThermalLayers(crustSample, CrustType, zeroCellMap);
    const bool zeroCellCrustSafe =
        zeroCellMap.crustType.values.empty() && zeroCellMap.crustThickness.values.empty() &&
        zeroCellMap.crustAge.values.empty() && zeroCellMap.crustTemperature.values.empty() &&
        zeroCellMap.crustRadiogenicHeat.values.empty() && zeroCellMap.cellIsContinentalCrust.empty() &&
        zeroCellMap.crustEdgeBoundaryRoles.empty() && zeroCellMap.continentalAreaFraction == 0.0;

    // 3b. Mixed 0.99 m / 1.00 m / 1.01 m visibility boundary: sub-1 m molten cells receive placeholder color and
    // stay excluded from solid age/temperature/radiogenic range while >= 1 m cells are colored and included.
    auto thresholdSample = crustSample;
    for (auto& cell : thresholdSample.crust.cells) {
        cell = {};
    }
    thresholdSample.crust.cells[0U].crustThicknessMeters = 0.99;
    thresholdSample.crust.cells[0U].lithosphereAgeSeconds = 5.0e6 * simulation::chronology::secondsPerJulianYear;
    thresholdSample.crust.cells[0U].crustMeanTemperatureKelvin = 1200.0;
    thresholdSample.crust.cells[1U].crustThicknessMeters = 1.00;
    thresholdSample.crust.cells[1U].lithosphereAgeSeconds = 20.0e6 * simulation::chronology::secondsPerJulianYear;
    thresholdSample.crust.cells[1U].crustMeanTemperatureKelvin = 600.0;
    thresholdSample.crust.cells[2U].crustThicknessMeters = 1.01;
    thresholdSample.crust.cells[2U].lithosphereAgeSeconds = 40.0e6 * simulation::chronology::secondsPerJulianYear;
    thresholdSample.crust.cells[2U].crustMeanTemperatureKelvin = 500.0;
    auto thresholdMap = baseSecularMap;
    render::world::attachSecularThermalLayers(thresholdSample, CrustTemperature, thresholdMap);
    const glm::vec4 placeholder{render::world::moltenCrustPlaceholderColor, 1.0f};
    const bool visibilityBoundaryValid = thresholdMap.crustTemperature.colors[0U] == placeholder &&
                                         thresholdMap.crustTemperature.colors[1U] != placeholder &&
                                         thresholdMap.crustTemperature.colors[2U] != placeholder &&
                                         std::abs(thresholdMap.crustAge.minimum - 20.0) < 1.0e-6 &&
                                         std::abs(thresholdMap.crustAge.maximum - 40.0) < 1.0e-6 &&
                                         std::abs(thresholdMap.crustTemperature.minimum - 500.0) < 1.0e-6 &&
                                         std::abs(thresholdMap.crustTemperature.maximum - 600.0) < 1.0e-6;

    // 4. Simulation tab crust thermal/radiogenic summary, Cell Probe thermal/slab rows, and warning class.
    auto warningReading = baseReading;
    warningReading.secularThermal->continentalAreaFraction = 0.263;
    warningReading.secularThermal->meanOceanicCrustThicknessMeters = 10'900.0;
    warningReading.secularThermal->meanContinentalCrustThicknessMeters = 36'800.0;
    warningReading.secularThermal->maximumCrustThicknessMeters = 65'200.0;
    warningReading.secularThermal->meanCrustTemperatureKelvin = 481.5;
    warningReading.secularThermal->meanMantleToCrustHeatFluxWattsPerSquareMeter = 56.2e-3;
    warningReading.secularThermal->radiogenicPowerWatts = 21.2e12;
    warningReading.secularThermal->mantleRadiogenicPowerWatts = 15.2e12;
    warningReading.secularThermal->crustRadiogenicPowerWatts = 6.0e12;
    warningReading.secularThermal->meanOceanicLithosphereAgeYears = 285.0e6;
    warningReading.secularThermal->meanContinentalLithosphereAgeYears = 865.0e6;
    warningReading.secularThermal->meanSlabPullForcePerMeterNewtons = 5.5e12;
    warningReading.secularThermal->crustRelativeMassBalanceResidual = 2.0e-9;
    warningReading.secularThermal->crustMassBalanceWithinTolerance = false;
    warningReading.secularThermal->probedCrustThicknessMeters = 8'000.0;
    warningReading.secularThermal->probedCrustMeanTemperatureKelvin = 340.0;
    warningReading.secularThermal->probedCrustRadiogenicHeatFluxWattsPerSquareMeter = 1.2e-3;
    warningReading.secularThermal->probedMantleToCrustHeatFluxWattsPerSquareMeter = 78.0e-3;
    warningReading.secularThermal->probedSlabCoolingHeatFluxWattsPerSquareMeter = -28.5e-3;
    diagnosticHud.publishPlanetGenerationDiagnostics(warningReading);
    context->Update();
    const bool hudSummaryAndWarningValid =
        element("secular-crust-coverage")->GetInnerRML().find("26.3%") != std::string::npos &&
        element("secular-crust-ages")->GetInnerRML().find("Pull 5.50 TN/m") != std::string::npos &&
        element("secular-crust-temperature")->GetInnerRML().find("481.5 K") != std::string::npos &&
        element("secular-radiogenic-power")->GetInnerRML().find("M 15.2") != std::string::npos &&
        element("secular-radiogenic-power")->GetInnerRML().find("C 6.0") != std::string::npos &&
        element("probe-cell-crust-thermal")->GetInnerRML() == "340.0 K · 1.2 mW/m²" &&
        element("probe-cell-mantle-basal-flux")->GetInnerRML().find("slab -28.50 mW/m²") != std::string::npos &&
        element("secular-crust-mass-drift")->IsClassSet("is-warning");

    diagnosticHud.publishPlanetGenerationDiagnostics(baseReading);
    context->Update();
    return crustTypeValid && crustThicknessValid && crustAgeValid && crustTemperatureValid && crustRadiogenicValid &&
           moltenCrustLegendValid && quenchedAgeSwatchValid && mixedArcLegendValid && mixedArcProbeValid &&
           highDetailCrustValid && zeroCellCrustSafe && visibilityBoundaryValid && hudSummaryAndWarningValid;
}

} // namespace derivean::application::test
