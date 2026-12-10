#pragma once

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/fn/EvaluateCrustBuoyancyAndMelting.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-generation-inspector/fn/BuildSecularThermalDiagnosticsReading.hpp"
#include "planet-generation-inspector/schema/PlanetGenerationDiagnosticsReading.hpp"
#include "planet-surface-map/fn/AttachSecularThermalLayers.hpp"
#include "planet-surface-map/fn/SurfaceMapPalette.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "secular-thermal/schema/SecularThermalPlanetState.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"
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
        if (northern) {
            crustCell.oceanicBasaltMassPerSquareMeter = 3'000.0 * oceanicBasaltDensityKilogramsPerCubicMeter;
            crustCell.continentalFelsicMassPerSquareMeter = 35'000.0 * continentalFelsicDensityKilogramsPerCubicMeter;
            crustCell.lithosphereAgeSeconds = 900.0 * millionYearsSeconds;
        } else {
            crustCell.oceanicBasaltMassPerSquareMeter = 8'000.0 * oceanicBasaltDensityKilogramsPerCubicMeter;
            crustCell.continentalFelsicMassPerSquareMeter = 0.0;
            crustCell.lithosphereAgeSeconds = 80.0 * millionYearsSeconds;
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

    // Molten planet (0 km crust) must show "No solid crust", "Molten · 0.0 Myr", and dark placeholder swatches.
    auto moltenCrustMap = baseSecularMap;
    render::world::attachSecularThermalLayers(secularSample, CrustAge, moltenCrustMap);
    diagnosticHud.publishPlanetMap(true, CrustAge, moltenCrustMap, 0U, true);
    context->Update();
    const bool moltenCrustLegendValid =
        element("surface-map-range")->GetInnerRML() == "No solid crust" &&
        element("surface-map-here")->GetInnerRML() == "Molten · 0.0 Myr" &&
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
    diagnosticHud.publishPlanetMap(true, CrustThickness, highDetailCrustMap, 0U, true);
    context->Update();
    const bool highDetailCrustValid = highDetailCrustMap.secularLayersInterpolated && projectedSawSubduction &&
                                      projectedSawCollision && projectedSawRidge &&
                                      hasStrongOverlay(highDetailCrustMap.edgeOverlayColorsAndWeights, 1.8f) &&
                                      element("surface-map-here")->GetInnerRML().find("Interpolated ") == 0U;

    // 3. Zero-cell target grid clears crust layers cleanly without stale values or UB.
    render::world::PlanetSurfaceMap zeroCellMap{};
    zeroCellMap.grid = std::make_shared<simulation::sphere::VoronoiSphereGrid>();
    zeroCellMap.continentalAreaFraction = 0.42;
    zeroCellMap.cellIsContinentalCrust.push_back(1U);
    render::world::attachSecularThermalLayers(crustSample, CrustType, zeroCellMap);
    const bool zeroCellCrustSafe = zeroCellMap.crustType.values.empty() && zeroCellMap.crustThickness.values.empty() &&
                                   zeroCellMap.crustAge.values.empty() && zeroCellMap.cellIsContinentalCrust.empty() &&
                                   zeroCellMap.crustEdgeBoundaryRoles.empty() &&
                                   zeroCellMap.continentalAreaFraction == 0.0;

    // 4. Simulation tab crust summary and warning class on mass-balance breach.
    auto warningReading = baseReading;
    warningReading.secularThermal->continentalAreaFraction = 0.263;
    warningReading.secularThermal->meanOceanicCrustThicknessMeters = 10'900.0;
    warningReading.secularThermal->meanContinentalCrustThicknessMeters = 36'800.0;
    warningReading.secularThermal->maximumCrustThicknessMeters = 65'200.0;
    warningReading.secularThermal->meanOceanicLithosphereAgeYears = 285.0e6;
    warningReading.secularThermal->meanContinentalLithosphereAgeYears = 865.0e6;
    warningReading.secularThermal->meanSlabPullForcePerMeterNewtons = 5.5e12;
    warningReading.secularThermal->crustRelativeMassBalanceResidual = 2.0e-9;
    warningReading.secularThermal->crustMassBalanceWithinTolerance = false;
    diagnosticHud.publishPlanetGenerationDiagnostics(warningReading);
    context->Update();
    const bool hudSummaryAndWarningValid =
        element("secular-crust-coverage")->GetInnerRML().find("26.3%") != std::string::npos &&
        element("secular-crust-ages")->GetInnerRML().find("Pull 5.50 TN/m") != std::string::npos &&
        element("secular-crust-mass-drift")->IsClassSet("is-warning");

    diagnosticHud.publishPlanetGenerationDiagnostics(baseReading);
    context->Update();
    return crustTypeValid && crustThicknessValid && crustAgeValid && moltenCrustLegendValid && quenchedAgeSwatchValid &&
           mixedArcLegendValid && mixedArcProbeValid && highDetailCrustValid && zeroCellCrustSafe &&
           hudSummaryAndWarningValid;
}

} // namespace derivean::application::test
