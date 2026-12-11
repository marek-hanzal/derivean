#pragma once

#include "planet-generation-inspector/fn/BuildSecularThermalDiagnosticsReading.hpp"
#include "planet-generation-inspector/schema/PlanetGenerationDiagnosticsReading.hpp"
#include "planet-surface-map/fn/AttachSecularThermalLayers.hpp"
#include "planet-surface-map/fn/SelectPlanetSurfaceMapLayer.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "secular-thermal/schema/SecularThermalPlanetState.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Context.h>
#include <RmlUi/Core/Element.h>
#include <glm/vec3.hpp>
#include <limits>
#include <string>

namespace derivean::application::test {

template <typename ElementLookup>
[[nodiscard]] inline bool verifySecularDiagnosticsAndFallbackContracts(
    ui::DiagnosticHud& hud, Rml::Context* context,
    const simulation::secularThermal::SecularThermalPlanetState& secularSample,
    const render::world::PlanetSurfaceMap& populatedSecularMap, const PlanetGenerationDiagnosticsReading& baseReading,
    std::size_t probedFineGridCellIndex, ElementLookup&& element) {
    using enum engine::camera::OrbitalDiagnosticOverlayMode;
    if (secularSample.grid == nullptr || populatedSecularMap.grid == nullptr) {
        return false;
    }

    // 1. Direct buildSecularThermalDiagnosticsReading checks: valid probe, invalid directions, empty & mismatched.
    const auto& sampleDirection = secularSample.grid->cellDirections[17U];
    const glm::dvec3 validProbe{sampleDirection.coordinateX, sampleDirection.coordinateY, sampleDirection.coordinateZ};
    const auto validReading = buildSecularThermalDiagnosticsReading(secularSample, validProbe);
    const std::uint32_t expectedCellIndex = simulation::sphere::locateVoronoiCell(*secularSample.grid, sampleDirection);
    const bool validProbeMatched = validReading.secularTotalCellCount == secularSample.cells.size() &&
                                   validReading.probedSecularCellIndex == expectedCellIndex &&
                                   validReading.probedMantlePotentialTemperatureKelvin ==
                                       secularSample.cells[expectedCellIndex].mantlePotentialTemperatureKelvin &&
                                   validReading.probedGeothermalHeatFluxWattsPerSquareMeter ==
                                       secularSample.cells[expectedCellIndex].geothermalHeatFluxWattsPerSquareMeter;

    const double quietNan = std::numeric_limits<double>::quiet_NaN();
    const double positiveInfinity = std::numeric_limits<double>::infinity();
    bool invalidDirectionsRejected = true;
    for (const glm::dvec3 badDirection : {glm::dvec3{0.0, 0.0, 0.0}, glm::dvec3{quietNan, 0.0, 1.0},
                                          glm::dvec3{positiveInfinity, 0.0, 0.0}, glm::dvec3{1.0e200, 0.0, 0.0}}) {
        const auto badProbeReading = buildSecularThermalDiagnosticsReading(secularSample, badDirection);
        if (badProbeReading.secularTotalCellCount != secularSample.cells.size() ||
            badProbeReading.probedSecularCellIndex.has_value()) {
            invalidDirectionsRejected = false;
        }
    }

    simulation::secularThermal::SecularThermalPlanetState emptySecularState{};
    auto mismatchedSecularState = secularSample;
    mismatchedSecularState.cells.pop_back();
    const auto emptyReading = buildSecularThermalDiagnosticsReading(emptySecularState, validProbe);
    const auto mismatchedReading = buildSecularThermalDiagnosticsReading(mismatchedSecularState, validProbe);
    const bool invalidStatesHandled =
        emptyReading.secularTotalCellCount == 0U && !emptyReading.probedSecularCellIndex.has_value() &&
        mismatchedReading.secularTotalCellCount == 0U && !mismatchedReading.probedSecularCellIndex.has_value();

    // 2. Engaged secularThermal reading without a valid probed cell must clear ALL twelve probe-cell secular rows to
    // "--".
    auto missingProbeHudReading = baseReading;
    missingProbeHudReading.secularThermal = buildSecularThermalDiagnosticsReading(secularSample, glm::dvec3{0.0});
    hud.publishPlanetGenerationDiagnostics(missingProbeHudReading);
    context->Update();
    const bool missingProbeClearedAllRows = element("probe-cell-secular-index")->GetInnerRML() == "--" &&
                                            element("probe-cell-mantle-temperature")->GetInnerRML() == "--" &&
                                            element("probe-cell-geothermal-flux")->GetInnerRML() == "--" &&
                                            element("probe-cell-melt-lithosphere")->GetInnerRML() == "--" &&
                                            element("probe-cell-mantle-flow")->GetInnerRML() == "--" &&
                                            element("probe-cell-mantle-viscosity")->GetInnerRML() == "--" &&
                                            element("probe-cell-tectonic-plate")->GetInnerRML() == "--" &&
                                            element("probe-cell-lithosphere-stress")->GetInnerRML() == "--" &&
                                            element("probe-cell-crust-composition")->GetInnerRML() == "--" &&
                                            element("probe-cell-crust-age-density")->GetInnerRML() == "--" &&
                                            element("probe-cell-crust-thermal")->GetInnerRML() == "--" &&
                                            element("probe-cell-mantle-basal-flux")->GetInnerRML() == "--";

    // 3. Transitioning a previously populated single-authority map onto an empty/mismatched state clears ALL stale
    // arrays (surface temperature, emission, geothermal, mantle, tectonics, crust, vectors, edges) and hides
    // unavailable legends.
    auto staleTransitionMap = populatedSecularMap;
    render::world::refreshPlanetSurfaceMapGradientOverlays(GeothermalHeatFlux, staleTransitionMap);
    staleTransitionMap.secularLayersInterpolated = true;
    render::world::attachSecularThermalLayers(emptySecularState, GeothermalHeatFlux, staleTransitionMap);
    const bool emptyClearedStale =
        !staleTransitionMap.secularLayersInterpolated && staleTransitionMap.emissionColors.empty() &&
        staleTransitionMap.temperature.values.empty() && staleTransitionMap.geothermalHeatFlux.values.empty() &&
        staleTransitionMap.mantlePotentialTemperature.values.empty() &&
        staleTransitionMap.mantleConvection.values.empty() &&
        staleTransitionMap.mantleHorizontalVelocitiesMetersPerSecond.empty() &&
        staleTransitionMap.tectonicPlates.values.empty() && staleTransitionMap.lithosphereStress.values.empty() &&
        staleTransitionMap.crustType.values.empty() && staleTransitionMap.crustThickness.values.empty() &&
        staleTransitionMap.crustAge.values.empty() && staleTransitionMap.crustTemperature.values.empty() &&
        staleTransitionMap.crustRadiogenicHeat.values.empty() && staleTransitionMap.cellIsContinentalCrust.empty() &&
        staleTransitionMap.crustEdgeBoundaryRoles.empty() && staleTransitionMap.continentalAreaFraction == 0.0 &&
        staleTransitionMap.cellPlateIdentifiers.empty() && staleTransitionMap.activeTectonicPlateCount == 0U &&
        render::world::selectPlanetSurfaceMapLayer(staleTransitionMap, ThermalState) == nullptr &&
        render::world::selectPlanetSurfaceMapLayer(staleTransitionMap, GeothermalHeatFlux) == nullptr &&
        render::world::selectPlanetSurfaceMapLayer(staleTransitionMap, TectonicPlates) == nullptr &&
        render::world::selectPlanetSurfaceMapLayer(staleTransitionMap, LithosphereStress) == nullptr &&
        render::world::selectPlanetSurfaceMapLayer(staleTransitionMap, CrustType) == nullptr &&
        render::world::selectPlanetSurfaceMapLayer(staleTransitionMap, CrustThickness) == nullptr &&
        render::world::selectPlanetSurfaceMapLayer(staleTransitionMap, CrustAge) == nullptr &&
        render::world::selectPlanetSurfaceMapLayer(staleTransitionMap, CrustTemperature) == nullptr &&
        render::world::selectPlanetSurfaceMapLayer(staleTransitionMap, CrustRadiogenicHeat) == nullptr &&
        staleTransitionMap.tangentVectorsAndStrengths.empty() && staleTransitionMap.edgeOverlayColorsAndWeights.empty();

    auto mismatchedTransitionMap = populatedSecularMap;
    render::world::attachSecularThermalLayers(mismatchedSecularState, MantleConvection, mismatchedTransitionMap);
    const bool mismatchedClearedStale =
        !mismatchedTransitionMap.secularLayersInterpolated && mismatchedTransitionMap.emissionColors.empty() &&
        mismatchedTransitionMap.temperature.values.empty() &&
        mismatchedTransitionMap.geothermalHeatFlux.values.empty() &&
        mismatchedTransitionMap.mantlePotentialTemperature.values.empty() &&
        mismatchedTransitionMap.mantleConvection.values.empty() &&
        mismatchedTransitionMap.mantleHorizontalVelocitiesMetersPerSecond.empty() &&
        mismatchedTransitionMap.tectonicPlates.values.empty() &&
        mismatchedTransitionMap.lithosphereStress.values.empty() && mismatchedTransitionMap.crustType.values.empty() &&
        mismatchedTransitionMap.crustThickness.values.empty() && mismatchedTransitionMap.crustAge.values.empty() &&
        mismatchedTransitionMap.crustTemperature.values.empty() &&
        mismatchedTransitionMap.crustRadiogenicHeat.values.empty() &&
        mismatchedTransitionMap.cellIsContinentalCrust.empty() &&
        mismatchedTransitionMap.crustEdgeBoundaryRoles.empty() &&
        mismatchedTransitionMap.continentalAreaFraction == 0.0 &&
        mismatchedTransitionMap.cellPlateIdentifiers.empty() &&
        mismatchedTransitionMap.activeTectonicPlateCount == 0U &&
        render::world::selectPlanetSurfaceMapLayer(mismatchedTransitionMap, MantleConvection) == nullptr &&
        render::world::selectPlanetSurfaceMapLayer(mismatchedTransitionMap, TectonicPlates) == nullptr &&
        render::world::selectPlanetSurfaceMapLayer(mismatchedTransitionMap, CrustType) == nullptr &&
        render::world::selectPlanetSurfaceMapLayer(mismatchedTransitionMap, CrustTemperature) == nullptr &&
        render::world::selectPlanetSurfaceMapLayer(mismatchedTransitionMap, CrustRadiogenicHeat) == nullptr &&
        mismatchedTransitionMap.tangentVectorsAndStrengths.empty() &&
        mismatchedTransitionMap.edgeOverlayColorsAndWeights.empty();

    // Null target grid pointer on a previously populated map must ALSO clear ALL stale layers & interpolation flags.
    auto nullGridTransitionMap = populatedSecularMap;
    nullGridTransitionMap.secularLayersInterpolated = true;
    nullGridTransitionMap.grid.reset();
    render::world::attachSecularThermalLayers(secularSample, CrustTemperature, nullGridTransitionMap);
    const bool nullGridClearedStale =
        !nullGridTransitionMap.secularLayersInterpolated && nullGridTransitionMap.temperature.values.empty() &&
        nullGridTransitionMap.crustTemperature.values.empty() &&
        nullGridTransitionMap.crustRadiogenicHeat.values.empty() &&
        render::world::selectPlanetSurfaceMapLayer(nullGridTransitionMap, CrustTemperature) == nullptr &&
        render::world::selectPlanetSurfaceMapLayer(nullGridTransitionMap, CrustRadiogenicHeat) == nullptr &&
        nullGridTransitionMap.tangentVectorsAndStrengths.empty() &&
        nullGridTransitionMap.edgeOverlayColorsAndWeights.empty();

    hud.publishPlanetMap(true, GeothermalHeatFlux, staleTransitionMap, probedFineGridCellIndex, true);
    context->Update();
    const bool emptyGeothermalHidesLegendAndFallsBack =
        !element("surface-map-scale")->IsVisible(true) &&
        element("planet-grid-toggle-vectors")->GetInnerRML() == "Surface thermal gradient [V]";

    // 4. Remaining vector-toggle bijection branches: MantlePotentialTemperature, TectonicPlates, and LithosphereStress.
    hud.publishPlanetMap(true, MantlePotentialTemperature, populatedSecularMap, probedFineGridCellIndex, true);
    context->Update();
    const bool mantleTemperatureWithFlowLabel =
        element("planet-grid-toggle-vectors")->GetInnerRML() == "Mantle flow [V]";
    auto noVelocityMantleMap = populatedSecularMap;
    noVelocityMantleMap.mantleHorizontalVelocitiesMetersPerSecond.clear();
    hud.publishPlanetMap(true, MantlePotentialTemperature, noVelocityMantleMap, probedFineGridCellIndex, true);
    context->Update();
    const bool mantleTemperatureGradientFallbackLabel =
        element("planet-grid-toggle-vectors")->GetInnerRML() == "Mantle thermal gradient [V]";
    hud.publishPlanetMap(true, TectonicPlates, populatedSecularMap, probedFineGridCellIndex, true);
    context->Update();
    const bool tectonicPlateVelocityLabel =
        element("planet-grid-toggle-vectors")->GetInnerRML() == "Plate velocity [V]";
    hud.publishPlanetMap(true, LithosphereStress, populatedSecularMap, probedFineGridCellIndex, true);
    context->Update();
    const bool lithosphereStressFlowLabel = element("planet-grid-toggle-vectors")->GetInnerRML() == "Mantle flow [V]";

    // 5. Thermal regime threshold labels: solid (0%), trace mush (<1% at 0.0049), locked mush (28%), and magma ocean.
    auto regimeReading = baseReading;
    regimeReading.secularThermal->isMagmaOceanLockedUp = true;
    regimeReading.secularThermal->meanMantleMeltFraction = 0.0;
    hud.publishPlanetGenerationDiagnostics(regimeReading);
    context->Update();
    const bool solidLabel = element("secular-thermal-regime")->GetInnerRML() == "Solid mantle (lockup 0.91 Myr)";

    regimeReading.secularThermal->meanMantleMeltFraction = 0.0049;
    hud.publishPlanetGenerationDiagnostics(regimeReading);
    context->Update();
    const bool traceMushLabel =
        element("secular-thermal-regime")->GetInnerRML() == "Locked mush (trace melt · lockup 0.91 Myr)";

    regimeReading.secularThermal->meanMantleMeltFraction = 0.005;
    hud.publishPlanetGenerationDiagnostics(regimeReading);
    context->Update();
    const bool exactHalfPercentLabel =
        element("secular-thermal-regime")->GetInnerRML() == "Locked mush (1% melt · lockup 0.91 Myr)";

    regimeReading.secularThermal->meanMantleMeltFraction = 0.28;
    hud.publishPlanetGenerationDiagnostics(regimeReading);
    context->Update();
    const bool lockedMushLabel =
        element("secular-thermal-regime")->GetInnerRML() == "Locked mush (28% melt · lockup 0.91 Myr)";

    regimeReading.secularThermal->isMagmaOceanLockedUp = false;
    regimeReading.secularThermal->meanMantleMeltFraction = 0.85;
    hud.publishPlanetGenerationDiagnostics(regimeReading);
    context->Update();
    const bool magmaOceanLabel = element("secular-thermal-regime")->GetInnerRML() == "Magma ocean (85% melt)";

    hud.publishPlanetGenerationDiagnostics(baseReading);
    context->Update();
    return validProbeMatched && invalidDirectionsRejected && invalidStatesHandled && missingProbeClearedAllRows &&
           emptyClearedStale && mismatchedClearedStale && nullGridClearedStale &&
           emptyGeothermalHidesLegendAndFallsBack && mantleTemperatureWithFlowLabel &&
           mantleTemperatureGradientFallbackLabel && tectonicPlateVelocityLabel && lithosphereStressFlowLabel &&
           solidLabel && traceMushLabel && exactHalfPercentLabel && lockedMushLabel && magmaOceanLabel;
}

} // namespace derivean::application::test
