#pragma once

#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet-surface-map/fn/AttachSecularThermalLayers.hpp"
#include "planet-surface-map/fn/PopulateTectonicPlateOverlays.hpp"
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
#include <glm/geometric.hpp>
#include <glm/vec4.hpp>
#include <memory>
#include <string>

namespace derivean::application::test {

template <typename ElementLookup, typename ClickElement>
[[nodiscard]] inline bool verifyTectonicPlateAndStressOverlays(
    ui::DiagnosticHud& diagnosticHud, Rml::Context* context, const simulation::sphere::VoronoiSphereGrid& fineGrid,
    const simulation::secularThermal::SecularThermalPlanetState& secularSample,
    const render::world::PlanetSurfaceMap& baseSecularMap, const render::world::PlanetSurfaceMap& highDetailSecularMap,
    std::size_t probedFineGridCellIndex, ElementLookup&& element, ClickElement&& clickElement) {
    auto tectonicSample = secularSample;
    auto& plateState = tectonicSample.tectonicPlates;
    plateState.activePlateCount = 2U;
    plateState.plates = {
        {.plateIdentifier = 1U, .eulerPoleAngularVelocityRadiansPerSecond = {0.0, 2.0e-16, 0.0}},
        {.plateIdentifier = 2U, .eulerPoleAngularVelocityRadiansPerSecond = {0.0, -2.0e-16, 0.0}},
    };
    for (std::size_t cellIndex = 0U; cellIndex < fineGrid.totalCellCount; ++cellIndex) {
        const bool northern = fineGrid.cellDirections[cellIndex].coordinateY >= 0.0;
        const std::uint32_t plateIdentifier = northern ? 1U : 2U;
        const auto& angularVelocity = plateState.plates[northern ? 0U : 1U].eulerPoleAngularVelocityRadiansPerSecond;
        const auto position =
            simulation::math::scaleVector(fineGrid.cellDirections[cellIndex], fineGrid.planetRadiusMeters);
        const auto velocity = simulation::math::computeCrossProduct(angularVelocity, position);
        plateState.cells[cellIndex] = {.plateIdentifier = plateIdentifier,
                                       .lithosphereStressPascals = northern ? 42.0e6 : 18.0e6,
                                       .lithosphereYieldStrengthPascals = 35.0e6,
                                       .lithosphereDamage = northern ? 0.65 : 0.15,
                                       .plateVelocityMetersPerSecond = velocity,
                                       .plateSpeedMetersPerSecond = simulation::math::computeVectorLength(velocity)};
    }
    for (std::size_t edgeIndex = 0U; edgeIndex < fineGrid.edges.size(); ++edgeIndex) {
        const auto& edge = fineGrid.edges[edgeIndex];
        const bool crossesBoundary = plateState.cells[edge.firstCellIndex].plateIdentifier !=
                                     plateState.cells[edge.secondCellIndex].plateIdentifier;
        plateState.edges[edgeIndex] = {
            .damage = crossesBoundary ? 0.85 : 0.10,
            .stressPascals = crossesBoundary ? 55.0e6 : 20.0e6,
            .yieldStrengthPascals = 35.0e6,
            .boundaryKind = crossesBoundary ? simulation::tectonicPlates::PlateBoundaryKind::Transform
                                            : simulation::tectonicPlates::PlateBoundaryKind::Interior,
        };
    }

    auto hasStrongOverlay = [](const std::vector<glm::vec4>& entries, float threshold) {
        for (const auto& entry : entries) {
            if (entry.w > threshold) {
                return true;
            }
        }
        return false;
    };

    // 1. Native L=4 tectonic plates & stress overlays, legends, categorical colors, and boundary edges.
    auto tectonicMap = baseSecularMap;
    render::world::attachSecularThermalLayers(
        tectonicSample, engine::camera::OrbitalDiagnosticOverlayMode::TectonicPlates, tectonicMap);
    const bool tectonicOverlayClicked = clickElement("overlay-tectonic-plates");
    const auto tectonicOverlaySelected = diagnosticHud.consumePendingOrbitalDiagnosticOverlayMode();
    diagnosticHud.publishPlanetMap(true, engine::camera::OrbitalDiagnosticOverlayMode::TectonicPlates, tectonicMap,
                                   probedFineGridCellIndex, true);
    context->Update();
    const bool tectonicPlatesOverlayValid =
        tectonicOverlayClicked &&
        tectonicOverlaySelected == engine::camera::OrbitalDiagnosticOverlayMode::TectonicPlates &&
        element("surface-map-scale-title")->GetInnerRML() == "Tectonic plates" &&
        element("surface-map-range")->GetInnerRML() == "2 plates" &&
        element("planet-grid-toggle-vectors")->GetInnerRML() == "Plate velocity [V]" &&
        hasStrongOverlay(tectonicMap.tangentVectorsAndStrengths, 0.2f) &&
        hasStrongOverlay(tectonicMap.edgeOverlayColorsAndWeights, 1.0f) &&
        tectonicMap.tectonicPlates.colors[0] ==
            glm::vec4{render::world::tectonicPlateColor(tectonicMap.cellPlateIdentifiers[0]), 1.0f};

    const bool stressOverlayClicked = clickElement("overlay-lithosphere-stress");
    const auto stressOverlaySelected = diagnosticHud.consumePendingOrbitalDiagnosticOverlayMode();
    render::world::refreshPlanetSurfaceMapGradientOverlays(
        engine::camera::OrbitalDiagnosticOverlayMode::LithosphereStress, tectonicMap);
    diagnosticHud.publishPlanetMap(true, engine::camera::OrbitalDiagnosticOverlayMode::LithosphereStress, tectonicMap,
                                   probedFineGridCellIndex, true);
    context->Update();
    const bool lithosphereStressOverlayValid =
        stressOverlayClicked &&
        stressOverlaySelected == engine::camera::OrbitalDiagnosticOverlayMode::LithosphereStress &&
        element("surface-map-scale-title")->GetInnerRML() == "Lithosphere stress" &&
        element("planet-grid-toggle-vectors")->GetInnerRML() == "Mantle flow [V]" &&
        hasStrongOverlay(tectonicMap.edgeOverlayColorsAndWeights, 1.0f);

    // 2. Active-plate projection onto L=5 (10,242 cells): sharp plate ownership, tangent omega x r velocities,
    // classified boundaries, and Interpolated stress legend.
    auto highDetailTectonicMap = highDetailSecularMap;
    render::world::attachSecularThermalLayers(
        tectonicSample, engine::camera::OrbitalDiagnosticOverlayMode::TectonicPlates, highDetailTectonicMap);
    bool highDetailSawBothPlates = false;
    bool highDetailSawPlateOne = false;
    bool highDetailSawPlateTwo = false;
    bool highDetailVelocitiesTangent = true;
    for (std::size_t cellIndex = 0U; cellIndex < highDetailTectonicMap.cellPlateIdentifiers.size(); ++cellIndex) {
        const std::uint32_t identifier = highDetailTectonicMap.cellPlateIdentifiers[cellIndex];
        highDetailSawPlateOne = highDetailSawPlateOne || identifier == 1U;
        highDetailSawPlateTwo = highDetailSawPlateTwo || identifier == 2U;
        const auto& velocity = highDetailTectonicMap.tectonicPlateVelocitiesMetersPerSecond[cellIndex];
        const auto& direction = highDetailTectonicMap.grid->cellDirections[cellIndex];
        const float normalDot = std::abs(velocity.x * static_cast<float>(direction.coordinateX) +
                                         velocity.y * static_cast<float>(direction.coordinateY) +
                                         velocity.z * static_cast<float>(direction.coordinateZ));
        if (normalDot > 1.0e-5f * std::max(1.0f, glm::length(velocity))) {
            highDetailVelocitiesTangent = false;
        }
    }
    highDetailSawBothPlates = highDetailSawPlateOne && highDetailSawPlateTwo;
    diagnosticHud.publishPlanetMap(true, engine::camera::OrbitalDiagnosticOverlayMode::LithosphereStress,
                                   highDetailTectonicMap, 0U, true);
    context->Update();
    const bool highDetailActivePlatesValid =
        highDetailTectonicMap.secularLayersInterpolated && highDetailSawBothPlates && highDetailVelocitiesTangent &&
        hasStrongOverlay(highDetailTectonicMap.tangentVectorsAndStrengths, 0.2f) &&
        hasStrongOverlay(highDetailTectonicMap.edgeOverlayColorsAndWeights, 1.0f) &&
        element("surface-map-here")->GetInnerRML().find("Interpolated ") == 0U;

    // 3. Isolated single-edge ruptured fault (damage = 0.80 on edge 0 only, 0.0 elsewhere) must remain visible
    // at full ruptured weight on BOTH L=4 and L=5 without perimeter-average smearing.
    auto isolatedFaultSample = secularSample;
    for (auto& edgeState : isolatedFaultSample.tectonicPlates.edges) {
        edgeState = {};
    }
    for (auto& cellState : isolatedFaultSample.tectonicPlates.cells) {
        cellState = {};
    }
    isolatedFaultSample.tectonicPlates.edges[0].damage = 0.80;
    const auto& faultEdge = fineGrid.edges[0];
    isolatedFaultSample.tectonicPlates.cells[faultEdge.firstCellIndex].lithosphereDamage = 0.80 / 6.0;
    isolatedFaultSample.tectonicPlates.cells[faultEdge.secondCellIndex].lithosphereDamage = 0.80 / 6.0;

    auto isolatedCoarseMap = baseSecularMap;
    auto isolatedFineMap = highDetailSecularMap;
    render::world::attachSecularThermalLayers(
        isolatedFaultSample, engine::camera::OrbitalDiagnosticOverlayMode::LithosphereStress, isolatedCoarseMap);
    render::world::attachSecularThermalLayers(
        isolatedFaultSample, engine::camera::OrbitalDiagnosticOverlayMode::LithosphereStress, isolatedFineMap);
    const bool isolatedFaultVisibleOnBothResolutions =
        hasStrongOverlay(isolatedCoarseMap.edgeOverlayColorsAndWeights, 1.2f) &&
        hasStrongOverlay(isolatedFineMap.edgeOverlayColorsAndWeights, 1.2f);

    // 4. Zero-cell target grid must clear secular & tectonic layers safely without UB or stale flags.
    render::world::PlanetSurfaceMap zeroCellTargetMap{};
    zeroCellTargetMap.grid = std::make_shared<simulation::sphere::VoronoiSphereGrid>();
    zeroCellTargetMap.secularLayersInterpolated = true;
    render::world::attachSecularThermalLayers(
        tectonicSample, engine::camera::OrbitalDiagnosticOverlayMode::TectonicPlates, zeroCellTargetMap);
    const bool zeroCellTargetSafe =
        zeroCellTargetMap.temperature.values.empty() && zeroCellTargetMap.tectonicPlates.values.empty() &&
        zeroCellTargetMap.activeTectonicPlateCount == 0U && !zeroCellTargetMap.secularLayersInterpolated;

    return tectonicPlatesOverlayValid && lithosphereStressOverlayValid && highDetailActivePlatesValid &&
           isolatedFaultVisibleOnBothResolutions && zeroCellTargetSafe;
}

} // namespace derivean::application::test
