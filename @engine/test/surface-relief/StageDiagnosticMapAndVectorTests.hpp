// Cohesive Stage 0-6 diagnostic map layers & tangent vector overlay test suite (~440 lines): checks bijective Layer
// mappings, all 18 scalar layers (including MantleFlow), zero fabrication, orthogonality, ridge-push sign, and 1T==4T.
#pragma once

#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"
#include "camera/schema/VectorOverlayMode.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "planet-view/schema/Layer.hpp"
#include "planet-view/schema/View.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "surface-relief/fn/BuildDiagnosticSurfaceMapLayers.hpp"
#include "surface-relief/fn/BuildDiagnosticVectorOverlays.hpp"
#include "surface-relief/fn/ReadSurfaceColumnProperties.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <set>
#include <string_view>
#include <utility>
#include <vector>

namespace derivean::engine::test {

[[nodiscard]] inline bool verifyDiagnosticLayerFiniteAndBounds(const surfaceExplorer::DiagnosticSurfaceLayerData& layer,
                                                               std::size_t expectedCellCount,
                                                               std::string_view expectedLabel,
                                                               std::string_view expectedUnit) noexcept {
    if (layer.label != expectedLabel || layer.unit != expectedUnit ||
        layer.colorsAndScalars.size() != expectedCellCount || !std::isfinite(layer.minimumValue) ||
        !std::isfinite(layer.maximumValue) || layer.maximumValue < layer.minimumValue) {
        return false;
    }
    for (const glm::vec3& swatch : layer.legendSwatchColors) {
        if (!std::isfinite(swatch.r) || !std::isfinite(swatch.g) || !std::isfinite(swatch.b)) {
            return false;
        }
    }
    for (const glm::vec4& entry : layer.colorsAndScalars) {
        if (!std::isfinite(entry.x) || !std::isfinite(entry.y) || !std::isfinite(entry.z) || !std::isfinite(entry.w)) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] inline bool verifyVectorFieldGeometryAndBounds(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                             const std::vector<glm::vec4>& vectors,
                                                             double& maximumNormalDotOut,
                                                             std::size_t& activeCountOut) noexcept {
    maximumNormalDotOut = 0.0;
    activeCountOut = 0U;
    if (vectors.size() != grid.totalCellCount) {
        return false;
    }
    for (std::size_t cellIndex = 0U; cellIndex < vectors.size(); ++cellIndex) {
        const glm::vec4 arrow = vectors[cellIndex];
        if (!std::isfinite(arrow.x) || !std::isfinite(arrow.y) || !std::isfinite(arrow.z) || !std::isfinite(arrow.w)) {
            return false;
        }
        if (arrow.w < 0.0f || arrow.w > 1.0f) {
            return false;
        }
        if (arrow.w == 0.0f) {
            if (arrow.x != 0.0f || arrow.y != 0.0f || arrow.z != 0.0f) {
                return false;
            }
            continue;
        }
        ++activeCountOut;
        const glm::vec3 tangent{arrow.x, arrow.y, arrow.z};
        const float tangentLength = glm::length(tangent);
        if (std::abs(tangentLength - 1.0f) > 1.0e-4f) {
            return false;
        }
        const auto& normalRaw = grid.cellDirections[cellIndex];
        const glm::dvec3 normalUnit =
            glm::normalize(glm::dvec3{normalRaw.coordinateX, normalRaw.coordinateY, normalRaw.coordinateZ});
        const double normalDot = std::abs(glm::dot(
            glm::dvec3{static_cast<double>(arrow.x), static_cast<double>(arrow.y), static_cast<double>(arrow.z)},
            normalUnit));
        maximumNormalDotOut = std::max(maximumNormalDotOut, normalDot);
        if (normalDot >= 1.0e-5) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] inline bool checkStageDiagnosticLayersAndVectorOverlays(const planetRun::Snapshot& evolvedSnapshot) {
    using camera::OrbitalDiagnosticOverlayMode;
    using camera::VectorOverlayMode;
    using planetView::Layer;

    // 1. Default View state & exhaustive bijective Layer <-> OrbitalDiagnosticOverlayMode mapping.
    const planetView::View defaultView{};
    if (defaultView.layer != Layer::natural || defaultView.vectorOverlay != VectorOverlayMode::None) {
        std::fprintf(stderr, "[stage-diagnostics] Default View layer or vectorOverlay changed unexpectedly.\n");
        return false;
    }
    constexpr std::array<std::pair<Layer, OrbitalDiagnosticOverlayMode>, 18U> expectedMappings{{
        {Layer::natural, OrbitalDiagnosticOverlayMode::NaturalSurface},
        {Layer::temperature, OrbitalDiagnosticOverlayMode::Temperature},
        {Layer::iron, OrbitalDiagnosticOverlayMode::IronFraction},
        {Layer::pressure, OrbitalDiagnosticOverlayMode::Pressure},
        {Layer::density, OrbitalDiagnosticOverlayMode::Density},
        {Layer::liquid, OrbitalDiagnosticOverlayMode::LiquidFraction},
        {Layer::gravity, OrbitalDiagnosticOverlayMode::Gravity},
        {Layer::elevation, OrbitalDiagnosticOverlayMode::Elevation},
        {Layer::crustalMotion, OrbitalDiagnosticOverlayMode::CrustalMotion},
        {Layer::crustalStrain, OrbitalDiagnosticOverlayMode::CrustalStrain},
        {Layer::heatFlux, OrbitalDiagnosticOverlayMode::HeatFlux},
        {Layer::lowerCrustBasalt, OrbitalDiagnosticOverlayMode::LowerCrustBasalt},
        {Layer::upperCrustFelsic, OrbitalDiagnosticOverlayMode::UpperCrustFelsic},
        {Layer::thermalLithosphere, OrbitalDiagnosticOverlayMode::ThermalLithosphere},
        {Layer::plasticDamage, OrbitalDiagnosticOverlayMode::PlasticDamage},
        {Layer::cratonicKeel, OrbitalDiagnosticOverlayMode::CratonicKeel},
        {Layer::slabPull, OrbitalDiagnosticOverlayMode::SlabPull},
        {Layer::mantleFlow, OrbitalDiagnosticOverlayMode::MantleFlow},
    }};
    std::set<std::uint8_t> distinctOverlayValues;
    for (const auto& [layer, expectedMode] : expectedMappings) {
        const auto mapped = planetView::toOverlayMode(layer);
        if (mapped != expectedMode) {
            std::fprintf(stderr, "[stage-diagnostics] Layer mapping mismatch.\n");
            return false;
        }
        distinctOverlayValues.insert(static_cast<std::uint8_t>(mapped));
    }
    if (distinctOverlayValues.size() != expectedMappings.size()) {
        return false;
    }

    // 2. Authoritative evolved snapshot scalar layers (all 7 new Stage 0-6 layers).
    const auto extracted = surfaceExplorer::acquireAuthoritativeCrustalReliefData(evolvedSnapshot);
    if (!extracted || !extracted->surfaceGrid || !extracted->crustalSurface) {
        return false;
    }
    const auto& surfaceGrid = *extracted->surfaceGrid;
    const auto& mantleGrid = *evolvedSnapshot.sample->matter->grid;
    const auto* mantleMapping = extracted->usesCrustalSurfaceGrid ? extracted->mantleMapping.get() : nullptr;
    const auto* tectonicSurface = evolvedSnapshot.tectonicSurface.get();
    const auto* crustal = extracted->crustalSurface.get();
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;

    std::vector<double> heatFluxWattsPerSquareMeter(cellCount, 0.0);
    const auto firstColumnProperties = surfaceExplorer::readSurfaceColumnProperties(evolvedSnapshot, 0U);
    if (!(firstColumnProperties.surfaceThermalEmissivity >= 0.05 &&
          firstColumnProperties.surfaceThermalEmissivity <= 1.0)) {
        return false;
    }
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double skinKelvin = std::max(0.0, extracted->cellSurfaceTemperaturesKelvin[cellIndex]);
        const double squared = skinKelvin * skinKelvin;
        const double radiativeFlux = firstColumnProperties.surfaceThermalEmissivity *
                                     simulation::material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
                                     (squared * squared);
        const double fluidFlux =
            cellIndex < crustal->surfaceFluidHeatFluxWattsPerSquareMeter.size()
                ? std::max(0.0, static_cast<double>(crustal->surfaceFluidHeatFluxWattsPerSquareMeter[cellIndex]))
                : 0.0;
        heatFluxWattsPerSquareMeter[cellIndex] = std::max(radiativeFlux, fluidFlux);
    }

    const auto heatFluxLayer = surfaceExplorer::buildHeatFluxDiagnosticLayer(heatFluxWattsPerSquareMeter);
    const auto basaltLayer = surfaceExplorer::buildLowerCrustBasaltDiagnosticLayer(crustal, cellCount);
    const auto felsicLayer = surfaceExplorer::buildUpperCrustFelsicDiagnosticLayer(crustal, cellCount);
    const auto lithosphereLayer = surfaceExplorer::buildThermalLithosphereDiagnosticLayer(crustal, cellCount);
    const auto damageLayer = surfaceExplorer::buildPlasticDamageDiagnosticLayer(crustal, cellCount);
    const auto keelLayer = surfaceExplorer::buildCratonicKeelDiagnosticLayer(crustal, cellCount);
    const auto slabPullLayer = surfaceExplorer::buildSlabPullDiagnosticLayer(crustal, cellCount);
    const auto mantleFlowLayer =
        surfaceExplorer::buildMantleFlowDiagnosticLayer(surfaceGrid, mantleGrid, mantleMapping, tectonicSurface);

    const bool authoritativeLayersValid =
        verifyDiagnosticLayerFiniteAndBounds(heatFluxLayer, cellCount, "Surface heat flux", "W/m^2") &&
        verifyDiagnosticLayerFiniteAndBounds(basaltLayer, cellCount, "Lower crust (basalt)", "km") &&
        verifyDiagnosticLayerFiniteAndBounds(felsicLayer, cellCount, "Upper crust (felsic)", "km") &&
        verifyDiagnosticLayerFiniteAndBounds(lithosphereLayer, cellCount, "Thermal lithosphere", "km") &&
        verifyDiagnosticLayerFiniteAndBounds(damageLayer, cellCount, "Plastic damage", "") &&
        verifyDiagnosticLayerFiniteAndBounds(keelLayer, cellCount, "Cratonic keel", "km") &&
        verifyDiagnosticLayerFiniteAndBounds(slabPullLayer, cellCount, "Slab pull load", "t/m^2") &&
        verifyDiagnosticLayerFiniteAndBounds(mantleFlowLayer, cellCount, "Mantle convection", "cm/yr") &&
        heatFluxLayer.maximumValue > 0.0 && damageLayer.minimumValue >= 0.0 && damageLayer.maximumValue <= 1.0 &&
        mantleFlowLayer.maximumValue > 0.0;
    if (!authoritativeLayersValid) {
        std::fprintf(stderr, "[stage-diagnostics] Authoritative snapshot scalar layer check failed.\n");
        return false;
    }

    // 3. Zero fabrication & exact zero when authoritative data is absent.
    const auto absentBasalt = surfaceExplorer::buildLowerCrustBasaltDiagnosticLayer(nullptr, 4U);
    const auto absentFelsic = surfaceExplorer::buildUpperCrustFelsicDiagnosticLayer(nullptr, 4U);
    const auto absentLithosphere = surfaceExplorer::buildThermalLithosphereDiagnosticLayer(nullptr, 4U);
    const auto absentDamage = surfaceExplorer::buildPlasticDamageDiagnosticLayer(nullptr, 4U);
    const auto absentKeel = surfaceExplorer::buildCratonicKeelDiagnosticLayer(nullptr, 4U);
    const auto absentSlab = surfaceExplorer::buildSlabPullDiagnosticLayer(nullptr, 4U);
    const std::array<double, 4U> zeroHeatFlux{0.0, 0.0, 0.0, 0.0};
    const auto absentHeatFlux = surfaceExplorer::buildHeatFluxDiagnosticLayer(zeroHeatFlux);
    for (const auto* layer :
         {&absentBasalt, &absentFelsic, &absentLithosphere, &absentDamage, &absentKeel, &absentSlab, &absentHeatFlux}) {
        if (layer->minimumValue != 0.0 || layer->maximumValue != 0.0 || layer->colorsAndScalars.size() != 4U) {
            return false;
        }
        for (const glm::vec4& entry : layer->colorsAndScalars) {
            if (entry.w != 0.0f) {
                return false;
            }
        }
    }
    if (!surfaceExplorer::buildPlateVelocityVectorOverlay(surfaceGrid, nullptr).empty() ||
        !surfaceExplorer::buildSlabPullVectorOverlay(surfaceGrid, nullptr).empty() ||
        !surfaceExplorer::buildRidgePushVectorOverlay(surfaceGrid, extracted->meanSurfaceRadiusMeters, nullptr)
             .empty() ||
        !surfaceExplorer::buildMantleVelocityVectorOverlay(surfaceGrid, mantleGrid, mantleMapping, nullptr).empty()) {
        std::fprintf(stderr,
                     "[stage-diagnostics] Absent crustal/tectonic surface fabricated non-empty vector overlay.\n");
        return false;
    }
    const auto absentMantleLayer =
        surfaceExplorer::buildMantleFlowDiagnosticLayer(surfaceGrid, mantleGrid, mantleMapping, nullptr);
    if (absentMantleLayer.minimumValue != 0.0 || absentMantleLayer.maximumValue != 0.0 ||
        absentMantleLayer.colorsAndScalars.size() != cellCount) {
        std::fprintf(stderr, "[stage-diagnostics] Absent tectonic surface fabricated non-zero MantleFlow layer.\n");
        return false;
    }

    // Stage 1 zero-velocity control: explicit zero mantle horizontal velocities must produce 0.0 cm/yr and 0 active
    // arrows.
    simulation::crustalTectonics::TectonicSurfaceState stageOneTectonic{};
    stageOneTectonic.mantleHorizontalVelocityEastMetersPerSecond.assign(mantleGrid.totalCellCount, 0.0F);
    stageOneTectonic.mantleHorizontalVelocityNorthMetersPerSecond.assign(mantleGrid.totalCellCount, 0.0F);
    const auto stageOneMantleLayer =
        surfaceExplorer::buildMantleFlowDiagnosticLayer(surfaceGrid, mantleGrid, mantleMapping, &stageOneTectonic);
    const auto stageOneMantleVectors =
        surfaceExplorer::buildMantleVelocityVectorOverlay(surfaceGrid, mantleGrid, mantleMapping, &stageOneTectonic);
    double stageOneMantleDot = 0.0;
    std::size_t stageOneMantleActive = 0U;
    if (stageOneMantleLayer.maximumValue != 0.0 ||
        !verifyVectorFieldGeometryAndBounds(surfaceGrid, stageOneMantleVectors, stageOneMantleDot,
                                            stageOneMantleActive) ||
        stageOneMantleActive != 0U) {
        std::fprintf(stderr, "[stage-diagnostics] Stage 1 zero mantle flow produced non-zero layer or arrows.\n");
        return false;
    }

    // 4. Synthetic physical scaling, ridge-push outward sign, slab-pull & plate-velocity orthogonality.
    constexpr double testRadiusMeters = 6.371e6;
    const auto syntheticGrid =
        world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(3U, testRadiusMeters);
    if (!syntheticGrid || syntheticGrid->totalCellCount == 0U) {
        return false;
    }
    const std::uint32_t syntheticCount = syntheticGrid->totalCellCount;
    simulation::crustalSurface::CrustalSurfaceState syntheticCrustal{};
    syntheticCrustal.cellCount = syntheticCount;
    syntheticCrustal.layerThicknessMeters[simulation::crustalSurface::lowerCrustLayerIndex].assign(syntheticCount,
                                                                                                   8000.0f);
    syntheticCrustal.layerThicknessMeters[simulation::crustalSurface::upperCrustLayerIndex].assign(syntheticCount,
                                                                                                   25000.0f);
    syntheticCrustal.depletedMantleKeelThicknessMeters.assign(syntheticCount, 120000.0f);
    syntheticCrustal.plasticDamage.assign(syntheticCount, 0.0f);
    syntheticCrustal.plasticDamage[0U] = 0.75f;
    syntheticCrustal.plateVelocityEastMetersPerSecond.assign(syntheticCount, 0.0f);
    syntheticCrustal.plateVelocityNorthMetersPerSecond.assign(syntheticCount, 0.0f);
    syntheticCrustal.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter.assign(syntheticCount, 0.0f);
    syntheticCrustal.subductedSlabPullDirectionEast.assign(syntheticCount, 0.0f);
    syntheticCrustal.subductedSlabPullDirectionNorth.assign(syntheticCount, 0.0f);
    syntheticCrustal.thermalLithosphereThicknessMeters.resize(syntheticCount);

    for (std::uint32_t cellIndex = 0U; cellIndex < syntheticCount; ++cellIndex) {
        const double sineLatitude = std::clamp(syntheticGrid->cellDirections[cellIndex].coordinateY, -1.0, 1.0);
        // Equatorial spreading ridge: thin (5 km) at equator, thick (85 km) toward poles.
        syntheticCrustal.thermalLithosphereThicknessMeters[cellIndex] =
            static_cast<float>(5000.0 + 80000.0 * std::abs(sineLatitude));
        syntheticCrustal.plateVelocityEastMetersPerSecond[cellIndex] = 2.0e-9f;
        syntheticCrustal.plateVelocityNorthMetersPerSecond[cellIndex] = (cellIndex % 2U == 0U) ? 1.0e-9f : -1.0e-9f;
        if (cellIndex < 16U) {
            syntheticCrustal.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter[cellIndex] =
                static_cast<float>((cellIndex + 1U) * 1.0e5);
            syntheticCrustal.subductedSlabPullDirectionEast[cellIndex] = 0.6f;
            syntheticCrustal.subductedSlabPullDirectionNorth[cellIndex] = 0.8f;
        }
    }

    const auto syntheticBasalt =
        surfaceExplorer::buildLowerCrustBasaltDiagnosticLayer(&syntheticCrustal, syntheticCount);
    const auto syntheticFelsic =
        surfaceExplorer::buildUpperCrustFelsicDiagnosticLayer(&syntheticCrustal, syntheticCount);
    const auto syntheticKeel = surfaceExplorer::buildCratonicKeelDiagnosticLayer(&syntheticCrustal, syntheticCount);
    const auto syntheticSlab = surfaceExplorer::buildSlabPullDiagnosticLayer(&syntheticCrustal, syntheticCount);
    const auto syntheticDamage = surfaceExplorer::buildPlasticDamageDiagnosticLayer(&syntheticCrustal, syntheticCount);
    if (std::abs(syntheticBasalt.maximumValue - 8.0) > 1.0e-4 ||
        std::abs(syntheticFelsic.maximumValue - 25.0) > 1.0e-4 ||
        std::abs(syntheticKeel.maximumValue - 120.0) > 1.0e-4 ||
        std::abs(syntheticSlab.maximumValue - 1600.0) > 1.0e-2 ||
        std::abs(syntheticDamage.maximumValue - 0.75) > 1.0e-4) {
        std::fprintf(stderr, "[stage-diagnostics] Synthetic SI unit conversion check failed.\n");
        return false;
    }

    const auto syntheticPlateVectors =
        surfaceExplorer::buildPlateVelocityVectorOverlay(*syntheticGrid, &syntheticCrustal);
    const auto syntheticSlabVectors = surfaceExplorer::buildSlabPullVectorOverlay(*syntheticGrid, &syntheticCrustal);
    const auto syntheticRidgeVectors =
        surfaceExplorer::buildRidgePushVectorOverlay(*syntheticGrid, testRadiusMeters, &syntheticCrustal);

    double plateMaximumDot = 0.0;
    double slabMaximumDot = 0.0;
    double ridgeMaximumDot = 0.0;
    std::size_t plateActive = 0U;
    std::size_t slabActive = 0U;
    std::size_t ridgeActive = 0U;
    if (!verifyVectorFieldGeometryAndBounds(*syntheticGrid, syntheticPlateVectors, plateMaximumDot, plateActive) ||
        !verifyVectorFieldGeometryAndBounds(*syntheticGrid, syntheticSlabVectors, slabMaximumDot, slabActive) ||
        !verifyVectorFieldGeometryAndBounds(*syntheticGrid, syntheticRidgeVectors, ridgeMaximumDot, ridgeActive) ||
        plateActive != syntheticCount || slabActive != 16U || ridgeActive == 0U) {
        std::fprintf(stderr, "[stage-diagnostics] Synthetic vector geometry/bounds check failed.\n");
        return false;
    }

    // Verify ridge-push arrows point outward away from the equatorial thin-lithosphere ridge (+north in northern
    // mid-latitudes, -north in southern mid-latitudes).
    std::size_t checkedMidLatitudeCells = 0U;
    for (std::uint32_t cellIndex = 0U; cellIndex < syntheticCount; ++cellIndex) {
        const double sineLatitude = syntheticGrid->cellDirections[cellIndex].coordinateY;
        if (std::abs(sineLatitude) < 0.35 || std::abs(sineLatitude) > 0.75) {
            continue;
        }
        const glm::vec4 arrow = syntheticRidgeVectors[cellIndex];
        const auto& northRaw = syntheticGrid->cellNorthTangents[cellIndex];
        const double alignmentWithNorth = static_cast<double>(arrow.x) * northRaw.coordinateX +
                                          static_cast<double>(arrow.y) * northRaw.coordinateY +
                                          static_cast<double>(arrow.z) * northRaw.coordinateZ;
        const double expectedSign = sineLatitude > 0.0 ? 1.0 : -1.0;
        if (!(arrow.w > 0.1f && alignmentWithNorth * expectedSign > 0.90)) {
            std::fprintf(stderr, "[stage-diagnostics] Ridge-push sign check failed (align=%.4f sineLat=%.3f).\n",
                         alignmentWithNorth, sineLatitude);
            return false;
        }
        ++checkedMidLatitudeCells;
    }
    if (checkedMidLatitudeCells == 0U) {
        return false;
    }

    // Uniform lithosphere must produce strictly zero ridge-push arrows.
    syntheticCrustal.thermalLithosphereThicknessMeters.assign(syntheticCount, 50000.0f);
    const auto uniformRidgeVectors =
        surfaceExplorer::buildRidgePushVectorOverlay(*syntheticGrid, testRadiusMeters, &syntheticCrustal);
    double uniformMaximumDot = 0.0;
    std::size_t uniformActive = 0U;
    if (!verifyVectorFieldGeometryAndBounds(*syntheticGrid, uniformRidgeVectors, uniformMaximumDot, uniformActive) ||
        uniformActive != 0U) {
        std::fprintf(stderr, "[stage-diagnostics] Uniform lithosphere produced non-zero ridge-push arrows.\n");
        return false;
    }

    // 5. Authoritative snapshot 1T == 4T bitwise determinism & orthogonality across all 4 vector overlays.
    core::WorkQueue fourThreadQueue{4U};
    const auto plateSingleThread = surfaceExplorer::buildPlateVelocityVectorOverlay(surfaceGrid, crustal, nullptr);
    const auto plateFourThread =
        surfaceExplorer::buildPlateVelocityVectorOverlay(surfaceGrid, crustal, &fourThreadQueue);
    const auto slabSingleThread = surfaceExplorer::buildSlabPullVectorOverlay(surfaceGrid, crustal, nullptr);
    const auto slabFourThread = surfaceExplorer::buildSlabPullVectorOverlay(surfaceGrid, crustal, &fourThreadQueue);
    const auto ridgeSingleThread =
        surfaceExplorer::buildRidgePushVectorOverlay(surfaceGrid, extracted->meanSurfaceRadiusMeters, crustal, nullptr);
    const auto ridgeFourThread = surfaceExplorer::buildRidgePushVectorOverlay(
        surfaceGrid, extracted->meanSurfaceRadiusMeters, crustal, &fourThreadQueue);
    const auto mantleSingleThread = surfaceExplorer::buildMantleVelocityVectorOverlay(
        surfaceGrid, mantleGrid, mantleMapping, tectonicSurface, nullptr);
    const auto mantleFourThread = surfaceExplorer::buildMantleVelocityVectorOverlay(
        surfaceGrid, mantleGrid, mantleMapping, tectonicSurface, &fourThreadQueue);

    if (plateSingleThread != plateFourThread || slabSingleThread != slabFourThread ||
        ridgeSingleThread != ridgeFourThread || mantleSingleThread != mantleFourThread) {
        std::fprintf(stderr, "[stage-diagnostics] 1T != 4T determinism violation on vector overlays.\n");
        return false;
    }

    double snapshotPlateDot = 0.0;
    double snapshotSlabDot = 0.0;
    double snapshotRidgeDot = 0.0;
    double snapshotMantleDot = 0.0;
    std::size_t snapshotPlateActive = 0U;
    std::size_t snapshotSlabActive = 0U;
    std::size_t snapshotRidgeActive = 0U;
    std::size_t snapshotMantleActive = 0U;
    const bool snapshotVectorsValid =
        verifyVectorFieldGeometryAndBounds(surfaceGrid, plateSingleThread, snapshotPlateDot, snapshotPlateActive) &&
        verifyVectorFieldGeometryAndBounds(surfaceGrid, slabSingleThread, snapshotSlabDot, snapshotSlabActive) &&
        verifyVectorFieldGeometryAndBounds(surfaceGrid, ridgeSingleThread, snapshotRidgeDot, snapshotRidgeActive) &&
        verifyVectorFieldGeometryAndBounds(surfaceGrid, mantleSingleThread, snapshotMantleDot, snapshotMantleActive) &&
        snapshotMantleActive > 0U;
    if (!snapshotVectorsValid) {
        std::fprintf(stderr, "[stage-diagnostics] Authoritative snapshot vector geometry/bounds check failed.\n");
        return false;
    }

    std::printf("  [stage-diagnostics] 18 layers & 4 vector overlays PASS | heatFlux=[%.1f, %.1f] W/m^2 "
                "mantleFlow=[%.2f, %.2f] cm/yr max|dot(v,n)|=(%.2e/%.2e/%.2e/%.2e) active=(%zu/%zu/%zu/%zu) 1T==4T=1\n",
                heatFluxLayer.minimumValue, heatFluxLayer.maximumValue, mantleFlowLayer.minimumValue,
                mantleFlowLayer.maximumValue, snapshotPlateDot, snapshotSlabDot, snapshotRidgeDot, snapshotMantleDot,
                snapshotPlateActive, snapshotSlabActive, snapshotRidgeActive, snapshotMantleActive);
    return true;
}

} // namespace derivean::engine::test
