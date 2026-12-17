// Cohesive unified 6-rock terrain and globe GPU visual contract test suite (1,344 lines): verifies orbital globe,
// 2:1 flat map, aerial/cliff/eye-level 3D terrain rendering, relief cliffs, and live frame budgets.
#include "GpuContractTests.hpp"

#include "desktop/fn/DrawDesktop.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "frame-capture/service/PresentedFrame.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "planet/fn/PlanetSlot.hpp"
#include "planet/service/PlanetControl.hpp"
#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-walls/fn/MergeRegionalSurfaceWalls.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateCrustalStratigraphyOptical.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "ui/DesktopUiTestHelpers.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <SDL3/SDL_surface.h>
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <glm/geometric.hpp>
#include <numbers>
#include <set>
#include <vector>

namespace derivean::application::test {
namespace {

struct EscarpmentSite {
    glm::dvec3 midpointUnit{0.0, 1.0, 0.0};
    glm::dvec3 uphillNormalUnit{0.0, 0.0, 1.0};
    glm::dvec3 strikeTangentUnit{1.0, 0.0, 0.0};
    double radiusMeters = 6.371e6;
    double heightJumpMeters = 0.0;
    double damage = 0.0;
    int visibleContacts = 0;
    double localSlope = 0.0;
    bool found = false;
};

[[nodiscard]] bool waitPlanetReadyWithTimeout(PlanetControl& planet, int timeoutSeconds) {
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(timeoutSeconds);
    while (std::chrono::steady_clock::now() < deadline) {
        static_cast<void>(planet.pumpStorage());
        const auto status = planet.read();
        if (status.phase == engine::planetRun::Phase::paused && status.snapshot) {
            return true;
        }
        if (status.phase == engine::planetRun::Phase::failed) {
            return false;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }
    return false;
}

void saveProofPng(const PresentedFrame::Surface& surface, const std::filesystem::path& proofDirectory,
                  const char* fileName, bool& passed) {
    if (!surface || proofDirectory.empty()) {
        return;
    }
    const auto outputPath = proofDirectory / fileName;
    if (!SDL_SavePNG(surface.get(), outputPath.string().c_str())) {
        std::fprintf(stderr, "[unified-terrain] Failed saving proof %s.\n", outputPath.string().c_str());
        passed = false;
        return;
    }
    std::printf("[unified-terrain] saved proof: %s\n", outputPath.string().c_str());
}

[[nodiscard]] bool verifyStratifiedWallBands() {
    using namespace engine::surfaceExplorer;
    using namespace render::world;
    const auto lookup = buildSpeciesOpticalLookup(simulation::thermodynamics::defaultComponentLaws());
    StratigraphicColumnSample columnSample{};
    columnSample.valid = true;
    columnSample.horizonElevationMeters = 15.0f;
    columnSample.contactElevationsMeters = {13.0f, 11.5f, 8.5f};
    columnSample.bandMatteAlbedosRgb = {
        readSpeciesMatteAlbedoRgb(lookup, static_cast<std::uint8_t>(simulation::thermodynamics::basaltComponent)),
        readSpeciesMatteAlbedoRgb(lookup, static_cast<std::uint8_t>(simulation::thermodynamics::sulfurComponent)),
        readSpeciesMatteAlbedoRgb(lookup, static_cast<std::uint8_t>(simulation::thermodynamics::felsicComponent)),
        readSpeciesMatteAlbedoRgb(lookup, static_cast<std::uint8_t>(simulation::thermodynamics::forsteriteComponent)),
    };

    SampledChunkCells cells{};
    for (std::size_t row = 0U; row < cellsPerSurfaceChunkSide; ++row) {
        for (std::size_t column = 0U; column < cellsPerSurfaceChunkSide; ++column) {
            const bool cliffSide = column < 8U;
            const std::int32_t topLayer = cliffSide ? 120 : 10;
            const StratigraphicWallProfile wallProfile =
                cliffSide ? makeStratigraphicWallProfile(columnSample) : StratigraphicWallProfile{};
            cells[row * cellsPerSurfaceChunkSide + column] = SampledSurfaceCell{
                .column = {.topLayer = topLayer, .floorLayer = 0, .ceilingLayer = 0},
                .surfaceTemperatureKelvin = 270.0f,
                .matteAlbedoRgb = columnSample.bandMatteAlbedosRgb[0U],
                .stratigraphy = wallProfile,
            };
        }
    }

    std::vector<glm::vec4> walls;
    appendGreedyInteriorSurfaceWalls(walls, glm::vec4{0.0f, 0.0f, 1.0f, 0.0f}, cells, 6.371e6, false);
    const std::size_t wallCount = walls.size() / surfaceWallDrawWords;
    std::set<std::uint32_t> distinctPackedAlbedos;
    for (std::size_t wallIndex = 0U; wallIndex < wallCount; ++wallIndex) {
        distinctPackedAlbedos.insert(std::bit_cast<std::uint32_t>(walls[wallIndex * surfaceWallDrawWords + 2U].y));
    }
    std::printf("[unified-terrain] stratified-wall-bands walls=%zu distinctBands=%zu\n", wallCount,
                distinctPackedAlbedos.size());
    return wallCount >= 4U && distinctPackedAlbedos.size() == 4U;
}

[[nodiscard]] bool verifyDesktopSurfaceFlowSaveLoadRoundTrip() {
    TemporaryStorageDirectory temporaryStorage;
    PlanetControl controlSave;
    controlSave.prepareStorage(temporaryStorage.directories);

    engine::planetRun::Configuration configuration{};
    configuration.seed = 42U;
    configuration.surfaceRefinements = 3U;
    configuration.stepCount = 4568U;
    configuration.targetStep = 0U;
    configuration.mixingAmplitude = 0.05;
    if (!controlSave.start(configuration) || !waitPlanetReadyWithTimeout(controlSave, 30)) {
        return false;
    }

    const auto saveSnapshot = controlSave.read().snapshot;
    if (!saveSnapshot || !saveSnapshot->sample || !saveSnapshot->sample->matter) {
        return false;
    }
    const auto& grid = *saveSnapshot->sample->matter->grid;
    const auto& fields = *saveSnapshot->sample->matter->fields;
    core::Vector3Double moltenSite = grid.cellDirections.front();
    double hottestTemperature = -1.0;
    for (std::uint32_t columnIndex = 0U; columnIndex < grid.totalCellCount; ++columnIndex) {
        const double temperature =
            saveSnapshot->material[world::surfaceCellIndex(columnIndex, fields.radialLayerCount)].temperatureKelvin;
        if (temperature > hottestTemperature) {
            hottestTemperature = temperature;
            moltenSite = grid.cellDirections[columnIndex];
        }
    }

    if (!controlSave.enterLocalSurface(moltenSite, true, 12.0, 0.4, -0.3).has_value()) {
        return false;
    }
    for (int stepIndex = 0; stepIndex < 15; ++stepIndex) {
        if (!controlSave.stepSurfaceLiveTime(0.1).has_value()) {
            return false;
        }
    }
    const double savedElapsedSeconds = controlSave.surfaceState().localElapsedSeconds;
    const auto savedRelief = controlSave.surfaceState().relief;
    if (!controlSave.surfaceState().hasActiveSurfaceFlow || !savedRelief || !(savedElapsedSeconds > 1.0)) {
        return false;
    }

    const double radiusMeters = saveSnapshot->reference.meanSurfaceRadiusMeters;
    const auto savedExplorer = controlSave.surfaceState().explorer;
    std::vector<double> savedElevations;
    std::vector<double> savedTemperatures;
    savedElevations.reserve(32U);
    savedTemperatures.reserve(32U);
    std::uint32_t saveHint = engine::surfaceExplorer::invalidDelaunayTriangleHint;
    for (int sampleIndex = 0; sampleIndex < 32; ++sampleIndex) {
        const double offsetX = static_cast<double>(sampleIndex - 16) * 2.0;
        const double offsetZ = static_cast<double>((sampleIndex % 5) - 2) * 3.0;
        const glm::dvec3 direction = glm::normalize(engine::surfaceExplorer::surfaceDirectionToWorld(
            savedExplorer, {offsetX / radiusMeters, 1.0, offsetZ / radiusMeters}));
        double continuousElevation = 0.0;
        const auto sample = engine::surfaceExplorer::sampleSurfaceReliefWithHint(*savedRelief, direction, saveHint,
                                                                                 &continuousElevation);
        savedElevations.push_back(continuousElevation);
        savedTemperatures.push_back(static_cast<double>(sample.surfaceTemperatureKelvin));
    }

    constexpr std::string_view slotName = "phase4g2_flow_roundtrip";
    if (!controlSave.savePlanet(slotName).has_value()) {
        return false;
    }
    const auto saveOperation = controlSave.readWithStorage().operation;
    if (!saveOperation || !waitStorageFinished(controlSave, saveOperation->number)) {
        return false;
    }
    const auto savedSlotPath = planetSlot(temporaryStorage.directories, slotName);
    if (!savedSlotPath) {
        return false;
    }
    const auto sidecarPath = surfaceFlowSidecarPath(*savedSlotPath);
    std::error_code fileError;
    const bool sidecarExists = std::filesystem::is_regular_file(sidecarPath, fileError) && !fileError;
    if (!sidecarExists) {
        std::fprintf(stderr, "[unified-terrain] DRVSFLOW sidecar missing after save.\n");
        return false;
    }

    // Load into an independent PlanetControl (new runIdentity) and verify bitwise wave preservation.
    PlanetControl controlLoad;
    controlLoad.prepareStorage(temporaryStorage.directories);
    if (!controlLoad.loadPlanet(slotName).has_value()) {
        return false;
    }
    const auto loadOperation = controlLoad.readWithStorage().operation;
    if (!loadOperation || !waitStorageFinished(controlLoad, loadOperation->number)) {
        return false;
    }
    if (!controlLoad.enterLocalSurface(moltenSite, true, 12.0, 0.4, -0.3).has_value()) {
        return false;
    }
    const double loadedElapsedSeconds = controlLoad.surfaceState().localElapsedSeconds;
    const auto loadedRelief = controlLoad.surfaceState().relief;
    if (!controlLoad.surfaceState().hasActiveSurfaceFlow || !loadedRelief) {
        std::fprintf(stderr, "[unified-terrain] Loaded session did not restore active local flow.\n");
        return false;
    }

    double maximumElevationDifferenceMeters = 0.0;
    double maximumTemperatureDifferenceKelvin = 0.0;
    std::uint32_t loadHint = engine::surfaceExplorer::invalidDelaunayTriangleHint;
    for (std::size_t sampleIndex = 0U; sampleIndex < savedElevations.size(); ++sampleIndex) {
        const double offsetX = static_cast<double>(static_cast<int>(sampleIndex) - 16) * 2.0;
        const double offsetZ = static_cast<double>((static_cast<int>(sampleIndex) % 5) - 2) * 3.0;
        const glm::dvec3 direction = glm::normalize(engine::surfaceExplorer::surfaceDirectionToWorld(
            savedExplorer, {offsetX / radiusMeters, 1.0, offsetZ / radiusMeters}));
        double continuousElevation = 0.0;
        const auto sample = engine::surfaceExplorer::sampleSurfaceReliefWithHint(*loadedRelief, direction, loadHint,
                                                                                 &continuousElevation);
        maximumElevationDifferenceMeters =
            std::max(maximumElevationDifferenceMeters, std::abs(continuousElevation - savedElevations[sampleIndex]));
        maximumTemperatureDifferenceKelvin =
            std::max(maximumTemperatureDifferenceKelvin,
                     std::abs(static_cast<double>(sample.surfaceTemperatureKelvin) - savedTemperatures[sampleIndex]));
    }
    std::printf("[unified-terrain] drvsflow-roundtrip savedElapsed=%.3f s loadedElapsed=%.3f s "
                "maximumHeightDifference=%.9f m maximumTemperatureDifference=%.9f K\n",
                savedElapsedSeconds, loadedElapsedSeconds, maximumElevationDifferenceMeters,
                maximumTemperatureDifferenceKelvin);
    return std::abs(loadedElapsedSeconds - savedElapsedSeconds) == 0.0 && maximumElevationDifferenceMeters == 0.0 &&
           maximumTemperatureDifferenceKelvin == 0.0;
}

void logCrustalSurfaceDiagnostics(const engine::planetRun::Snapshot& snapshot) {
    if (!snapshot.crustalSurface) {
        return;
    }
    const auto& crustal = *snapshot.crustalSurface;
    float minimumElevation = 1.0e9f;
    float maximumElevation = -1.0e9f;
    float minimumSkin = 1.0e9f;
    float maximumSkin = -1.0e9f;
    float maximumDamage = 0.0f;
    float maximumLavaThickness = 0.0f;
    std::uint32_t hotSkinCells = 0U;
    std::array<float, 4U> maximumLayerThicknessMeters{};
    std::array<std::uint32_t, 8U> topSpeciesCounts{};
    std::array<std::uint32_t, 8U> lowerSpeciesCounts{};
    std::array<std::uint32_t, 8U> upperSpeciesCounts{};
    std::uint32_t lavaCells = 0U;
    for (std::uint32_t cell = 0U; cell < crustal.cellCount; ++cell) {
        minimumElevation = std::min(minimumElevation, crustal.surfaceElevationMeters[cell]);
        maximumElevation = std::max(maximumElevation, crustal.surfaceElevationMeters[cell]);
        minimumSkin = std::min(minimumSkin, crustal.surfaceSkinTemperatureKelvin[cell]);
        maximumSkin = std::max(maximumSkin, crustal.surfaceSkinTemperatureKelvin[cell]);
        if (crustal.surfaceSkinTemperatureKelvin[cell] > 700.0f) {
            ++hotSkinCells;
        }
        maximumDamage = std::max(maximumDamage, crustal.plasticDamage[cell]);
        maximumLavaThickness = std::max(maximumLavaThickness, crustal.emplacedSurfaceFluidThicknessMeters[cell]);
        if (crustal.emplacedSurfaceFluidThicknessMeters[cell] > 0.1f) {
            ++lavaCells;
        }
        std::uint8_t topSpecies = 0U;
        for (int layer = 3; layer >= 0; --layer) {
            const auto layerIndex = static_cast<std::size_t>(layer);
            const float thickness = crustal.layerThicknessMeters[layerIndex][cell];
            maximumLayerThicknessMeters[layerIndex] = std::max(maximumLayerThicknessMeters[layerIndex], thickness);
            if (thickness > 1.0f && topSpecies == 0U) {
                topSpecies = crustal.layerPrimarySpeciesKeys[layerIndex][cell];
            }
        }
        if (topSpecies < topSpeciesCounts.size()) {
            ++topSpeciesCounts[topSpecies];
        }
        if (crustal.layerThicknessMeters[1U][cell] > 1.0f &&
            crustal.layerPrimarySpeciesKeys[1U][cell] < lowerSpeciesCounts.size()) {
            ++lowerSpeciesCounts[crustal.layerPrimarySpeciesKeys[1U][cell]];
        }
        if (crustal.layerThicknessMeters[2U][cell] > 1.0f &&
            crustal.layerPrimarySpeciesKeys[2U][cell] < upperSpeciesCounts.size()) {
            ++upperSpeciesCounts[crustal.layerPrimarySpeciesKeys[2U][cell]];
        }
    }
    std::printf(
        "[unified-terrain] crustal-diagnostics level=%u cells=%u plateness=%.3f rigid=%.3f elevation=[%.0f, %.0f] m "
        "skin=[%.0f, %.0f] K hot(>700K)=%u maximumDamage=%.3f maximumLava=%.1f m (cells=%u) "
        "maximumThickness=%.0f/%.0f/%.0f/%.0f m topSpecies=%u/%u/%u/%u/%u/%u "
        "lowerEclogite=%u upperFelsic=%u macroCraters=%zu\n",
        crustal.subdivisionLevel, crustal.cellCount, crustal.platenessMetric, crustal.rigidInteriorAreaFraction,
        minimumElevation, maximumElevation, minimumSkin, maximumSkin, hotSkinCells, maximumDamage, maximumLavaThickness,
        lavaCells, maximumLayerThicknessMeters[0U], maximumLayerThicknessMeters[1U], maximumLayerThicknessMeters[2U],
        maximumLayerThicknessMeters[3U], topSpeciesCounts[2U], topSpeciesCounts[3U], topSpeciesCounts[4U],
        topSpeciesCounts[5U], topSpeciesCounts[6U], topSpeciesCounts[7U], lowerSpeciesCounts[6U],
        upperSpeciesCounts[5U], crustal.impactCatalog.macroCraters.size());
}

[[nodiscard]] EscarpmentSite findSunlitEscarpmentSite(const engine::planetRun::Snapshot& snapshot,
                                                      glm::dvec3 sunDirectionUnit, bool preferLavaAndCanyon,
                                                      bool preferStratifiedCliff) {
    EscarpmentSite best{};
    const auto relief = engine::surfaceExplorer::prepareSurfaceRelief(snapshot);
    if (!relief || !relief->planetaryCells || !relief->planetaryCells->grid) {
        return best;
    }
    const auto& cells = *relief->planetaryCells;
    const auto& grid = *cells.grid;
    const auto* crustal = snapshot.crustalSurface.get();

    double bestScore = -1.0e9;
    std::uint32_t probeHint = engine::surfaceExplorer::invalidDelaunayTriangleHint;
    for (const auto& edge : grid.edges) {
        const std::uint32_t firstIndex = edge.firstCellIndex;
        const std::uint32_t secondIndex = edge.secondCellIndex;
        const double firstElevation = cells.cellElevationsMeters[firstIndex];
        const double secondElevation = cells.cellElevationsMeters[secondIndex];
        const double heightJumpMeters = std::abs(firstElevation - secondElevation);
        if (!(heightJumpMeters > 350.0)) {
            continue;
        }
        const auto& firstDirection = grid.cellDirections[firstIndex];
        const auto& secondDirection = grid.cellDirections[secondIndex];
        const glm::dvec3 firstUnit{firstDirection.coordinateX, firstDirection.coordinateY, firstDirection.coordinateZ};
        const glm::dvec3 secondUnit{secondDirection.coordinateX, secondDirection.coordinateY,
                                    secondDirection.coordinateZ};
        const glm::dvec3 midpointUnit = glm::normalize(firstUnit + secondUnit);
        const std::uint32_t highCell = firstElevation >= secondElevation ? firstIndex : secondIndex;
        const std::uint32_t lowCell = firstElevation >= secondElevation ? secondIndex : firstIndex;
        const glm::dvec3 highUnit = firstElevation >= secondElevation ? firstUnit : secondUnit;
        const glm::dvec3 lowUnit = firstElevation >= secondElevation ? secondUnit : firstUnit;
        const glm::dvec3 uphillRaw = highUnit - lowUnit;
        const glm::dvec3 uphillTangent = uphillRaw - midpointUnit * glm::dot(uphillRaw, midpointUnit);
        if (!(glm::length(uphillTangent) > 1.0e-12)) {
            continue;
        }
        const glm::dvec3 uphillNormalUnit = glm::normalize(uphillTangent);
        const glm::dvec3 strikeTangentUnit = glm::normalize(glm::cross(midpointUnit, uphillNormalUnit));

        const double sunDot = glm::dot(midpointUnit, sunDirectionUnit);
        const double cliffFaceSunDot = glm::dot(-uphillNormalUnit, sunDirectionUnit);
        if (sunDot < 0.28 || cliffFaceSunDot < 0.22) {
            continue;
        }
        const float maximumCellSkinTemperatureKelvin =
            std::max(cells.cellSurfaceTemperaturesKelvin[firstIndex], cells.cellSurfaceTemperaturesKelvin[secondIndex]);
        if (!preferLavaAndCanyon && maximumCellSkinTemperatureKelvin > 450.0f) {
            continue;
        }

        const double edgeDamage =
            cells.cellPlasticDamages.size() == grid.totalCellCount
                ? 0.5 * (cells.cellPlasticDamages[firstIndex] + cells.cellPlasticDamages[secondIndex])
                : 0.0;
        if (preferLavaAndCanyon && (heightJumpMeters < 700.0 || edgeDamage < 0.05)) {
            continue;
        }
        if (preferStratifiedCliff && edgeDamage < 0.03) {
            continue;
        }

        glm::dvec3 chosenPointUnit = midpointUnit;
        int chosenVisibleContacts = 0;
        double chosenLocalSlope = 0.0;
        double score = heightJumpMeters * 0.0025 + edgeDamage * 10.0 + 3.5 * cliffFaceSunDot +
                       2.0 * (1.0 - std::abs(sunDot - 0.60));

        if (preferLavaAndCanyon && crustal != nullptr && highCell < crustal->cellCount) {
            // Require a tall (> 1.8 km) sunlit mountain/canyon escarpment with strong rock contrast and an active
            // glowing volcanic fissure along the rim or basin floor (not directly beneath the camera).
            const float lowSkin = cells.cellSurfaceTemperaturesKelvin[lowCell];
            const float highSkin = cells.cellSurfaceTemperaturesKelvin[highCell];
            if (highSkin > 450.0f || lowSkin > 500.0f || heightJumpMeters < 1800.0) {
                continue;
            }
            double nearbyLavaThickness = std::max(crustal->emplacedSurfaceFluidThicknessMeters[firstIndex],
                                                  crustal->emplacedSurfaceFluidThicknessMeters[secondIndex]);
            double nearbyHotLava = 0.0;
            const double albedoContrast =
                glm::length(cells.cellMatteAlbedoRgb[highCell] - cells.cellMatteAlbedoRgb[lowCell]);
            if (albedoContrast < 0.12) {
                continue;
            }
            const auto scanNeighborsForHotFissure = [&](std::uint32_t centerCell) {
                const std::uint8_t count = std::min<std::uint8_t>(grid.cellPolygonVertexCounts[centerCell], 6U);
                for (std::uint8_t slot = 0U; slot < count; ++slot) {
                    const std::uint32_t neighbor = grid.cellNeighborIndices[centerCell][slot];
                    if (neighbor < crustal->cellCount) {
                        nearbyLavaThickness = std::max<double>(nearbyLavaThickness,
                                                               crustal->emplacedSurfaceFluidThicknessMeters[neighbor]);
                        nearbyHotLava = std::max<double>(nearbyHotLava, cells.cellSurfaceTemperaturesKelvin[neighbor]);
                    }
                }
            };
            scanNeighborsForHotFissure(lowCell);
            scanNeighborsForHotFissure(highCell);
            if (!(nearbyHotLava > 800.0)) {
                continue;
            }
            score += heightJumpMeters * 0.006 + std::min(nearbyLavaThickness * 0.05, 18.0) + 45.0 +
                     albedoContrast * 65.0 + (cliffFaceSunDot > 0.45 ? 14.0 : 0.0);
        }

        if (preferStratifiedCliff) {
            // Search fine stations along sunlit steep escarpments for where MULTIPLE contrasting rock strata contacts
            // (basalt / sulfur / felsic / peridotite) visibly stripe the 1st-person vertical cliff wall!
            if (cliffFaceSunDot < 0.35) {
                continue;
            }
            double bestContactScore = -1.0e9;
            glm::dvec3 bestContactPoint = midpointUnit;
            int bestVisibleContacts = 0;
            double bestLocalSlope = 0.0;
            const engine::regionalCrustCascade::RegionalCascadeSamplingOptions scoutOptions{
                .anchorDistanceMeters = 10'000.0,
                .forceAuthoritativeStageB = false,
            };
            for (int stepIndex = 1; stepIndex <= 31; ++stepIndex) {
                const double fraction = static_cast<double>(stepIndex) / 32.0;
                const glm::dvec3 probeUnit = glm::normalize(lowUnit * (1.0 - fraction) + highUnit * fraction);
                double probeElevation = 0.0;
                const auto probeSample = engine::surfaceExplorer::sampleSurfaceReliefWithHint(
                    *relief, probeUnit, probeHint, &probeElevation, &scoutOptions);
                if (!probeSample.stratigraphy.valid || probeSample.surfaceTemperatureKelvin > 450.0f) {
                    continue;
                }
                const glm::dvec3 uphillProbe =
                    glm::normalize(probeUnit + uphillNormalUnit * (85.0 / cells.referenceRadiusMeters));
                double uphillElevation = 0.0;
                const auto uphillSample = engine::surfaceExplorer::sampleSurfaceReliefWithHint(
                    *relief, uphillProbe, probeHint, &uphillElevation, &scoutOptions);
                const double localSlope = (uphillElevation - probeElevation) / 85.0;
                if (localSlope < 0.16) {
                    continue;
                }
                // Count how many distinct geological strata contacts cross visibly across the cliff wall in front of
                // the observer [probeElevation - 2 m, max(uphillElevation + 15 m, probeElevation + 90 m)].
                int visibleContacts = 0;
                double totalContrast = 0.0;
                const double cliffBottom = probeElevation - 2.0;
                const double cliffTop = std::max(uphillElevation + 15.0, probeElevation + 90.0);
                for (std::size_t contactSlot = 0U; contactSlot < 3U; ++contactSlot) {
                    const double contactHeight = 0.5 * (probeSample.stratigraphy.contactElevationsMeters[contactSlot] +
                                                        uphillSample.stratigraphy.contactElevationsMeters[contactSlot]);
                    const double bandContrast =
                        glm::length(probeSample.stratigraphy.bandMatteAlbedosRgb[contactSlot] -
                                    probeSample.stratigraphy.bandMatteAlbedosRgb[contactSlot + 1U]);
                    if (contactHeight >= cliffBottom && contactHeight <= cliffTop && bandContrast > 0.12) {
                        ++visibleContacts;
                        totalContrast += bandContrast;
                    }
                }
                // Also reward cliffs where the base albedo and uphill top albedo visibly transition across rock types.
                const double surfaceBandDelta = glm::length(uphillSample.matteAlbedoRgb - probeSample.matteAlbedoRgb);
                const double probeScore = static_cast<double>(visibleContacts) * 90.0 + totalContrast * 110.0 +
                                          surfaceBandDelta * 140.0 + std::min(localSlope, 1.5) * 95.0 +
                                          cliffFaceSunDot * 20.0;
                if (probeScore > bestContactScore) {
                    bestContactScore = probeScore;
                    bestContactPoint = probeUnit;
                    bestVisibleContacts = visibleContacts;
                    bestLocalSlope = localSlope;
                }
            }
            if (bestContactScore > 0.0) {
                chosenPointUnit = bestContactPoint;
                chosenVisibleContacts = bestVisibleContacts;
                chosenLocalSlope = bestLocalSlope;
                score = bestContactScore + edgeDamage * 6.0;
            }
        }

        if (score > bestScore) {
            bestScore = score;
            best = EscarpmentSite{
                .midpointUnit = chosenPointUnit,
                .uphillNormalUnit = uphillNormalUnit,
                .strikeTangentUnit = strikeTangentUnit,
                .radiusMeters = cells.referenceRadiusMeters,
                .heightJumpMeters = heightJumpMeters,
                .damage = edgeDamage,
                .visibleContacts = chosenVisibleContacts,
                .localSlope = chosenLocalSlope,
                .found = true,
            };
        }
    }
    return best;
}

[[nodiscard]] glm::dvec3 geographicDegreesToUnitDirection(double latitudeDegrees, double longitudeDegrees) noexcept {
    const double latitudeRadians = latitudeDegrees * (std::numbers::pi / 180.0);
    const double longitudeRadians = longitudeDegrees * (std::numbers::pi / 180.0);
    const double cosineLatitude = std::cos(latitudeRadians);
    return glm::normalize(glm::dvec3{
        cosineLatitude * std::cos(longitudeRadians),
        std::sin(latitudeRadians),
        -cosineLatitude * std::sin(longitudeRadians),
    });
}

[[nodiscard]] bool capturePhase4g3bProofs(render::device::GraphicsDevice& headless, ui::DiagnosticHud& desktop,
                                          DesktopScene& scene, PresentedFrame& frame,
                                          const std::filesystem::path& proofDirectory) {
    bool passed = true;
    const auto renderSettledFrames = [&](int count) {
        for (int index = 0; index < count; ++index) {
            passed &= (drawDesktop(headless, desktop, &frame, &scene) == DesktopFrameResult::Complete);
        }
    };

    // 1. Evolve Seed 42 L=5/L=7 default planet to Step 4 (4 Myr) and verify mid-plate eye-level crater field.
    engine::planetRun::Configuration configuration{};
    configuration.seed = 42U;
    configuration.surfaceRefinements = 5U;
    configuration.stepCount = 4568U;
    configuration.targetStep = 4U;
    configuration.potentialTemperatureKelvin = 2400.0;
    configuration.mixingAmplitude = 0.05;
    passed &= scene.planet.start(configuration) && waitPlanetReadyWithTimeout(scene.planet, 180);
    const auto preparedFourMyr = scene.planet.prepare();
    const auto snapshotFourMyr = scene.planet.read().snapshot;
    if (!passed || !preparedFourMyr || !snapshotFourMyr || !snapshotFourMyr->crustalSurface) {
        return false;
    }
    logCrustalSurfaceDiagnostics(*snapshotFourMyr);

    const auto sunFour = (*preparedFourMyr)->spaceSky.sunDirectionAndIrradianceScale;
    const glm::dvec3 sunUnitFour = glm::normalize(glm::dvec3{sunFour.x, sunFour.y, sunFour.z});
    const double radiusFour = snapshotFourMyr->reference.meanSurfaceRadiusMeters;
    const auto reliefFour = engine::surfaceExplorer::prepareSurfaceRelief(*snapshotFourMyr);
    if (!reliefFour || !reliefFour->planetaryCells || !reliefFour->planetaryCells->grid) {
        return false;
    }

    // Prefer exact user mid-plate site (1.25 S, 54.34 E) if in grazing daylight; otherwise pick same latitude -1.25 deg
    // on the sunlit low-damage mid-plate grazing band (sunDot ~= 0.28) so crater rims cast dramatic long shadows.
    glm::dvec3 fourMyrSiteUnit = geographicDegreesToUnitDirection(-1.25, 54.34);
    const double userSiteSunDot = glm::dot(fourMyrSiteUnit, sunUnitFour);
    if (userSiteSunDot < 0.16 || userSiteSunDot > 0.65) {
        double bestMidPlateScore = -1.0e9;
        std::uint32_t probeHint = engine::surfaceExplorer::invalidDelaunayTriangleHint;
        for (int longitudeStep = -180; longitudeStep < 180; longitudeStep += 3) {
            const glm::dvec3 candidate = geographicDegreesToUnitDirection(-1.25, static_cast<double>(longitudeStep));
            const double sunDot = glm::dot(candidate, sunUnitFour);
            if (sunDot < 0.20 || sunDot > 0.42) {
                continue;
            }
            const auto probe = engine::surfaceExplorer::sampleSurfaceReliefWithHint(*reliefFour, candidate, probeHint);
            const std::uint32_t cell = probe.nearestColumnIndex;
            if (probe.surfaceTemperatureKelvin > 450.0f || cell >= snapshotFourMyr->crustalSurface->cellCount) {
                continue;
            }
            const float damage = snapshotFourMyr->crustalSurface->plasticDamage[cell];
            const float fluence =
                snapshotFourMyr->crustalSurface->impactCatalog.cellImpactFluencePerSquareKilometer[cell];
            if (damage > 0.08f || !(fluence > 0.01f)) {
                continue;
            }
            // Measure local crater elevation span within 1.5 km to confirm generic mid-plate crater relief.
            const glm::dvec3 eastAxis = glm::normalize(glm::cross(glm::dvec3{0.0, 1.0, 0.0}, candidate));
            const glm::dvec3 northAxis = glm::normalize(glm::cross(candidate, eastAxis));
            double minimumHeight = 1.0e9;
            double maximumHeight = -1.0e9;
            for (int sampleY = -3; sampleY <= 3; ++sampleY) {
                for (int sampleX = -3; sampleX <= 3; ++sampleX) {
                    const glm::dvec3 offsetDirection =
                        glm::normalize(candidate + eastAxis * ((static_cast<double>(sampleX) * 400.0) / radiusFour) +
                                       northAxis * ((static_cast<double>(sampleY) * 400.0) / radiusFour));
                    double elevationMeters = 0.0;
                    static_cast<void>(engine::surfaceExplorer::sampleSurfaceReliefWithHint(
                        *reliefFour, offsetDirection, probeHint, &elevationMeters));
                    minimumHeight = std::min(minimumHeight, elevationMeters);
                    maximumHeight = std::max(maximumHeight, elevationMeters);
                }
            }
            const double localRelief = maximumHeight - minimumHeight;
            const double score =
                std::min(localRelief, 180.0) - std::abs(sunDot - 0.28) * 180.0 - static_cast<double>(damage) * 400.0;
            if (score > bestMidPlateScore) {
                bestMidPlateScore = score;
                fourMyrSiteUnit = candidate;
            }
        }
    }

    const core::Vector3Double fourMyrCamera{fourMyrSiteUnit.x, fourMyrSiteUnit.y, fourMyrSiteUnit.z};
    {
        std::uint32_t diagnosticHint = engine::surfaceExplorer::invalidDelaunayTriangleHint;
        const auto centerSample =
            engine::surfaceExplorer::sampleSurfaceReliefWithHint(*reliefFour, fourMyrSiteUnit, diagnosticHint);
        const std::uint32_t siteCell = centerSample.nearestColumnIndex;
        const float siteFluence =
            siteCell < snapshotFourMyr->crustalSurface->cellCount
                ? snapshotFourMyr->crustalSurface->impactCatalog.cellImpactFluencePerSquareKilometer[siteCell]
                : 0.0F;
        const float siteBurial =
            siteCell < snapshotFourMyr->crustalSurface->cellCount
                ? snapshotFourMyr->crustalSurface->impactCatalog.cellImpactBurialDepthMeters[siteCell]
                : 0.0F;
        const glm::dvec3 eastAxis = glm::normalize(glm::cross(glm::dvec3{0.0, 1.0, 0.0}, fourMyrSiteUnit));
        const glm::dvec3 northAxis = glm::normalize(glm::cross(fourMyrSiteUnit, eastAxis));
        double minRelief = 1.0e9;
        double maxRelief = -1.0e9;
        for (int sampleY = -10; sampleY <= 10; ++sampleY) {
            for (int sampleX = -10; sampleX <= 10; ++sampleX) {
                const glm::dvec3 probeDirection =
                    glm::normalize(fourMyrSiteUnit + eastAxis * ((static_cast<double>(sampleX) * 180.0) / radiusFour) +
                                   northAxis * ((static_cast<double>(sampleY) * 180.0) / radiusFour));
                double elevationMeters = 0.0;
                static_cast<void>(engine::surfaceExplorer::sampleSurfaceReliefWithHint(
                    *reliefFour, probeDirection, diagnosticHint, &elevationMeters));
                minRelief = std::min(minRelief, elevationMeters);
                maxRelief = std::max(maxRelief, elevationMeters);
            }
        }
        std::printf("[unified-terrain] phase4g3b-4myr-site sunDot=%.3f fluence=%.4f burial=%.1f m localSpan=%.1f m\n",
                    glm::dot(fourMyrSiteUnit, sunUnitFour), siteFluence, siteBurial, maxRelief - minRelief);
    }
    passed &= scene.planet.setDaylight(true).has_value();
    passed &= scene.planet.enterLocalSurface(fourMyrCamera, true, 32.0, 0.0, -0.10).has_value();
    {
        const auto& explorer = scene.planet.surfaceState().explorer;
        const glm::dvec3 sunTangent =
            glm::normalize(sunUnitFour - fourMyrSiteUnit * glm::dot(sunUnitFour, fourMyrSiteUnit));
        const glm::dvec3 crossSunLook = glm::normalize(glm::cross(fourMyrSiteUnit, sunTangent));
        const double crossSunYaw =
            std::atan2(glm::dot(crossSunLook, explorer.east), -glm::dot(crossSunLook, explorer.south));
        passed &= scene.planet.setSurfaceOrientation(crossSunYaw, -0.10).has_value();
        renderSettledFrames(4);
        saveProofPng(frame.download(), proofDirectory, "01_4myr_eyelevel_craters_and_shadows.png", passed);
        passed &= scene.planet.leaveLocalSurface().has_value();
    }

    if (const char* onlyStepFour = std::getenv("DERIVEAN_PHASE4G3B_ONLY_STEP4");
        onlyStepFour != nullptr && onlyStepFour[0] == '1') {
        return passed;
    }

    // 2. Continue Seed 42 L=5/L=7 seamlessly from Step 4 -> Step 150 (150 Myr) for proofs 02, 03, and 04!
    passed &= scene.planet.runTo(150U).has_value();
    if (passed) {
        const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(900);
        std::uint64_t lastLoggedStep = 4U;
        bool reached = false;
        while (std::chrono::steady_clock::now() < deadline) {
            static_cast<void>(scene.planet.pumpStorage());
            const auto status = scene.planet.read();
            if (status.snapshot && status.snapshot->sample) {
                const std::uint64_t currentStep = status.snapshot->sample->time.step;
                if (currentStep >= lastLoggedStep + 25U || currentStep == 150U) {
                    std::printf("[unified-terrain] phase4g3b evolving step=%llu/150\n",
                                static_cast<unsigned long long>(currentStep));
                    std::fflush(stdout);
                    lastLoggedStep = currentStep;
                }
            }
            if (status.phase == engine::planetRun::Phase::paused && status.snapshot) {
                reached = true;
                break;
            }
            if (status.phase == engine::planetRun::Phase::failed) {
                break;
            }
            std::this_thread::sleep_for(std::chrono::milliseconds(10));
        }
        passed &= reached;
    }
    const auto prepared150 = scene.planet.prepare();
    const auto snapshot150 = scene.planet.read().snapshot;
    if (!passed || !prepared150 || !snapshot150 || !snapshot150->crustalSurface) {
        return false;
    }
    logCrustalSurfaceDiagnostics(*snapshot150);
    const auto& crustal150 = *snapshot150->crustalSurface;
    const auto sun150 = (*prepared150)->spaceSky.sunDirectionAndIrradianceScale;
    const glm::dvec3 sunUnit150 = glm::normalize(glm::dvec3{sun150.x, sun150.y, sun150.z});
    const double radius150 = snapshot150->reference.meanSurfaceRadiusMeters;

    // Proof 04: Orbital globe at 150 Myr framed on sunlit giant impact basins & 6-rock tectonic plates.
    glm::dvec3 orbitalFocusUnit = sunUnit150;
    double bestBasinScore = -1.0;
    double largestBasinDiameterMeters = 0.0;
    std::size_t giantBasinCount = 0U;
    for (const auto& crater : crustal150.impactCatalog.macroCraters) {
        const double diameterMeters = 2.0 * static_cast<double>(crater.rimRadiusMeters);
        largestBasinDiameterMeters = std::max(largestBasinDiameterMeters, diameterMeters);
        if (diameterMeters >= 80'000.0) {
            ++giantBasinCount;
        }
        if (diameterMeters < 80'000.0) {
            continue;
        }
        const glm::dvec3 centerUnit = glm::normalize(glm::dvec3{
            static_cast<double>(crater.centerDirectionX),
            static_cast<double>(crater.centerDirectionY),
            static_cast<double>(crater.centerDirectionZ),
        });
        const double sunDot = glm::dot(centerUnit, sunUnit150);
        if (sunDot < 0.22) {
            continue;
        }
        const double score = diameterMeters * (1.0 - std::abs(sunDot - 0.50));
        if (score > bestBasinScore) {
            bestBasinScore = score;
            orbitalFocusUnit = glm::normalize(0.45 * sunUnit150 + 0.55 * centerUnit);
        }
    }
    std::printf("[unified-terrain] phase4g3b-150myr macroCraters=%zu giantBasins(>=80km)=%zu largestBasin=%.1f km\n",
                crustal150.impactCatalog.macroCraters.size(), giantBasinCount, largestBasinDiameterMeters * 0.001);
    {
        auto globeView = scene.planet.view();
        globeView.daylight = true;
        globeView.flatMap = false;
        globeView.showGrid = false;
        globeView.layer = engine::planetView::Layer::natural;
        const double azimuth = std::atan2(orbitalFocusUnit.z, orbitalFocusUnit.x) - 0.25;
        const double elevation = std::clamp(std::asin(orbitalFocusUnit.y), -0.55, 0.55);
        globeView.longitudeRadians = azimuth;
        globeView.latitudeRadians = elevation;
        globeView.orbitalOrientation = engine::camera::orbitalOrientationFromSpherical(azimuth, elevation);
        globeView.zoom = 1.45;
        passed &= scene.planet.applyView(globeView).has_value();
        renderSettledFrames(3);
        saveProofPng(frame.download(), proofDirectory, "04_150myr_orbital_globe_basins_and_plates.png", passed);
    }

    // Proof 03: Alt 14 km regional view showing sunlit complex craters + tectonic ridges + long shadows.
    const auto relief150 = engine::surfaceExplorer::prepareSurfaceRelief(*snapshot150);
    if (relief150 && relief150->planetaryCells && relief150->planetaryCells->grid) {
        const auto& grid150 = *relief150->planetaryCells->grid;
        glm::dvec3 bestRegionalTarget = sunUnit150;
        double bestRegionalRadiusMeters = 12'000.0;
        double bestRegionalScore = -1.0e9;
        for (const auto& crater : crustal150.impactCatalog.macroCraters) {
            const double diameterMeters = 2.0 * static_cast<double>(crater.rimRadiusMeters);
            if (diameterMeters < 10'000.0 || diameterMeters > 65'000.0 ||
                crater.hostCellIndex >= crustal150.cellCount) {
                continue;
            }
            const glm::dvec3 centerUnit = glm::normalize(glm::dvec3{
                static_cast<double>(crater.centerDirectionX),
                static_cast<double>(crater.centerDirectionY),
                static_cast<double>(crater.centerDirectionZ),
            });
            const double sunDot = glm::dot(centerUnit, sunUnit150);
            if (sunDot < 0.20 || sunDot > 0.55 ||
                crustal150.surfaceSkinTemperatureKelvin[crater.hostCellIndex] > 450.0f) {
                continue;
            }
            double localReliefMeters = 0.0;
            const double hostElevation = static_cast<double>(crustal150.surfaceElevationMeters[crater.hostCellIndex]);
            const std::uint8_t neighborCount =
                std::min<std::uint8_t>(grid150.cellPolygonVertexCounts[crater.hostCellIndex], 6U);
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t neighbor = grid150.cellNeighborIndices[crater.hostCellIndex][slot];
                if (neighbor < crustal150.cellCount) {
                    localReliefMeters = std::max(
                        localReliefMeters,
                        std::abs(static_cast<double>(crustal150.surfaceElevationMeters[neighbor]) - hostElevation));
                }
            }
            const double score = std::min(localReliefMeters, 5000.0) * 0.01 +
                                 (1.0 - static_cast<double>(crater.degradationFraction)) * 25.0 +
                                 (1.0 - std::abs(sunDot - 0.34)) * 30.0 +
                                 (1.0 - std::abs(diameterMeters - 26'000.0) / 30'000.0) * 20.0;
            if (score > bestRegionalScore) {
                bestRegionalScore = score;
                bestRegionalTarget = centerUnit;
                bestRegionalRadiusMeters = static_cast<double>(crater.rimRadiusMeters);
            }
        }
        const glm::dvec3 sunTangent =
            glm::normalize(sunUnit150 - bestRegionalTarget * glm::dot(sunUnit150, bestRegionalTarget));
        const glm::dvec3 crossTangent = glm::normalize(glm::cross(bestRegionalTarget, sunTangent));
        const double standoffMeters = std::clamp(bestRegionalRadiusMeters * 2.1, 22'000.0, 48'000.0);
        const glm::dvec3 cameraUnit = glm::normalize(bestRegionalTarget - crossTangent * (standoffMeters / radius150) -
                                                     sunTangent * (6'000.0 / radius150));
        const core::Vector3Double cameraDirection{cameraUnit.x, cameraUnit.y, cameraUnit.z};
        passed &= scene.planet.setDaylight(true).has_value();
        passed &= scene.planet.enterLocalSurface(cameraDirection, true, 14'000.0, 0.0, -0.36).has_value();
        const glm::dvec3 lookDirection = glm::normalize(bestRegionalTarget - cameraUnit);
        const auto& explorer = scene.planet.surfaceState().explorer;
        const double regionalYaw =
            std::atan2(glm::dot(lookDirection, explorer.east), -glm::dot(lookDirection, explorer.south));
        passed &= scene.planet.setSurfaceOrientation(regionalYaw, -0.36).has_value();
        renderSettledFrames(3);
        saveProofPng(frame.download(), proofDirectory, "03_150myr_alt14km_regional_craters_and_ridges.png", passed);
        passed &= scene.planet.leaveLocalSurface().has_value();
    }

    // Proof 02: Eye-level (Alt 14 m) stratified cliff ledges, dry talus apron, craters, horizon shadows & AO.
    const auto cliffSite150 = findSunlitEscarpmentSite(*snapshot150, sunUnit150, false, true);
    passed &= cliffSite150.found;
    if (cliffSite150.found) {
        const glm::dvec3 cameraUnit = glm::normalize(
            cliffSite150.midpointUnit - cliffSite150.uphillNormalUnit * (160.0 / cliffSite150.radiusMeters) +
            cliffSite150.strikeTangentUnit * (110.0 / cliffSite150.radiusMeters));
        const glm::dvec3 lookTargetUnit = glm::normalize(
            cliffSite150.midpointUnit + cliffSite150.uphillNormalUnit * (65.0 / cliffSite150.radiusMeters));
        const core::Vector3Double cameraDirection{cameraUnit.x, cameraUnit.y, cameraUnit.z};
        passed &= scene.planet.setDaylight(true).has_value();
        passed &= scene.planet.enterLocalSurface(cameraDirection, true, 14.0, 0.0, 0.05).has_value();
        const glm::dvec3 lookDirection = glm::normalize(lookTargetUnit - cameraUnit);
        const auto& explorer = scene.planet.surfaceState().explorer;
        const double cliffYaw =
            std::atan2(glm::dot(lookDirection, explorer.east), -glm::dot(lookDirection, explorer.south));
        passed &= scene.planet.setSurfaceOrientation(cliffYaw, 0.05).has_value();
        std::printf("[unified-terrain] phase4g3b-150myr-cliff jump=%.0f m damage=%.3f contacts=%d slope=%.2f\n",
                    cliffSite150.heightJumpMeters, cliffSite150.damage, cliffSite150.visibleContacts,
                    cliffSite150.localSlope);
        renderSettledFrames(4);
        saveProofPng(frame.download(), proofDirectory, "02_150myr_eyelevel_stratified_cliff_and_crater.png", passed);
        passed &= scene.planet.leaveLocalSurface().has_value();
    }

    return passed;
}

[[nodiscard]] bool capturePhase4g4Proofs(render::device::GraphicsDevice& headless, ui::DiagnosticHud& desktop,
                                         DesktopScene& scene, PresentedFrame& frame,
                                         const std::filesystem::path& proofDirectory) {
    bool passed = true;
    const auto renderSettledFrames = [&](int count) {
        for (int index = 0; index < count; ++index) {
            passed &= (drawDesktop(headless, desktop, &frame, &scene) == DesktopFrameResult::Complete);
        }
    };

    // 1. Seed 42 L=5/L=7 at Step 4 (4 Myr): Proof 03 — generic mid-plate Hadean crater field + Stage B 16 m talus.
    engine::planetRun::Configuration configuration{};
    configuration.seed = 42U;
    configuration.surfaceRefinements = 5U;
    configuration.stepCount = 4568U;
    configuration.targetStep = 4U;
    configuration.potentialTemperatureKelvin = 2400.0;
    configuration.mixingAmplitude = 0.05;
    passed &= scene.planet.start(configuration) && waitPlanetReadyWithTimeout(scene.planet, 180);
    const auto preparedFourMyr = scene.planet.prepare();
    const auto snapshotFourMyr = scene.planet.read().snapshot;
    if (!passed || !preparedFourMyr || !snapshotFourMyr || !snapshotFourMyr->crustalSurface) {
        return false;
    }
    logCrustalSurfaceDiagnostics(*snapshotFourMyr);

    const auto sunFour = (*preparedFourMyr)->spaceSky.sunDirectionAndIrradianceScale;
    const glm::dvec3 sunUnitFour = glm::normalize(glm::dvec3{sunFour.x, sunFour.y, sunFour.z});
    const double radiusFour = snapshotFourMyr->reference.meanSurfaceRadiusMeters;
    const auto reliefFour = engine::surfaceExplorer::prepareSurfaceRelief(*snapshotFourMyr);
    if (!reliefFour || !reliefFour->planetaryCells || !reliefFour->planetaryCells->grid) {
        return false;
    }

    glm::dvec3 fourMyrSiteUnit = geographicDegreesToUnitDirection(-1.25, 54.34);
    const double userSiteSunDot = glm::dot(fourMyrSiteUnit, sunUnitFour);
    if (userSiteSunDot < 0.18 || userSiteSunDot > 0.55) {
        double bestMidPlateScore = -1.0e9;
        std::uint32_t probeHint = engine::surfaceExplorer::invalidDelaunayTriangleHint;
        const engine::regionalCrustCascade::RegionalCascadeSamplingOptions scoutOptions{
            .anchorDistanceMeters = 10'000.0,
            .forceAuthoritativeStageB = false,
        };
        for (int longitudeStep = -180; longitudeStep < 180; longitudeStep += 3) {
            const glm::dvec3 candidate = geographicDegreesToUnitDirection(-1.25, static_cast<double>(longitudeStep));
            const double sunDot = glm::dot(candidate, sunUnitFour);
            if (sunDot < 0.20 || sunDot > 0.42) {
                continue;
            }
            const auto probe = engine::surfaceExplorer::sampleSurfaceReliefWithHint(*reliefFour, candidate, probeHint,
                                                                                    nullptr, &scoutOptions);
            const std::uint32_t cell = probe.nearestColumnIndex;
            if (probe.surfaceTemperatureKelvin > 450.0f || cell >= snapshotFourMyr->crustalSurface->cellCount) {
                continue;
            }
            const float damage = snapshotFourMyr->crustalSurface->plasticDamage[cell];
            const float fluence =
                snapshotFourMyr->crustalSurface->impactCatalog.cellImpactFluencePerSquareKilometer[cell];
            if (damage > 0.08f || !(fluence > 0.01f)) {
                continue;
            }
            const glm::dvec3 eastAxis = glm::normalize(glm::cross(glm::dvec3{0.0, 1.0, 0.0}, candidate));
            const glm::dvec3 northAxis = glm::normalize(glm::cross(candidate, eastAxis));
            double minimumHeight = 1.0e9;
            double maximumHeight = -1.0e9;
            for (int sampleY = -2; sampleY <= 2; ++sampleY) {
                for (int sampleX = -2; sampleX <= 2; ++sampleX) {
                    const glm::dvec3 offsetDirection =
                        glm::normalize(candidate + eastAxis * ((static_cast<double>(sampleX) * 450.0) / radiusFour) +
                                       northAxis * ((static_cast<double>(sampleY) * 450.0) / radiusFour));
                    double elevationMeters = 0.0;
                    static_cast<void>(engine::surfaceExplorer::sampleSurfaceReliefWithHint(
                        *reliefFour, offsetDirection, probeHint, &elevationMeters, &scoutOptions));
                    minimumHeight = std::min(minimumHeight, elevationMeters);
                    maximumHeight = std::max(maximumHeight, elevationMeters);
                }
            }
            const double score = std::min(maximumHeight - minimumHeight, 180.0) - std::abs(sunDot - 0.28) * 180.0 -
                                 static_cast<double>(damage) * 400.0;
            if (score > bestMidPlateScore) {
                bestMidPlateScore = score;
                fourMyrSiteUnit = candidate;
            }
        }
    }

    const core::Vector3Double fourMyrCamera{fourMyrSiteUnit.x, fourMyrSiteUnit.y, fourMyrSiteUnit.z};
    passed &= scene.planet.setDaylight(true).has_value();
    passed &= scene.planet.enterLocalSurface(fourMyrCamera, true, 30.0, 0.0, -0.10).has_value();
    {
        const auto& explorer = scene.planet.surfaceState().explorer;
        const glm::dvec3 sunTangent =
            glm::normalize(sunUnitFour - fourMyrSiteUnit * glm::dot(sunUnitFour, fourMyrSiteUnit));
        const glm::dvec3 crossSunLook = glm::normalize(glm::cross(fourMyrSiteUnit, sunTangent));
        const double crossSunYaw =
            std::atan2(glm::dot(crossSunLook, explorer.east), -glm::dot(crossSunLook, explorer.south));
        passed &= scene.planet.setSurfaceOrientation(crossSunYaw, -0.10).has_value();
        renderSettledFrames(4);
        saveProofPng(frame.download(), proofDirectory, "03_4myr_eyelevel_hadean_craters_and_talus_cascade.png", passed);
        passed &= scene.planet.leaveLocalSurface().has_value();
    }

    // 2. Continue Seed 42 L=5/L=7 seamlessly from Step 4 -> Step 150 (150 Myr) for proofs 01, 02, and 04.
    passed &= scene.planet.runTo(150U).has_value();
    if (passed) {
        const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(900);
        std::uint64_t lastLoggedStep = 4U;
        bool reached = false;
        while (std::chrono::steady_clock::now() < deadline) {
            static_cast<void>(scene.planet.pumpStorage());
            const auto status = scene.planet.read();
            if (status.snapshot && status.snapshot->sample) {
                const std::uint64_t currentStep = status.snapshot->sample->time.step;
                if (currentStep >= lastLoggedStep + 25U || currentStep == 150U) {
                    std::printf("[unified-terrain] phase4g4 evolving step=%llu/150\n",
                                static_cast<unsigned long long>(currentStep));
                    std::fflush(stdout);
                    lastLoggedStep = currentStep;
                }
            }
            if (status.phase == engine::planetRun::Phase::paused && status.snapshot) {
                reached = true;
                break;
            }
            if (status.phase == engine::planetRun::Phase::failed) {
                break;
            }
            std::this_thread::sleep_for(std::chrono::milliseconds(10));
        }
        passed &= reached;
    }

    const auto prepared150 = scene.planet.prepare();
    const auto snapshot150 = scene.planet.read().snapshot;
    if (!passed || !prepared150 || !snapshot150 || !snapshot150->crustalSurface) {
        return false;
    }
    logCrustalSurfaceDiagnostics(*snapshot150);
    const auto sun150 = (*prepared150)->spaceSky.sunDirectionAndIrradianceScale;
    const glm::dvec3 sunUnit150 = glm::normalize(glm::dvec3{sun150.x, sun150.y, sun150.z});

    // Proof 01: Alt 14 km Krusne Hory-scale tectonic fault mountain range (Stage A 256 m ridges, valleys, craters).
    const auto rangeSite150 = findSunlitEscarpmentSite(*snapshot150, sunUnit150, false, false);
    passed &= rangeSite150.found;
    if (rangeSite150.found) {
        const glm::dvec3 cameraUnit = glm::normalize(
            rangeSite150.midpointUnit - rangeSite150.uphillNormalUnit * (32'000.0 / rangeSite150.radiusMeters) -
            rangeSite150.strikeTangentUnit * (18'000.0 / rangeSite150.radiusMeters));
        const core::Vector3Double cameraDirection{cameraUnit.x, cameraUnit.y, cameraUnit.z};
        passed &= scene.planet.setDaylight(true).has_value();
        passed &= scene.planet.enterLocalSurface(cameraDirection, true, 14'000.0, 0.0, -0.34).has_value();
        const glm::dvec3 lookDirection = glm::normalize(rangeSite150.midpointUnit - cameraUnit);
        const auto& explorer = scene.planet.surfaceState().explorer;
        const double rangeYaw =
            std::atan2(glm::dot(lookDirection, explorer.east), -glm::dot(lookDirection, explorer.south));
        passed &= scene.planet.setSurfaceOrientation(rangeYaw, -0.34).has_value();
        std::printf("[unified-terrain] phase4g4-150myr-range jump=%.0f m damage=%.3f\n", rangeSite150.heightJumpMeters,
                    rangeSite150.damage);
        renderSettledFrames(4);
        saveProofPng(frame.download(), proofDirectory, "01_150myr_alt14km_krusne_hory_ridge_cascade.png", passed);
        passed &= scene.planet.leaveLocalSurface().has_value();
    }

    // Proof 02: Eye-level (Alt 16 m) Adrspach-scale Stage B 16 m fractured cliffs, stratified ledges & concave talus.
    const auto cliffSite150 = findSunlitEscarpmentSite(*snapshot150, sunUnit150, false, true);
    passed &= cliffSite150.found;
    if (cliffSite150.found) {
        const glm::dvec3 cameraUnit = glm::normalize(
            cliffSite150.midpointUnit - cliffSite150.uphillNormalUnit * (175.0 / cliffSite150.radiusMeters) +
            cliffSite150.strikeTangentUnit * (120.0 / cliffSite150.radiusMeters));
        const glm::dvec3 lookTargetUnit = glm::normalize(
            cliffSite150.midpointUnit + cliffSite150.uphillNormalUnit * (75.0 / cliffSite150.radiusMeters));
        const core::Vector3Double cameraDirection{cameraUnit.x, cameraUnit.y, cameraUnit.z};
        passed &= scene.planet.setDaylight(true).has_value();
        passed &= scene.planet.enterLocalSurface(cameraDirection, true, 16.0, 0.0, 0.04).has_value();
        const glm::dvec3 lookDirection = glm::normalize(lookTargetUnit - cameraUnit);
        const auto& explorer = scene.planet.surfaceState().explorer;
        const double cliffYaw =
            std::atan2(glm::dot(lookDirection, explorer.east), -glm::dot(lookDirection, explorer.south));
        passed &= scene.planet.setSurfaceOrientation(cliffYaw, 0.04).has_value();
        std::printf("[unified-terrain] phase4g4-150myr-cliff jump=%.0f m damage=%.3f contacts=%d slope=%.2f\n",
                    cliffSite150.heightJumpMeters, cliffSite150.damage, cliffSite150.visibleContacts,
                    cliffSite150.localSlope);
        renderSettledFrames(4);
        saveProofPng(frame.download(), proofDirectory, "02_150myr_eyelevel_adrspach_fractured_cliffs_and_talus.png",
                     passed);
        passed &= scene.planet.leaveLocalSurface().has_value();

        // Proof 04: Alt 500 m canyon/valley panorama proving seamless Stage B (16 m) -> Stage A (256 m) -> horizon.
        const glm::dvec3 panoramaCameraUnit = glm::normalize(
            cliffSite150.midpointUnit - cliffSite150.uphillNormalUnit * (1'600.0 / cliffSite150.radiusMeters) -
            cliffSite150.strikeTangentUnit * (1'400.0 / cliffSite150.radiusMeters));
        const glm::dvec3 panoramaLookTarget = glm::normalize(
            cliffSite150.midpointUnit + cliffSite150.uphillNormalUnit * (3'500.0 / cliffSite150.radiusMeters) +
            cliffSite150.strikeTangentUnit * (2'500.0 / cliffSite150.radiusMeters));
        const core::Vector3Double panoramaDirection{panoramaCameraUnit.x, panoramaCameraUnit.y, panoramaCameraUnit.z};
        passed &= scene.planet.setDaylight(true).has_value();
        passed &= scene.planet.enterLocalSurface(panoramaDirection, true, 500.0, 0.0, -0.14).has_value();
        const glm::dvec3 panoramaLook = glm::normalize(panoramaLookTarget - panoramaCameraUnit);
        const auto& panoramaExplorer = scene.planet.surfaceState().explorer;
        const double panoramaYaw =
            std::atan2(glm::dot(panoramaLook, panoramaExplorer.east), -glm::dot(panoramaLook, panoramaExplorer.south));
        passed &= scene.planet.setSurfaceOrientation(panoramaYaw, -0.14).has_value();
        renderSettledFrames(4);
        saveProofPng(frame.download(), proofDirectory, "04_150myr_alt500m_canyon_valley_panorama.png", passed);
        passed &= scene.planet.leaveLocalSurface().has_value();
    }

    return passed;
}

} // namespace

bool verifyUnifiedSixRockTerrainGpu(render::device::GraphicsDevice&) {
    bool passed = verifyStratifiedWallBands();
    passed &= verifyDesktopSurfaceFlowSaveLoadRoundTrip();

    render::device::GraphicsDevice headless;
    if (!headless.initialize(nullptr)) {
        return false;
    }

    std::filesystem::path proofDirectory{};
    if (const char* environmentPath = std::getenv("DERIVEAN_PHASE4G2_PROOF_DIR");
        environmentPath != nullptr && environmentPath[0] != '\0') {
        proofDirectory = environmentPath;
        std::error_code directoryError;
        std::filesystem::create_directories(proofDirectory, directoryError);
    }
    const bool generateProofs = !proofDirectory.empty();

    std::filesystem::path phase4g3aProofDirectory{};
    if (const char* environmentPath = std::getenv("DERIVEAN_PHASE4G3A_PROOF_DIR");
        environmentPath != nullptr && environmentPath[0] != '\0') {
        phase4g3aProofDirectory = environmentPath;
        std::error_code directoryError;
        std::filesystem::create_directories(phase4g3aProofDirectory, directoryError);
    }
    const bool generatePhase4g3aProofs = !phase4g3aProofDirectory.empty();

    std::filesystem::path phase4g3bProofDirectory{};
    if (const char* environmentPath = std::getenv("DERIVEAN_PHASE4G3B_PROOF_DIR");
        environmentPath != nullptr && environmentPath[0] != '\0') {
        phase4g3bProofDirectory = environmentPath;
        std::error_code directoryError;
        std::filesystem::create_directories(phase4g3bProofDirectory, directoryError);
    }
    const bool generatePhase4g3bProofs = !phase4g3bProofDirectory.empty();

    std::filesystem::path phase4g4ProofDirectory{};
    if (const char* environmentPath = std::getenv("DERIVEAN_PHASE4G4_PROOF_DIR");
        environmentPath != nullptr && environmentPath[0] != '\0') {
        phase4g4ProofDirectory = environmentPath;
        std::error_code directoryError;
        std::filesystem::create_directories(phase4g4ProofDirectory, directoryError);
    }
    const bool generatePhase4g4Proofs = !phase4g4ProofDirectory.empty();

    {
        ui::DiagnosticHud desktop;
        if (desktop.initialize(headless, 1280, 720, 1.0f, false, false)) {
            DesktopScene scene;
            desktop.bindPlanet(scene.planet);
            PresentedFrame frame;

            if (generatePhase4g4Proofs) {
                passed &= capturePhase4g4Proofs(headless, desktop, scene, frame, phase4g4ProofDirectory);
            } else if (generatePhase4g3bProofs) {
                passed &= capturePhase4g3bProofs(headless, desktop, scene, frame, phase4g3bProofDirectory);
            } else {

                // High-resolution L=5 + L_surface=7 (163,842 Voronoi cells!) orbital globe & flat map test.
                // Proof mode evolves a cooled rocky planet (T0=1750 K, 55 Myr, Seed 42) or Phase 4G-3a default Step 19
                // (T0=2400 K, 19 Myr, Seed 42); fast CI evolves 2 Myr.
                engine::planetRun::Configuration highResolutionConfiguration{};
                highResolutionConfiguration.seed = 42U;
                highResolutionConfiguration.surfaceRefinements = 5U;
                highResolutionConfiguration.stepCount = 4568U;
                highResolutionConfiguration.targetStep = generateProofs ? 55U : (generatePhase4g3aProofs ? 19U : 2U);
                highResolutionConfiguration.potentialTemperatureKelvin = generateProofs ? 1750.0 : 2400.0;
                highResolutionConfiguration.mixingAmplitude = generateProofs ? 0.08 : 0.05;
                passed &=
                    scene.planet.start(highResolutionConfiguration) &&
                    waitPlanetReadyWithTimeout(scene.planet, (generateProofs || generatePhase4g3aProofs) ? 240 : 60);

                const auto prepared = scene.planet.prepare();
                const auto snapshot = scene.planet.read().snapshot;
                if (passed && prepared && snapshot && (*prepared)->surfaceMap && (*prepared)->surfaceMap->grid) {
                    logCrustalSurfaceDiagnostics(*snapshot);
                    const std::uint32_t globeCells = (*prepared)->surfaceMap->grid->totalCellCount;
                    passed &= (globeCells == 163'842U);

                    const auto sunVector = (*prepared)->spaceSky.sunDirectionAndIrradianceScale;
                    const glm::dvec3 sunUnit = glm::normalize(glm::dvec3{sunVector.x, sunVector.y, sunVector.z});
                    if (generatePhase4g3aProofs) {
                        const auto sunGeographic = simulation::sphere::computeGeographicCoordinatesDegrees(
                            {sunVector.x, sunVector.y, sunVector.z});
                        auto flatProofView = scene.planet.view();
                        flatProofView.flatMap = true;
                        flatProofView.flatZoom = 1.0;
                        flatProofView.flatCenterLongitudeRadians =
                            sunGeographic.longitudeDegrees * (std::numbers::pi / 180.0);
                        flatProofView.flatCenterLatitudeRadians = 0.0;
                        flatProofView.showGrid = false;
                        flatProofView.layer = engine::planetView::Layer::natural;
                        flatProofView.daylight = true;
                        passed &= scene.planet.applyView(flatProofView).has_value();
                        passed &= (drawDesktop(headless, desktop, &frame, &scene) == DesktopFrameResult::Complete);
                        saveProofPng(frame.download(), phase4g3aProofDirectory, "01_19myr_flat_map_clean.png", passed);

                        flatProofView.daylight = false;
                        passed &= scene.planet.applyView(flatProofView).has_value();
                        passed &= (drawDesktop(headless, desktop, &frame, &scene) == DesktopFrameResult::Complete);
                        saveProofPng(frame.download(), phase4g3aProofDirectory, "02_19myr_flat_map_daylight_d.png",
                                     passed);
                    }
                    auto globeView = scene.planet.view();
                    globeView.daylight = true;
                    globeView.flatMap = false;
                    globeView.showGrid = false;
                    const double cameraAzimuthRadians = std::atan2(sunUnit.z, sunUnit.x) - 0.35;
                    const double cameraElevationRadians = std::clamp(std::asin(sunUnit.y) + 0.14, -0.50, 0.50);
                    globeView.longitudeRadians = cameraAzimuthRadians;
                    globeView.latitudeRadians = cameraElevationRadians;
                    globeView.orbitalOrientation =
                        engine::camera::orbitalOrientationFromSpherical(cameraAzimuthRadians, cameraElevationRadians);
                    globeView.zoom = 1.45;
                    passed &= scene.planet.applyView(globeView).has_value();
                    passed &= (drawDesktop(headless, desktop, &frame, &scene) == DesktopFrameResult::Complete);
                    saveProofPng(frame.download(), proofDirectory, "01_orbital_globe_6rock_plates_l7.png", passed);

                    // Benchmark L=7 (163,842 cells) Orbital Globe FPS (>= 120 FPS).
                    constexpr int benchmarkFrames = 60;
                    const auto orbitalStart = std::chrono::steady_clock::now();
                    for (int frameIndex = 0; frameIndex < benchmarkFrames; ++frameIndex) {
                        passed &= scene.planet.rotate(0.02, 0.0).has_value();
                        passed &= (drawDesktop(headless, desktop, &frame, &scene) == DesktopFrameResult::Complete);
                    }
                    const double orbitalFrameMilliseconds =
                        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - orbitalStart)
                            .count() /
                        static_cast<double>(benchmarkFrames);
                    const double orbitalFramesPerSecond =
                        orbitalFrameMilliseconds > 0.0 ? (1000.0 / orbitalFrameMilliseconds) : 0.0;

                    // Benchmark L=7 (163,842 cells) 2:1 Flat Map frames per second (>= 120).
                    passed &= scene.planet.setFlatMap(true).has_value();
                    passed &= (drawDesktop(headless, desktop, &frame, &scene) == DesktopFrameResult::Complete);
                    const auto flatStart = std::chrono::steady_clock::now();
                    for (int frameIndex = 0; frameIndex < benchmarkFrames; ++frameIndex) {
                        passed &= scene.planet.panFlatMapPixels(4.0, 0.0).has_value();
                        passed &= (drawDesktop(headless, desktop, &frame, &scene) == DesktopFrameResult::Complete);
                    }
                    const double flatMapFrameMilliseconds =
                        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - flatStart)
                            .count() /
                        static_cast<double>(benchmarkFrames);
                    const double flatMapFramesPerSecond =
                        flatMapFrameMilliseconds > 0.0 ? (1000.0 / flatMapFrameMilliseconds) : 0.0;
                    passed &= scene.planet.setFlatMap(false).has_value();
                    std::printf("[unified-terrain] level7-globe cells=%u orbital=%.2f ms (%.1f framesPerSecond) "
                                "flatMap=%.2f ms (%.1f framesPerSecond)\n",
                                globeCells, orbitalFrameMilliseconds, orbitalFramesPerSecond, flatMapFrameMilliseconds,
                                flatMapFramesPerSecond);
                    passed &= (orbitalFramesPerSecond >= 120.0 && flatMapFramesPerSecond >= 120.0);

                    // In default fast test mode, evolve a cooled rocky refinement-4 planet (40,962 surface cells)
                    // across 15 million years so tectonic escarpments, stratified cliffs, and active vents form
                    // quickly; in proof mode, keep the already-evolved 55-million-year refinement-5 planet (163,842
                    // surface cells).
                    if (!generateProofs) {
                        engine::planetRun::Configuration evolvedSurfaceConfiguration{};
                        evolvedSurfaceConfiguration.seed = 42U;
                        evolvedSurfaceConfiguration.surfaceRefinements = 4U;
                        evolvedSurfaceConfiguration.stepCount = 4568U;
                        evolvedSurfaceConfiguration.targetStep = 15U;
                        evolvedSurfaceConfiguration.mixingAmplitude = 0.08;
                        passed &= scene.planet.start(evolvedSurfaceConfiguration) &&
                                  waitPlanetReadyWithTimeout(scene.planet, 60);
                    }

                    const auto surfacePrepared = scene.planet.prepare();
                    const auto surfaceSnapshot = scene.planet.read().snapshot;
                    if (passed && surfacePrepared && surfaceSnapshot) {
                        const auto surfaceSun = (*surfacePrepared)->spaceSky.sunDirectionAndIrradianceScale;
                        const glm::dvec3 surfaceSunUnit =
                            glm::normalize(glm::dvec3{surfaceSun.x, surfaceSun.y, surfaceSun.z});

                        // Proof 02: Alt 450 km anti-soccer-ball planetary aerial view.
                        const auto aerialSite =
                            findSunlitEscarpmentSite(*surfaceSnapshot, surfaceSunUnit, false, false);
                        if (!aerialSite.found) {
                            std::fprintf(stderr, "[unified-terrain] FAILED: aerialSite not found!\n");
                        }
                        passed &= aerialSite.found;
                        if (aerialSite.found) {
                            const glm::dvec3 cameraUnit =
                                glm::normalize(aerialSite.midpointUnit -
                                               aerialSite.uphillNormalUnit * (240'000.0 / aerialSite.radiusMeters));
                            const core::Vector3Double cameraDirection{cameraUnit.x, cameraUnit.y, cameraUnit.z};
                            passed &= scene.planet.setDaylight(true).has_value();
                            passed &= scene.planet.enterLocalSurface(cameraDirection, true, 450'000.0, 0.0, -0.68)
                                          .has_value();
                            const glm::dvec3 lookDirection = glm::normalize(aerialSite.midpointUnit - cameraUnit);
                            const auto& explorer = scene.planet.surfaceState().explorer;
                            const double aerialYaw = std::atan2(glm::dot(lookDirection, explorer.east),
                                                                -glm::dot(lookDirection, explorer.south));
                            passed &= scene.planet.setSurfaceOrientation(aerialYaw, -0.68).has_value();
                            passed &= (drawDesktop(headless, desktop, &frame, &scene) == DesktopFrameResult::Complete);
                            saveProofPng(frame.download(), proofDirectory, "02_alt450km_anti_soccerball_proof.png",
                                         passed);
                            passed &= scene.planet.leaveLocalSurface().has_value();
                        }

                        // Proof 03: Alt 14 km canyons, mountain chain, and emplaced lava.
                        auto canyonSite = findSunlitEscarpmentSite(*surfaceSnapshot, surfaceSunUnit, true, false);
                        if (!canyonSite.found) {
                            canyonSite = findSunlitEscarpmentSite(*surfaceSnapshot, surfaceSunUnit, false, false);
                        }
                        passed &= canyonSite.found;
                        if (canyonSite.found) {
                            const glm::dvec3 cameraUnit =
                                glm::normalize(canyonSite.midpointUnit -
                                               canyonSite.uphillNormalUnit * (42'000.0 / canyonSite.radiusMeters) -
                                               canyonSite.strikeTangentUnit * (24'000.0 / canyonSite.radiusMeters));
                            const core::Vector3Double cameraDirection{cameraUnit.x, cameraUnit.y, cameraUnit.z};
                            passed &= scene.planet.setDaylight(true).has_value();
                            passed &=
                                scene.planet.enterLocalSurface(cameraDirection, true, 14'000.0, 0.0, -0.34).has_value();
                            const glm::dvec3 lookDirection = glm::normalize(canyonSite.midpointUnit - cameraUnit);
                            const auto& explorer = scene.planet.surfaceState().explorer;
                            const double canyonYaw = std::atan2(glm::dot(lookDirection, explorer.east),
                                                                -glm::dot(lookDirection, explorer.south));
                            passed &= scene.planet.setSurfaceOrientation(canyonYaw, -0.34).has_value();
                            passed &= (drawDesktop(headless, desktop, &frame, &scene) == DesktopFrameResult::Complete);
                            saveProofPng(frame.download(), proofDirectory, "03_alt14km_canyons_mountains_lava.png",
                                         passed);
                            passed &= scene.planet.leaveLocalSurface().has_value();
                        }

                        // Proof 04: Eye-level (Alt 6 m) broad sunlit stratified canyon cliff wall + talus slope +
                        // 60-frame FPS.
                        const auto cliffSite = findSunlitEscarpmentSite(*surfaceSnapshot, surfaceSunUnit, false, true);
                        if (!cliffSite.found) {
                            std::fprintf(stderr, "[unified-terrain] FAILED: cliffSite not found!\n");
                        }
                        passed &= cliffSite.found;
                        if (cliffSite.found) {
                            const glm::dvec3 cameraUnit = glm::normalize(
                                cliffSite.midpointUnit - cliffSite.uphillNormalUnit * (140.0 / cliffSite.radiusMeters) +
                                cliffSite.strikeTangentUnit * (95.0 / cliffSite.radiusMeters));
                            const glm::dvec3 lookTargetUnit = glm::normalize(
                                cliffSite.midpointUnit + cliffSite.uphillNormalUnit * (60.0 / cliffSite.radiusMeters));
                            const core::Vector3Double cameraDirection{cameraUnit.x, cameraUnit.y, cameraUnit.z};
                            passed &= scene.planet.setDaylight(true).has_value();
                            passed &= scene.planet.enterLocalSurface(cameraDirection, true, 6.0, 0.0, 0.09).has_value();
                            const glm::dvec3 lookDirection = glm::normalize(lookTargetUnit - cameraUnit);
                            const auto& explorer = scene.planet.surfaceState().explorer;
                            const double cliffYaw = std::atan2(glm::dot(lookDirection, explorer.east),
                                                               -glm::dot(lookDirection, explorer.south));
                            passed &= scene.planet.setSurfaceOrientation(cliffYaw, 0.09).has_value();
                            passed &= (drawDesktop(headless, desktop, &frame, &scene) == DesktopFrameResult::Complete);
                            saveProofPng(frame.download(), proofDirectory, "04_eyelevel_stratified_cliff_talus.png",
                                         passed);

                            const auto surfaceStart = std::chrono::steady_clock::now();
                            for (int frameIndex = 0; frameIndex < benchmarkFrames; ++frameIndex) {
                                const double yaw = cliffYaw + 0.015 * static_cast<double>(frameIndex);
                                passed &= scene.planet.setSurfaceOrientation(yaw, 0.09).has_value();
                                passed &=
                                    (drawDesktop(headless, desktop, &frame, &scene) == DesktopFrameResult::Complete);
                            }
                            const double surfaceFrameMilliseconds = std::chrono::duration<double, std::milli>(
                                                                        std::chrono::steady_clock::now() - surfaceStart)
                                                                        .count() /
                                                                    static_cast<double>(benchmarkFrames);
                            const double surfaceFramesPerSecond =
                                surfaceFrameMilliseconds > 0.0 ? (1000.0 / surfaceFrameMilliseconds) : 0.0;
                            std::printf(
                                "[unified-terrain] eyelevel-cliff jump=%.0f m damage=%.3f contacts=%d slope=%.2f "
                                "render=%.2f ms (%.1f framesPerSecond)\n",
                                cliffSite.heightJumpMeters, cliffSite.damage, cliffSite.visibleContacts,
                                cliffSite.localSlope, surfaceFrameMilliseconds, surfaceFramesPerSecond);
                            passed &= (surfaceFramesPerSecond >= 60.0);
                            passed &= scene.planet.leaveLocalSurface().has_value();
                        }
                    } else {
                        passed = false;
                    }
                } else {
                    passed = false;
                }
            }
            scene.releaseRenderResources();
        } else {
            passed = false;
        }
    }
    headless.shutdown();
    return passed;
}

} // namespace derivean::application::test
