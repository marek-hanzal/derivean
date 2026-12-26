#include "GpuContractTests.hpp"

#include "desktop/fn/DrawDesktop.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "frame-capture/service/PresentedFrame.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "planet/service/PlanetControl.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <SDL3/SDL_surface.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <glm/geometric.hpp>
#include <numbers>
#include <string>
#include <thread>
#include <vector>

namespace derivean::application::test {
namespace {

struct AuditSite {
    const char* identifier = "";
    const char* description = "";
    glm::dvec3 directionUnit{0.0, 1.0, 0.0};
    double yawRadians = 0.0;
    double aerialAltitudeMeters = 65.0;
    double aerialPitchRadians = -0.24;
    double closeAltitudeMeters = 1.8;
    double closePitchRadians = -0.18;
    double score = -1.0e9;
    bool found = false;
};

[[nodiscard]] bool waitPlanetPaused(PlanetControl& planet, int timeoutSeconds) {
    const auto started = std::chrono::steady_clock::now();
    const auto deadline = started + std::chrono::seconds(timeoutSeconds);
    auto lastLog = started;
    while (std::chrono::steady_clock::now() < deadline) {
        static_cast<void>(planet.pollBackgroundState());
        const auto status = planet.read();
        if (status.phase == engine::planetRun::Phase::paused && status.snapshot) {
            return true;
        }
        if (status.phase == engine::planetRun::Phase::failed) {
            std::fprintf(stderr, "[terrain-visual-audit] Planet run failed: %s\n", status.error.c_str());
            return false;
        }
        const auto now = std::chrono::steady_clock::now();
        if (now - lastLog >= std::chrono::seconds(5)) {
            lastLog = now;
            const std::uint64_t step = status.snapshot ? status.snapshot->sample->time.step : 0U;
            std::printf("[terrain-visual-audit] evolving... step=%llu/%llu elapsed=%.1fs\n",
                        static_cast<unsigned long long>(step), static_cast<unsigned long long>(status.targetStep),
                        std::chrono::duration<double>(now - started).count());
            std::fflush(stdout);
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(10));
    }
    return false;
}

[[nodiscard]] double computeYawFacingDirection(const glm::dvec3& surfaceUpUnit,
                                               const glm::dvec3& targetTangentUnit) noexcept {
    glm::dvec3 northReference =
        std::abs(surfaceUpUnit.y) < 0.99 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{0.0, 0.0, 1.0};
    const glm::dvec3 eastAxis = glm::normalize(glm::cross(northReference, surfaceUpUnit));
    const glm::dvec3 southAxis = glm::normalize(glm::cross(eastAxis, surfaceUpUnit));
    const double eastComponent = glm::dot(targetTangentUnit, eastAxis);
    const double northComponent = -glm::dot(targetTangentUnit, southAxis);
    return std::atan2(eastComponent, northComponent);
}

[[nodiscard]] std::array<AuditSite, 6U> selectSixDiverseEarthSites(const engine::planetRun::Snapshot& snapshot,
                                                                   const glm::dvec3& sunDirectionUnit) {
    std::array<AuditSite, 6U> sites{{
        {"01_alpine_orogen", "High alpine orogen ridge", {}, 0.0, 85.0, -0.25, 2.2, -0.16, -1.0e9, false},
        {"02_arid_canyon", "Arid incised canyon escarpment", {}, 0.0, 65.0, -0.26, 2.0, -0.18, -1.0e9, false},
        {"03_coastal_cliff_dry", "Coastal cliff & drained shelf", {}, 0.0, 55.0, -0.26, 2.0, -0.18, -1.0e9, false},
        {"04_rolling_hill_rip", "Vegetated soil hillslope (Rip-like)", {}, 0.0, 48.0, -0.22, 1.4, -0.20, -1.0e9, false},
        {"05_basalt_fault_scarp", "Fractured mafic/fault escarpment", {}, 0.0, 60.0, -0.25, 2.0, -0.18, -1.0e9, false},
        {"06_rock_province", "Lithified sandstone/karst outcrop", {}, 0.0, 50.0, -0.24, 1.8, -0.16, -1.0e9, false},
    }};
    const auto relief = engine::surfaceExplorer::prepareSurfaceRelief(snapshot);
    const auto* columns = snapshot.columns();
    if (!relief || !relief->planetaryCells || !relief->planetaryCells->grid || columns == nullptr) {
        return sites;
    }
    const auto& cells = *relief->planetaryCells;
    const auto& grid = *cells.grid;
    const auto& process = cells.processFields;
    const std::uint32_t cellCount = grid.totalCellCount;
    if (!process.valid || process.columnCount() != cellCount ||
        process.cellTopographicReliefSlope.size() != cellCount ||
        process.drainage.budykoAridityIndex.size() != cellCount) {
        return sites;
    }

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& rawDirection = grid.cellDirections[cellIndex];
        const glm::dvec3 unit{rawDirection.coordinateX, rawDirection.coordinateY, rawDirection.coordinateZ};
        const double sunCosine = glm::dot(unit, sunDirectionUnit);
        // Prefer dramatic side-lit daylight (20 deg .. 58 deg solar elevation) for strong relief shadowing.
        if (sunCosine < 0.32 || sunCosine > 0.88) {
            continue;
        }
        const double temperatureKelvin = columns->surfaceTemperatureKelvin[cellIndex];
        if (temperatureKelvin > 420.0) {
            continue;
        }
        const double waterDepthMeters = cells.hasAuthoritativeSurfaceWater
                                            ? static_cast<double>(cells.hydrosphere.cellWaterDepthMeters[cellIndex])
                                            : 0.0;
        const bool dryLand = waterDepthMeters <= 0.05;
        const double elevationMeters = cells.cellElevationsMeters[cellIndex];
        const double gradientEast = static_cast<double>(process.deformation.topographicGradientEast[cellIndex]);
        const double gradientNorth = static_cast<double>(process.deformation.topographicGradientNorth[cellIndex]);
        const double slope = std::hypot(gradientEast, gradientNorth);
        const double reliefSlope = static_cast<double>(process.cellTopographicReliefSlope[cellIndex]);
        const double aridity = static_cast<double>(process.drainage.budykoAridityIndex[cellIndex]);
        const double discharge = static_cast<double>(process.drainage.runoffDischargeCubicMetersPerSecond[cellIndex]);
        const double soilMeters = static_cast<double>(process.cellSoilThicknessMeters[cellIndex]);
        const double biomass = static_cast<double>(process.cellVegetationBiomassKilogramsPerSquareMeter[cellIndex]);
        const double coarseMeters = static_cast<double>(process.cellCoarseSiliciclasticThicknessMeters[cellIndex]);
        const double carbonateMeters = static_cast<double>(process.cellCarbonateThicknessMeters[cellIndex]);
        const double lithification = static_cast<double>(process.cellSedimentLithificationFraction[cellIndex]);
        const double damage = static_cast<double>(columns->brittleDamage[cellIndex]);
        const double basaltMeters = columns->basaltThicknessMeters[cellIndex];
        const double felsicMeters = columns->felsicThicknessMeters[cellIndex];
        const double sideLightBonus = 1.0 - std::abs(sunCosine - 0.56);

        // Compute tangent direction roughly facing the steepest uphill neighbor (or across sunlight).
        glm::dvec3 uphillTangent = sunDirectionUnit - unit * sunCosine;
        double bestHeightDelta = 0.0;
        const std::uint8_t neighborCount = std::min<std::uint8_t>(grid.cellPolygonVertexCounts[cellIndex], 6U);
        bool touchesOcean = false;
        glm::dvec3 landwardTangent = uphillTangent;
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t neighborIndex = grid.cellNeighborIndices[cellIndex][slot];
            if (neighborIndex >= cellCount) {
                continue;
            }
            const auto& neighborRaw = grid.cellDirections[neighborIndex];
            const glm::dvec3 neighborUnit{neighborRaw.coordinateX, neighborRaw.coordinateY, neighborRaw.coordinateZ};
            const glm::dvec3 deltaTangent = (neighborUnit - unit) - unit * glm::dot(neighborUnit - unit, unit);
            const double heightDelta = cells.cellElevationsMeters[neighborIndex] - elevationMeters;
            if (heightDelta > bestHeightDelta && glm::length(deltaTangent) > 1.0e-12) {
                bestHeightDelta = heightDelta;
                uphillTangent = glm::normalize(deltaTangent);
            }
            if (cells.hasAuthoritativeSurfaceWater && cells.hydrosphere.cellWaterDepthMeters[neighborIndex] > 50.0f &&
                glm::length(deltaTangent) > 1.0e-12) {
                touchesOcean = true;
                landwardTangent = -glm::normalize(deltaTangent);
            }
        }
        if (glm::length(uphillTangent) > 1.0e-12) {
            uphillTangent = glm::normalize(uphillTangent);
        }
        const double uphillYaw = computeYawFacingDirection(unit, uphillTangent);

        const auto consider = [&](std::size_t siteIndex, double candidateScore, double yaw) {
            if (candidateScore > sites[siteIndex].score) {
                sites[siteIndex].score = candidateScore;
                sites[siteIndex].directionUnit = unit;
                sites[siteIndex].yawRadians = yaw;
                sites[siteIndex].found = true;
            }
        };

        // 1. Alpine Orogen: high steep emergent mountain ridge.
        if (dryLand && elevationMeters > 1200.0) {
            const double alpineScore =
                elevationMeters * 0.002 + (slope + reliefSlope) * 140.0 + damage * 4.0 + sideLightBonus * 3.0;
            consider(0U, alpineScore, uphillYaw);
        }
        // 2. Arid incised canyon / escarpment.
        if (dryLand && elevationMeters > 300.0) {
            const double aridScore = std::min(aridity, 4.0) * 5.0 + std::log10(1.0 + discharge) * 4.5 +
                                     (slope + reliefSlope) * 90.0 + (coarseMeters + carbonateMeters) * 0.015 +
                                     sideLightBonus * 3.0;
            consider(1U, aridScore, uphillYaw);
        }
        // 3. Coastal cliff bordering ocean (will be photographed with water OFF + ON!).
        if (dryLand && touchesOcean && elevationMeters > 30.0) {
            const double coastScore =
                std::min(elevationMeters, 1500.0) * 0.006 + (slope + reliefSlope) * 160.0 + sideLightBonus * 4.0;
            consider(2U, coastScore, computeYawFacingDirection(unit, -landwardTangent));
        }
        // 4. Vegetated soil-mantled rolling hill (Rip-like temperate hillslope; always pick best available).
        if (dryLand && elevationMeters > 20.0 && elevationMeters < 1800.0 && temperatureKelvin > 272.0) {
            const double ripScore = std::min(soilMeters, 1.5) * 14.0 + std::min(biomass, 4.0) * 10.0 +
                                    (1.0 - std::min(slope * 10.0, 1.0)) * 5.0 + reliefSlope * 30.0 +
                                    sideLightBonus * 3.0;
            consider(3U, ripScore, uphillYaw);
        }
        // 5. Fractured basalt / fault escarpment.
        if (dryLand && damage > 0.05) {
            const double basaltRatio = basaltMeters / std::max(basaltMeters + felsicMeters, 1.0);
            const double faultScore =
                damage * 25.0 + basaltRatio * 12.0 + (slope + reliefSlope) * 120.0 + sideLightBonus * 3.0;
            consider(4U, faultScore, uphillYaw);
        }
        // 6. Lithified sandstone / karst rock formation province.
        if (dryLand && lithification > 0.35 && (coarseMeters > 30.0 || carbonateMeters > 30.0)) {
            const double provinceScore = lithification * 12.0 + std::min(coarseMeters + carbonateMeters, 300.0) * 0.08 +
                                         (slope + reliefSlope) * 80.0 + sideLightBonus * 3.0;
            consider(5U, provinceScore, uphillYaw);
        }
    }
    return sites;
}

void saveAuditPng(const PresentedFrame::Surface& surface, const std::filesystem::path& directory,
                  const std::string& filename) {
    if (!surface || directory.empty()) {
        return;
    }
    std::filesystem::create_directories(directory);
    const auto path = directory / filename;
    if (!SDL_SavePNG(surface.get(), path.string().c_str())) {
        std::fprintf(stderr, "[terrain-visual-audit] Failed to write %s\n", path.string().c_str());
    } else {
        std::printf("[terrain-visual-audit] saved %s\n", path.string().c_str());
    }
}

} // namespace

bool runTerrainVisualAuditGpu(render::device::GraphicsDevice& graphicsDevice) {
    const char* outputDirectoryEnvironment = std::getenv("DERIVEAN_TERRAIN_AUDIT_DIR");
    const std::filesystem::path outputDirectory =
        (outputDirectoryEnvironment != nullptr && outputDirectoryEnvironment[0] != '\0')
            ? std::filesystem::path(outputDirectoryEnvironment)
            : std::filesystem::path(".out/terrain-audit");

    ui::DiagnosticHud desktop;
    if (!desktop.initialize(graphicsDevice, 1280, 720, 1.0f, false, false)) {
        return false;
    }
    DesktopScene scene;
    desktop.bindPlanet(scene.planet);
    PresentedFrame frame;

    const char* levelEnvironment = std::getenv("DERIVEAN_TERRAIN_AUDIT_LEVEL");
    const unsigned subdivisionLevel =
        (levelEnvironment != nullptr && levelEnvironment[0] >= '2' && levelEnvironment[0] <= '6')
            ? static_cast<unsigned>(levelEnvironment[0] - '0')
            : 4U;
    const auto evolveStart = std::chrono::steady_clock::now();
    engine::planetRun::Configuration earthConfiguration{};
    earthConfiguration.seed = 42U;
    earthConfiguration.surfaceRefinements = subdivisionLevel;
    earthConfiguration.stepCount = 457U;
    earthConfiguration.targetStep = 457U;
    earthConfiguration.mixingAmplitude = 0.08;
    if (!scene.planet.start(earthConfiguration) || !waitPlanetPaused(scene.planet, 300)) {
        std::fprintf(stderr, "[terrain-visual-audit] Failed to evolve 4.568 Gyr Earth.\n");
        scene.releaseRenderResources();
        return false;
    }
    const double evolveSeconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - evolveStart).count();
    const auto preparedOrbital = scene.planet.prepare(false);
    const auto snapshot = scene.planet.read().snapshot;
    if (!preparedOrbital || !snapshot) {
        scene.releaseRenderResources();
        return false;
    }
    std::printf("[terrain-visual-audit] Evolved L%u 4.568 Gyr Earth (seed=42, steps=457) in %.2f s\n", subdivisionLevel,
                evolveSeconds);

    const auto sunVector = (*preparedOrbital)->spaceSky.sunDirectionAndIrradianceScale;
    const glm::dvec3 sunUnit = glm::normalize(glm::dvec3{sunVector.x, sunVector.y, sunVector.z});
    const auto sites = selectSixDiverseEarthSites(*snapshot, sunUnit);

    bool passed = true;
    for (const auto& site : sites) {
        if (!site.found) {
            std::fprintf(stderr, "[terrain-visual-audit] Site %s not found on Earth!\n", site.identifier);
            continue;
        }
        const auto geo = simulation::sphere::computeGeographicCoordinatesDegrees(
            {site.directionUnit.x, site.directionUnit.y, site.directionUnit.z});
        const core::Vector3Double targetDirection{site.directionUnit.x, site.directionUnit.y, site.directionUnit.z};

        auto capturePose = [&](bool flying, double altitudeMeters, double pitchRadians, bool waterVisible,
                               const std::string& suffix, bool measurePerformance) {
            passed &=
                scene.planet.enterLocalSurface(targetDirection, flying, altitudeMeters, site.yawRadians, pitchRadians)
                    .has_value();
            passed &= scene.planet.setSurfaceWaterRenderingVisible(waterVisible).has_value();
            // Warm up progressive chunk & rock-formation streaming until fully converged.
            for (int warmup = 0; warmup < 48; ++warmup) {
                if (drawDesktop(graphicsDevice, desktop, &frame, &scene) != DesktopFrameResult::Complete) {
                    passed = false;
                    return;
                }
            }
            const auto image = frame.download();
            saveAuditPng(image, outputDirectory, std::string(site.identifier) + "_" + suffix + ".png");

            if (measurePerformance) {
                constexpr int timedFrames = 24;
                std::vector<double> frameMilliseconds;
                frameMilliseconds.reserve(timedFrames);
                for (int sampleIndex = 0; sampleIndex < timedFrames; ++sampleIndex) {
                    const auto frameStart = std::chrono::steady_clock::now();
                    if (drawDesktop(graphicsDevice, desktop, &frame, &scene) != DesktopFrameResult::Complete) {
                        passed = false;
                        return;
                    }
                    frameMilliseconds.push_back(
                        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - frameStart)
                            .count());
                }
                std::ranges::sort(frameMilliseconds);
                const double medianMilliseconds = frameMilliseconds[frameMilliseconds.size() / 2U];
                const double framesPerSecond = medianMilliseconds > 0.0 ? (1000.0 / medianMilliseconds) : 0.0;
                std::printf("[terrain-visual-audit] %-22s (%.2f deg, %.2f deg) %-8s | median=%.2f ms (%.1f FPS) "
                            "| chunks=%zu hf=%u | %s\n",
                            site.identifier, geo.latitudeDegrees, geo.longitudeDegrees, suffix.c_str(),
                            medianMilliseconds, framesPerSecond, scene.planet.surfaceVisibleChunkCount(),
                            scene.planet.surfaceHeightfieldChunkCount(), site.description);
            }
        };

        capturePose(true, site.aerialAltitudeMeters, site.aerialPitchRadians, false, "aerial_dry", true);
        capturePose(true, site.closeAltitudeMeters, site.closePitchRadians, false, "closeup_dry", true);
        if (std::string(site.identifier) == "03_coastal_cliff_dry") {
            capturePose(true, site.aerialAltitudeMeters, site.aerialPitchRadians, true, "aerial_water_on", false);
        }
    }

    scene.releaseRenderResources();
    return passed;
}

} // namespace derivean::application::test
