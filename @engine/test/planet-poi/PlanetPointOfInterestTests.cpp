#include "planet-poi/PlanetPointOfInterestTests.hpp"

#include "planet-poi/constant/LandmarkNameDictionary.hpp"
#include "planet-poi/fn/ExtractPlanetPointsOfInterest.hpp"
#include "planet-poi/fn/LayoutAtlasLabels.hpp"
#include "planet-poi/fn/ProjectPointsOfInterest.hpp"
#include "planet-run/service/PlanetRun.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "surface-relief/fn/ReadSurfaceColumnProperties.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <set>
#include <string>
#include <string_view>
#include <thread>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::planetPointOfInterest;

[[nodiscard]] planetRun::Status waitUntilPaused(const planetRun::PlanetRun& run) {
    for (int attempt = 0; attempt < 4000; ++attempt) {
        const auto status = run.read();
        if (status.phase == planetRun::Phase::paused || status.phase == planetRun::Phase::failed) {
            return status;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }
    return run.read();
}

[[nodiscard]] bool verifyCondition(bool condition, const char* message) {
    if (!condition) {
        std::fprintf(stderr, "FAIL planet-poi: %s\n", message);
        return false;
    }
    return true;
}

[[nodiscard]] bool verifyCatalogIntegrity(const PlanetPointOfInterestCatalog& catalog, const char* label) {
    bool valid = true;
    std::set<std::string> seenIdentifiers;
    std::set<std::string> seenTitles;
    for (const auto& point : catalog.pointsOfInterest) {
        valid &= verifyCondition(!point.stableIdentifier.empty(), "POI stableIdentifier must be non-empty");
        valid &= verifyCondition(!point.title.empty(), "POI title must be non-empty");
        valid &= verifyCondition(!point.detailSummary.empty(), "POI detailSummary must be non-empty");
        valid &= verifyCondition(std::isfinite(point.latitudeDegrees) && point.latitudeDegrees >= -90.0 &&
                                     point.latitudeDegrees <= 90.0,
                                 "POI latitude must be finite in [-90, 90]");
        valid &= verifyCondition(std::isfinite(point.longitudeDegrees) && point.longitudeDegrees >= -180.0 &&
                                     point.longitudeDegrees <= 180.0,
                                 "POI longitude must be finite in [-180, 180]");
        valid &= verifyCondition(std::isfinite(point.primaryMetricValue), "POI primaryMetricValue must be finite");
        valid &= verifyCondition(seenIdentifiers.insert(point.stableIdentifier).second,
                                 "POI stableIdentifier must be unique");
        valid &= verifyCondition(seenTitles.insert(point.title).second,
                                 "POI cartographic landmark title must be collision-free on a planet");
    }
    if (!valid) {
        std::fprintf(stderr, "FAIL planet-poi integrity for %s\n", label);
    }
    return valid;
}

} // namespace

bool checkPlanetPointsOfInterest() {
    bool passed = true;

    // 1. Dictionary invariant: >= 140 unique curated root names with zero duplicates.
    {
        std::set<std::string_view> uniqueRoots(landmarkRootNames.begin(), landmarkRootNames.end());
        passed &= verifyCondition(landmarkRootNames.size() >= 140U && uniqueRoots.size() == landmarkRootNames.size(),
                                  "Landmark dictionary must contain >= 140 distinct root names");
    }

    // 2. Seed 42 Year 0 hot planet (real peaks, basins, thermal hotspots, anomalies, deterministic landmark names).
    planetRun::PlanetRun run;
    planetRun::Configuration initialConfiguration{};
    initialConfiguration.seed = 42U;
    initialConfiguration.surfaceRefinements = 3U;
    initialConfiguration.stepCount = 4568U; // 1 Myr per step
    initialConfiguration.targetStep = 0U;
    initialConfiguration.mixingAmplitude = 0.05;
    passed &= verifyCondition(run.start(initialConfiguration).has_value(), "Start Seed 42 Year 0 planet");
    const auto yearZeroStatus = waitUntilPaused(run);
    passed &= verifyCondition(yearZeroStatus.phase == planetRun::Phase::paused && yearZeroStatus.snapshot != nullptr,
                              "Seed 42 Year 0 snapshot available");
    if (!passed) {
        return false;
    }

    const auto yearZeroCatalog = extractPlanetPointsOfInterest(*yearZeroStatus.snapshot, 42U);
    const auto yearZeroRepeated = extractPlanetPointsOfInterest(*yearZeroStatus.snapshot, 42U);
    const auto differentSeedCatalog = extractPlanetPointsOfInterest(*yearZeroStatus.snapshot, 999U);
    passed &= verifyCatalogIntegrity(yearZeroCatalog, "Seed 42 Year 0");
    std::size_t yearZeroVolcanoCount = 0U;
    std::size_t yearZeroPeakCount = 0U;
    std::size_t yearZeroBasinCount = 0U;
    std::size_t yearZeroThermalAnomalyCount = 0U;
    for (const auto& point : yearZeroCatalog.pointsOfInterest) {
        if (point.category == PointOfInterestCategory::Volcano) {
            ++yearZeroVolcanoCount;
        }
        if (point.category == PointOfInterestCategory::Peak) {
            ++yearZeroPeakCount;
        }
        if (point.category == PointOfInterestCategory::Basin) {
            ++yearZeroBasinCount;
        }
        if (point.category == PointOfInterestCategory::Anomaly &&
            point.detailSummary.find("Thermal Anomaly") != std::string::npos) {
            ++yearZeroThermalAnomalyCount;
        }
    }
    passed &=
        verifyCondition(yearZeroVolcanoCount == 0U, "P1 #6: Year 0 (age == 0, 0 eruptions) emits exact 0 Volcano POIs");
    passed &= verifyCondition(yearZeroPeakCount == 0U && yearZeroBasinCount == 0U,
                              "P1 #4: Year 0 flat L_surface sphere emits exact 0 Peak and 0 Basin POIs");
    passed &= verifyCondition(yearZeroThermalAnomalyCount >= 1U,
                              "P1 #6: Year 0 super-solidus hotspots emit strictly under Anomaly as Thermal Anomaly");
    passed &=
        verifyCondition(yearZeroCatalog.pointsOfInterest.size() >= 6U, "Seed 42 Year 0 extracts multiple real POIs");
    passed &= verifyCondition(yearZeroCatalog.pointsOfInterest.size() == yearZeroRepeated.pointsOfInterest.size(),
                              "Deterministic POI extraction count matches on repeat");
    bool titlesMatchSameSeed = true;
    std::size_t namedYearZeroCount = 0U;
    std::size_t differentTitleCount = 0U;
    for (std::size_t index = 0U; index < yearZeroCatalog.pointsOfInterest.size(); ++index) {
        if (yearZeroCatalog.pointsOfInterest[index].title != yearZeroRepeated.pointsOfInterest[index].title) {
            titlesMatchSameSeed = false;
        }
        if (yearZeroCatalog.pointsOfInterest[index].isNamedLandmark) {
            ++namedYearZeroCount;
        }
        if (index < differentSeedCatalog.pointsOfInterest.size() &&
            yearZeroCatalog.pointsOfInterest[index].title != differentSeedCatalog.pointsOfInterest[index].title) {
            ++differentTitleCount;
        }
    }
    passed &= verifyCondition(titlesMatchSameSeed, "Same seed yields identical deterministic landmark names");
    passed &= verifyCondition(differentTitleCount > 0U, "Different seed yields distinct landmark names");
    passed &= verifyCondition(namedYearZeroCount >= 3U && namedYearZeroCount <= 16U,
                              "Prominence threshold yields curated named landmark set");

    // 3. Evolve Seed 42 (real tectonic stepping) -> verify tectonic faults & volcanic/thermal POIs extracted cleanly.
    passed &= verifyCondition(run.advance(2U).has_value(), "Advance Seed 42 2 Myr with tectonics");
    const auto evolvedStatus = waitUntilPaused(run);
    passed &= verifyCondition(evolvedStatus.phase == planetRun::Phase::paused && evolvedStatus.snapshot != nullptr,
                              "Seed 42 evolved snapshot available");
    if (!passed) {
        return false;
    }
    const auto evolvedCatalog = extractPlanetPointsOfInterest(*evolvedStatus.snapshot, 42U);
    passed &= verifyCatalogIntegrity(evolvedCatalog, "Seed 42 evolved");
    std::size_t peakCount = 0U;
    std::size_t basinCount = 0U;
    std::size_t volcanoCount = 0U;
    std::size_t faultCount = 0U;
    std::size_t anomalyCount = 0U;
    for (const auto& point : evolvedCatalog.pointsOfInterest) {
        switch (point.category) {
        case PointOfInterestCategory::Peak:
            ++peakCount;
            break;
        case PointOfInterestCategory::Basin:
            ++basinCount;
            break;
        case PointOfInterestCategory::Volcano:
            ++volcanoCount;
            if (point.detailSummary.starts_with("Active") &&
                evolvedStatus.snapshot->sample->continuation.morphologyMemory) {
                const auto& memoryColumns = evolvedStatus.snapshot->sample->continuation.morphologyMemory->columns;
                const double ventTemperature = point.columnIndex < memoryColumns.size()
                                                   ? memoryColumns[point.columnIndex].volcanicVentTemperatureKelvin
                                                   : 0.0;
                const double columnSkinTemperature =
                    surfaceExplorer::readSurfaceColumnProperties(*evolvedStatus.snapshot, point.columnIndex)
                        .temperatureKelvin;
                passed &=
                    verifyCondition(std::max(ventTemperature, columnSkinTemperature) >= 700.0,
                                    "Audit #4: Atlas Active volcano label requires vent or skin temperature >= 700 K");
            }
            break;
        case PointOfInterestCategory::Fault:
            ++faultCount;
            break;
        case PointOfInterestCategory::Anomaly:
            ++anomalyCount;
            break;
        }
    }
    std::printf(
        "[planet-poi-test] Seed42 evolved counts: total=%zu volcano=%zu fault=%zu peak=%zu basin=%zu anomaly=%zu\n",
        evolvedCatalog.pointsOfInterest.size(), volcanoCount, faultCount, peakCount, basinCount, anomalyCount);
    passed &= verifyCondition(peakCount >= 1U && basinCount >= 1U && anomalyCount >= 1U,
                              "Evolved planet mines real peaks, basins, and anomalies");
    if (evolvedStatus.snapshot->tectonicSurface != nullptr) {
        bool anyActiveFaultInSnapshot = false;
        for (const auto& column : evolvedStatus.snapshot->tectonicSurface->columns) {
            if (column.faultRegime != simulation::crustalTectonics::FaultRegime::none &&
                column.deviatoricStressPascals > 0.0) {
                anyActiveFaultInSnapshot = true;
                break;
            }
        }
        if (anyActiveFaultInSnapshot) {
            passed &= verifyCondition(faultCount >= 1U, "Active tectonic faults mined when present in snapshot");
        }
    }

    // 4. Spherically symmetric flat planet (mixingAmplitude = 0): filters out insignificant noise cleanly.
    planetRun::Configuration flatConfiguration{};
    flatConfiguration.seed = 42U;
    flatConfiguration.surfaceRefinements = 2U;
    flatConfiguration.stepCount = 10U;
    flatConfiguration.targetStep = 0U;
    flatConfiguration.mixingAmplitude = 0.0;
    passed &= verifyCondition(run.start(flatConfiguration).has_value(), "Start flat symmetric planet");
    const auto flatStatus = waitUntilPaused(run);
    passed &= verifyCondition(flatStatus.phase == planetRun::Phase::paused && flatStatus.snapshot != nullptr,
                              "Flat planet snapshot available");
    if (flatStatus.snapshot) {
        const auto flatCatalog = extractPlanetPointsOfInterest(*flatStatus.snapshot, 42U);
        passed &= verifyCondition(flatCatalog.pointsOfInterest.empty(),
                                  "Uniform flat symmetric planet emits zero synthetic noise POIs");
    }

    // 5. Screen-space clustering: nearby POIs merge at zoom=1.0 and split apart at zoom=4.0;
    //    3D orbital globe hides back-hemisphere POIs cleanly when dot(dir, camDir) <= 0.08.
    PlanetPointOfInterestCatalog syntheticClusterCatalog{};
    syntheticClusterCatalog.pointsOfInterest = {
        PlanetPointOfInterest{
            .stableIdentifier = "volcano-1",
            .category = PointOfInterestCategory::Volcano,
            .title = "Pyros Caldera",
            .detailSummary = "1 550 K · 45% melt",
            .unitDirection = {std::cos(0.0), 0.0, 0.0},
            .latitudeDegrees = 0.0,
            .longitudeDegrees = 0.0,
            .prominenceScore = 2.0,
            .columnIndex = 1U,
            .isNamedLandmark = true,
        },
        PlanetPointOfInterest{
            .stableIdentifier = "peak-2",
            .category = PointOfInterestCategory::Peak,
            .title = "Valdris Massif",
            .detailSummary = "+9.2 km",
            .unitDirection = {std::cos(5.0 * std::numbers::pi / 180.0), 0.0, -std::sin(5.0 * std::numbers::pi / 180.0)},
            .latitudeDegrees = 0.0,
            .longitudeDegrees = 5.0,
            .prominenceScore = 1.8,
            .columnIndex = 2U,
            .isNamedLandmark = true,
        },
        PlanetPointOfInterest{
            .stableIdentifier = "basin-3",
            .category = PointOfInterestCategory::Basin,
            .title = "Morven Rift",
            .detailSummary = "-6.4 km",
            .unitDirection = {-1.0, 0.0, 0.0},
            .latitudeDegrees = 0.0,
            .longitudeDegrees = 180.0,
            .prominenceScore = 1.6,
            .columnIndex = 3U,
            .isNamedLandmark = true,
        },
    };
    syntheticClusterCatalog.pointsOfInterest[0].unitDirection = {1.0, 0.0, 0.0};

    PointOfInterestFilter allEnabled{};
    planetView::View flatZoomOne{};
    flatZoomOne.flatMap = true;
    flatZoomOne.flatZoom = 1.0;
    const auto projectedZoomOne =
        projectPointsOfInterest(syntheticClusterCatalog, allEnabled, flatZoomOne, 1280.0, 720.0);
    const auto clustersZoomOne = clusterProjectedPointsOfInterest(projectedZoomOne, syntheticClusterCatalog, 38.0);
    const bool mergedAtZoomOne = std::ranges::any_of(clustersZoomOne, [](const PointOfInterestCluster& cluster) {
        return cluster.memberIndices.size() == 2U && cluster.primaryCategory == PointOfInterestCategory::Volcano;
    });
    passed &= verifyCondition(mergedAtZoomOne, "Nearby POIs merge into numbered Volcano-priority cluster at zoom=1.0");

    planetView::View flatZoomFour = flatZoomOne;
    flatZoomFour.flatZoom = 4.0;
    const auto projectedZoomFour =
        projectPointsOfInterest(syntheticClusterCatalog, allEnabled, flatZoomFour, 1280.0, 720.0);
    const auto clustersZoomFour = clusterProjectedPointsOfInterest(projectedZoomFour, syntheticClusterCatalog, 38.0);
    passed &= verifyCondition(clustersZoomFour.size() == 2U && clustersZoomFour[0].memberIndices.size() == 1U &&
                                  clustersZoomFour[1].memberIndices.size() == 1U,
                              "Zooming in to flatZoom=4.0 splits merged cluster into separate individual pins");

    // Seamless longitude wrap across +/-180 deg when centered at +175 deg.
    planetView::View wrappedView = flatZoomOne;
    wrappedView.flatCenterLongitudeRadians = 175.0 * std::numbers::pi / 180.0;
    const auto wrappedProjected =
        projectPointsOfInterest(syntheticClusterCatalog, allEnabled, wrappedView, 1280.0, 720.0);
    const bool antimeridianVisible = std::ranges::any_of(wrappedProjected, [](const ProjectedPointOfInterest& item) {
        return item.catalogIndex == 2U && item.normalizedHorizontal > 0.45 && item.normalizedHorizontal < 0.60;
    });
    passed &=
        verifyCondition(antimeridianVisible, "Flat map projects +/-180 deg antimeridian POI seamlessly near center");

    // 3D orbital globe hides back-hemisphere POI (-X when camera faces +X).
    const planetView::View orbitalPrimeMeridian = planetView::resetViewCamera(planetView::View{});
    const auto orbitalProjected =
        projectPointsOfInterest(syntheticClusterCatalog, allEnabled, orbitalPrimeMeridian, 1280.0, 720.0);
    const bool frontVisible = std::ranges::any_of(orbitalProjected, [](const ProjectedPointOfInterest& item) {
        return item.catalogIndex == 0U;
    });
    const bool backHidden = std::ranges::none_of(orbitalProjected, [](const ProjectedPointOfInterest& item) {
        return item.catalogIndex == 2U;
    });
    passed &=
        verifyCondition(frontVisible && backHidden, "3D globe shows front-hemisphere POI and hides back hemisphere");

    // Atlas label layout: never produces overlapping rectangles.
    const auto evolvedProjected = projectPointsOfInterest(evolvedCatalog, allEnabled, flatZoomOne, 1280.0, 720.0);
    const auto labels = layoutAtlasLabels(evolvedProjected, evolvedCatalog, 1280.0, 720.0);
    passed &= verifyCondition(!labels.empty(), "Atlas label layout places prominent landmark labels");
    bool anyOverlap = false;
    for (std::size_t firstIndex = 0U; firstIndex < labels.size(); ++firstIndex) {
        for (std::size_t secondIndex = firstIndex + 1U; secondIndex < labels.size(); ++secondIndex) {
            const auto& first = labels[firstIndex];
            const auto& second = labels[secondIndex];
            if (first.screenLeftPixels < second.screenLeftPixels + second.widthPixels &&
                first.screenLeftPixels + first.widthPixels > second.screenLeftPixels &&
                first.screenTopPixels < second.screenTopPixels + second.heightPixels &&
                first.screenTopPixels + first.heightPixels > second.screenTopPixels) {
                anyOverlap = true;
            }
        }
    }
    passed &= verifyCondition(!anyOverlap, "Atlas label layout guarantees zero overlapping labels");

    // 6. P1 #4 Atlas vs player-landing elevation parity across BOTH L=4/L=6 and L=5/L=7 at t=0 and t=1 Myr.
    for (const std::uint32_t mantleLevel : {4U, 5U}) {
        planetRun::Configuration parityConfiguration{};
        parityConfiguration.seed = 42U;
        parityConfiguration.surfaceRefinements = mantleLevel;
        parityConfiguration.stepCount = 4568U;
        parityConfiguration.targetStep = 0U;
        parityConfiguration.mixingAmplitude = 0.05;
        passed &= verifyCondition(run.start(parityConfiguration).has_value(), "Start P1 #4 parity planet at t=0");
        const auto zeroStatus = waitUntilPaused(run);
        passed &= verifyCondition(zeroStatus.phase == planetRun::Phase::paused && zeroStatus.snapshot != nullptr,
                                  "P1 #4 t=0 snapshot available");
        if (!zeroStatus.snapshot) {
            return false;
        }
        const auto zeroCatalog = extractPlanetPointsOfInterest(*zeroStatus.snapshot, 42U);
        std::size_t zeroTopographicCount = 0U;
        for (const auto& point : zeroCatalog.pointsOfInterest) {
            if (point.category == PointOfInterestCategory::Peak || point.category == PointOfInterestCategory::Basin) {
                ++zeroTopographicCount;
            }
        }
        passed &= verifyCondition(zeroTopographicCount == 0U,
                                  "P1 #4: t=0 flat sphere emits exact 0 Peak/Basin POIs on L=4/L=6 and L=5/L=7");

        passed &= verifyCondition(run.advance(1U).has_value(), "Advance P1 #4 parity planet to 1 Myr");
        const auto oneMyrStatus = waitUntilPaused(run);
        passed &= verifyCondition(oneMyrStatus.phase == planetRun::Phase::paused && oneMyrStatus.snapshot != nullptr,
                                  "P1 #4 1 Myr snapshot available");
        if (!oneMyrStatus.snapshot) {
            return false;
        }
        const auto oneMyrCatalog = extractPlanetPointsOfInterest(*oneMyrStatus.snapshot, 42U);
        const auto oneMyrRelief = surfaceExplorer::prepareSurfaceRelief(*oneMyrStatus.snapshot);
        passed &= verifyCondition(oneMyrRelief != nullptr, "Prepare surface relief for P1 #4 parity check");
        if (!oneMyrRelief) {
            return false;
        }
        const double radiusMeters = oneMyrStatus.snapshot->reference.meanSurfaceRadiusMeters;
        double maximumElevationDiscrepancyMeters = 0.0;
        double highestPeakMeters = -1.0e9;
        double lowestBasinMeters = 1.0e9;
        std::size_t checkedTopographicCount = 0U;
        for (const auto& point : oneMyrCatalog.pointsOfInterest) {
            if (point.category != PointOfInterestCategory::Peak && point.category != PointOfInterestCategory::Basin) {
                continue;
            }
            const auto explorer = surfaceExplorer::placeSurfaceExplorer(
                {point.unitDirection.coordinateX, point.unitDirection.coordinateY, point.unitDirection.coordinateZ});
            const double landingFeetElevationMeters =
                surfaceExplorer::readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, oneMyrRelief.get());
            const double discrepancyMeters = std::abs(point.primaryMetricValue - landingFeetElevationMeters);
            maximumElevationDiscrepancyMeters = std::max(maximumElevationDiscrepancyMeters, discrepancyMeters);
            if (point.category == PointOfInterestCategory::Peak) {
                highestPeakMeters = std::max(highestPeakMeters, point.primaryMetricValue);
            } else {
                lowestBasinMeters = std::min(lowestBasinMeters, point.primaryMetricValue);
            }
            ++checkedTopographicCount;
        }
        std::printf(
            "[planet-poi-test] P1 #4 parity L=%u/L=%u t=0 topo=%zu | t=1Myr topo=%zu peak=%+.2f m basin=%+.2f m "
            "max|Atlas-landing|=%.4f m\n",
            mantleLevel, mantleLevel + 2U, zeroTopographicCount, checkedTopographicCount, highestPeakMeters,
            lowestBasinMeters, maximumElevationDiscrepancyMeters);
        passed &= verifyCondition(
            checkedTopographicCount > 0U && maximumElevationDiscrepancyMeters <= 0.125001,
            "P1 #4: Every Atlas Peak & Basin elevation matches player landing feet within <= 0.125 m voxel rounding");
    }

    return passed;
}

} // namespace derivean::engine::test
