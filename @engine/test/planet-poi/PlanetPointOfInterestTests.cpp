#include "planet-poi/PlanetPointOfInterestTests.hpp"

#include "planet-poi/fn/ExtractPlanetPointsOfInterest.hpp"
#include "planet-run/schema/Configuration.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <stop_token>

namespace derivean::engine::test {
namespace {

[[nodiscard]] planetRun::Snapshot cloneWithModifiedColumns(
    const planetRun::Snapshot& baseSnapshot, const std::shared_ptr<simulation::planetColumns::PlanetColumns>& columns) {
    auto modifiedSample = std::make_shared<planetRun::PlanetSample>(*baseSnapshot.sample);
    modifiedSample->columns = columns;
    planetRun::Snapshot modifiedSnapshot = baseSnapshot;
    modifiedSnapshot.sample = std::move(modifiedSample);
    return modifiedSnapshot;
}

[[nodiscard]] std::size_t countCategory(const planetPointOfInterest::PlanetPointOfInterestCatalog& catalog,
                                        planetPointOfInterest::PointOfInterestCategory category) noexcept {
    std::size_t count = 0U;
    for (const auto& entry : catalog.pointsOfInterest) {
        if (entry.category == category) {
            ++count;
        }
    }
    return count;
}

[[nodiscard]] std::shared_ptr<simulation::planetColumns::PlanetColumns> makeQuiescentSolidColumns(
    const simulation::planetColumns::PlanetColumns& source, std::uint64_t revisionOffset) {
    auto columns = std::make_shared<simulation::planetColumns::PlanetColumns>(source);
    columns->revision += revisionOffset;
    std::fill(columns->surfaceTemperatureKelvin.begin(), columns->surfaceTemperatureKelvin.end(), 288.0);
    std::fill(columns->crustTemperatureKelvin.begin(), columns->crustTemperatureKelvin.end(), 288.0);
    std::fill(columns->surfaceLiquidFraction.begin(), columns->surfaceLiquidFraction.end(), 0.0);
    std::fill(columns->surfaceHeatFluxWattsPerSquareMeter.begin(), columns->surfaceHeatFluxWattsPerSquareMeter.end(),
              0.06);
    std::fill(columns->maficVolcanicEdificeThicknessMeters.begin(), columns->maficVolcanicEdificeThicknessMeters.end(),
              0.0);
    std::fill(columns->felsicVolcanicEdificeThicknessMeters.begin(),
              columns->felsicVolcanicEdificeThicknessMeters.end(), 0.0);
    std::fill(columns->brittleDamage.begin(), columns->brittleDamage.end(), 0.05);
    std::fill(columns->strainRatePerSecond.begin(), columns->strainRatePerSecond.end(), 0.0);
    std::fill(columns->plateVelocityEastMetersPerSecond.begin(), columns->plateVelocityEastMetersPerSecond.end(), 0.0);
    std::fill(columns->plateVelocityNorthMetersPerSecond.begin(), columns->plateVelocityNorthMetersPerSecond.end(),
              0.0);
    std::fill(columns->elevationMeters.begin(), columns->elevationMeters.end(), 250.0);
    return columns;
}

} // namespace

bool checkPlanetPointsOfInterest() {
    core::WorkQueue workQueue(2U);
    planetRun::Configuration configuration{};
    configuration.seed = 42U;
    configuration.surfaceRefinements = 3U;
    configuration.stepCount = 4568U;
    configuration.targetStep = 0U;

    const auto snapshot = planetRun::PlanetModel::initialize(configuration, 1U, std::stop_token{}, workQueue);
    if (!snapshot || !*snapshot || !(*snapshot)->columns() || !(*snapshot)->columns()->grid) {
        std::fprintf(stderr, "[FAIL] PlanetPointOfInterestTests: PlanetModel::initialize failed\n");
        return false;
    }

    const auto& baseSnapshot = **snapshot;
    const auto& baseColumns = *baseSnapshot.columns();
    const auto& grid = *baseColumns.grid;
    const std::uint32_t cellCount = baseColumns.columnCount();

    // 1. Seeded initial L=3 snapshot produces valid POIs with unit directions, finite metrics, and titles.
    const auto initialCatalog =
        planetPointOfInterest::extractPlanetPointsOfInterest(baseSnapshot, configuration.seed, false);
    if (initialCatalog.pointsOfInterest.empty()) {
        std::fprintf(stderr, "[FAIL] PlanetPointOfInterestTests: expected at least one POI on seeded L=3 planet\n");
        return false;
    }
    for (const auto& item : initialCatalog.pointsOfInterest) {
        const double directionLength =
            std::hypot(item.unitDirection.coordinateX, item.unitDirection.coordinateY, item.unitDirection.coordinateZ);
        if (item.title.empty() || !std::isfinite(item.primaryMetricValue) || std::abs(directionLength - 1.0) > 1.0e-6) {
            std::fprintf(stderr, "[FAIL] PlanetPointOfInterestTests: invalid POI entry\n");
            return false;
        }
    }

    // 2. Uniform magma ocean control: zero Volcano and zero Fault POIs.
    auto magmaOceanColumns = makeQuiescentSolidColumns(baseColumns, 1U);
    std::fill(magmaOceanColumns->surfaceTemperatureKelvin.begin(), magmaOceanColumns->surfaceTemperatureKelvin.end(),
              2'400.0);
    std::fill(magmaOceanColumns->surfaceLiquidFraction.begin(), magmaOceanColumns->surfaceLiquidFraction.end(), 1.0);
    std::fill(magmaOceanColumns->brittleDamage.begin(), magmaOceanColumns->brittleDamage.end(), 0.90);
    std::fill(magmaOceanColumns->strainRatePerSecond.begin(), magmaOceanColumns->strainRatePerSecond.end(), 2.0e-15);
    const auto magmaOceanCatalog = planetPointOfInterest::extractPlanetPointsOfInterest(
        cloneWithModifiedColumns(baseSnapshot, magmaOceanColumns), configuration.seed, false);
    if (countCategory(magmaOceanCatalog, planetPointOfInterest::PointOfInterestCategory::Volcano) != 0U ||
        countCategory(magmaOceanCatalog, planetPointOfInterest::PointOfInterestCategory::Fault) != 0U) {
        std::fprintf(
            stderr, "[FAIL] PlanetPointOfInterestTests: uniform magma ocean unexpectedly emitted Volcano/Fault POIs\n");
        return false;
    }

    // 3. Quiescent solid planet control: zero Volcano and zero Fault POIs.
    const auto quiescentColumns = makeQuiescentSolidColumns(baseColumns, 2U);
    const auto quiescentCatalog = planetPointOfInterest::extractPlanetPointsOfInterest(
        cloneWithModifiedColumns(baseSnapshot, quiescentColumns), configuration.seed, false);
    if (countCategory(quiescentCatalog, planetPointOfInterest::PointOfInterestCategory::Volcano) != 0U ||
        countCategory(quiescentCatalog, planetPointOfInterest::PointOfInterestCategory::Fault) != 0U) {
        std::fprintf(stderr,
                     "[FAIL] PlanetPointOfInterestTests: quiescent planet unexpectedly emitted Volcano/Fault POIs\n");
        return false;
    }

    // 4. Active volcanic centers (constructive edifice + localized eruptive vent) and active fault zones (high brittle
    //    damage + convergent/transform deformation + topographic relief contrast) extract cleanly & deterministically.
    auto activeColumns = makeQuiescentSolidColumns(baseColumns, 3U);
    const auto findColumnNearestDirection = [&](double targetX, double targetY, double targetZ) noexcept {
        std::uint32_t bestIndex = 0U;
        double bestDot = -2.0;
        for (std::uint32_t columnIndex = 0U; columnIndex < cellCount; ++columnIndex) {
            const auto& direction = grid.cellDirections[columnIndex];
            const double alignment =
                direction.coordinateX * targetX + direction.coordinateY * targetY + direction.coordinateZ * targetZ;
            if (alignment > bestDot) {
                bestDot = alignment;
                bestIndex = columnIndex;
            }
        }
        return bestIndex;
    };

    const std::uint32_t shieldColumn = findColumnNearestDirection(1.0, 0.0, 0.0);
    const std::uint32_t eruptiveVentColumn = findColumnNearestDirection(0.0, 1.0, 0.0);
    const std::uint32_t convergentFaultColumn = findColumnNearestDirection(-1.0, 0.0, 0.0);
    const std::uint32_t transformFaultColumn = findColumnNearestDirection(0.0, 0.0, 1.0);

    activeColumns->maficVolcanicEdificeThicknessMeters[shieldColumn] = 2'400.0;
    activeColumns->elevationMeters[shieldColumn] = 3'100.0;
    activeColumns->felsicVolcanicEdificeThicknessMeters[eruptiveVentColumn] = 950.0;
    activeColumns->surfaceLiquidFraction[eruptiveVentColumn] = 0.38;
    activeColumns->surfaceTemperatureKelvin[eruptiveVentColumn] = 1'360.0;
    activeColumns->surfaceHeatFluxWattsPerSquareMeter[eruptiveVentColumn] = 12.0;
    activeColumns->elevationMeters[eruptiveVentColumn] = 2'850.0;

    // Convergent plate boundary belt around convergentFaultColumn with high brittle damage and topographic scarp.
    const double radiusMeters = activeColumns->parameters.referenceRadiusMeters;
    for (std::uint32_t columnIndex = 0U; columnIndex < cellCount; ++columnIndex) {
        const auto& direction = grid.cellDirections[columnIndex];
        if (direction.coordinateX < -0.55) {
            const double latitudeRadians = std::asin(std::clamp(direction.coordinateY, -1.0, 1.0));
            activeColumns->plateVelocityNorthMetersPerSecond[columnIndex] = -1.8e-15 * radiusMeters * latitudeRadians;
        }
    }
    activeColumns->brittleDamage[convergentFaultColumn] = 0.88;
    activeColumns->elevationMeters[convergentFaultColumn] = 2'400.0;
    for (std::uint8_t slot = 0U; slot < grid.cellPolygonVertexCounts[convergentFaultColumn]; ++slot) {
        const std::uint32_t neighbor = grid.cellNeighborIndices[convergentFaultColumn][slot];
        activeColumns->brittleDamage[neighbor] = 0.45;
        activeColumns->elevationMeters[neighbor] = 750.0;
    }

    // Strike-slip transform fault zone around transformFaultColumn.
    activeColumns->brittleDamage[transformFaultColumn] = 0.82;
    activeColumns->strainRatePerSecond[transformFaultColumn] = 1.6e-15;
    activeColumns->elevationMeters[transformFaultColumn] = 1'600.0;

    const auto activeSnapshot = cloneWithModifiedColumns(baseSnapshot, activeColumns);
    const auto activeCatalogFirst =
        planetPointOfInterest::extractPlanetPointsOfInterest(activeSnapshot, configuration.seed, false);
    const auto activeCatalogSecond =
        planetPointOfInterest::extractPlanetPointsOfInterest(activeSnapshot, configuration.seed, false);

    const std::size_t volcanoCount =
        countCategory(activeCatalogFirst, planetPointOfInterest::PointOfInterestCategory::Volcano);
    const std::size_t faultCount =
        countCategory(activeCatalogFirst, planetPointOfInterest::PointOfInterestCategory::Fault);
    bool foundShieldVolcano = false;
    bool foundEruptiveVent = false;
    bool foundConvergentFault = false;
    bool foundTransformFault = false;
    for (const auto& entry : activeCatalogFirst.pointsOfInterest) {
        if (entry.category == planetPointOfInterest::PointOfInterestCategory::Volcano) {
            foundShieldVolcano = foundShieldVolcano || entry.columnIndex == shieldColumn;
            foundEruptiveVent = foundEruptiveVent || entry.columnIndex == eruptiveVentColumn;
        } else if (entry.category == planetPointOfInterest::PointOfInterestCategory::Fault) {
            foundConvergentFault = foundConvergentFault || entry.columnIndex == convergentFaultColumn;
            foundTransformFault = foundTransformFault || entry.columnIndex == transformFaultColumn;
        }
    }
    const bool deterministic =
        activeCatalogFirst.pointsOfInterest.size() == activeCatalogSecond.pointsOfInterest.size() &&
        std::ranges::equal(activeCatalogFirst.pointsOfInterest, activeCatalogSecond.pointsOfInterest,
                           [](const auto& left, const auto& right) {
                               return left.stableIdentifier == right.stableIdentifier && left.title == right.title &&
                                      left.detailSummary == right.detailSummary &&
                                      left.primaryMetricValue == right.primaryMetricValue;
                           });
    if (volcanoCount < 2U || faultCount < 2U || !foundShieldVolcano || !foundEruptiveVent || !foundConvergentFault ||
        !foundTransformFault || !deterministic) {
        std::fprintf(stderr,
                     "[FAIL] PlanetPointOfInterestTests: active Volcano/Fault POI extraction failed "
                     "(volcanoes=%zu faults=%zu shield=%d vent=%d convergent=%d transform=%d deterministic=%d)\n",
                     volcanoCount, faultCount, foundShieldVolcano ? 1 : 0, foundEruptiveVent ? 1 : 0,
                     foundConvergentFault ? 1 : 0, foundTransformFault ? 1 : 0, deterministic ? 1 : 0);
        return false;
    }
    return true;
}

} // namespace derivean::engine::test
