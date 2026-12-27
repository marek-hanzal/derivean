// Cohesive planetary point-of-interest extraction, magma-ocean suppression, active edifice/fault classification, and
// empty/non-finite/oversized column span guard test suite (292 lines).
#include "planet-poi/PlanetPointOfInterestTests.hpp"

#include "planet-poi/fn/ExtractPlanetPointsOfInterest.hpp"
#include "planet-poi/fn/InternalPointOfInterestScoring.hpp"
#include "planet-run/schema/Configuration.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <limits>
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
    const std::uint32_t pureVentColumn = findColumnNearestDirection(0.0, -1.0, 0.0);
    const std::uint32_t convergentFaultColumn = findColumnNearestDirection(-1.0, 0.0, 0.0);
    const std::uint32_t transformFaultColumn = findColumnNearestDirection(0.0, 0.0, 1.0);

    // High-relief intact shield edifice (2,850 m relief contrast, low damage): Volcano POI, never a Fault POI.
    activeColumns->maficVolcanicEdificeThicknessMeters[shieldColumn] = 2'400.0;
    activeColumns->elevationMeters[shieldColumn] = 3'100.0;
    activeColumns->felsicVolcanicEdificeThicknessMeters[eruptiveVentColumn] = 950.0;
    activeColumns->surfaceLiquidFraction[eruptiveVentColumn] = 0.38;
    activeColumns->surfaceTemperatureKelvin[eruptiveVentColumn] = 1'360.0;
    activeColumns->surfaceHeatFluxWattsPerSquareMeter[eruptiveVentColumn] = 12.0;
    activeColumns->elevationMeters[eruptiveVentColumn] = 2'850.0;

    // Pure edifice-free localized magmatic vent (zero mafic/felsic edifice, active melt + high surface temperature).
    activeColumns->surfaceLiquidFraction[pureVentColumn] = 0.28;
    activeColumns->surfaceTemperatureKelvin[pureVentColumn] = 1'280.0;
    activeColumns->surfaceHeatFluxWattsPerSquareMeter[pureVentColumn] = 9.0;

    // Disjoint convergent belt around convergentFaultColumn and strike-slip shear belt around transformFaultColumn.
    const double radiusMeters = activeColumns->parameters.referenceRadiusMeters;
    for (std::uint32_t columnIndex = 0U; columnIndex < cellCount; ++columnIndex) {
        const auto& direction = grid.cellDirections[columnIndex];
        const double latitudeRadians = std::asin(std::clamp(direction.coordinateY, -1.0, 1.0));
        if (direction.coordinateX < -0.75) {
            activeColumns->plateVelocityNorthMetersPerSecond[columnIndex] = -1.8e-15 * radiusMeters * latitudeRadians;
        } else if (direction.coordinateZ > 0.75) {
            activeColumns->plateVelocityEastMetersPerSecond[columnIndex] = 2.4e-15 * radiusMeters * latitudeRadians;
        }
    }
    activeColumns->brittleDamage[convergentFaultColumn] = 0.88;
    activeColumns->elevationMeters[convergentFaultColumn] = 2'400.0;
    for (std::uint8_t slot = 0U; slot < grid.cellPolygonVertexCounts[convergentFaultColumn]; ++slot) {
        const std::uint32_t neighbor = grid.cellNeighborIndices[convergentFaultColumn][slot];
        activeColumns->brittleDamage[neighbor] = 0.45;
        activeColumns->elevationMeters[neighbor] = 750.0;
    }
    activeColumns->brittleDamage[transformFaultColumn] = 0.82;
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
    bool foundPureVent = false;
    bool foundConvergentFault = false;
    bool foundTransformFault = false;
    bool shieldClassifiedAsFault = false;
    for (const auto& entry : activeCatalogFirst.pointsOfInterest) {
        if (entry.category == planetPointOfInterest::PointOfInterestCategory::Volcano) {
            foundShieldVolcano = foundShieldVolcano || entry.columnIndex == shieldColumn;
            foundEruptiveVent = foundEruptiveVent || entry.columnIndex == eruptiveVentColumn;
            foundPureVent = foundPureVent ||
                            (entry.columnIndex == pureVentColumn && entry.detailSummary.starts_with("Magmatic vent"));
        } else if (entry.category == planetPointOfInterest::PointOfInterestCategory::Fault) {
            foundConvergentFault = foundConvergentFault || (entry.columnIndex == convergentFaultColumn &&
                                                            entry.detailSummary.starts_with("Convergent fault"));
            foundTransformFault = foundTransformFault || (entry.columnIndex == transformFaultColumn &&
                                                          entry.detailSummary.starts_with("Transform fault"));
            shieldClassifiedAsFault = shieldClassifiedAsFault || entry.columnIndex == shieldColumn;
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

    // 5. Scoring helpers reject empty/null-grid columns and non-finite inputs.
    const std::vector<double> nonFiniteSamples{std::numeric_limits<double>::quiet_NaN(),
                                               std::numeric_limits<double>::infinity()};
    simulation::planetColumns::PlanetColumns emptyColumns{};
    std::vector<planetPointOfInterest::detail::MagmaticActivitySummary> emptyMagmatic;
    std::vector<planetPointOfInterest::detail::BrittleFaultZoneSummary> emptyFaults;
    const bool guardsValid =
        planetPointOfInterest::detail::readColumnDouble(nonFiniteSamples, 0U) == 0.0 &&
        planetPointOfInterest::detail::readColumnDouble(nonFiniteSamples, 1U) == 0.0 &&
        planetPointOfInterest::detail::computeMagmaticCenterScores(emptyColumns, emptyMagmatic).empty() &&
        planetPointOfInterest::detail::computeBrittleFaultZoneScores(emptyColumns, emptyFaults).empty();

    // 6. Empty or non-finite (NaN/inf) temperature and elevation column arrays stay UB-free with finite outputs.
    auto emptySpanColumns = makeQuiescentSolidColumns(baseColumns, 4U);
    emptySpanColumns->surfaceTemperatureKelvin.clear();
    emptySpanColumns->elevationMeters.clear();
    const auto emptySpanCatalog = planetPointOfInterest::extractPlanetPointsOfInterest(
        cloneWithModifiedColumns(baseSnapshot, emptySpanColumns), configuration.seed, false);
    auto nonFiniteFieldColumns = makeQuiescentSolidColumns(baseColumns, 5U);
    nonFiniteFieldColumns->surfaceTemperatureKelvin[0U] = std::numeric_limits<double>::quiet_NaN();
    nonFiniteFieldColumns->surfaceTemperatureKelvin[1U] = std::numeric_limits<double>::infinity();
    nonFiniteFieldColumns->surfaceTemperatureKelvin[2U] = 650.0;
    nonFiniteFieldColumns->elevationMeters[0U] = std::numeric_limits<double>::quiet_NaN();
    nonFiniteFieldColumns->elevationMeters[1U] = -std::numeric_limits<double>::infinity();
    nonFiniteFieldColumns->elevationMeters[2U] = 1'200.0;
    const auto nonFiniteFieldCatalog = planetPointOfInterest::extractPlanetPointsOfInterest(
        cloneWithModifiedColumns(baseSnapshot, nonFiniteFieldColumns), configuration.seed, false);
    bool nonFiniteOutputsFinite = true;
    for (const auto& entry : nonFiniteFieldCatalog.pointsOfInterest) {
        if (!std::isfinite(entry.primaryMetricValue) || !std::isfinite(entry.prominenceScore)) {
            nonFiniteOutputsFinite = false;
        }
    }
    auto oversizedSpanColumns = makeQuiescentSolidColumns(baseColumns, 6U);
    oversizedSpanColumns->surfaceTemperatureKelvin.push_back(10'000.0);
    oversizedSpanColumns->elevationMeters.push_back(50'000.0);
    const auto oversizedSpanCatalog = planetPointOfInterest::extractPlanetPointsOfInterest(
        cloneWithModifiedColumns(baseSnapshot, oversizedSpanColumns), configuration.seed, false);
    const bool spanSafetyValid =
        countCategory(emptySpanCatalog, planetPointOfInterest::PointOfInterestCategory::Anomaly) == 0U &&
        countCategory(emptySpanCatalog, planetPointOfInterest::PointOfInterestCategory::Peak) == 0U &&
        countCategory(emptySpanCatalog, planetPointOfInterest::PointOfInterestCategory::Basin) == 0U &&
        countCategory(oversizedSpanCatalog, planetPointOfInterest::PointOfInterestCategory::Anomaly) == 0U &&
        countCategory(oversizedSpanCatalog, planetPointOfInterest::PointOfInterestCategory::Peak) == 0U &&
        countCategory(oversizedSpanCatalog, planetPointOfInterest::PointOfInterestCategory::Basin) == 0U &&
        nonFiniteOutputsFinite &&
        countCategory(nonFiniteFieldCatalog, planetPointOfInterest::PointOfInterestCategory::Anomaly) >= 1U &&
        countCategory(nonFiniteFieldCatalog, planetPointOfInterest::PointOfInterestCategory::Peak) >= 1U;

    if (volcanoCount < 3U || faultCount < 2U || !foundShieldVolcano || !foundEruptiveVent || !foundPureVent ||
        !foundConvergentFault || !foundTransformFault || shieldClassifiedAsFault || !deterministic || !guardsValid ||
        !spanSafetyValid) {
        std::fprintf(stderr,
                     "[FAIL] PlanetPointOfInterestTests: active Volcano/Fault POI failed (volcanoes=%zu faults=%zu "
                     "shield=%d vent=%d pure=%d convergent=%d transform=%d shieldFault=%d deterministic=%d guards=%d "
                     "spanSafe=%d)\n",
                     volcanoCount, faultCount, foundShieldVolcano ? 1 : 0, foundEruptiveVent ? 1 : 0,
                     foundPureVent ? 1 : 0, foundConvergentFault ? 1 : 0, foundTransformFault ? 1 : 0,
                     shieldClassifiedAsFault ? 1 : 0, deterministic ? 1 : 0, guardsValid ? 1 : 0,
                     spanSafetyValid ? 1 : 0);
        return false;
    }
    return true;
}

} // namespace derivean::engine::test
