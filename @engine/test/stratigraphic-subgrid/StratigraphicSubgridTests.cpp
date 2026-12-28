#include "stratigraphic-subgrid/StratigraphicSubgridTests.hpp"

#include "arithmetic/fn/ExactSum.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "mesoscale-incision/fn/EvaluateHorizonMaterialProperties.hpp"
#include "stratigraphic-subgrid/StratigraphicSubgridTestFixture.hpp"
#include "stratigraphic-subgrid/fn/BuildStratigraphicInventorySubgrid.hpp"
#include "stratigraphic-subgrid/fn/ConvertStratigraphicSubgridToMesoscale.hpp"
#include "stratigraphic-subgrid/fn/DisaggregateColumnStratigraphyWeights.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <numbers>
#include <vector>

namespace derivean::engine::test {

[[nodiscard]] bool verifyMesoscaleEndToEndStratifiedCoupling();
[[nodiscard]] bool verifyStratigraphicWindowInvarianceAndMultiLevelCoverage();
[[nodiscard]] bool verifyMesoscaleReviewRegressions();

namespace {

using namespace derivean::engine::stratigraphicSubgrid;
using namespace derivean::simulation::columnStratigraphy;
using namespace derivean::simulation::planetColumns;

[[nodiscard]] double computeExactDoubleSum(const std::vector<double>& values) noexcept {
    double sum = 0.0;
    double residual = 0.0;
    for (const double value : values) {
        const auto [nextSum, roundingError] = core::exactSum(sum, value);
        sum = nextSum;
        residual += roundingError;
    }
    return sum + residual;
}

[[nodiscard]] bool verifyClosedPartitionConservationAndDeterminism() {
    const PlanetColumns columns = detail::buildMultiHorizonStratifiedColumnsFixture();
    const std::array<std::uint32_t, 4U> targetColumns{12U, 45U, 128U, 210U};

    core::WorkQueue fourThreadQueue(4U);
    const StratigraphicInventorySubgrid singleThreadPartition =
        buildClosedColumnStratigraphicPartition(columns, targetColumns, 8'000.0, 9001U, nullptr);
    const StratigraphicInventorySubgrid fourThreadPartition =
        buildClosedColumnStratigraphicPartition(columns, targetColumns, 8'000.0, 9001U, &fourThreadQueue);

    if (singleThreadPartition.cells.size() < 40U ||
        singleThreadPartition.cells.size() != fourThreadPartition.cells.size() ||
        singleThreadPartition.conservationReport.hasNegativeMassViolation ||
        singleThreadPartition.conservationReport.hasSubpartitionViolation ||
        !(singleThreadPartition.conservationReport.maximumSolidConstituentRelativeError < 1.0e-13) ||
        !(singleThreadPartition.conservationReport.maximumPoreFluidRelativeError < 1.0e-13)) {
        std::printf("[StratigraphicSubgrid] FAIL: closed partition report solidErr=%.3e fluidErr=%.3e neg=%d sub=%d\n",
                    singleThreadPartition.conservationReport.maximumSolidConstituentRelativeError,
                    singleThreadPartition.conservationReport.maximumPoreFluidRelativeError,
                    singleThreadPartition.conservationReport.hasNegativeMassViolation ? 1 : 0,
                    singleThreadPartition.conservationReport.hasSubpartitionViolation ? 1 : 0);
        return false;
    }

    // Independently verify sum_{i in sub(C)} m_{c,u,i} A_i == M_{c,u,C} A_C and non-trivial spatial variation.
    double independentMaximumError = 0.0;
    double maximumCoarseRatio = 1.0;
    for (const std::uint32_t columnIndex : targetColumns) {
        const double parentArea = columns.grid->cellAreasSquareMeters[columnIndex];
        for (std::uint32_t unitIndex = 0U; unitIndex < 5U; ++unitIndex) {
            const StratigraphicHorizonUnit parentUnit =
                readStratigraphicHorizonUnit(columns.stratigraphy, columnIndex, unitIndex);
            std::array<std::vector<double>, 8U> massTerms{};
            double minimumCoarse = 1.0e30;
            double maximumCoarse = 0.0;
            for (const auto& cell : singleThreadPartition.cells) {
                if (cell.parentColumnIndex != columnIndex) {
                    continue;
                }
                const auto& horizon = cell.horizons[unitIndex];
                const double area = cell.subcellAreaSquareMeters;
                massTerms[0U].push_back(horizon.maficSilicateMassPerAreaKilogramsPerSquareMeter * area);
                massTerms[1U].push_back(horizon.felsicSilicateMassPerAreaKilogramsPerSquareMeter * area);
                massTerms[2U].push_back(horizon.coarseClasticMassPerAreaKilogramsPerSquareMeter * area);
                massTerms[3U].push_back(horizon.fineClasticMassPerAreaKilogramsPerSquareMeter * area);
                massTerms[4U].push_back(horizon.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter * area);
                massTerms[5U].push_back(horizon.evaporiteMassPerAreaKilogramsPerSquareMeter * area);
                massTerms[6U].push_back(horizon.surfaceIronMassPerAreaKilogramsPerSquareMeter * area);
                massTerms[7U].push_back(horizon.poreFluid.carrierFluidMassPerAreaKilogramsPerSquareMeter * area);
                if (unitIndex == 2U) {
                    minimumCoarse = std::min(minimumCoarse, horizon.coarseClasticMassPerAreaKilogramsPerSquareMeter);
                    maximumCoarse = std::max(maximumCoarse, horizon.coarseClasticMassPerAreaKilogramsPerSquareMeter);
                }
            }
            if (unitIndex == 2U && minimumCoarse > 0.0) {
                maximumCoarseRatio = std::max(maximumCoarseRatio, maximumCoarse / minimumCoarse);
            }
            const std::array<double, 8U> expectedDensities{
                parentUnit.maficSilicateMassPerAreaKilogramsPerSquareMeter,
                parentUnit.felsicSilicateMassPerAreaKilogramsPerSquareMeter,
                parentUnit.coarseClasticMassPerAreaKilogramsPerSquareMeter,
                parentUnit.fineClasticMassPerAreaKilogramsPerSquareMeter,
                parentUnit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter,
                parentUnit.evaporiteMassPerAreaKilogramsPerSquareMeter,
                parentUnit.surfaceIronMassPerAreaKilogramsPerSquareMeter,
                parentUnit.poreFluidMassPerAreaKilogramsPerSquareMeter,
            };
            for (std::size_t slot = 0U; slot < 8U; ++slot) {
                const double expectedMass = expectedDensities[slot] * parentArea;
                if (expectedMass > 0.0) {
                    const double actualMass = computeExactDoubleSum(massTerms[slot]);
                    independentMaximumError =
                        std::max(independentMaximumError, std::abs(actualMass - expectedMass) / expectedMass);
                }
            }
        }
    }

    // 1T == 4T bitwise determinism check across regional subgrid.
    const glm::dvec3 windowCenter = glm::normalize(glm::dvec3{0.6, 0.7, 0.35});
    const StratigraphicInventorySubgrid regionalOneThread = buildRegionalStratigraphicSubgrid(
        columns, windowCenter, StratigraphicSubgridBuildParameters{.windowSpanMeters = 32'000.0, .workQueue = nullptr});
    const StratigraphicInventorySubgrid regionalFourThread = buildRegionalStratigraphicSubgrid(
        columns, windowCenter,
        StratigraphicSubgridBuildParameters{.windowSpanMeters = 32'000.0, .workQueue = &fourThreadQueue});
    bool bitwiseIdentical = regionalOneThread.cells.size() == regionalFourThread.cells.size();
    for (std::size_t index = 0U; index < regionalOneThread.cells.size() && bitwiseIdentical; ++index) {
        for (std::uint32_t unitIndex = 0U; unitIndex < 5U; ++unitIndex) {
            const auto& left = regionalOneThread.cells[index].horizons[unitIndex];
            const auto& right = regionalFourThread.cells[index].horizons[unitIndex];
            if (std::bit_cast<std::uint64_t>(left.coarseClasticMassPerAreaKilogramsPerSquareMeter) !=
                    std::bit_cast<std::uint64_t>(right.coarseClasticMassPerAreaKilogramsPerSquareMeter) ||
                std::bit_cast<std::uint64_t>(left.poreFluid.carrierFluidMassPerAreaKilogramsPerSquareMeter) !=
                    std::bit_cast<std::uint64_t>(right.poreFluid.carrierFluidMassPerAreaKilogramsPerSquareMeter)) {
                bitwiseIdentical = false;
                break;
            }
        }
    }

    // Lagrangian plate-translation coherence: geodesic plate translation carrying cellMaterialOrigin
    // leaves co-translated Lagrangian coordinates invariant within float32 origin precision (< 1e-6).
    PlanetColumns rotatedColumns = columns;
    const std::uint32_t testColumn = 12U;
    const auto& rawCenter = columns.grid->cellDirections[testColumn];
    const glm::dvec3 originalCenter =
        glm::normalize(glm::dvec3{rawCenter.coordinateX, rawCenter.coordinateY, rawCenter.coordinateZ});
    const glm::dvec3 originalProbe = glm::normalize(originalCenter + glm::dvec3{0.004, -0.002, 0.003});
    const double angleRadians = 15.0 * (std::numbers::pi / 180.0);
    const glm::dvec3 geodesicAxis = glm::normalize(glm::cross(originalCenter, glm::dvec3{0.0, 1.0, 0.0}));
    const auto translateAlongGeodesic = [&](const glm::dvec3& vector) noexcept -> glm::dvec3 {
        const double cosineAngle = std::cos(angleRadians);
        const double sineAngle = std::sin(angleRadians);
        return vector * cosineAngle + glm::cross(geodesicAxis, vector) * sineAngle +
               geodesicAxis * glm::dot(geodesicAxis, vector) * (1.0 - cosineAngle);
    };
    const glm::dvec3 shiftedOrigin = translateAlongGeodesic(originalCenter);
    rotatedColumns.impactCraters.cellMaterialOriginX[testColumn] = static_cast<float>(shiftedOrigin.x);
    rotatedColumns.impactCraters.cellMaterialOriginY[testColumn] = static_cast<float>(shiftedOrigin.y);
    rotatedColumns.impactCraters.cellMaterialOriginZ[testColumn] = static_cast<float>(shiftedOrigin.z);
    const glm::dvec3 mappedProbe = computeLagrangianSubcellDirection(rotatedColumns, testColumn, originalProbe);
    const double lagrangianTransportError = glm::length(mappedProbe - translateAlongGeodesic(originalProbe));

    // Zero silicate double-counting check between subgrid -> mesoscale profile conversion and ColumnStratigraphy.
    const auto profile = convertSubgridCellToHorizonProfile(singleThreadPartition.cells[0U], 600.0);
    double convertedThicknessMeters = 0.0;
    for (std::uint32_t unitIndex = 0U; unitIndex < profile.horizonCount; ++unitIndex) {
        convertedThicknessMeters +=
            mesoscaleIncision::computeStratifiedHorizonThicknessMeters(profile.horizons[unitIndex]);
    }
    const double profileTopErrorMeters = std::abs((profile.baseElevationMeters + convertedThicknessMeters) - 600.0);

    if (!(independentMaximumError < 1.0e-13 && maximumCoarseRatio > 1.25 && bitwiseIdentical &&
          lagrangianTransportError < 1.0e-6 && profileTopErrorMeters < 1.0e-9 &&
          regionalOneThread.conservationReport.maximumSolidConstituentRelativeError < 1.0e-13)) {
        std::printf("[StratigraphicSubgrid] FAIL: indepErr=%.3e ratio=%.2f bitwise=%d lagrErr=%.3e topErr=%.3e\n",
                    independentMaximumError, maximumCoarseRatio, bitwiseIdentical ? 1 : 0, lagrangianTransportError,
                    profileTopErrorMeters);
        return false;
    }
    std::printf("[stratigraphic-subgrid] indepErr=%.3e coarseRatio=%.2fx 1T==4T=1 lagrErr=%.3e topErr=%.3e PASS\n",
                independentMaximumError, maximumCoarseRatio, lagrangianTransportError, profileTopErrorMeters);
    return true;
}

} // namespace

bool checkStratigraphicSubgrid() {
    return verifyClosedPartitionConservationAndDeterminism() &&
           verifyStratigraphicWindowInvarianceAndMultiLevelCoverage() && verifyMesoscaleEndToEndStratifiedCoupling() &&
           verifyMesoscaleReviewRegressions();
}

} // namespace derivean::engine::test
