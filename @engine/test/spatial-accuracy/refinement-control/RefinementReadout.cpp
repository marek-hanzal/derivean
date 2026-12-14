#include "RefinementReadout.hpp"

#include "../PeakReadingCase.hpp"
#include "../SpatialReadingFixtures.hpp"
#include "RefinementDensity.hpp"
#include "matter-query/schema/QueryNumericalQuality.hpp"
#include "matter-range/fn/ReadRange.hpp"
#include "matter-range/schema/RangeQuantity.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>

namespace derivean::engine::test::spatialAccuracy::refinementControl {
namespace {
double upperRounded(double error) {
    return error == 0 ? 0 : std::nextafter(error, std::numeric_limits<double>::infinity());
}

DensityCell measureCell(const world::MatterView& source, double lowerMeters, double upperMeters, std::size_t depth,
                        DensityReadout& readout) {
    const auto reading = fixtures::checked(
        world::readRange(source, densityTrace(lowerMeters, upperMeters),
                         {world::RangeQuantity::componentDensity, fixtures::peakComponent, referenceAllowance, {}}),
        "measure S09e density readout cell");
    fixtures::require(reading.fields == source->fields && reading.minimum && reading.maximum &&
                          reading.quality == world::QueryNumericalQuality::certifiedEnclosure,
                      "readout cell must retain certified material bounds");
    ++readout.queries;
    const auto lower = reading.minimum->lower;
    const auto upper = reading.maximum->upper;
    const auto density = depth == 0 ? 0.0 : std::midpoint(lower, upper);
    const auto bound = upperRounded(std::max(density - lower, upper - density));
    return {lowerMeters, upperMeters, lower, upper, density, bound, depth};
}

void readLocally(const world::MatterView& source, double lowerMeters, double upperMeters, std::size_t depth,
                 double tolerance, DensityReadout& readout) {
    const auto cell = measureCell(source, lowerMeters, upperMeters, depth, readout);
    if (cell.errorBound <= tolerance) {
        readout.cells.push_back(cell);
        return;
    }
    fixtures::require(depth < 10, "S09e refinement control exceeded its maximum local readout depth");
    const double midpointMeters = std::midpoint(lowerMeters, upperMeters);
    readLocally(source, lowerMeters, midpointMeters, depth + 1, tolerance, readout);
    readLocally(source, midpointMeters, upperMeters, depth + 1, tolerance, readout);
}

double referenceError(const ProfileLinear& reference, const DensityCell& cell) {
    // The error against a constant can attain its maximum only at an endpoint or a reference knot.
    auto error = std::max(std::abs(cell.density - readProfileDensity(reference, cell.lowerMeters)),
                          std::abs(cell.density - readProfileDensity(reference, cell.upperMeters)));
    for (const auto& knot : reference) {
        if (knot.coordinateMetres > cell.lowerMeters && knot.coordinateMetres < cell.upperMeters) {
            error = std::max(error, std::abs(cell.density - knot.densityKilogramsPerCubicMetre));
        }
    }
    return error;
}

void checkReadout(DensityReadout& readout, const ProfileLinear& reference, double tolerance) {
    for (const auto& cell : readout.cells) {
        readout.maximumErrorBound = std::max(readout.maximumErrorBound, cell.errorBound);
        readout.maximumReferenceError = std::max(readout.maximumReferenceError, referenceError(reference, cell));
    }
    fixtures::require(readout.maximumErrorBound <= tolerance &&
                          readout.maximumReferenceError <= readout.maximumErrorBound + referenceAllowance,
                      "S09e readout failed its certified or independent density error check");
}
} // namespace

ReadoutComparison compareReadouts(const world::MatterView& source, const ProfileLinear& reference, double tolerance) {
    using Clock = std::chrono::steady_clock;
    using Milliseconds = std::chrono::duration<double, std::milli>;
    ReadoutComparison result;
    const auto localStart = Clock::now();
    for (std::size_t index = 1; index < coarseCoordinatesMeters.size(); ++index) {
        readLocally(source, coarseCoordinatesMeters[index - 1], coarseCoordinatesMeters[index], 0, tolerance,
                    result.local);
    }
    result.local.milliseconds = Milliseconds(Clock::now() - localStart).count();

    // Give the uniform run the finest necessary local depth without charging it for a resolution search.
    const std::size_t depth = std::ranges::max(result.local.cells, {}, &DensityCell::depth).depth;
    const std::size_t cellCount = (coarseCoordinatesMeters.size() - 1) << depth;
    const auto uniformStart = Clock::now();
    result.uniform.cells.reserve(cellCount);
    for (std::size_t index = 0; index < cellCount; ++index) {
        const double lowerMeters = static_cast<double>(index) / static_cast<double>(cellCount);
        const double upperMeters = static_cast<double>(index + 1) / static_cast<double>(cellCount);
        result.uniform.cells.push_back(measureCell(source, lowerMeters, upperMeters, depth, result.uniform));
    }
    result.uniform.milliseconds = Milliseconds(Clock::now() - uniformStart).count();
    checkReadout(result.local, reference, tolerance);
    checkReadout(result.uniform, reference, tolerance);
    return result;
}

void verifyPreservedReadout(const world::MatterView& partition, const DensityReadout& original) {
    DensityReadout replay;
    for (const auto& cell : original.cells) {
        const auto measured = measureCell(partition, cell.lowerMeters, cell.upperMeters, cell.depth, replay);
        fixtures::compare(measured.minimumDensity, cell.minimumDensity, referenceAllowance,
                          "preserved cut minimum (kg/m^3)");
        fixtures::compare(measured.maximumDensity, cell.maximumDensity, referenceAllowance,
                          "preserved cut maximum (kg/m^3)");
    }
}
} // namespace derivean::engine::test::spatialAccuracy::refinementControl
