#include "RefinementPeak.hpp"

#include "../PeakReadingCase.hpp"
#include "../SpatialReadingFixtures.hpp"
#include "RefinementDensity.hpp"
#include "RefinementGeometry.hpp"
#include "RefinementVolumeError.hpp"
#include "calculation-graph/schema/CalculationContext.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter-range/fn/ReadRange.hpp"
#include "matter-range/schema/RangeQuantity.hpp"
#include "matter/schema/ComponentMass.hpp"
#include "refinement-budget/schema/RefinementCandidate.hpp"
#include "refinement-evidence/schema/ActivitySource.hpp"
#include "refinement-execution/schema/RefinementLimits.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <array>
#include <utility>
#include <vector>

namespace derivean::engine::test::spatialAccuracy::refinementControl {
namespace {
double peakMass(const world::MatterView& matter) {
    const auto total =
        fixtures::checked(world::readAnalyticVolume(matter, fixtures::peakBox(0, 1)), "refinement control mass");
    const auto found = std::ranges::find(total.components, fixtures::peakComponent, &world::ComponentMass::component);
    fixtures::require(found != total.components.end(), "refinement control trial lost the peak component");
    return found->kilograms;
}

PeakPartition measurePartition(const world::MatterView& source, world::SpaceBox accuracy, double initialError,
                               const refinement::RefinementLimits& limits) {
    using namespace simulation::refinement;
    auto store = beginControlTrial(source);
    std::vector<double> measuredErrors;
    const auto requests = [accuracy, &measuredErrors](const world::MatterView& matter,
                                                      const simulation::graph::CalculationContext& context) {
        const double error = volumeDensityError(matter);
        measuredErrors.push_back(error);
        if (error <= volumeDensityTolerance) {
            return std::vector<RefinementCandidate>{};
        }
        return std::vector{makeControlCandidate(context, accuracy, fixtures::peakBox(0, 1), "volume mean density RMS",
                                                "kg/m^3", volumeDensityTolerance, error,
                                                ActivitySource::materialRange)};
    };
    const auto measurement = advanceControlTrial(store, requests, limits);
    const auto matter = store.read()->matter;
    const double finalError = volumeDensityError(matter);
    fixtures::require(
        measuredErrors.size() >= 2 && measuredErrors.front() == initialError && measuredErrors.back() == finalError &&
            finalError <= volumeDensityTolerance,
        "the 3D refinement control trial must remeasure the changed state before accepting its density error");
    return {measurement, matter, finalError};
}
} // namespace

PeakMeasurement measurePeak(const world::MatterView& source, const ProfileLinear& reference) {
    const auto whole = fixtures::peakBox(0, 1);
    // Locate the witness once, before timing either partition strategy.
    const auto range = fixtures::checked(
        world::readRange(source, densityTrace(0, 1),
                         {world::RangeQuantity::componentDensity, fixtures::peakComponent, referenceAllowance, {}}),
        "locate the S09e refinement control witness");
    fixtures::require(range.maximum.has_value(), "refinement control peak has no located bound");
    const double witnessMeters = range.maximum->positionMeters.coordinateX;
    fixtures::compare(witnessMeters, reference[1].coordinateMetres, referenceAllowance,
                      "refinement control peak location (m)");
    constexpr double reachMeters = 1.0 / 64;
    const auto accuracy = fixtures::peakBox(witnessMeters - reachMeters, witnessMeters + reachMeters);
    const double initialError = volumeDensityError(source);
    fixtures::require(initialError > volumeDensityTolerance, "the original partition already meets the 3D target");
    const auto dimensions = world::subtractVectors(whole.upperMeters, whole.lowerMeters);
    refinement::RefinementLimits limits;
    limits.matter.resolutionMeters = {volumeDensityTolerance / fixtures::peakSlopeKilogramsPerFourthPowerMeter,
                                      dimensions.coordinateY, dimensions.coordinateZ};
    const auto local = measurePartition(source, accuracy, initialError, limits);
    const auto uniform = measurePartition(source, whole, initialError, limits);
    const auto originalMass = peakMass(source);
    const double bodyVolume = world::boxVolume(whole);
    const auto referenceMass = fixtures::expectedPeakMassKilograms(0, 1, reference[1].coordinateMetres);
    for (const auto& matter : {source, local.matter, uniform.matter}) {
        const auto currentMass = peakMass(matter);
        fixtures::compare(currentMass, originalMass, fixtures::peakMassToleranceKilograms,
                          "refinement control conserved mass (kg)");
        fixtures::compare(currentMass, referenceMass, fixtures::peakMassToleranceKilograms,
                          "refinement control mass against analytic input (kg)");
        fixtures::compare(volumeDensityError(matter), referenceVolumeDensityError(matter, reference, whole),
                          referenceAllowance, "3D density error against analytic input (kg/m^3)");
    }

    const std::array localRegions{
        fixtures::peakBox(reference.front().coordinateMetres, reference.back().coordinateMetres)};
    const std::array uniformRegions{whole};
    auto localGeometry = checkPartitionGeometry(source, local.matter, localRegions);
    const auto uniformGeometry = checkPartitionGeometry(source, uniform.matter, uniformRegions);
    fixtures::require(localGeometry.footprints.size() == 2 && localGeometry.introducedInteriorX &&
                          uniformGeometry.introducedInteriorX &&
                          localGeometry.splitParents == local.measurement.counts.refinedParents &&
                          uniformGeometry.splitParents == uniform.measurement.counts.refinedParents &&
                          local.measurement.afterPoints < uniform.measurement.afterPoints,
                      "the local 3D trial must split both peak ramps and keep their neighbours coarse");
    const auto inventory =
        fixtures::checked(world::readAnalyticVolume(source, whole), "refinement control inventory mass");
    fixtures::compare(inventory.occupiedCubicMeters, bodyVolume, 0, "refinement control inventory volume (m^3)");
    return {local, uniform, initialError, world::totalMassKilograms(inventory), std::move(localGeometry.footprints)};
}
} // namespace derivean::engine::test::spatialAccuracy::refinementControl
