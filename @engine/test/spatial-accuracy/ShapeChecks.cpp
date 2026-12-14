#include "ShapeChecks.hpp"

#include "hydrostatic-geometry/fn/HydrostaticGeometry.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <format>
#include <numbers>
#include <numeric>
#include <span>
#include <stdexcept>

namespace derivean::engine::test::spatialAccuracy {
namespace {
constexpr double referenceRadiusMeters = 1.0;
constexpr double referenceVolumeCubicMeters = 4.0 * std::numbers::pi / 3.0;
constexpr double densityKilogramsPerCubicMeter = 1.0;
constexpr double referenceMassKilograms = densityKilogramsPerCubicMeter * referenceVolumeCubicMeters;
constexpr double capStartMeters = 0.75;
constexpr double capHeightMeters = referenceRadiusMeters - capStartMeters;
// Integrate the disk area pi * (radius^2 - coordinateX^2) from capStartMeters to referenceRadiusMeters.
constexpr double referenceCapCubicMeters =
    std::numbers::pi * capHeightMeters * capHeightMeters * (referenceRadiusMeters - capHeightMeters / 3.0);
// Absolute roundoff allowance for sums of these meter-scale intersections, separate from the shape errors.
constexpr double volumeToleranceCubicMeters = 1e-12;
constexpr double massToleranceKilograms = 1e-12;
constexpr double outerProbeMeters = 1.25;
constexpr unsigned densePointReads = 24;
constexpr unsigned denseVolumeReads = 4;
constexpr double probeHalfWidthMeters = outerProbeMeters / (2 * (1U << densePointReads));
// The two radius reads normalize and scale the ray separately. Allow binary64 roundoff in addition to the bracket.
constexpr double probeToleranceMeters = probeHalfWidthMeters + 1e-14;
const world::Vector3Double rayDirection = world::normalizeVector({1, 1, 1});
using ReadClock = std::chrono::steady_clock;

struct ShapeReading {
    double radiusMeters;
    double capCubicMeters;
};

world::MatterView assembleSphere(unsigned refinement) {
    constexpr std::array components{world::ComponentMass{1, referenceMassKilograms}};
    const simulation::hydrostatic::GeometryLayer layer{components, referenceVolumeCubicMeters, 0.0};
    const auto geometry = simulation::hydrostatic::buildHydrostaticGeometry(std::span{&layer, 1}, refinement, 1.0);
    if (!geometry) {
        throw std::runtime_error(
            std::format("refinement {} S06 construction: {}", refinement, geometry.error().reason));
    }
    if (!(geometry->maximumSurfaceRadiusMeters < outerProbeMeters)) {
        throw std::runtime_error(std::format("refinement {} outer radius {:.17g} m exceeds the probe extent {:.17g} m",
                                             refinement, geometry->maximumSurfaceRadiusMeters, outerProbeMeters));
    }
    const auto view = world::makeMatterView(geometry->points, 1, geometry->layout);
    if (!view) {
        throw std::runtime_error(std::format("refinement {} S01 commit: {}", refinement, view.error()));
    }
    const auto total = world::readVolume(*view, (*view)->layout.coverage);
    if (!total) {
        throw std::runtime_error(std::format("refinement {} full-volume read: {}", refinement, total.error()));
    }
    const double massKilograms = world::totalMassKilograms(*total);
    if (!(std::abs(total->occupiedCubicMeters - referenceVolumeCubicMeters) <= volumeToleranceCubicMeters &&
          std::abs(massKilograms - referenceMassKilograms) <= massToleranceKilograms)) {
        throw std::runtime_error(std::format("refinement {} full volume {:.17g} m^3 and mass {:.17g} kg; "
                                             "expected {:.17g} m^3 and {:.17g} kg within {:.2g} m^3 and {:.2g} kg",
                                             refinement, total->occupiedCubicMeters, massKilograms,
                                             referenceVolumeCubicMeters, referenceMassKilograms,
                                             volumeToleranceCubicMeters, massToleranceKilograms));
    }
    return *view;
}

double readRadiusMeters(const world::MatterView& view) {
    const auto ray = world::readSurfaceRay(view, {}, rayDirection);
    if (!ray) {
        throw std::runtime_error(std::format("surface ray along (1, 1, 1): {}", ray.error()));
    }
    if (ray->crossings.size() != 1 || ray->crossings.front().entering) {
        throw std::runtime_error(
            std::format("surface ray along (1, 1, 1) returned {} crossings; expected one exit", ray->crossings.size()));
    }
    return ray->crossings.front().distanceMeters;
}

double probeRadiusMeters(const world::MatterView& view) {
    // All cones start at the origin and the whole body fits inside outerProbeMeters.
    double insideMeters = 0.0;
    double outsideMeters = outerProbeMeters;
    for (unsigned probe = 0; probe < densePointReads; ++probe) {
        const double middleMeters = std::midpoint(insideMeters, outsideMeters);
        const auto point = world::readPosition(view, world::scaleVector(rayDirection, middleMeters));
        if (!point) {
            throw std::runtime_error(
                std::format("point on (1, 1, 1) ray at {:.17g} m: {}", middleMeters, point.error()));
        }
        if (point->material) {
            insideMeters = middleMeters;
        } else {
            outsideMeters = middleMeters;
        }
    }
    return std::midpoint(insideMeters, outsideMeters);
}

double readCapCubicMeters(const world::MatterView& view, unsigned volumeReads) {
    world::CompensatedSum occupied;
    const double widthMeters = (outerProbeMeters - capStartMeters) / volumeReads;
    for (unsigned slab = 0; slab < volumeReads; ++slab) {
        const double lowerMeters = capStartMeters + widthMeters * slab;
        const double upperMeters = capStartMeters + widthMeters * (slab + 1);
        const auto reading = world::readVolume(view, {{lowerMeters, -outerProbeMeters, -outerProbeMeters},
                                                      {upperMeters, outerProbeMeters, outerProbeMeters}});
        if (!reading) {
            throw std::runtime_error(
                std::format("cap slab x=[{}, {}] m: {}", lowerMeters, upperMeters, reading.error()));
        }
        accumulate(occupied, reading->occupiedCubicMeters);
    }
    return combined(occupied);
}

ShapeReading measureShape(const char* label, const world::MatterView& view, bool denseReads) {
    const auto started = ReadClock::now();
    const unsigned volumeReads = denseReads ? denseVolumeReads : 1;
    const ShapeReading reading{denseReads ? probeRadiusMeters(view) : readRadiusMeters(view),
                               readCapCubicMeters(view, volumeReads)};
    const std::chrono::duration<double, std::micro> elapsed = ReadClock::now() - started;
    std::printf("shape %s, %zu tetrahedra, %zu field bytes, %zu index bytes, %u ray/%u point/%u volume reads "
                "%.3f us, radius %.12f m (error %+.12f m), cap %.12f m^3 (error %+.12f m^3)\n",
                label, view->fields->extents.size(), world::materialStorageBytes(*view->fields),
                world::indexStorageBytes(*view), denseReads ? 0U : 1U, denseReads ? densePointReads : 0U, volumeReads,
                elapsed.count(), reading.radiusMeters, reading.radiusMeters - referenceRadiusMeters,
                reading.capCubicMeters, reading.capCubicMeters - referenceCapCubicMeters);
    return reading;
}
} // namespace

bool checkSpatialShape() try {
    const auto coarse = assembleSphere(0);
    const auto refined = assembleSphere(1);
    std::printf("shape reference, unit sphere, ray (1, 1, 1), cap x >= %.2f m = %.12f m^3\n", capStartMeters,
                referenceCapCubicMeters);
    const auto coarseReading = measureShape("coarse", coarse, false);
    const auto denseReading = measureShape("dense reading", coarse, true);
    const auto refinedReading = measureShape("refined geometry", refined, false);

    const double radiusChangeMeters = std::abs(denseReading.radiusMeters - coarseReading.radiusMeters);
    const double capChangeCubicMeters = std::abs(denseReading.capCubicMeters - coarseReading.capCubicMeters);
    if (!(radiusChangeMeters <= probeToleranceMeters && capChangeCubicMeters <= volumeToleranceCubicMeters)) {
        std::fprintf(stderr,
                     "shape dense reads moved the same wall by %.17g m or cap by %.17g m^3; "
                     "expected at most %.17g m and %.17g m^3\n",
                     radiusChangeMeters, capChangeCubicMeters, probeToleranceMeters, volumeToleranceCubicMeters);
        return false;
    }

    const double coarseRadiusErrorMeters = std::abs(coarseReading.radiusMeters - referenceRadiusMeters);
    const double coarseCapErrorCubicMeters = std::abs(coarseReading.capCubicMeters - referenceCapCubicMeters);
    const double refinedRadiusErrorMeters = std::abs(refinedReading.radiusMeters - referenceRadiusMeters);
    const double refinedCapErrorCubicMeters = std::abs(refinedReading.capCubicMeters - referenceCapCubicMeters);
    if (!(refinedRadiusErrorMeters + probeHalfWidthMeters < coarseRadiusErrorMeters &&
          refinedCapErrorCubicMeters + volumeToleranceCubicMeters < coarseCapErrorCubicMeters)) {
        std::fprintf(stderr,
                     "shape refined errors %.17g m and %.17g m^3 must decrease from %.17g m and %.17g m^3 "
                     "by more than %.17g m and %.17g m^3\n",
                     refinedRadiusErrorMeters, refinedCapErrorCubicMeters, coarseRadiusErrorMeters,
                     coarseCapErrorCubicMeters, probeHalfWidthMeters, volumeToleranceCubicMeters);
        return false;
    }
    return true;
} catch (const std::exception& error) {
    std::fprintf(stderr, "shape control: %s\n", error.what());
    return false;
}
} // namespace derivean::engine::test::spatialAccuracy
