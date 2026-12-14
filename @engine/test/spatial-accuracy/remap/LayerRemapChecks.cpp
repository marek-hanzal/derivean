#include "RemapControls.hpp"

#include "../ShapeDetail.hpp"
#include "../SpatialReadingFixtures.hpp"
#include "RemapAssertions.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "matter-contact/fn/ReadMatterContacts.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter-refinement/fn/RefineMatter.hpp"
#include "matter-section/fn/ReadExactSection.hpp"
#include "matter-section/schema/SectionPlane.hpp"
#include "matter/ControlVolumes.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "surface-ray/fn/ReadSurfaceTraceRay.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstdio>

namespace derivean::engine::test::spatialAccuracy::remap {
namespace {
using fixtures::checked;
using fixtures::compare;
using fixtures::require;

void checkThinReading(const world::MatterView& matter, world::SpaceBox region, double widthMeters) {
    const auto volume = checked(world::readAnalyticVolume(matter, region), "read thin-band volume");
    require(volume.fields == matter->fields && volume.components.size() == 2 && volume.components[0].component == 0 &&
                volume.components[1].component == 1,
            "thin-band volume lost its source or material");
    compare(volume.occupiedCubicMeters, widthMeters, relativeTolerance * widthMeters, "thin-band body (m³)");
    compare(volume.components[0].kilograms, 950 * widthMeters, 950 * widthMeters * relativeTolerance,
            "thin-band surrounding material (kg)");
    compare(volume.components[1].kilograms, 50 * widthMeters, 50 * widthMeters * relativeTolerance,
            "thin-band material (kg)");
    const world::SectionPlane plane{{region.lowerMeters.coordinateX, 0.5, 0}, {widthMeters, 0, 0}, {0, 0, 1}, true};
    const auto cut = checked(world::readExactSection(matter, plane), "slice the inclined band");
    require(cut.fields == matter->fields, "thin-band cut used a stale field identity");
    compare(simulation::test::componentArea(cut, 1), 0.05 * widthMeters, 0.05 * widthMeters * relativeTolerance,
            "thin-band cut area (m²)");
}

void checkThinBand(const world::MatterView& matter) {
    checkThinReading(matter, {{0, 0, 0}, {2, 1, 1}}, 2);
    checkThinReading(matter, {{0.75, 0, 0}, {1.25, 1, 1}}, 0.5);
    for (double coordinate : {0.875, 1.125}) {
        const double lower = 0.1 + 0.25 * coordinate;
        for (const double offset : {-0.005, 0.005, 0.045, 0.055}) {
            const auto trace = checked(world::readPosition(matter, {coordinate, 0.375, lower + offset}),
                                       "sample either side of the inclined band");
            require(trace.fields == matter->fields && trace.sample && trace.sample->components.size() == 1,
                    "inclined-band probe lost its material");
            const auto& component = trace.sample->components.front();
            require(component.component == (offset > 0 && offset < 0.05 ? 1U : 0U),
                    "inclined-band boundary shifted across a 5 mm probe");
            compare(component.kilogramsPerCubicMeter, 1000, 1000 * relativeTolerance, "inclined-band density (kg/m³)");
        }
    }
}

void checkGapInventory(const world::MatterView& matter, world::SpaceBox region, double occupied, double energy,
                       double verticalMomentum) {
    const auto reading = checked(world::readVolume(matter, region, {}), "read gap and lobe inventory");
    require(reading.fields == matter->fields && reading.angularMomentum, "gap reading lost its source or moment");
    compare(reading.occupiedCubicMeters, occupied, occupied * relativeTolerance, "gap control occupied support (m³)");
    if (occupied == 0) {
        require(reading.components.empty() && reading.contributions.empty(), "vacuum gained mass or an owner");
    } else {
        require(reading.components.size() == 2 && reading.components[0].component == 0 &&
                    reading.components[1].component == 1,
                "gap control lost one of its stocks");
        compare(reading.components[0].kilograms, 2400 * occupied, 2400 * occupied * relativeTolerance,
                "gap control first component (kg)");
        compare(reading.components[1].kilograms, 600 * occupied, 600 * occupied * relativeTolerance,
                "gap control second component (kg)");
    }
    const double momentumTolerance = 36000 * occupied * relativeTolerance;
    compare(reading.internalEnergyJoules, energy, energy * relativeTolerance, "gap control internal energy (J)");
    compareVector(reading.momentumKilogramMetersPerSecond, {0, 0, verticalMomentum}, {0, 0, momentumTolerance},
                  "gap control linear momentum (kg m/s)");
    compareVector(reading.angularMomentum->kilogramMetersSquaredPerSecond,
                  {verticalMomentum / 2, -verticalMomentum / 2, 0}, {momentumTolerance, momentumTolerance, 0},
                  "gap control angular momentum (kg m²/s)");
}

void checkGapBoundary(const world::MatterView& matter, double height, double outwardSign) {
    const world::SpaceBox boundary{{0, 0, height}, {1, 1, height}};
    double area = 0;
    for (const auto owner : world::closedCandidates(*matter, boundary)) {
        const auto contacts =
            checked(world::readMatterContacts(matter, owner, boundary), "read the vacuum-facing bank");
        require(contacts.fields == matter->fields, "gap bank used stale material fields");
        for (const auto& patch : contacts.patches) {
            require(!patch.oppositePoint && !patch.oppositeState &&
                        patch.outwardUnitNormal == world::Vector3Double{0, 0, outwardSign},
                    "vacuum-facing bank gained a neighbour or reversed normal");
            area += patch.areaSquareMeters;
        }
    }
    compare(area, 1, relativeTolerance, "vacuum-facing bank area (m²)");
}

void checkGapReading(const world::MatterView& matter) {
    checkGapInventory(matter, {{0, 0, 0}, {1, 1, 0.25}}, 0.25, 2'000'000, -1500);
    checkGapInventory(matter, {{0, 0, 0.75}, {1, 1, 1}}, 0.25, 3'000'000, 1500);
    checkGapInventory(matter, {{0, 0, 0.25}, {1, 1, 0.75}}, 0, 0, 0);
    checkGapInventory(matter, {{0, 0, 0}, {1, 1, 1}}, 0.5, 5'000'000, 0);
    checkGapBoundary(matter, 0.25, 1);
    checkGapBoundary(matter, 0.75, -1);
    const auto ray = checked(world::readSurfaceTraceRay(matter, {0.375, 0.625, -0.5}, {0, 0, 1}), "trace the gap");
    constexpr std::array distances{0.5, 0.75, 1.25, 1.5};
    require(ray.fields == matter->fields && ray.crossings.size() == distances.size(), "gap lost a vacuum transition");
    for (std::size_t crossing = 0; crossing < distances.size(); ++crossing) {
        compare(ray.crossings[crossing].crossing.distanceMeters, distances[crossing], 0, "gap ray crossing (m)");
        require(ray.crossings[crossing].crossing.entering == (crossing % 2 == 0), "gap crossing orientation changed");
    }
    const auto emptyCut =
        checked(world::readExactSection(matter, {{0, 0, 0.5}, {1, 0, 0}, {0, 1, 0}, true}), "slice the gap");
    require(emptyCut.fields == matter->fields && emptyCut.patches.empty(), "the gap has acquired a section");
}
} // namespace

void checkThinLayerAndGap() {
    const auto thin = makeShapeDetailThinLayer();
    constexpr std::array thinOwners{std::uint32_t{24}, std::uint32_t{25}, std::uint32_t{26}};
    // The thin prisms use owners [6, 12) and [24, 30) on either side of x = 1.
    const auto thinRefinement = checked(world::refineMatter(thin, thinOwners), "split the inclined thin layer");
    require(thinRefinement.matter->fields->extents.size() == thin->fields->extents.size() + thinOwners.size(),
            "thin layer did not add one owner per split");
    for (const auto& matter : {thin, thinRefinement.matter}) {
        checkThinBand(matter);
    }

    const auto gap = makeShapeDetailGap();
    constexpr std::array gapOwners{std::uint32_t{0}, std::uint32_t{6}};
    const auto gapRefinement = checked(world::refineMatter(gap, gapOwners), "split both banks of the gap");
    require(gapRefinement.matter->fields->extents.size() == gap->fields->extents.size() + gapOwners.size(),
            "gap did not add one owner per split");
    for (const auto& matter : {gap, gapRefinement.matter}) {
        checkGapReading(matter);
    }
    std::puts("remap layer and gap | 100 kg in the inclined layer, 0 kg between the separated lobes");
}
} // namespace derivean::engine::test::spatialAccuracy::remap
