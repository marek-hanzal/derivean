#include "AffineBody.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter-range/fn/ReadRange.hpp"
#include "matter-section/fn/ReadExactSection.hpp"
#include "planet-run/RunExpectations.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <array>

namespace derivean::engine::test::planetRestart {
namespace {
using planetChecks::checked;
using world::SpaceBox;
using world::Vector3Double;
constexpr SpaceBox full{{0, 0, 0}, {1, 1, 2}};
constexpr SpaceBox tip{{0, 0, 1}, {1, 1, 2}};
constexpr double tolerance = 1e-11;

struct SiteReadings {
    world::PointReading point;
    world::RangeReading range;
    world::VolumeReading whole;
    world::VolumeReading clipped;
};

SiteReadings readSite(const world::MatterView& matter, Vector3Double originMeters) {
    return {checked(world::readPosition(matter, addVectors(originMeters, {1.0 / 32, 1.0 / 32, 1.75}))),
            checked(world::readRange(matter, world::planetBox(tip, originMeters),
                                     {.quantity = world::RangeQuantity::internalEnergyDensity})),
            checked(world::readVolume(matter, world::planetBox(full, originMeters), originMeters)),
            checked(world::readVolume(matter, world::planetBox(tip, originMeters), originMeters))};
}

void observeVolume(FieldEvidence& evidence, const world::VolumeReading& volume) {
    require(volume.angularMomentum.has_value(), "affine integral lacks its angular moment");
    evidence.field("volume.occupied", "m^3", volume.occupiedCubicMeters);
    evidence.field("volume.energy", "J", volume.internalEnergyJoules);
    evidence.vector("volume.momentum", "kg m/s", volume.momentumKilogramMetersPerSecond);
    evidence.vector("volume.angularMomentum", "kg m^2/s", volume.angularMomentum->kilogramMetersSquaredPerSecond);
    evidence.field("volume.components", "entries", volume.components.size());
    for (const auto& [component, kilograms] : volume.components) {
        evidence.field("volume.component", "key", component);
        evidence.field("volume.componentMass", "kg", kilograms);
    }
    evidence.field("volume.contributions", "entries", volume.contributions.size());
    for (const auto& [owner, cubicMeters, fraction] : volume.contributions) {
        evidence.field("volume.owner", "index", owner);
        evidence.field("volume.ownerSupport", "m^3", cubicMeters);
        evidence.field("volume.ownerFraction", "fraction", fraction);
    }
}

void checkVector(Vector3Double actual, Vector3Double expected, std::string_view quantity) {
    for (const auto axis : world::coordinateAxes) {
        compare(actual.*axis, expected.*axis, quantity, tolerance);
    }
}

void observeSite(FieldEvidence& evidence, const SiteReadings& site, Vector3Double originMeters, bool heated) {
    require(site.point.material && site.point.sample && site.range.touchesMatter && site.range.maximum,
            "affine probe or local maximum lost its material");
    const auto& peak = *site.range.maximum;
    const auto& sample = *site.point.sample;
    evidence.field("probe.owner", "index", site.point.material->point);
    evidence.field("probe.energyDensity", "J/m^3", sample.internalEnergyJoulesPerCubicMeter);
    evidence.field("probe.density", "kg/m^3", sample.densityKilogramsPerCubicMeter);
    evidence.field("peak.lower", "J/m^3", peak.lower);
    evidence.field("peak.upper", "J/m^3", peak.upper);
    evidence.field("peak.owner", "index", peak.point);
    evidence.vector("peak.position", "m", peak.positionMeters);
    observeVolume(evidence, site.whole);
    observeVolume(evidence, site.clipped);

    // Independent integrals of the input polynomials. The tip is a 1/2-scale translated copy
    // of the tetrahedron. See Powell and Abel, equations 3.2 and 3.3, in docs/credits.md.
    compare(site.whole.occupiedCubicMeters, 1.0 / 3, "whole sender occupied volume in m^3", tolerance);
    compare(site.clipped.occupiedCubicMeters, 1.0 / 24, "top sender occupied volume in m^3", tolerance);
    compare(site.whole.internalEnergyJoules, heated ? 99.5 : 100, "whole sender energy in J", tolerance);
    require(site.whole.components.size() == 2 && site.clipped.components.size() == 2 &&
                site.whole.components.front().component == 1 && site.clipped.components.front().component == 1,
            "affine integral changed constituent keys");
    compare(site.whole.components.front().kilograms, 2, "whole varying constituent in kg", tolerance);
    compare(site.clipped.components.front().kilograms, 7.0 / 16, "top varying constituent in kg", tolerance);
    checkVector(site.whole.momentumKilogramMetersPerSecond, {}, "whole linear momentum in kg m/s");
    checkVector(site.clipped.momentumKilogramMetersPerSecond, {0, 0.25, 0}, "top linear momentum in kg m/s");
    checkVector(site.whole.angularMomentum->kilogramMetersSquaredPerSecond, {-0.4, 0, -1.0 / 15},
                "whole angular momentum in kg m^2/s");
    checkVector(site.clipped.angularMomentum->kilogramMetersSquaredPerSecond, {-0.325, 0, 7.0 / 240},
                "top angular momentum in kg m^2/s");
    if (!heated) {
        compare(site.clipped.internalEnergyJoules, 12.875, "top sender energy in J", tolerance);
        compare(sample.internalEnergyJoulesPerCubicMeter, 315, "point energy density in J/m^3", tolerance);
        compare(peak.lower, 318, "lower bound on local maximum in J/m^3", tolerance);
        compare(peak.upper, 318, "upper bound on local maximum in J/m^3", tolerance);
        require(peak.positionMeters == addVectors(originMeters, {0, 0, 2}), "local maximum moved off the original tip");
    }
}

void observeInterface(FieldEvidence& evidence, const world::MatterView& matter, bool transferred) {
    const world::SectionPlane plane{bodyOriginMeters, {1, 0, 0}, {0, 1, 0}, true};
    const auto section = checked(world::readExactSection(matter, plane));
    require(!section.patches.empty(), "exact section lost the shared interface at Z = 16 m");
    evidence.field("section.patchCount", "entries", section.patches.size());
    double areaSquareMeters = 0;
    for (const auto& patch : section.patches) {
        evidence.field("section.owner", "index", patch.point);
        evidence.field("section.area", "m^2", patch.areaSquareMeters);
        evidence.field("section.corners", "entries", patch.polygon.size());
        for (const auto& corner : patch.polygon) {
            evidence.field("section.horizontal", "fraction", corner.horizontal);
            evidence.field("section.vertical", "fraction", corner.vertical);
        }
        areaSquareMeters += patch.areaSquareMeters;
    }
    compare(areaSquareMeters, 0.5, "retained interface section in m^2", tolerance);
    const auto interfaceProbe = addVectors(bodyOriginMeters, {0.25, 0.25, 0});
    const auto upper = checked(world::readPosition(matter, interfaceProbe, {0, 0, 1}));
    const auto lower = checked(world::readPosition(matter, interfaceProbe, {0, 0, -1}));
    require(upper.material && lower.material && upper.sample && lower.sample &&
                upper.material->point != lower.material->point,
            "opposite directions failed to select the two sides at the retained interface");
    evidence.field("interface.upperEnergyDensity", "J/m^3", upper.sample->internalEnergyJoulesPerCubicMeter);
    evidence.field("interface.lowerEnergyDensity", "J/m^3", lower.sample->internalEnergyJoulesPerCubicMeter);
    if (!transferred) {
        compare(upper.sample->internalEnergyJoulesPerCubicMeter, 294, "sender surface energy density in J/m^3");
        compare(lower.sample->internalEnergyJoulesPerCubicMeter, 240, "receiver surface energy density in J/m^3");
    }
    constexpr SpaceBox receiver{{0, 0, -1}, {1, 1, 0}};
    const auto sink =
        checked(world::readVolume(matter, world::planetBox(receiver, bodyOriginMeters), bodyOriginMeters));
    observeVolume(evidence, sink);
    compare(sink.internalEnergyJoules, transferred ? 40.5 : 40, "total receiver energy in J", tolerance);
    if (transferred) {
        require(sink.contributions.size() == 2, "accepted transfer did not reach two receiver children");
        for (const auto& contribution : sink.contributions) {
            compare(contribution.occupiedCubicMeters, 1.0 / 12, "one receiver child occupied volume in m^3", tolerance);
            compare(matter->fields->internalEnergyJoules.at(contribution.point), 20.25,
                    "one receiver child energy in J", tolerance);
        }
    }
}
} // namespace

void observeAffineBody(FieldEvidence& evidence, const AffineStore::Sample& sample, bool reverse, bool transferred) {
    const auto& matter = sample.matter;
    observeTime(evidence, sample.time);
    observeMatter(evidence, *matter);
    evidence.field("continuation.energyDensityPerUnitRate", "J/m^3 per (J/m^2/s)",
                   sample.continuation.energyDensityPerUnitRate);
    constexpr std::array origins{bodyOriginMeters, detachedOriginMeters};
    std::array<SiteReadings, origins.size()> observations;
    for (std::size_t visit = 0; visit < observations.size(); ++visit) {
        const auto site = reverse ? observations.size() - visit - 1 : visit;
        observations[site] = readSite(matter, origins[site]);
    }
    for (std::size_t site = 0; site < observations.size(); ++site) {
        evidence.region = site;
        observeSite(evidence, observations[site], origins[site], transferred && site == 0);
    }
    evidence.region = 0;
    observeInterface(evidence, matter, transferred);
    constexpr SpaceBox gap{{1, 0, 0}, {2, 1, 2}};
    const auto vacuum = checked(world::readPosition(matter, addVectors(bodyOriginMeters, {1.5, 0.25, 0.25})));
    const auto vacant = checked(world::readAnalyticVolume(matter, world::planetBox(gap, bodyOriginMeters)));
    require(!vacuum.sample && vacant.occupiedCubicMeters == 0 && vacant.contributions.empty(),
            "restored matter bridged the gap to the detached tetrahedron");
}
} // namespace derivean::engine::test::planetRestart
