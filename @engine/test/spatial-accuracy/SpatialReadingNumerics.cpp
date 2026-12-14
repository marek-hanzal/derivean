#include "PeakReadingCase.hpp"

#include "SpatialReadingFixtures.hpp"
#include "material-geometry/schema/MaterialVolume.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter-query/schema/QueryNumericalQuality.hpp"
#include "matter/schema/ComponentMass.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "spatial-index/schema/SpatialLayout.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <algorithm>
#include <array>
#include <cstdio>
#include <expected>
#include <format>
#include <limits>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>

namespace derivean::engine::test::spatialAccuracy::fixtures {
namespace {
constexpr world::SpatialLayout layout{{{-1, -1, -1}, {8, 5, 4}}, 1, 1024};
constexpr double smallestSubnormal = std::numeric_limits<double>::denorm_min();
constexpr world::SpaceBox subnormalCrop{{0, 0, 0}, {3, 1, 0.125}};

void checkUnresolvedLocalEnergy() {
    const world::MaterialVolume extent{{{{}, {3, 0, 0}, {0, 4, 0}, {0, 0, 2}}}};
    constexpr double internalEnergyJoules = -std::numeric_limits<double>::denorm_min();
    const world::MaterialPointInput input{extent, {{1, 4}}, internalEnergyJoules, {}};
    const auto view = checked(world::makeMatterView(std::span{&input, 1}, peakRevision, layout), "commit energy floor");
    // Its exact volume is 4 m^3. The negative total is representable, but its local density rounds to zero.
    const auto point =
        checked(world::readPosition(view, {0.25, 0.25, 0.25}), "occupied point with unrepresentable energy");
    require(point.fields == view->fields && point.material && point.material->point == 0 &&
                point.material->massKilograms == 4 && !point.sample &&
                point.quality == world::QueryNumericalQuality::unresolved &&
                point.reason.find("internal energy density") != std::string::npos,
            "unrepresentable local energy must retain the owner and report the unavailable sample");
    const auto vacuum = checked(world::readPosition(view, {4, 4, 2}), "vacuum beside the unrepresentable sample");
    require(vacuum.fields == view->fields && !vacuum.material && !vacuum.sample && vacuum.reason.empty(),
            "vacuum beside the known owner must remain distinguishable from its unresolved local sample");
    const auto full = checked(world::readVolume(view, {{0, 0, 0}, {3, 4, 2}}), "integrate representable total energy");
    compare(full.occupiedCubicMeters, 4, 0, "occupied volume of the energy fixture (m^3)");
    compare(full.internalEnergyJoules, internalEnergyJoules, 0, "available total internal energy (J)");
}

void checkThinHomogeneousVolume() {
    constexpr double shear = 0x1p-15;
    constexpr double perturbation = 0x1p-52;
    constexpr double determinant = shear * shear - (1 + shear) * perturbation;
    constexpr double capVolume = determinant / 48;
    world::MaterialPointInput input{
        {{{{}, {1, 1 + shear, 0}, {1 - shear + perturbation, 1, 0}, {0, 0, 1}}}}, {{1, 3}}, 0, {}};
    constexpr world::SpaceBox cap{{0, 0, 0.5}, {2, 2, 1}};
    // The top half in Z is a similar simplex: its volume and uniform component mass are exactly one eighth of each
    // total.
    for (int permutation = 0; permutation < 2; ++permutation) {
        const auto view = checked(world::makeMatterView(std::span{&input, 1}, peakRevision, layout),
                                  "commit ill-conditioned simplex");
        const auto ordinary = checked(world::readVolume(view, cap), "default thin simplex cap");
        const auto direct = checked(world::readAnalyticVolume(view, cap), "explicit analytic thin simplex cap");
        require(ordinary.fields == view->fields && ordinary.quality == world::QueryNumericalQuality::analytic &&
                    ordinary.contributions.size() == 1,
                "thin homogeneous cap must retain the owner and use analytic normalization");
        for (const auto* read : {&ordinary, &direct}) {
            compare(read->occupiedCubicMeters, capVolume, 0, "thin cap occupied volume (m^3)");
            compare(world::totalMassKilograms(*read), 0.375, 0, "thin cap component mass (kg)");
            compare(read->contributions.front().fractionOfPoint, 0.125, 0, "thin cap fraction");
        }
        std::swap(input.extent.cornersMeters[1], input.extent.cornersMeters[2]);
    }
    std::printf("spatial numeric limits | thin cap %.15g m^3, 0.375 kg in both corner orders\n", capVolume);
}

world::MaterialPointInput unitSimplex(double offsetMeters, double energyJoules = 0,
                                      double lateralMomentumKilogramMetersPerSecond = 0) {
    const world::MaterialVolume extent{
        {{{offsetMeters, 0, 0}, {offsetMeters + 1, 0, 0}, {offsetMeters, 1, 0}, {offsetMeters, 0, 1}}}};
    return {extent, {{1, 1}}, energyJoules, {0, lateralMomentumKilogramMetersPerSecond, 0}};
}

void checkAccumulatedUnderflow() {
    std::array inputs{unitSimplex(0), unitSimplex(2)};
    for (auto& input : inputs) {
        input.components.push_back({2, smallestSubnormal});
    }
    // A lower eighth in height keeps 1 - (7/8)^3 of each tetrahedron. One contribution rounds to
    // zero; two sum to 169/256 of the smallest subnormal and round once to the smallest subnormal.
    const auto one = checked(world::makeMatterView(std::span{inputs}.first(1), peakRevision, layout),
                             "commit individually unrepresentable mass");
    const auto absent = world::readVolume(one, subnormalCrop);
    require(!absent && !absent.error().empty(), "an unrepresentable nonzero component total must report a reason");

    const auto both = checked(world::makeMatterView(inputs, peakRevision, layout), "commit pair of subnormal masses");
    const auto verify = [&](const world::VolumeReading& reading) {
        const auto trace = std::ranges::find(reading.components, 2, &world::ComponentMass::component);
        require(reading.fields == both->fields && reading.contributions.size() == 2 &&
                    trace != reading.components.end(),
                "subnormal mass integral lost its source, support or component");
        compare(trace->kilograms, smallestSubnormal, 0, "component mass summed before rounding (kg)");
    };
    verify(checked(world::readAnalyticVolume(both, subnormalCrop),
                   "reference sum of two subnormal component contributions"));
    verify(checked(world::readVolume(both, subnormalCrop), "production sum of two subnormal component contributions"));
}

template <typename Integral>
void checkSignedUnderflow(const world::MaterialPointInput& first, double expected, Integral integral,
                          const char* quantity) {
    auto second = first;
    for (auto& corner : second.extent.cornersMeters) {
        corner.coordinateX += 2;
    }
    const std::array inputs{first, second};
    const auto one = checked(world::makeMatterView(std::span{inputs}.first(1), peakRevision, layout),
                             "commit a single signed subnormal inventory");
    const auto unavailable = world::readVolume(one, subnormalCrop);
    require(!unavailable && !unavailable.error().empty(),
            std::format("unrepresentable single signed contribution must report a reason for {}", quantity));

    const auto both =
        checked(world::makeMatterView(inputs, peakRevision, layout), "commit two signed subnormal inventories");
    const auto verify = [&](const world::VolumeReading& volume) {
        require(volume.fields == both->fields && volume.contributions.size() == 2,
                "signed subnormal integral lost its source or support");
        compare(integral(volume), expected, 0, quantity);
    };
    verify(checked(world::readAnalyticVolume(both, subnormalCrop), "analytic signed subnormal sum"));
    verify(checked(world::readVolume(both, subnormalCrop), "production signed subnormal sum"));
}

void checkNonzeroSubnormalContributions() {
    struct Crop {
        const char* name;
        world::SpaceBox box;
        double leftTotal;
        double rightTotal;
        std::optional<double> roundedTotal;
        bool joinAtTips = false;
    };

    constexpr double smallestNormal = std::numeric_limits<double>::min();
    constexpr std::array cases{
        // Extents with their bases at X=0 retain 7/8 on the left and 37/64 on the right.
        // Individually rounding the opposite contributions would hide the nonzero -19/64 subnormal remainder.
        Crop{"opposite subnormals", {{-0.5, 0, 0}, {0.25, 1, 1}}, -smallestSubnormal, smallestSubnormal, {}},
        // Each side keeps 37/64. Round the sum of 74/64 units to one unit rather than rounding each to one.
        Crop{
            "equal subnormals", {{-0.25, 0, 0}, {0.25, 1, 1}}, smallestSubnormal, smallestSubnormal, smallestSubnormal},
        // At the tips the fractions are the cubes of the widths. Scaling the smallest normal gives
        // -4.52197265625 and +5.19921875 subnormal units. Both round to magnitude five before the sum.
        Crop{"normal inputs clipped to subnormals",
             {{-0x1.5p-17, 0, 0}, {0x1.6p-17, 1, 1}},
             -smallestNormal,
             smallestNormal,
             smallestSubnormal,
             true},
    };
    for (const auto& crop : cases) {
        for (const bool isMomentum : {false, true}) {
            std::array inputs{
                unitSimplex(0, isMomentum ? 0 : crop.leftTotal, isMomentum ? crop.leftTotal : 0),
                unitSimplex(0, isMomentum ? 0 : crop.rightTotal, isMomentum ? crop.rightTotal : 0),
            };
            if (crop.joinAtTips) {
                for (auto& corner : inputs[1].extent.cornersMeters) {
                    corner.coordinateX = 1 - corner.coordinateX;
                }
            }
            inputs[0].extent = inputs[1].extent;
            for (auto& corner : inputs[0].extent.cornersMeters) {
                corner.coordinateX = -corner.coordinateX;
            }
            const auto view =
                checked(world::makeMatterView(inputs, peakRevision, layout), "commit reflected unit simplices");
            const auto quantity = std::format("{} {}", crop.name, isMomentum ? "Y momentum (kg m/s)" : "energy (J)");
            const auto verify = [&](const std::expected<world::VolumeReading, std::string>& result,
                                    std::string_view operation) {
                const auto description = std::format("{} {}", operation, quantity);
                if (!crop.roundedTotal) {
                    require(!result && !result.error().empty(),
                            std::format("{} must report an unrepresentable signed remainder", description));
                    return;
                }
                require(result && result->fields == view->fields && result->contributions.size() == 2,
                        std::format("{} lost its source or support", description));
                const double actual =
                    isMomentum ? result->momentumKilogramMetersPerSecond.coordinateY : result->internalEnergyJoules;
                compare(actual, *crop.roundedTotal, 0, description);
            };
            verify(world::readAnalyticVolume(view, crop.box), "analytic");
            verify(world::readVolume(view, crop.box), "production");
        }
    }
}

void checkSignedCancellation() {
    constexpr double largeContribution = 0x1p100;
    std::array inputs{unitSimplex(0, largeContribution, largeContribution), unitSimplex(2, 1, 1),
                      unitSimplex(4, -largeContribution, -largeContribution)};
    constexpr world::SpaceBox box{{0, 0, 0}, {5, 1, 1}};
    for (int permutation = 0; permutation < 2; ++permutation) {
        const auto view = checked(world::makeMatterView(inputs, peakRevision, layout), "commit signed cancellation");
        const auto volume = checked(world::readVolume(view, box), "integrate canceling contributions");
        require(volume.fields == view->fields && volume.contributions.size() == 3,
                "cancellation lost an occupied contribution or its source");
        compare(world::totalMassKilograms(volume), 3, 0, "mass after opposing signed contributions (kg)");
        compare(volume.internalEnergyJoules, 1, 0, "internal energy after cancellation (J)");
        compare(volume.momentumKilogramMetersPerSecond.coordinateY, 1, 0, "Y momentum after cancellation (kg m/s)");
        std::ranges::reverse(inputs);
    }
}
} // namespace

void checkSpatialReadingNumerics() {
    checkUnresolvedLocalEnergy();
    checkThinHomogeneousVolume();
    checkSignedCancellation();
    auto energy = unitSimplex(0);
    energy.internalEnergyJoules = -smallestSubnormal;
    checkSignedUnderflow(
        energy, -smallestSubnormal,
        [](const world::VolumeReading& volume) {
            return volume.internalEnergyJoules;
        },
        "signed internal energy after summing subnormal contributions (J)");
    auto momentum = unitSimplex(0);
    momentum.momentumKilogramMetersPerSecond.coordinateY = smallestSubnormal;
    checkSignedUnderflow(
        momentum, smallestSubnormal,
        [](const world::VolumeReading& volume) {
            return volume.momentumKilogramMetersPerSecond.coordinateY;
        },
        "signed Y momentum after summing subnormal contributions (kg m/s)");
    checkAccumulatedUnderflow();
    checkNonzeroSubnormalContributions();
    std::puts("spatial numeric limits | known owner with unresolved energy, signed cancellation, and subnormal sums");
}
} // namespace derivean::engine::test::spatialAccuracy::fixtures
