#include "PlanetVolumeChecks.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-run/InterfaceCube.hpp"
#include "planet-run/RunExpectations.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <format>
#include <initializer_list>
#include <map>
#include <ratio>
#include <stdexcept>
#include <string_view>
#include <vector>

namespace derivean::engine::test::spatialAccuracy {
namespace {
using planetChecks::checked;
using Clock = std::chrono::steady_clock;

// Use the documented S01 narrow-box arithmetic allowance. This measures the represented
// geometry and integration in binary64, independently of any physical model error.
void compareVolumeArithmetic(double actual, double expected, std::string_view quantity) {
    compare(actual, expected, quantity, 1e-13 * std::abs(expected));
}

void checkInventory(const world::VolumeReading& reading, const std::vector<world::VolumeContribution>& local) {
    std::map<std::uint32_t, double> expectedComponents;
    const auto& fields = *reading.fields;
    double expectedEnergy = 0;
    world::Vector3Double expectedMomentum{};
    require(local.size() <= 2, "planet cube control requires at most one separating plane");
    const auto center = world::scaleVector(world::addVectors(reading.box.lowerMeters, reading.box.upperMeters), 0.5);
    for (const auto& cut : local) {
        const auto point = world::pointProperties(fields, cut.point);
        double volume = reading.queryCubicMeters;
        auto centroid = center;
        if (local.size() == 1) {
            compare(reading.occupiedCubicMeters, volume, "single-owner cube must be full (m³)");
            compare(cut.occupiedCubicMeters, volume, "local single-owner cube must be full (m³)");
        } else {
            const auto neighbor = local.front().point == cut.point ? local.back().point : local.front().point;
            const auto reference =
                planetChecks::interfaceCube(fields.extents.at(cut.point), fields.extents.at(neighbor), center,
                                            center.coordinateX - reading.box.lowerMeters.coordinateX);
            volume = reference.occupiedCubicMeters;
            centroid = reference.centroidMeters;
            compareVolumeArithmetic(cut.occupiedCubicMeters, volume, "local owner volume against half-space (m³)");
        }
        for (const auto& component : world::pointComponents(fields, cut.point)) {
            expectedComponents[component.component] += (component.kilograms / point.volumeCubicMeters) * volume;
        }
        expectedEnergy += (fields.internalEnergyJoules.at(cut.point) / point.volumeCubicMeters) * volume;
        // A linear field integrates to its value at the centroid of its own clipped support times volume.
        const auto sample = checked(world::sampleMaterialField(fields, cut.point, centroid));
        expectedMomentum = world::addVectors(
            expectedMomentum, world::scaleVector(sample.momentumKilogramMetersPerSecondPerCubicMeter, volume));
    }
    require(reading.components.size() == expectedComponents.size(), "S01 cropped component count differs from local");
    double expectedMass = 0;
    for (const auto& component : reading.components) {
        const auto expected = expectedComponents.find(component.component);
        require(expected != expectedComponents.end(),
                std::format("S01 crop returned unexpected component key {}", component.component));
        compareVolumeArithmetic(component.kilograms, expected->second,
                                std::format("S01 cropped mass of component {} in kg", component.component));
        expectedMass += expected->second;
    }
    compareVolumeArithmetic(world::totalMassKilograms(reading), expectedMass, "S01 cropped mass in kg");
    compareVolumeArithmetic(reading.internalEnergyJoules, expectedEnergy, "S01 cropped internal energy in J");
    compareVolumeArithmetic(reading.momentumKilogramMetersPerSecond.coordinateX, expectedMomentum.coordinateX,
                            "S01 cropped x momentum in kg m/s");
    compareVolumeArithmetic(reading.momentumKilogramMetersPerSecond.coordinateY, expectedMomentum.coordinateY,
                            "S01 cropped y momentum in kg m/s");
    compareVolumeArithmetic(reading.momentumKilogramMetersPerSecond.coordinateZ, expectedMomentum.coordinateZ,
                            "S01 cropped z momentum in kg m/s");
}

template <class Query> double measureAverageMicroseconds(Query query, double expectedChecksumPerQuery) {
    constexpr unsigned repetitions = 128;
    const auto start = Clock::now();
    double checksum = 0;
    for (unsigned repetition = 0; repetition < repetitions; ++repetition) {
        checksum += query();
    }
    const auto elapsed = std::chrono::duration<double, std::micro>(Clock::now() - start).count();
    compareVolumeArithmetic(checksum, repetitions * expectedChecksumPerQuery, "repeated query checksum");
    return elapsed / repetitions;
}
} // namespace

world::LocalMatter preparePlanetVolume(const world::MatterView& matter, world::SpaceBox region, const char* name) {
    const auto start = Clock::now();
    auto local = checked(world::prepareLocalMatter(matter, region));
    const auto elapsed = std::chrono::duration<double, std::micro>(Clock::now() - start).count();
    std::printf("S09c planet | %s local preparation %.3f us, %.17g m^3 region\n", name, elapsed,
                world::boxVolume(region));
    return local;
}

void checkPlanetVolume(const world::MatterView& matter, const world::LocalMatter& local, world::SpaceBox box,
                       double edgeMeters, std::initializer_list<std::uint32_t> owners, const char* name) try {
    const auto integrated = checked(world::readVolume(matter, box));
    const auto cuts = checked(world::readLocalVolume(local, box));
    const auto exposure = checked(world::readLocalExposure(local, box));
    require(integrated.fields == matter->fields, "S01 volume returned an unrelated revision");
    require(integrated.contributions.size() == owners.size() && cuts.size() == owners.size(),
            std::format("expected {} owners, got {} S01 and {} S09b", owners.size(), integrated.contributions.size(),
                        cuts.size()));
    require(exposure.empty(), "the crop must have no true exposed area");
    const double cubeVolume = edgeMeters * edgeMeters * edgeMeters;
    compare(integrated.queryCubicMeters, cubeVolume, "S01 analytic cube volume in m^3");
    compareVolumeArithmetic(integrated.occupiedCubicMeters, owners.size() == 0 ? 0 : cubeVolume,
                            "S01 occupied volume in m^3");

    double maximumCutDifference = 0;
    double localOccupied = 0;
    for (std::size_t owner = 0; owner < owners.size(); ++owner) {
        const auto& cut = integrated.contributions[owner];
        const auto& localCut = cuts[owner];
        require(
            cut.point == owners.begin()[owner] && localCut.point == cut.point,
            std::format("expected owner {}, got {} S01 and {} S09b", owners.begin()[owner], cut.point, localCut.point));
        require(cut.occupiedCubicMeters > 0 && localCut.occupiedCubicMeters > 0, "nonpositive owner contribution");
        compareVolumeArithmetic(localCut.occupiedCubicMeters, cut.occupiedCubicMeters, "S09b owner volume in m^3");
        compareVolumeArithmetic(localCut.fractionOfPoint, cut.fractionOfPoint, "S09b fraction of source volume");
        maximumCutDifference =
            std::max(maximumCutDifference, std::abs(localCut.occupiedCubicMeters - cut.occupiedCubicMeters));
        localOccupied += localCut.occupiedCubicMeters;
        std::printf("S09c planet | %s owner %u S01 %.17g m^3 S09b %.17g m^3 fraction %.17g\n", name, cut.point,
                    cut.occupiedCubicMeters, localCut.occupiedCubicMeters, cut.fractionOfPoint);
    }
    checkInventory(integrated, cuts);
    const auto integratedCost = measureAverageMicroseconds(
        [&] {
            return checked(world::readVolume(matter, box)).occupiedCubicMeters;
        },
        integrated.occupiedCubicMeters);
    const auto localCost = measureAverageMicroseconds(
        [&] {
            double volume = 0;
            for (const auto& cut : checked(world::readLocalVolume(local, box))) {
                volume += cut.occupiedCubicMeters;
            }
            return volume;
        },
        localOccupied);
    std::printf("S09c planet | %s box [(%.17g, %.17g, %.17g), (%.17g, %.17g, %.17g)] m edge %.17g m "
                "occupied %.17g m^3 mass %.17g kg energy %.17g J mean density %.17g kg/m^3 exterior 0 m^2 "
                "S01 fill residual %.3g m^3 max cut difference %.3g m^3 S01 %.3f us S09b %.3f us\n",
                name, box.lowerMeters.coordinateX, box.lowerMeters.coordinateY, box.lowerMeters.coordinateZ,
                box.upperMeters.coordinateX, box.upperMeters.coordinateY, box.upperMeters.coordinateZ, edgeMeters,
                integrated.occupiedCubicMeters, world::totalMassKilograms(integrated), integrated.internalEnergyJoules,
                world::meanDensityKilogramsPerCubicMeter(integrated),
                integrated.occupiedCubicMeters - (owners.size() == 0 ? 0 : cubeVolume), maximumCutDifference,
                integratedCost, localCost);
} catch (const std::exception& failure) {
    throw std::runtime_error(std::format("{} | {}", name, failure.what()));
}
} // namespace derivean::engine::test::spatialAccuracy
