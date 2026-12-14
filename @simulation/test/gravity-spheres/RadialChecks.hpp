#pragma once
#include "gravity-spheres/SphereChecks.hpp"
#include "matter-refinement/fn/RefineMatter.hpp"

namespace derivean::simulation::test::gravitySpheres {
inline constexpr double massKilograms = 1e22;
inline constexpr double densityKilogramsPerCubicMeter = 4000;
inline constexpr world::Vector3Double direction{2. / 7, 3. / 7, 6. / 7};

inline double sphereRadiusMeters() {
    return std::cbrt(3 * massKilograms / (4 * std::numbers::pi * densityKilogramsPerCubicMeter));
}

inline std::vector<world::MaterialPointInput> radialInventory(Shape shape, unsigned refinement,
                                                              world::Vector3Double centerMeters = {}) {
    std::vector<world::MaterialPointInput> points;
    for (auto extent : sphereVolumes(sphereRadiusMeters(), refinement, shape)) {
        const double kilograms = densityKilogramsPerCubicMeter * materialVolumeCubicMeters(extent);
        for (auto& corner : extent.cornersMeters) {
            corner = addVectors(corner, centerMeters);
        }
        points.push_back({extent, {{0, kilograms}}, 0, {}});
    }
    return points;
}

// Integrate concentric shells inward from zero potential at infinity (docs/gravity-spheres.md).
inline gravity::GravitySample idealSample(double radialFraction, Shape shape) {
    const double potentialScale =
        newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared * massKilograms / sphereRadiusMeters();
    const auto solid = [=](double radiusFraction) -> gravity::GravitySample {
        const double massFraction = radiusFraction * radiusFraction * radiusFraction;
        const double potential =
            radialFraction < radiusFraction
                ? -potentialScale * (3 * radiusFraction * radiusFraction - radialFraction * radialFraction) / 2
                : -potentialScale * massFraction / radialFraction;
        const double inward =
            radialFraction < radiusFraction ? radialFraction : massFraction / (radialFraction * radialFraction);
        return {potential, scaleVector(direction, -inward * potentialScale / sphereRadiusMeters())};
    };
    auto sample = solid(1);
    if (shape == Shape::shell) {
        const auto cavity = solid(0.5);
        sample.potentialJoulesPerKilogram -= cavity.potentialJoulesPerKilogram;
        sample.accelerationMetersPerSecondSquared =
            subtractVectors(sample.accelerationMetersPerSecondSquared, cavity.accelerationMetersPerSecondSquared);
    }
    return sample;
}

struct Probe {
    double fraction;
    double potentialTolerance;
    double accelerationTolerance;
    double directionTolerance;
};

// Absolute budgets for the specified oblique ray through the 80-face control, including shape error.
inline constexpr std::array solidProbes{Probe{0, 210, 1e-12, 0},        Probe{0.5, 210, 3e-4, 6e-4},
                                        Probe{0.95, 110, 3e-3, 1.5e-3}, Probe{1, 310, 1e-2, 5e-3},
                                        Probe{1.05, 200, 2e-3, 1.5e-3}, Probe{2, 5, 4e-5, 1.5e-4}};
inline constexpr std::array shellProbes{Probe{0, 170, 1e-12, 0}, Probe{0.125, 170, 5e-6, 0},
                                        Probe{0.25, 170, 1.3e-4, 0}, Probe{2, 5, 4e-5, 1.5e-4}};

inline void checkRadialField(int& failures, Shape shape, std::span<const Probe> probes) {
    const bool hollow = shape == Shape::shell;
    const auto name = std::string(hollow ? "shell" : "sphere");
    const auto points = radialInventory(shape, 1);
    checkInventory(failures, name, points, hollow ? massKilograms * 7 / 8 : massKilograms,
                   densityKilogramsPerCubicMeter, {});
    const auto nearLayout =
        world::SpatialLayout{{{-1e6, -1e6, -1e6}, {1e6, 1e6, 1e6}}, sphereRadiusMeters() / 2, 1'000'000};
    const auto matter = checked(world::makeMatterView(points, 1, nearLayout), name);
    auto expanded = nearLayout;
    expanded.coverage = {{-1e7, -1e7, -1e7}, {1e7, 1e7, 1e7}};
    const auto rebuilt = checked(world::rebuildIndex(matter, expanded), name + " larger margin");
    const auto field = checked(gravity::assembleGravityField(matter->fields), name);
    const auto rebuiltField = checked(gravity::assembleGravityField(rebuilt->fields), name + " reindexed");
    const auto surface = boundary(matter->fields->extents, shape);
    const world::Vector3Double translation{3e6, -4e6, 5e6};
    const auto shifted = radialInventory(shape, 1, translation);
    checkInventory(failures, name + " shifted", shifted, hollow ? massKilograms * 7 / 8 : massKilograms,
                   densityKilogramsPerCubicMeter, translation);
    const auto displaced = checked(world::makeMatterView(shifted, 2, expanded), name + " shifted");
    const auto shiftedField = checked(gravity::assembleGravityField(displaced->fields), name + " shifted");
    const auto central = checked(gravityAt(field, {}), name + " center");
    gravity::GravityView refinedField;
    if (!hollow) {
        const auto refined = checked(world::refineMatter(matter, std::array<std::uint32_t, 3>{0, 37, 79}),
                                     name + " local S09e partition");
        requireSimulationCondition(failures, refined.matter->fields->extents.size() > points.size(),
                                   "sphere S09e partition increases the material count");
        refinedField = checked(gravity::assembleGravityField(refined.matter->fields), name + " refined");
    }
    for (const auto& probe : probes) {
        const auto inputs = std::format("{} r/R={}", name, probe.fraction);
        const auto position = scaleVector(direction, probe.fraction * sphereRadiusMeters());
        const auto reading = checked(readPosition(matter, position), inputs);
        if (probe.fraction != 1) {
            const bool inside = !hollow && probe.fraction < 1;
            requireSimulationCondition(failures, reading.material.has_value() == inside,
                                       (inputs + " occupied status").c_str());
        }
        const auto sample = checked(gravityAt(field, position), inputs);
        const auto ideal = idealSample(probe.fraction, shape);
        checkSample(failures, inputs + " vs smooth", sample, ideal, probe.potentialTolerance,
                    probe.accelerationTolerance);
        if (probe.directionTolerance > 0) {
            checkDirection(failures, inputs, sample.accelerationMetersPerSecondSquared,
                           ideal.accelerationMetersPerSecondSquared, probe.directionTolerance);
        }
        if (hollow && probe.fraction < 0.5) {
            requireSimulationNear(failures, (inputs + " vs center").c_str(), sample.potentialJoulesPerKilogram,
                                  central.potentialJoulesPerKilogram, 2, "J/kg");
        }
        checkShape(failures, inputs, surface, densityKilogramsPerCubicMeter, position, sample);
        if (refinedField) {
            const auto refined = checked(gravityAt(refinedField, position), inputs + " refined");
            checkSample(failures, inputs + " unchanged support and density after S09e", refined, sample, 1e-8, 1e-13);
            checkSample(failures, inputs + " refined vs smooth", refined, ideal, probe.potentialTolerance,
                        probe.accelerationTolerance);
        }
        const auto wider = checked(gravityAt(rebuiltField, position), inputs + " larger margin");
        requireSimulationCondition(failures,
                                   wider.potentialJoulesPerKilogram == sample.potentialJoulesPerKilogram &&
                                       wider.accelerationMetersPerSecondSquared ==
                                           sample.accelerationMetersPerSecondSquared,
                                   (inputs + " identical after margin change").c_str());
        const auto translated =
            checked(gravityAt(shiftedField, addVectors(position, translation)), inputs + " translated");
        checkSample(failures, inputs + " translation", translated, sample, 2e-6, 1e-10);
    }
}
} // namespace derivean::simulation::test::gravitySpheres
