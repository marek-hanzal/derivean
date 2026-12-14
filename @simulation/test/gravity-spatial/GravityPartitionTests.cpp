#include "gravity-spatial/GravityPartitionReference.hpp"
#include "gravity-spheres/SphereChecks.hpp"
#include "matter-refinement/fn/RefineMatter.hpp"

namespace derivean::simulation::test {
namespace {
using gravitySpatial::boundaryWrench;
using gravitySpatial::tetrahedronSurface;
using gravitySpheres::checked;
using gravitySpheres::checkSample;
using gravitySpheres::checkVector;
using world::MaterialPointInput;
using world::MaterialVolume;
using world::Vector3Double;

constexpr Vector3Double leftCorner{-2, 0, 0};
constexpr Vector3Double rightCorner{2, 0, 0};
constexpr Vector3Double edgeMidpoint{};
constexpr Vector3Double upperCorner{0, 1, 0};
constexpr Vector3Double backCorner{0, 0, 1};
constexpr MaterialVolume parent{{leftCorner, rightCorner, upperCorner, backCorner}};
constexpr std::array halves{MaterialVolume{{leftCorner, edgeMidpoint, upperCorner, backCorner}},
                            MaterialVolume{{edgeMidpoint, rightCorner, upperCorner, backCorner}}};
constexpr Vector3Double leftCentroid{-0.5, 0.25, 0.25};
constexpr Vector3Double rightCentroid{0.5, 0.25, 0.25};
constexpr world::SpatialLayout layout{{{-4, -4, -4}, {4, 4, 4}}, 1, 2048};

constexpr double homogeneousDensity = 6000;
constexpr std::array contrastDensity{3000.0, 9000.0};
constexpr std::array contrastMass{1000.0, 3000.0};
constexpr double totalMassKilograms = 4000;
constexpr std::array stageNames{"homogeneous parent", "homogeneous children", "contrast children",
                                "restricted contrast children"};

void checkInventory(int& failures, const gravity::GravityView& field, const std::string& inputs,
                    double firstMomentOnXAxis) {
    world::CompensatedSum mass;
    world::CompensatedSum volume;
    Vector3Double firstMoment{};
    for (std::size_t owner = 0; owner < field->massesKilograms.size(); ++owner) {
        const double kilograms = field->massesKilograms[owner];
        const auto& extent = field->fields->extents[owner];
        world::accumulate(mass, kilograms);
        world::accumulate(volume, materialVolumeCubicMeters(extent));
        firstMoment = addVectors(firstMoment, scaleVector(volumeCentroid(extent), kilograms));
    }
    requireSimulationNear(failures, inputs.c_str(), world::combined(mass), totalMassKilograms, 1e-12, "kg");
    requireSimulationNear(failures, inputs.c_str(), world::combined(volume), 2.0 / 3, 5e-16, "m^3");
    checkVector(failures, inputs + " first mass moment", firstMoment, {firstMomentOnXAxis, 1000, 1000}, 1e-12, "kg m");
}

gravity::GravitySample combine(gravity::GravitySample left, gravity::GravitySample right) {
    return {left.potentialJoulesPerKilogram + right.potentialJoulesPerKilogram,
            addVectors(left.accelerationMetersPerSecondSquared, right.accelerationMetersPerSecondSquared)};
}

void checkProbes(int& failures, const std::array<gravity::GravityView, 4>& fields) {
    const auto left = tetrahedronSurface(halves[0]);
    const auto right = tetrahedronSurface(halves[1]);
    const auto whole = tetrahedronSurface(parent);
    for (const auto& probe : {leftCentroid, rightCentroid, Vector3Double{0, 0.25, 0.25}, Vector3Double{4, 2, -1}}) {
        const auto description =
            std::format("partition probe ({}, {}, {}) m", probe.coordinateX, probe.coordinateY, probe.coordinateZ);
        const auto reference = [&](unsigned panels) {
            return combine(gravitySpheres::shapeSample(left, contrastDensity[0], probe, panels),
                           gravitySpheres::shapeSample(right, contrastDensity[1], probe, panels));
        };
        const auto contrast = reference(8);
        const auto homogeneous = gravitySpheres::shapeSample(whole, homogeneousDensity, probe, 8);
        checkSample(failures, description + " contrast boundary 4 vs 8 panels", reference(4), contrast, 2e-19, 2e-19);
        checkSample(failures, description + " homogeneous boundary 4 vs 8 panels",
                    gravitySpheres::shapeSample(whole, homogeneousDensity, probe, 4), homogeneous, 2e-19, 2e-19);
        std::array<gravity::GravitySample, stageNames.size()> readings{};
        for (std::size_t stage = 0; stage < fields.size(); ++stage) {
            const auto caseName = std::format("{} {}", description, stageNames[stage]);
            readings[stage] = checked(gravity::gravityAt(fields[stage], probe), caseName);
            checkSample(failures, caseName, readings[stage], stage < 2 ? homogeneous : contrast, 3e-19, 3e-19);
        }
        const auto expectedChange = subtractVectors(contrast.accelerationMetersPerSecondSquared,
                                                    homogeneous.accelerationMetersPerSecondSquared);
        const auto observedChange = subtractVectors(readings[3].accelerationMetersPerSecondSquared,
                                                    readings[0].accelerationMetersPerSecondSquared);
        checkVector(failures, description + " acceleration change at fixed total mass", observedChange, expectedChange,
                    6e-19, "m/s^2");
        requireSimulationCondition(failures, computeVectorLength(observedChange) > 1e-10,
                                   (description + " density-contrast signal exceeds 1e-10 m/s^2").c_str());
    }
}

using gravitySpatial::BoundaryWrench;

void checkWrench(int& failures, const std::string& inputs, BoundaryWrench actual, BoundaryWrench reference,
                 double tolerance) {
    checkVector(failures, inputs + " force", actual.forceNewtons, reference.forceNewtons, tolerance, "N");
    checkVector(failures, inputs + " torque", actual.torqueNewtonMeters, reference.torqueNewtonMeters, tolerance,
                "N m");
    requireSimulationNear(failures, (inputs + " dilation").c_str(), actual.dilationJoules, reference.dilationJoules,
                          tolerance, "J");
}

void checkMechanics(int& failures, const std::array<gravity::GravityView, 4>& fields) {
    const auto left = tetrahedronSurface(halves[0]);
    const auto right = tetrahedronSurface(halves[1]);
    const auto self = boundaryWrench(left, left, leftCentroid, 16);
    const auto attraction = boundaryWrench(left, right, leftCentroid, 16);
    const auto reaction = boundaryWrench(right, left, rightCentroid, 16);
    constexpr double referenceTolerance = 5e-18;
    checkWrench(failures, "left self, 8 vs 16 panels", boundaryWrench(left, left, leftCentroid, 8), self,
                referenceTolerance);
    checkWrench(failures, "right on left, 8 vs 16 panels", boundaryWrench(left, right, leftCentroid, 8), attraction,
                referenceTolerance);
    checkWrench(failures, "left on right, 8 vs 16 panels", boundaryWrench(right, left, rightCentroid, 8), reaction,
                referenceTolerance);

    const double unitSelfEnergyJoules = self.dilationJoules / 5;
    const double unitMutualEnergyJoules = (attraction.dilationJoules + reaction.dilationJoules) / 5;
    for (std::size_t stage = 0; stage < fields.size(); ++stage) {
        const auto description = std::format("partition mechanics {}", stageNames[stage]);
        const auto mechanics = checked(gravity::gravityMechanics(fields[stage]), description);
        const auto densities = stage < 2 ? std::array{homogeneousDensity, homogeneousDensity} : contrastDensity;
        const double mutualScale = densities[0] * densities[1];
        const std::array selfEnergies{unitSelfEnergyJoules * densities[0] * densities[0],
                                      unitSelfEnergyJoules * densities[1] * densities[1]};
        const double expectedEnergy = selfEnergies[0] + selfEnergies[1] + unitMutualEnergyJoules * mutualScale;
        requireSimulationNear(failures, description.c_str(), mechanics.potentialEnergyJoules, expectedEnergy, 2e-10,
                              "J");

        std::array<Vector3Double, 2> forces{}, torques{};
        Vector3Double resultant{}, totalTorque{};
        for (const auto& volume : mechanics.volumes) {
            const auto side = volume.centroidMeters.coordinateX < 0 ? 0u : 1u;
            const auto origin = side == 0 ? leftCentroid : rightCentroid;
            forces[side] = addVectors(forces[side], volume.forceNewtons);
            torques[side] = addVectors(
                torques[side],
                addVectors(volume.torqueAboutCentroidNewtonMeters,
                           computeCrossProduct(subtractVectors(volume.centroidMeters, origin), volume.forceNewtons)));
            resultant = addVectors(resultant, volume.forceNewtons);
            totalTorque =
                addVectors(totalTorque, addVectors(volume.torqueAboutCentroidNewtonMeters,
                                                   computeCrossProduct(volume.centroidMeters, volume.forceNewtons)));
        }
        checkVector(failures, description + " net internal force", resultant, {}, 2e-18, "N");
        checkVector(failures, description + " net internal torque", totalTorque, {}, 2e-18, "N m");
        if (stage == 0) {
            requireSimulationCondition(failures,
                                       mechanics.volumes[0].selfEnergyJoules == mechanics.potentialEnergyJoules,
                                       "one homogeneous parent, entire energy is its own self energy");
            continue;
        }
        for (std::size_t side = 0; side < selfEnergies.size(); ++side) {
            const auto inputs = description + (side == 0 ? " left half" : " right half");
            const auto& reference = side == 0 ? attraction : reaction;
            checkVector(failures, inputs + " force", forces[side], scaleVector(reference.forceNewtons, mutualScale),
                        2e-8, "N");
            checkVector(failures, inputs + " torque", torques[side],
                        scaleVector(reference.torqueNewtonMeters, mutualScale), 4e-9, "N m");
            if (stage < 3) {
                requireSimulationNear(failures, (inputs + " self energy").c_str(),
                                      mechanics.volumes[side].selfEnergyJoules, selfEnergies[side], 6e-11, "J");
            }
        }
    }
}

void checkUnsupportedGradient(int& failures, MaterialPointInput point) {
    point.fieldGradients = {{world::MaterialFieldQuantity::componentMass, 1, {12, 0, 0}}};
    const auto affine = checked(world::makeMatterView(std::span(&point, 1), 17, layout), "affine mass density");
    const auto split = checked(world::refineMatter(affine, std::array{std::uint32_t{0}}), "affine mass restriction");
    for (const auto& matter : {affine, split.matter}) {
        const auto field = gravity::assembleGravityField(matter->fields);
        requireSimulationCondition(failures, !field && field.error().contains("requires uniform mass density"),
                                   "S05 rejects nonzero affine mass gradient both before and after S09e restriction");
    }
}
} // namespace

void checkGravityPartition(int& failures) {
    const MaterialPointInput input{parent, {{1, totalMassKilograms}}, 0, {}};
    const auto coarse = checked(world::makeMatterView(std::span(&input, 1), 17, layout), "one homogeneous parent");
    const auto split = checked(world::refineMatter(coarse, std::array{std::uint32_t{0}}), "homogeneous S09e partition");
    if (split.matter->fields->extents.size() != halves.size()) {
        throw std::runtime_error("Longest-edge partition of the symmetric 4 m edge needs two children");
    }
    std::array<MaterialPointInput, 2> contrast{};
    for (std::size_t side = 0; side < halves.size(); ++side) {
        const auto extent = split.matter->fields->extents[side];
        requireSimulationCondition(failures, extent.cornersMeters == halves[side].cornersMeters,
                                   "S09e support is the expected half of the 4 m parent");
        contrast[side] = {extent, {{1, contrastMass[side]}}, 0, {}};
    }
    const auto resolved = checked(world::makeMatterView(contrast, 17, layout), "3000 and 9000 kg/m^3");
    const auto refined = checked(world::refineMatter(resolved, std::array{std::uint32_t{0}, std::uint32_t{1}}),
                                 "density jump preserved by S09e restriction");
    const std::array fields{
        checked(gravity::assembleGravityField(coarse->fields), "homogeneous parent"),
        checked(gravity::assembleGravityField(split.matter->fields), "homogeneous children"),
        checked(gravity::assembleGravityField(resolved->fields), "contrast children"),
        checked(gravity::assembleGravityField(refined.matter->fields), "refined contrast children")};
    requireSimulationCondition(
        failures, refined.matter->fields->extents.size() == 4 && split.source == coarse && refined.source == resolved,
        "S09e retains source identity for both private restrictions");
    for (std::size_t stage = 0; stage < fields.size(); ++stage) {
        checkInventory(failures, fields[stage], std::format("partition {} balances", stageNames[stage]),
                       stage < 2 ? 0 : 1000);
    }
    checkProbes(failures, fields);
    checkMechanics(failures, fields);
    checkUnsupportedGradient(failures, input);
}
} // namespace derivean::simulation::test
