#include "SimulationTestSupport.hpp"
#include "gravity/SphereFixture.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "gravity/fn/Gravity.hpp"
#include "gravity/fn/SphereKernel.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <format>
#include <vector>

namespace derivean::simulation::test {
namespace {
using gravitySpheres::assemblePoints;
using gravitySpheres::makeTetrahedronPoint;
constexpr double gravitationalConstant = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;

void checkHollowShellTheorem(int& failures) {
    // Centrosymmetric spherical shell of 320 equal-area elements (refinement 2 > 256 exercises Barnes-Hut).
    constexpr double shellRadiusMeters = 1.0e6;
    constexpr double elementMassKilograms = 1.0e18;
    const auto faces = gravitySpheres::unitSurface(2);
    std::vector<world::MaterialPointInput> shellPoints;
    shellPoints.reserve(faces.size());
    double totalMassKilograms = 0.0;
    for (const auto& face : faces) {
        const world::Vector3Double faceNormal =
            world::normalizeVector(world::addVectors(face[0], world::addVectors(face[1], face[2])));
        const world::Vector3Double centerMeters = world::scaleVector(faceNormal, shellRadiusMeters);
        shellPoints.push_back(makeTetrahedronPoint(centerMeters, 5.0e4, elementMassKilograms));
        totalMassKilograms += elementMassKilograms;
    }
    const auto shellField = assemblePoints(shellPoints);
    const double surfaceGravity = gravitationalConstant * totalMassKilograms / (shellRadiusMeters * shellRadiusMeters);

    const auto centerSample = gravity::gravityAt(shellField, {0.0, 0.0, 0.0}).value();
    requireSimulationNear(failures, "hollow shell center acceleration",
                          world::computeVectorLength(centerSample.accelerationMetersPerSecondSquared), 0.0,
                          1.0e-3 * surfaceGravity, "m/s^2");
    const auto interiorOffCenter = gravity::gravityAt(shellField, {2.0e5, -1.0e5, 1.5e5}).value();
    requireSimulationNear(failures, "hollow shell off-center interior acceleration",
                          world::computeVectorLength(interiorOffCenter.accelerationMetersPerSecondSquared), 0.0,
                          1.0e-2 * surfaceGravity, "m/s^2");
    for (double radiusMultiplier : {1.5, 3.0}) {
        const double radius = radiusMultiplier * shellRadiusMeters;
        const world::Vector3Double direction = world::normalizeVector({1.0, 2.0, -2.0});
        const auto exteriorSample = gravity::gravityAt(shellField, world::scaleVector(direction, radius)).value();
        const double expectedAcceleration = gravitationalConstant * totalMassKilograms / (radius * radius);
        const double expectedPotential = -gravitationalConstant * totalMassKilograms / radius;
        const double difference = world::computeVectorLength(world::subtractVectors(
            exteriorSample.accelerationMetersPerSecondSquared, world::scaleVector(direction, -expectedAcceleration)));
        requireSimulationNear(failures,
                              std::format("hollow shell exterior acceleration at {} R", radiusMultiplier).c_str(),
                              difference, 0.0, 5.0e-3 * expectedAcceleration, "m/s^2");
        requireSimulationNear(
            failures, std::format("hollow shell exterior potential at {} R", radiusMultiplier).c_str(),
            exteriorSample.potentialJoulesPerKilogram, expectedPotential, 5.0e-3 * std::abs(expectedPotential), "J/kg");
    }
}

void checkBarnesHutAgainstDirectReference(int& failures) {
    constexpr std::size_t bodyCount = 400;
    std::vector<world::MaterialPointInput> bodies;
    bodies.reserve(bodyCount);
    for (std::size_t index = 0; index < bodyCount; ++index) {
        const double parameter = static_cast<double>(index) + 0.5;
        const double goldenAngle = 2.399963229728653 * parameter;
        const double elevation = 1.0 - 2.0 * parameter / static_cast<double>(bodyCount);
        const double radialScale = std::sqrt(std::max(0.0, 1.0 - elevation * elevation));
        const double radius = 2.0e5 + 8.0e5 * std::cbrt(parameter / static_cast<double>(bodyCount));
        const world::Vector3Double center{radius * radialScale * std::cos(goldenAngle),
                                          radius * radialScale * std::sin(goldenAngle), radius * elevation};
        bodies.push_back(makeTetrahedronPoint(center, 4.0e4 + 5.0e3 * static_cast<double>(index % 4),
                                              1.0e18 * (1.0 + 0.25 * static_cast<double>(index % 5))));
    }
    const auto field = assemblePoints(bodies);
    const auto treeMechanics = gravity::gravityMechanics(field).value();

    std::vector<world::Vector3Double> directForces(bodyCount);
    double directPotentialEnergy = 0.0;
    for (std::size_t point = 0; point < bodyCount; ++point) {
        directPotentialEnergy +=
            gravity::sphereSelfEnergyJoules(field->massesKilograms[point], field->equivalentRadiiMeters[point]).value();
    }
    for (std::size_t first = 0; first < bodyCount; ++first) {
        for (std::size_t second = first + 1; second < bodyCount; ++second) {
            const double softening = gravity::pairwiseSofteningRadiusMeters(field->equivalentRadiiMeters[first],
                                                                            field->equivalentRadiiMeters[second]);
            const auto sample =
                gravity::evaluateSphereSample(field->centroidsMeters[second], field->massesKilograms[second], softening,
                                              field->centroidsMeters[first])
                    .value();
            const auto force =
                world::scaleVector(sample.accelerationMetersPerSecondSquared, field->massesKilograms[first]);
            directForces[first] = world::addVectors(directForces[first], force);
            directForces[second] = world::subtractVectors(directForces[second], force);
            directPotentialEnergy += field->massesKilograms[first] * sample.potentialJoulesPerKilogram;
        }
    }

    double squaredForceError = 0.0;
    double squaredForceReference = 0.0;
    world::Vector3Double netTreeForce{};
    double forceMagnitudeSum = 0.0;
    for (std::size_t point = 0; point < bodyCount; ++point) {
        const auto errorVector = world::subtractVectors(treeMechanics.volumes[point].forceNewtons, directForces[point]);
        squaredForceError += world::computeVectorLengthSquared(errorVector);
        squaredForceReference += world::computeVectorLengthSquared(directForces[point]);
        netTreeForce = world::addVectors(netTreeForce, treeMechanics.volumes[point].forceNewtons);
        forceMagnitudeSum += world::computeVectorLength(treeMechanics.volumes[point].forceNewtons);
    }
    const double relativeRootMeanSquareForceError = std::sqrt(squaredForceError / squaredForceReference);
    const double relativeEnergyError =
        std::abs(treeMechanics.potentialEnergyJoules - directPotentialEnergy) / std::abs(directPotentialEnergy);
    const double relativeMomentumResidual = world::computeVectorLength(netTreeForce) / forceMagnitudeSum;
    requireSimulationNear(failures, "400-body Barnes-Hut root-mean-square force error vs direct",
                          relativeRootMeanSquareForceError, 0.0, 5.0e-3, "relative");
    requireSimulationNear(failures, "400-body Barnes-Hut energy error vs direct", relativeEnergyError, 0.0, 1.0e-3,
                          "relative");
    requireSimulationNear(failures, "400-body Barnes-Hut momentum residual", relativeMomentumResidual, 0.0, 2.0e-3,
                          "relative");
}

void checkDeterminismCancellationAndTiming(int& failures) {
    const auto measureGrid = [&](std::size_t targetVolumes) {
        const unsigned refinement = targetVolumes == 200 ? 0U : (targetVolumes == 800 ? 1U : 2U);
        const auto inner = gravitySpheres::sphereVolumes(2.5e6, refinement, gravitySpheres::Shape::solid);
        const auto outer = gravitySpheres::sphereVolumes(5.0e6, refinement, gravitySpheres::Shape::shell);
        std::vector<world::MaterialPointInput> points;
        points.reserve(inner.size() + 3 * outer.size());
        for (const auto& extent : inner) {
            points.push_back({extent, {{1, 5500.0 * world::materialVolumeCubicMeters(extent)}}, 0.0, {}});
        }
        for (int shellIndex = 0; shellIndex < 3; ++shellIndex) {
            const double scale = 0.75 + 0.25 * static_cast<double>(shellIndex);
            for (auto extent : outer) {
                for (auto& corner : extent.cornersMeters) {
                    corner = world::scaleVector(corner, scale);
                }
                points.push_back({extent, {{1, 4000.0 * world::materialVolumeCubicMeters(extent)}}, 0.0, {}});
            }
        }
        const auto fields = world::assembleMaterialFields(points, 1).value();
        const auto start = std::chrono::steady_clock::now();
        const auto firstField = gravity::assembleGravityField(fields).value();
        const auto firstMechanics = gravity::gravityMechanicsWithDiagnostics(firstField).value();
        const double elapsedMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();

        const auto secondField = gravity::assembleGravityField(fields).value();
        const auto secondMechanics = gravity::gravityMechanicsWithDiagnostics(secondField).value();
        const bool energyBitEqual = std::bit_cast<std::uint64_t>(firstMechanics.potentialEnergyJoules) ==
                                    std::bit_cast<std::uint64_t>(secondMechanics.potentialEnergyJoules);
        bool volumesBitEqual = firstMechanics.volumes.size() == secondMechanics.volumes.size();
        for (std::size_t point = 0; volumesBitEqual && point < firstMechanics.volumes.size(); ++point) {
            const auto& left = firstMechanics.volumes[point];
            const auto& right = secondMechanics.volumes[point];
            volumesBitEqual = std::bit_cast<std::uint64_t>(left.forceNewtons.coordinateX) ==
                                  std::bit_cast<std::uint64_t>(right.forceNewtons.coordinateX) &&
                              std::bit_cast<std::uint64_t>(left.forceNewtons.coordinateY) ==
                                  std::bit_cast<std::uint64_t>(right.forceNewtons.coordinateY) &&
                              std::bit_cast<std::uint64_t>(left.forceNewtons.coordinateZ) ==
                                  std::bit_cast<std::uint64_t>(right.forceNewtons.coordinateZ) &&
                              std::bit_cast<std::uint64_t>(left.selfEnergyJoules) ==
                                  std::bit_cast<std::uint64_t>(right.selfEnergyJoules);
        }
        requireSimulationCondition(failures, energyBitEqual && volumesBitEqual,
                                   std::format("{} volumes bitwise deterministic replay", points.size()).c_str());

        std::stop_source stopSource;
        stopSource.request_stop();
        const auto cancelled = gravity::gravityMechanicsWithDiagnostics(firstField, stopSource.get_token());
        requireSimulationCondition(failures, !cancelled && cancelled.error().reason.contains("cancelled"),
                                   std::format("{} volumes honors cancellation token", points.size()).c_str());

        if (currentTest.verbose) {
            std::printf("[gravity] %4zu volumes | assemble + mechanics %.3f ms | U = %.12g J\n", points.size(),
                        elapsedMilliseconds, firstMechanics.potentialEnergyJoules);
        }
    };

    measureGrid(200);
    measureGrid(800);
    measureGrid(3200);
}
} // namespace

int runGravityTreeTests() {
    int failures = 0;
    checkHollowShellTheorem(failures);
    checkBarnesHutAgainstDirectReference(failures);
    checkDeterminismCancellationAndTiming(failures);
    return failures;
}
} // namespace derivean::simulation::test
