#include "Gravity.hpp"
#include "Study.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "initial-planet/ControlInputs.hpp"
#include "initial-planet/RelaxationLimit.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-motion-stage/fn/EvaluateStage.hpp"
#include <cstdio>
#include <numbers>

namespace derivean::engine::test::seededStudy {
namespace {
using world::Vector3Double;

struct Peak {
    double magnitude{};
    std::size_t owner{};
    std::size_t corner{};

    void include(Vector3Double acceleration, std::size_t point, std::size_t vertex) {
        const double value = computeVectorLength(acceleration);
        require(std::isfinite(value), std::format("nonfinite acceleration at point {} corner {}", point, vertex));
        if (value > magnitude) {
            *this = {value, point, vertex};
        }
    }
};

// For linear position and acceleration the degree-two tetrahedron mean is
// (4 f(centroid) + mean of f(vertices)) / 5 for f = x dot a. See docs/motion-startproof.md.
double meanMoment(const world::MaterialVolume& volume, const simulation::motion::CornerVectors& acceleration) {
    Vector3Double center{};
    double vertexSum = 0;
    for (std::size_t index = 0; index < acceleration.size(); ++index) {
        center = addVectors(center, scaleVector(acceleration[index], 0.25));
        vertexSum += computeDotProduct(volume.cornersMeters[index], acceleration[index]);
    }
    return (4 * computeDotProduct(world::volumeCentroid(volume), center) + vertexSum / 4) / 5;
}
} // namespace

void checkRest(const Initialization& control, const initialPlanet::Initialization* original) {
    namespace motion = simulation::motion;
    const auto& matter = fields(control);
    const auto stage = motion::evaluateStage(control.sample->matter, motion::recoverMotionMaterial, {});
    if (!stage) {
        throw std::runtime_error(std::format("S08 unmixed S10 acceleration failed at point {} | {}",
                                             stage.error().point ? std::to_string(*stage.error().point) : "unknown",
                                             stage.error().reason));
    }
    const auto& mechanics = stage->gravity.mechanics;
    require(stage->matter == control.sample->matter && mechanics.field->fields == control.sample->matter->fields &&
                mechanics.field->massesKilograms == control.mechanics.field->massesKilograms,
            "S10 changed S08 sources before motion");
    compareMechanics(mechanics, control.mechanics);
    world::CompensatedSum pressureVolume, occupied, moment, radiusMoment;
    Peak peak, tangent;
    for (std::size_t point = 0; point < matter.extents.size(); ++point) {
        const auto& volume = matter.extents[point];
        const auto cubicMeters = world::materialVolumeCubicMeters(volume);
        const auto kilograms = world::componentMassKilograms(world::pointComponents(matter, point));
        const auto& state = stage->material.states.at(point);
        const auto& source = control.material.at(point);
        const auto location = std::format("S10 unmixed point {}", point);
        compare(state.volumeCubicMeters, cubicMeters, location + " m^3");
        compare(state.internalEnergyJoules, matter.internalEnergyJoules.at(point), location + " J");
        // General and accelerated S04 roots each have their own recovery budget.
        compare(state.pressurePascals, source.pressurePascals, location + " Pa", 0.1);
        compare(state.temperatureKelvin, source.temperatureKelvin, location + " K", 2.e-6);
        const auto& acceleration = stage->forces.accelerationMetersPerSecondSquared.at(point);
        world::accumulate(pressureVolume, state.pressurePascals * cubicMeters);
        world::accumulate(occupied, cubicMeters);
        world::accumulate(moment, kilograms * meanMoment(volume, acceleration));
        for (std::size_t index = 0; index < acceleration.size(); ++index) {
            const auto corner = volume.cornersMeters[index];
            world::accumulate(radiusMoment, kilograms * computeVectorLength(corner) / 4);
            peak.include(acceleration[index], point, index);
            if (computeVectorLength(corner) > 0) {
                tangent.include(projectOntoTangentPlane(acceleration[index], normalizeVector(corner)), point, index);
            }
        }
    }
    const double radius = std::cbrt(3 * world::combined(occupied) / (4 * std::numbers::pi));
    const double surfaceGravity =
        simulation::gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared *
        control.parameters.massKilograms / (radius * radius);
    const double pressure = 3 * world::combined(pressureVolume);
    const double binding = mechanics.potentialEnergyJoules;
    const double residual = pressure + binding;
    std::printf("S08 rest | %zu points, radius %.12g m, surface gravity %.12g m/s^2, 3 integral p dV %.12g J, "
                "S10 gravity %.12g J, virial %.12g J (%.12g), acceleration moment %.12g J, "
                "max %.12g m/s^2 at %zu/%zu, max tangential %.12g m/s^2 at %zu/%zu\n",
                matter.extents.size(), radius, surfaceGravity, pressure, binding, residual, residual / -binding,
                world::combined(moment), peak.magnitude, peak.owner, peak.corner, tangent.magnitude, tangent.owner,
                tangent.corner);
    const auto input = simulation::test::initialControls::prepareControl(control.parameters, control.shellCount);
    // Standalone S08 samples retain only the occupied geometry. Paired checks use the exact S07 scale.
    const double scale = original ? original->planet.radial.radiusMeters : radius;
    const double target = relaxationLimit(input.relativeTolerance, control.parameters.massKilograms, scale);
    const double identityTolerance = 1.e-10 * (pressure - binding);
    // Linear interpolation bounds |a| by its largest corner and |x| by the interpolated vertex norms.
    const double virialLimit = (target * world::combined(radiusMoment) + identityTolerance) / -binding;
    std::printf("S08 equilibrium limits | acceleration %.12g m/s^2, absolute relative virial %.12g\n", target,
                virialLimit);
    compare(world::combined(moment), residual, "S08 rest virial J", identityTolerance);
    compare(peak.magnitude, 0, std::format("S08 unmixed point {} corner {} peak m/s^2", peak.owner, peak.corner),
            target);
    compare(residual / -binding, 0, "S08 unmixed relative virial", virialLimit);
}
} // namespace derivean::engine::test::seededStudy
