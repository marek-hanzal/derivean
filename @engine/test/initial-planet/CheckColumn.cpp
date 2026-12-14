#include "CheckColumn.hpp"
#include "CheckProjection.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "hydrostatic-geometry/constant/LayerVolumeTolerance.hpp"
#include "hydrostatic-geometry/fn/HydrostaticGeometry.hpp"
#include "hydrostatic-material/fn/Material.hpp"
#include "initial-planet/ControlInputs.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include <array>
#include <boost/multiprecision/cpp_dec_float.hpp>
#include <cstdio>
#include <limits>
#include <numbers>
#include <numeric>

namespace derivean::engine::test {
namespace {
using Real = boost::multiprecision::cpp_dec_float_100;
using Cubic = std::array<Real, 4>;
using Groups = std::array<Real, 3>;
constexpr double projectionTolerance = simulation::hydrostatic::relativeLayerVolumeTolerance;
constexpr double gravity = simulation::gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;

// Cubics in u = r / outerRadius, in order of increasing powers. Use only masses grouped
// by the observed number of outer vertices. See docs/motion-startproof.md for the change of variable.
Cubic cumulative(const Real& inner, const Real& enclosed, const Groups& groups) {
    const Real width = 1 - inner;
    const auto& [first, middle, last] = groups;
    const Real linear = 3 * first / width;
    const Real quadratic = 3 * (middle - first) / (width * width);
    const Real cubic = (first - 2 * middle + last) / (width * width * width);
    return {enclosed - inner * (linear - inner * (quadratic - inner * cubic)),
            linear - inner * (2 * quadratic - 3 * inner * cubic), quadratic - 3 * inner * cubic, cubic};
}

// Closed primitive of m(u) m'(u) weight(u) / u^4. A zero lower limit occurs only
// in the central shell where the mass polynomial is proportional to u^3.
Real integral(const Cubic& mass, const Cubic& weight, const Real& lower) {
    std::array<Real, 10> coefficients{};
    for (int first = 0; first < 4; ++first) {
        for (int second = 1; second < 4; ++second) {
            for (int third = 0; third < 4; ++third) {
                coefficients[first + second + third] += mass[first] * second * mass[second] * weight[third];
            }
        }
    }
    Real total{};
    for (int power = -3; power <= 5; ++power) {
        const auto& coefficient = coefficients[power + 4];
        if (coefficient == 0) {
            continue;
        }
        require(lower > 0 || power > 0, "S07 singular radial mass at the center");
        if (power == 0) {
            total -= coefficient * log(lower);
        } else {
            total += coefficient * (1 - pow(lower, power)) / power;
        }
    }
    return total;
}

Real halfMassRadius(const Cubic& mass, Real lower) {
    const Real target = (std::accumulate(mass.begin(), mass.end(), Real{}) + mass[0] +
                         lower * (mass[1] + lower * (mass[2] + lower * mass[3]))) /
                        2;
    Real upper = 1;
    for (unsigned iteration = 0; iteration < 80; ++iteration) {
        const Real radius = (upper + lower) / 2;
        const Real kilograms = mass[0] + radius * (mass[1] + radius * (mass[2] + radius * mass[3]));
        (kilograms < target ? lower : upper) = radius;
    }
    return upper;
}

struct ObservedShell {
    Groups mass{};
    Real iron{};
    Real silicate{};
    Groups volume{};
};

std::size_t group(const world::MaterialVolume& volume, double inner, double outer) {
    std::size_t count = 0;
    for (const auto& corner : volume.cornersMeters) {
        const double radius = computeVectorLength(corner);
        const bool exterior = radius > std::midpoint(inner, outer);
        compare(radius, exterior ? outer : inner, "S07 vertex radius m", projectionTolerance * outer);
        count += exterior;
    }
    require(count >= 1 && count <= 3, "S07 tetrahedron does not bridge its two shell surfaces");
    return count - 1;
}
} // namespace

void checkColumn(const initialPlanet::Initialization& initial, unsigned refinements) {
    const auto& planet = initial.planet;
    const auto& radial = planet.radial;
    const auto& fields = *planet.sample->matter->fields;
    const auto count = radial.shells.size();
    const auto control = simulation::test::initialControls::prepareControl(initial.parameters, count);
    const double entropy = control.layers.front().specificEntropyJoulesPerKilogramKelvin.value();
    std::vector<simulation::hydrostatic::GeometryLayer> layers;
    for (const auto& shell : radial.shells) {
        layers.push_back({shell.components, shell.volumeCubicMeters, shell.internalEnergyJoules});
    }
    const auto reference = simulation::hydrostatic::buildHydrostaticGeometry(layers, refinements, 0);
    if (!reference) {
        throw std::runtime_error(reference.error().reason);
    }
    checkProjection(initial, *reference, refinements, entropy);
    require(!fields.extents.empty() && radial.diagnostics.maximumRelativePressureError <= control.relativeTolerance &&
                radial.diagnostics.maximumRelativeBalanceError <= control.relativeTolerance,
            "S07 equilibrium iteration count or residual differs from the solve contract");
    const auto& corners = planet.balance.corners;
    const double target = std::sqrt(control.relativeTolerance) * gravity * initial.parameters.massKilograms /
                          (radial.radiusMeters * radial.radiusMeters);
    require(corners && initial.relaxationIterations <= 128, "S07 missing corner or relaxation diagnostics");
    compare(corners->maximumAccelerationMetersPerSecondSquared, 0, "S07 relaxed peak m/s^2", target);
    compare(radial.centralPressurePascals, radial.shells.front().innerPressurePascals, "S07 central Pa");
    compare(radial.shells.back().outerPressurePascals, 0, "S07 free surface Pa");
    compare(radial.radiusMeters, radial.shells.back().outerRadiusMeters, "S07 outer radius m");
    const double scale =
        computeVectorLength(reference->points.back().extent.cornersMeters.back()) / radial.radiusMeters;
    std::vector<ObservedShell> shells(count);
    std::vector<std::size_t> groups;
    Real pressureVolume{};
    for (std::size_t point = 0; point < fields.extents.size(); ++point) {
        const auto index = planet.layerByPoint.at(point);
        auto& current = shells.at(index);
        const auto& shell = radial.shells[index];
        const auto& extent = reference->points.at(point).extent;
        const auto part = group(extent, scale * shell.innerRadiusMeters, scale * shell.outerRadiusMeters);
        groups.push_back(part);
        const auto components = world::pointComponents(fields, point);
        require(components.size() == 2, "S07 column requires both components");
        current.mass[part] += Real(components.front().kilograms) + components.back().kilograms;
        current.iron += components.front().kilograms;
        current.silicate += components.back().kilograms;
        current.volume[part] += world::materialVolumeCubicMeters(extent);
    }
    const double tolerance = control.relativeTolerance + 4 * projectionTolerance;
    std::vector<Groups> density(count);
    Real enclosed{}, binding{};
    for (std::size_t index = 0; index < count; ++index) {
        const auto& current = shells[index];
        const auto& shell = radial.shells[index];
        const auto location = std::format("S07 shell {} ", index);
        const auto check = [&](const Real& sum, double amount, std::string_view field) {
            compare(sum.convert_to<double>(), amount, location + std::string(field),
                    projectionTolerance * std::abs(amount));
        };
        const double fraction = static_cast<double>(index + 1) / count;
        compare(shell.outerMassFraction, fraction * fraction * fraction, location + "outer mass fraction",
                8 * std::numeric_limits<double>::epsilon());
        compare(shell.innerMassFraction, index ? radial.shells[index - 1].outerMassFraction : 0,
                location + "inner mass fraction");
        compare(shell.innerRadiusMeters, index ? radial.shells[index - 1].outerRadiusMeters : 0,
                location + "inner radius m");
        if (index) {
            compare(shell.innerPressurePascals, radial.shells[index - 1].outerPressurePascals,
                    location + "interface Pa");
        }
        const double share = shell.outerMassFraction - shell.innerMassFraction;
        check(current.iron, share * control.inventory.front().kilograms, "Fe kg");
        check(current.silicate, share * control.inventory.back().kilograms, "Mg2SiO4 kg");
        check(std::accumulate(current.volume.begin(), current.volume.end(), Real{}), shell.volumeCubicMeters, "m^3");
        const auto recover = [&](double pressure) {
            const auto response = simulation::hydrostatic::evaluateMaterialState(
                {shell.components,
                 std::midpoint(shell.innerMassFraction, shell.outerMassFraction),
                 pressure,
                 shell.temperatureKelvin,
                 {},
                 entropy});
            if (!response) {
                throw std::runtime_error(location + response.error().reason);
            }
            return *response;
        };
        const Real outer = shell.outerRadiusMeters;
        const Real inner = Real(shell.innerRadiusMeters) / outer;
        const auto mass = cumulative(inner, enclosed, current.mass);
        const Real factor = gravity / (4 * std::numbers::pi * pow(outer, 4));
        const auto pressureAt = [&](const Real& level) -> Real {
            return shell.outerPressurePascals + factor * integral(mass, {1, 0, 0, 0}, level);
        };
        compare(shell.innerPressurePascals, pressureAt(inner).convert_to<double>(), location + "inner Pa",
                tolerance * shell.innerPressurePascals);
        // The spherical center and every occupied interface must themselves be covered by S04.
        require(recover(shell.innerPressurePascals).temperatureKelvin > 0, location + "invalid interface K");
        const double half = pressureAt(halfMassRadius(mass, inner)).convert_to<double>();
        compare(shell.pressurePascals, half, location + "half-mass Pa", tolerance * shell.pressurePascals);
        compare(shell.temperatureKelvin, recover(half).temperatureKelvin, location + "half-mass K", 1.e-6);
        const double kilograms = world::componentMassKilograms(shell.components);
        Real internal{};
        for (std::size_t part = index ? 0 : 2; part < 3; ++part) {
            Groups unit{};
            unit[part] = 1;
            const auto weight = cumulative(inner, 0, unit);
            const Real pressure = shell.outerPressurePascals + factor * integral(mass, weight, inner);
            const auto material = recover(pressure.convert_to<double>());
            pressureVolume += pressure * current.volume[part];
            density[index][part] = material.densityKilogramsPerCubicMeter;
            internal += current.mass[part] * material.internalEnergyJoules / kilograms;
        }
        compare(shell.internalEnergyJoules / kilograms, (internal / kilograms).convert_to<double>(),
                location + "specific energy J/kg", 0.001);
        binding -= gravity * integral(mass, {0, 0, 0, 1}, inner) / outer;
        enclosed += current.iron + current.silicate;
    }
    double greatest = 0;
    for (std::size_t point = 0; point < groups.size(); ++point) {
        const double expected = density.at(planet.layerByPoint[point])[groups[point]].convert_to<double>();
        const double kilograms = world::componentMassKilograms(world::pointComponents(fields, point));
        const double volume = world::materialVolumeCubicMeters(reference->points[point].extent);
        compare(kilograms, expected * volume, std::format("S07 point {} prescribed kg", point), 1.e-6 * volume);
        greatest = std::max(greatest, std::abs(kilograms / volume - expected));
    }
    const double energy = binding.convert_to<double>();
    compare(radial.gravitationalEnergyJoules, energy, "S07 radial binding J", tolerance * std::abs(energy));
    const double residual = (3 * pressureVolume + binding).convert_to<double>();
    compare(residual, 0, "S07 radial virial J", tolerance * std::abs(energy));
    std::printf("S07 column | max density difference %.12g kg/m^3, binding %.12g J, radial virial %.12g J (%.12g)\n",
                greatest, energy, residual, residual / -energy);
}
} // namespace derivean::engine::test
