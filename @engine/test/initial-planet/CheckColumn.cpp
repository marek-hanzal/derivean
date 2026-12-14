#include "CheckColumn.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "hydrostatic-geometry/constant/LayerVolumeTolerance.hpp"
#include "initial-equilibrium/fn/Solve.hpp"
#include "initial-planet/ControlInputs.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/fn/MaterialField.hpp"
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
    Real energy{};
    Real volume{};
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
    const auto solved = simulation::initialEquilibrium::solve(initial.parameters, count, refinements, 0);
    if (!solved) {
        throw std::runtime_error(solved.error());
    }
    const auto rebuilt = world::assembleMaterialFields(solved->geometry.points, fields.revision);
    require(rebuilt && !world::hasMaterialFieldGradients(fields) &&
                solved->geometry.layerByPoint == planet.layerByPoint &&
                solved->pressurePascalsByPoint.size() == fields.extents.size(),
            "S07 projection lost uniform point fields, layer membership or pressures");
    compareMatter(fields, **rebuilt);
    require(!fields.extents.empty() && radial.diagnostics.iterations == solved->radial.diagnostics.iterations &&
                radial.diagnostics.maximumRelativePressureError <= control.relativeTolerance &&
                radial.diagnostics.maximumRelativeBalanceError <= control.relativeTolerance,
            "S07 equilibrium iteration count or residual differs from the solve contract");
    compare(radial.centralPressurePascals, radial.shells.front().innerPressurePascals, "S07 central Pa");
    compare(radial.shells.back().outerPressurePascals, 0, "S07 free surface Pa");
    compare(radial.radiusMeters, radial.shells.back().outerRadiusMeters, "S07 outer radius m");
    const double scale = computeVectorLength(fields.extents.back().cornersMeters.back()) / radial.radiusMeters;
    std::vector<ObservedShell> shells(count);
    std::vector<std::size_t> groups;
    Real pressureVolume{};
    for (std::size_t point = 0; point < fields.extents.size(); ++point) {
        const auto index = planet.layerByPoint.at(point);
        auto& current = shells.at(index);
        const auto& shell = radial.shells[index];
        const auto& extent = fields.extents[point];
        const auto part = group(extent, scale * shell.innerRadiusMeters, scale * shell.outerRadiusMeters);
        groups.push_back(part);
        const auto components = world::pointComponents(fields, point);
        require(components.size() == 2, "S07 column requires both components");
        current.mass[part] += Real(components.front().kilograms) + components.back().kilograms;
        current.iron += components.front().kilograms;
        current.silicate += components.back().kilograms;
        current.energy += fields.internalEnergyJoules.at(point);
        const auto volume = world::materialVolumeCubicMeters(extent);
        current.volume += volume;
        const auto& state = planet.material.at(point);
        compare(state.specificEntropyJoulesPerKilogramKelvin,
                control.layers.front().specificEntropyJoulesPerKilogramKelvin.value(),
                std::format("S07 point {} entropy J/(kg K)", point), 1.e-9);
        const double pressure = state.pressurePascals;
        pressureVolume += Real(pressure) * volume;
        compare(pressure, solved->pressurePascalsByPoint.at(point), std::format("S07 point {} Pa", point), 0.05);
    }
    const double tolerance = control.relativeTolerance + 4 * projectionTolerance;
    std::vector<Groups> expected(count);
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
        check(current.energy, shell.internalEnergyJoules, "J");
        check(current.volume, shell.volumeCubicMeters, "m^3");
        const Real outer = shell.outerRadiusMeters;
        const Real inner = Real(shell.innerRadiusMeters) / outer;
        const auto mass = cumulative(inner, enclosed, current.mass);
        const Real factor = gravity / (4 * std::numbers::pi * pow(outer, 4));
        const auto pressureAt = [&](const Real& level) -> Real {
            return shell.outerPressurePascals + factor * integral(mass, {1, 0, 0, 0}, level);
        };
        compare(shell.innerPressurePascals, pressureAt(inner).convert_to<double>(), location + "inner Pa",
                tolerance * shell.innerPressurePascals);
        compare(shell.pressurePascals, pressureAt(halfMassRadius(mass, inner)).convert_to<double>(),
                location + "half-mass Pa", tolerance * shell.pressurePascals);
        for (std::size_t part = index ? 0 : 2; part < 3; ++part) {
            Groups unit{};
            unit[part] = 1;
            const auto weight = cumulative(inner, 0, unit);
            expected[index][part] = shell.outerPressurePascals + factor * integral(mass, weight, inner);
        }
        binding -= gravity * integral(mass, {0, 0, 0, 1}, inner) / outer;
        enclosed += current.iron + current.silicate;
    }
    double greatest = 0;
    for (std::size_t point = 0; point < groups.size(); ++point) {
        const double pressure = expected.at(planet.layerByPoint[point])[groups[point]].convert_to<double>();
        const double measured = solved->pressurePascalsByPoint[point];
        compare(measured, pressure, std::format("S07 point {} mean Pa", point), tolerance * pressure);
        greatest = std::max(greatest, std::abs(measured - pressure));
    }
    const double energy = binding.convert_to<double>();
    compare(radial.gravitationalEnergyJoules, energy, "S07 radial binding J", tolerance * std::abs(energy));
    const double residual = (3 * pressureVolume + binding).convert_to<double>();
    compare(residual, 0, "S07 radial virial J", tolerance * std::abs(energy) + 3 * 0.05 * radial.volumeCubicMeters);
    std::printf("S07 column | max pressure difference %.12g Pa, binding %.12g J, radial virial %.12g J (%.12g)\n",
                greatest, energy, residual, residual / -energy);
}
} // namespace derivean::engine::test
