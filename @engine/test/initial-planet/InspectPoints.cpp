#include "InspectPoints.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "hydrostatic-geometry/constant/LayerVolumeTolerance.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <boost/multiprecision/cpp_int.hpp>
#include <cstdio>
#include <limits>
#include <numbers>

namespace derivean::engine::test {
namespace {
constexpr double projectionTolerance = simulation::hydrostatic::relativeLayerVolumeTolerance;
constexpr double epsilon = std::numeric_limits<double>::epsilon();

void checkClipping(const initialPlanet::Initialization& initial) {
    const auto& matter = initial.planet.sample->matter;
    auto left = matter->layout.coverage;
    auto right = left;
    // Force the common plane through occupied tetrahedra away from the symmetry plane.
    left.upperMeters.coordinateX = right.lowerMeters.coordinateX =
        initial.planet.balance.diagnostics.equivalentRadiusMeters / 3;
    const auto first = world::readVolume(matter, left);
    const auto second = world::readVolume(matter, right);
    require(first && second && first->occupiedCubicMeters < first->queryCubicMeters &&
                second->occupiedCubicMeters < second->queryCubicMeters &&
                first->contributions.size() + second->contributions.size() > matter->fields->extents.size() &&
                first->components.size() == 2 && second->components.size() == 2,
            "S07 split coverage must include vacuum and cut through material points");
    const auto& balance = initial.balance;
    compare(first->components[0].kilograms + second->components[0].kilograms, balance.ironMassKilograms,
            "split coverage Fe kg", projectionTolerance * balance.ironMassKilograms);
    compare(first->components[1].kilograms + second->components[1].kilograms, balance.silicateMassKilograms,
            "split coverage Mg2SiO4 kg", projectionTolerance * balance.silicateMassKilograms);
    compare(first->internalEnergyJoules + second->internalEnergyJoules, balance.internalEnergyJoules,
            "split coverage J", projectionTolerance * std::abs(balance.internalEnergyJoules));
}

void printPoint(const initialPlanet::Initialization& initial, std::size_t point, double massKilograms) {
    const auto& planet = initial.planet;
    const auto& shell = planet.radial.shells.at(planet.layerByPoint.at(point));
    const auto& state = planet.material.at(point);
    const auto& iron = state.components.at(0);
    const auto& silicate = state.components.at(1);
    std::printf("S07 point %zu shell q=[%.12g, %.12g] | %.12g Pa, %.12g K, %.12g kg/m^3, %.12g J/kg | "
                "liquid fraction by mass, volume Fe %.12g %.12g Mg2SiO4 %.12g %.12g\n",
                point, shell.innerMassFraction, shell.outerMassFraction, state.pressurePascals, state.temperatureKelvin,
                state.densityKilogramsPerCubicMeter, state.internalEnergyJoules / massKilograms,
                iron.liquidMassKilograms / (iron.solidMassKilograms + iron.liquidMassKilograms),
                iron.liquidVolumeCubicMeters / (iron.solidVolumeCubicMeters + iron.liquidVolumeCubicMeters),
                silicate.liquidMassKilograms / (silicate.solidMassKilograms + silicate.liquidMassKilograms),
                silicate.liquidVolumeCubicMeters /
                    (silicate.solidVolumeCubicMeters + silicate.liquidVolumeCubicMeters));
}
} // namespace

std::pair<double, double> inspectPoints(const initialPlanet::Initialization& initial,
                                        double referenceEntropyJoulesPerKilogramKelvin) {
    const auto& planet = initial.planet;
    const auto& fields = *planet.sample->matter->fields;
    const std::size_t count = fields.extents.size();
    if (count == 0 || count != planet.material.size() || count != planet.layerByPoint.size()) {
        throw std::runtime_error("S07 missing point, material or shell mapping");
    }
    // Reverse point order and sum the stored binary64 values as exact rationals (Boost, docs/credits.md).
    using Exact = boost::multiprecision::cpp_rational;
    Exact iron{}, silicate{}, energy{}, volume{}, liquidIron{}, liquidSilicate{};
    double maximumEntropyError = 0;
    for (std::size_t remaining = count; remaining != 0; --remaining) {
        const auto point = remaining - 1;
        const auto components = world::pointComponents(fields, point);
        const auto& state = planet.material.at(point);
        require(components.size() == 2 && components.front().component == simulation::thermodynamics::ironComponent &&
                    components.back().component == simulation::thermodynamics::forsteriteComponent &&
                    state.components.size() == 2 &&
                    state.components.front().component == components.front().component &&
                    state.components.back().component == components.back().component &&
                    fields.momentumKilogramMetersPerSecond.at(point) == world::Vector3Double{},
                std::format("S07 point {} lost its composition or acquired momentum", point));
        const double mass = components.front().kilograms + components.back().kilograms;
        compare(components.front().kilograms / mass, initial.parameters.ironMassFraction,
                std::format("point {} Fe fraction", point), 8 * epsilon);
        compare(components.back().kilograms / mass, initial.parameters.silicateMassFraction,
                std::format("point {} Mg2SiO4 fraction", point), 8 * epsilon);
        compare(state.specificEntropyJoulesPerKilogramKelvin, referenceEntropyJoulesPerKilogramKelvin,
                std::format("point {} entropy J/(kg K)", point), 1.e-9);
        maximumEntropyError = std::max(maximumEntropyError, std::abs(state.specificEntropyJoulesPerKilogramKelvin -
                                                                     referenceEntropyJoulesPerKilogramKelvin));
        iron += components.front().kilograms;
        silicate += components.back().kilograms;
        energy += fields.internalEnergyJoules.at(point);
        volume += world::materialVolumeCubicMeters(fields.extents[point]);
        liquidIron += state.components.front().liquidMassKilograms;
        liquidSilicate += state.components.back().liquidMassKilograms;
        if (!point || planet.layerByPoint.at(point) != planet.layerByPoint.at(point - 1)) {
            printPoint(initial, point, mass);
        }
    }

    const auto& balance = initial.balance;
    const double ironKilograms = iron.convert_to<double>();
    const double silicateKilograms = silicate.convert_to<double>();
    compare(balance.ironMassKilograms, ironKilograms, "exact point Fe kg", 2 * epsilon * balance.ironMassKilograms);
    compare(balance.silicateMassKilograms, silicateKilograms, "exact point Mg2SiO4 kg",
            2 * epsilon * balance.silicateMassKilograms);
    compare(balance.internalEnergyJoules, energy.convert_to<double>(), "exact point energy J",
            2 * epsilon * std::abs(balance.internalEnergyJoules));
    const double radius = planet.balance.diagnostics.equivalentRadiusMeters;
    const double occupied = 4 * std::numbers::pi * radius * radius * radius / 3;
    compare(volume.convert_to<double>(), occupied, "occupied volume m^3", projectionTolerance * occupied);
    compare(balance.gravitationalEnergyJoules, planet.balance.mechanics.potentialEnergyJoules, "S05 binding energy J");
    require(planet.balance.mechanics.field->fields == planet.sample->matter->fields &&
                balance.gravitationalEnergyJoules < 0 && planet.radial.shells.back().outerPressurePascals == 0 &&
                planet.material.back().pressurePascals > 0 &&
                planet.material.front().pressurePascals > planet.material.back().pressurePascals &&
                planet.material.front().temperatureKelvin > planet.material.back().temperatureKelvin,
            "S07 requires one gravitational source, a free face and nonuniform hot interior");
    checkClipping(initial);
    std::printf("S07 exact sums | Fe %.17g kg, Mg2SiO4 %.17g kg, volume %.17g m^3, internal %.17g J, "
                "gravity %.17g J, liquid Fe %.12g kg, liquid Mg2SiO4 %.12g kg, max entropy error %.12g J/(kg K)\n",
                ironKilograms, silicateKilograms, volume.convert_to<double>(), energy.convert_to<double>(),
                balance.gravitationalEnergyJoules, liquidIron.convert_to<double>(), liquidSilicate.convert_to<double>(),
                maximumEntropyError);
    return {ironKilograms, silicateKilograms};
}
} // namespace derivean::engine::test
