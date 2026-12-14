#include "Gravity.hpp"
#include "Study.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "seeded-replay/SameMaterial.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include <array>
#include <boost/multiprecision/cpp_dec_float.hpp>
#include <cstdio>

namespace derivean::engine::test::seededStudy {
namespace thermal = simulation::thermodynamics;
using Reference = boost::multiprecision::cpp_dec_float_100;

initialPlanet::Balance totals(const world::MaterialFields& matter, double gravityJoules) {
    // Accumulate binary64 inputs independently at 100 decimal digits (docs/credits.md).
    Reference metal{}, rock{}, energy{};
    for (const auto& component : matter.components) {
        require(component.kilograms >= 0 && std::isfinite(component.kilograms), "invalid S01 stock in kg");
        require(component.component == thermal::ironComponent || component.component == thermal::forsteriteComponent,
                "unexpected component in the dry planet");
        (component.component == thermal::ironComponent ? metal : rock) += component.kilograms;
    }
    for (const double joules : matter.internalEnergyJoules) {
        require(std::isfinite(joules), "invalid S01 internal energy in J");
        energy += joules;
    }
    return {metal.convert_to<double>(), rock.convert_to<double>(), energy.convert_to<double>(), gravityJoules};
}

namespace {
void comparePhase(const thermal::ComponentPhases& actual, const thermal::ComponentPhases& expected,
                  std::string_view location) {
    require(actual.component == expected.component && actual.solidMassKilograms == expected.solidMassKilograms &&
                actual.liquidMassKilograms == expected.liquidMassKilograms &&
                actual.solidVolumeCubicMeters == expected.solidVolumeCubicMeters &&
                actual.liquidVolumeCubicMeters == expected.liquidVolumeCubicMeters &&
                actual.specificInternalEnergyJoulesPerKilogram == expected.specificInternalEnergyJoulesPerKilogram,
            std::format("{} S04 phase inventory differs at component {}", location, expected.component));
}

void checkMaterial(const Initialization& result, std::size_t point) {
    static const std::array laws{thermal::ironLaw(), thermal::forsteriteLaw()};
    const auto& matter = fields(result);
    const auto components = world::pointComponents(matter, point);
    const auto location = std::format("seed {} point {}", result.settings.seed, point);
    require(components.size() == laws.size() && components.front().component == thermal::ironComponent &&
                components.back().component == thermal::forsteriteComponent &&
                matter.momentumKilogramMetersPerSecond.at(point) == world::Vector3Double{},
            location + " wrong components or nonzero momentum");
    const auto properties = world::pointProperties(matter, static_cast<std::uint32_t>(point));
    const auto joules = matter.internalEnergyJoules.at(point);
    const auto& state = result.material.at(point);
    const auto restored = thermal::recoverFromVolumeAndEnergy(components, laws, properties.volumeCubicMeters, joules);
    if (!restored) {
        throw std::runtime_error(std::format("{} S04 | {}", location, restored.error().reason));
    }
    require(state.purpose == thermal::EvaluationPurpose::occupiedVolume && state.purpose == restored->purpose &&
                state.pressurePascals > 0 && state.temperatureKelvin > 0 && state.components.size() == laws.size(),
            location + " expected occupied S04 material");
    compare(state.volumeCubicMeters, properties.volumeCubicMeters, location + " volume m^3");
    compare(state.internalEnergyJoules, joules, location + " energy J");
    compare(state.densityKilogramsPerCubicMeter, properties.densityKilogramsPerCubicMeter, location + " kg/m^3");
    compare(state.pressurePascals, restored->pressurePascals, location + " Pa");
    compare(state.temperatureKelvin, restored->temperatureKelvin, location + " K");
    compare(state.specificEntropyJoulesPerKilogramKelvin, restored->specificEntropyJoulesPerKilogramKelvin,
            location + " J/(kg K)");
    // A single equilibrium point uses additive constituent energies (Benjelloun, equation 23,
    // docs/credits.md). This checks each recovered state independently of the S08 transfer.
    double reconstructed = 0;
    double magnitude = 0;
    double occupied = 0;
    for (std::size_t index = 0; index < laws.size(); ++index) {
        const auto& phase = state.components.at(index);
        comparePhase(phase, restored->components.at(index), location);
        const auto stock = components[index];
        require(phase.component == stock.component && phase.liquidMassKilograms >= 0 && phase.solidMassKilograms >= 0 &&
                    phase.solidVolumeCubicMeters >= 0 && phase.liquidVolumeCubicMeters >= 0,
                location + " invalid phases");
        compare(phase.solidMassKilograms + phase.liquidMassKilograms, stock.kilograms, location + " phase kg",
                2 * epsilon * stock.kilograms);
        const double contribution = stock.kilograms * phase.specificInternalEnergyJoulesPerKilogram;
        magnitude += std::abs(contribution);
        reconstructed += contribution;
        occupied += phase.liquidVolumeCubicMeters + phase.solidVolumeCubicMeters;
    }
    const double scale = std::max({std::abs(joules), magnitude, state.pressurePascals * state.volumeCubicMeters});
    compare(reconstructed, joules, location + " sum of component energies J", 258 * epsilon * scale);
    // S04 volume residual plus two epsilons for summing the stored phases (docs/mixture.md).
    compare(occupied, state.volumeCubicMeters, location + " phase m^3", 34 * epsilon * state.volumeCubicMeters);
}

} // namespace

void inspect(const Initialization& result, const initialPlanet::Initialization* original) {
    const auto& matter = fields(result);
    const auto count = matter.extents.size();
    const auto& mechanics = result.mechanics;
    require(count > 0 && result.material.size() == count && result.layerByPoint.size() == count && mechanics.field &&
                mechanics.field->fields == result.sample->matter->fields && mechanics.volumes.size() == count &&
                mechanics.potentialEnergyJoules < 0 && mechanics.field->massesKilograms.size() == count,
            "S08 missing committed material, shell or gravity column");
    require(!world::hasMaterialFieldGradients(matter), "S08 introduced a spatial gradient during initialization");
    const bool homogeneous = result.settings.amplitude == 0;
    double maximumDeviation = 0;
    for (std::size_t remaining = count; remaining > 0; --remaining) {
        const auto point = remaining - 1;
        checkMaterial(result, point);
        const auto components = world::pointComponents(matter, point);
        const auto mass = components.front().kilograms + components.back().kilograms;
        compare(mechanics.field->massesKilograms[point], mass, std::format("S05 point {} kg", point));
        maximumDeviation =
            std::max(maximumDeviation, std::abs(ironFraction(matter, point) - result.parameters.ironMassFraction));
        if (original) {
            const auto& planet = original->planet;
            require(planet.sample->matter->fields->extents.at(point).cornersMeters ==
                            matter.extents[point].cornersMeters &&
                        planet.layerByPoint.at(point) == result.layerByPoint[point],
                    std::format("S08 moved point {}", point));
            if (homogeneous) {
                require(seededReplay::sameMaterial(result.material[point], planet.material.at(point)),
                        std::format("Zero mixing changed S07 thermodynamics at point {}", point));
            }
            compare(result.material[point].densityKilogramsPerCubicMeter,
                    planet.material.at(point).densityKilogramsPerCubicMeter, std::format("point {} kg/m^3", point));
        }
    }
    if (homogeneous) {
        compare(maximumDeviation, 0, "S07 maximum Fe deviation", 8 * epsilon);
    }
    const auto sum = totals(matter, mechanics.potentialEnergyJoules);
    const auto& parameters = result.parameters;
    const auto checkMass = [](double actual, double expected, std::string_view label) {
        compare(actual, expected, label, 16 * epsilon * expected);
    };
    checkMass(sum.ironMassKilograms, parameters.ironMassFraction * parameters.massKilograms, "S08 Fe kg");
    checkMass(sum.silicateMassKilograms, parameters.silicateMassFraction * parameters.massKilograms, "S08 Mg2SiO4 kg");
    checkMass(sum.ironMassKilograms + sum.silicateMassKilograms, parameters.massKilograms, "S08 total kg");
    if (original) {
        const auto& planet = original->planet;
        const auto& before = *planet.sample->matter->fields;
        if (homogeneous) {
            compareMatter(matter, before);
        }
        const auto source = totals(before, planet.balance.mechanics.potentialEnergyJoules);
        checkMass(sum.ironMassKilograms, source.ironMassKilograms, "S07 to S08 Fe kg");
        checkMass(sum.silicateMassKilograms, source.silicateMassKilograms, "S07 to S08 Mg2SiO4 kg");
        compare(sum.internalEnergyJoules, source.internalEnergyJoules, "S07 to S08 internal J",
                16 * epsilon * std::abs(source.internalEnergyJoules));
        compareGravity(mechanics, planet.balance.mechanics);
    }
    std::printf("S08 sums | Fe %.17g kg, Mg2SiO4 %.17g kg, internal %.17g J, gravity %.17g J, "
                "momentum (0,0,0) kg m/s, maximum absolute Fe deviation %.12g\n",
                sum.ironMassKilograms, sum.silicateMassKilograms, sum.internalEnergyJoules,
                sum.gravitationalEnergyJoules, maximumDeviation);
}
} // namespace derivean::engine::test::seededStudy
