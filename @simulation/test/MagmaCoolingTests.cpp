#include "SimulationTestSupport.hpp"
#include "magma-cooling/fn/CoolMagma.hpp"
#include "silicate-thermal/fn/SilicateThermalState.hpp"

#include <array>
#include <cmath>
#include <format>
#include <limits>
#include <numbers>

namespace derivean::simulation::test {
namespace {

using planet::coolMagma;
using planet::MagmaCoolingInput;
using planet::magmaHeatRetention;

// Integrate the heat kernel in z/b at diffusivity = time = 1 (composite Simpson, NIST DLMF 3.5.7–8).
double integratedRetention(double width, int subdivisions) {
    double sum = 1.;
    for (int index = 1; index < subdivisions; ++index) {
        const double fraction = static_cast<double>(index) / subdivisions;
        const double offset = width * fraction;
        sum += (index % 2 == 0 ? 2. : 4.) * (1. - fraction) * std::exp(-offset * offset / 4.);
    }
    return width * sum / (3. * subdivisions * std::sqrt(std::numbers::pi));
}

void checkRetention(int& failures) {
    for (const double width : {1.e-9, 0.1, 0.5, 1., 2., 4., 8., 16., 32.}) {
        const auto description = std::format("Strip {} m, 1 m²/s for 1 s", width);
        const double coarse = integratedRetention(width, 2048);
        const double fine = integratedRetention(width, 4096);
        // Composite Simpson error scales as step^4. Include summation roundoff for 4096 positive terms.
        requireSimulationNear(failures, description.c_str(), coarse, fine, 1.e-10 * fine, "fraction");
        requireSimulationNear(failures, description.c_str(), magmaHeatRetention(width, 1., 1.).value(), fine,
                              (std::abs(coarse - fine) / 10. + 1.e-12 * fine), "fraction");
    }
    constexpr double smallest = std::numeric_limits<double>::denorm_min();
    constexpr double largest = std::numeric_limits<double>::max();
    requireSimulationCondition(failures,
                               magmaHeatRetention(1., 1., 0.) == 1. && magmaHeatRetention(1., smallest, smallest) == 1.,
                               "No resolvable loss at zero time or at the shortest exposure");
    // Uniform scaling preserves b / sqrt(diffusivity * time). Allow for rounding both roots and the kernel.
    for (const double scale : {smallest, 1.e-220, 1.e220, largest}) {
        const auto description = std::format("Width, diffusivity and time scaled by {}", scale);
        requireSimulationNear(failures, description.c_str(), magmaHeatRetention(scale, scale, scale).value(),
                              0.27090328965297876, 8.e-16, "fraction");
    }
    requireSimulationNear(failures, "Subnormal diffusion length",
                          magmaHeatRetention(32. * smallest, smallest, 2. * smallest).value(),
                          magmaHeatRetention(32., 1., 2.).value(), 8.e-16, "fraction");
    requireSimulationNear(failures, "Late-time Gaussian over 1 m at 1e200 m²/s after 1e200 s",
                          magmaHeatRetention(1., 1.e200, 1.e200).value(), 2.8209479177387814e-201, 4.e-216, "fraction");
}

// Rounded inputs from seed 42, marker 9765, 4.568 billion years. The common diffusivity
// uses the secant heat capacity across the source and wall, including fusion once.
constexpr MagmaCoolingInput passage{2.929107443124028,  9.007125583781886e-7, 7629998.457080596,
                                    3657966.3148797243, 292576.86456489406,   3252487163.111041};

void checkPassage(int& failures) {
    auto input = passage;
    // Independent integration of the Gaussian kernel at 55 decimal digits and roots of u = 1000 Ts(P).
    // For ordinary crossings allow 2e-14 relative time and a few binary64 spacings in energy.
    for (const auto& [duration, stop, energy] :
         std::array{std::array{76299984.57080595, 3170897.4503629175, 1759284.9158135229},
                    std::array{7629998.457080596, 4526136.593312648, 1560650.73818251},
                    std::array{3000000., 3000000., 1791484.9107211174},
                    std::array{762999.8457080595, 762999.8457080595, 2588634.691220583}}) {
        input.durationSeconds = duration;
        const auto description = std::format("42/9765, nominal ascent {} s", duration);
        const auto result = coolMagma(input).value();
        requireSimulationNear(failures, description.c_str(), result.travelSeconds, stop, stop * 2.e-14, "s");
        requireSimulationNear(failures, description.c_str(), result.finalJoulesPerKilogram, energy, 5.e-9, "J/kg");
        requireSimulationCondition(failures, (result.meltMassFraction == 0.) == (stop < duration), description.c_str());
        // Wall heating plus the surviving sensible and latent energy closes the specific budget.
        const double wallHeating = input.initialJoulesPerKilogram - result.finalJoulesPerKilogram;
        const double total = wallHeating + 1000. * result.temperatureKelvin + 400000. * result.meltMassFraction;
        requireSimulationNear(failures, description.c_str(), total, input.initialJoulesPerKilogram, 2.e-9, "J/kg");
        if (duration == 3000000.) {
            requireSimulationNear(failures, description.c_str(), result.meltMassFraction, 0.3896145815377409, 6.e-15,
                                  "kg/kg");
            requireSimulationNear(failures, description.c_str(), result.temperatureKelvin, 1635.639078106021, 5.e-12,
                                  "K");
        }
    }
    input = passage;
    input.initialPressurePascals = 0.;
    const double surfaceStop = coolMagma(input)->travelSeconds;
    requireSimulationNear(failures, "42/9765 held at 0 Pa", surfaceStop, 6271350.348326427, 1.3e-7, "s");
    input.widthMeters /= 2.;
    requireSimulationNear(failures, "Half width quarters the time at 0 Pa", coolMagma(input)->travelSeconds,
                          surfaceStop / 4., 4.e-8, "s");
    input.widthMeters = passage.widthMeters * 1.e-6;
    requireSimulationNear(failures, "Micrometre sheet freezes near the start of the same long passage",
                          coolMagma(input)->travelSeconds, surfaceStop * 1.e-12, 1.3e-19, "s");
}

void checkTransientFreezing(int& failures) {
    // At 2, 4 and 10 GPa choose source and wall energies by matching value and slope
    // of the Gaussian integral to each dry solidus branch. Perturb the source by
    // ±1e-5 J/kg. The resulting frozen intervals are shorter than 7 microseconds.
    for (const auto& [pressure, source, wall, first] :
         std::array{std::array{2.e9, 2208514.911249339, 1129255.877062904, 0.6312311264764044},
                    std::array{4.e9, 2006063.4742718358, 1504166.530423413, 0.21345453949929532},
                    std::array{10.e9, 2603876.3000943177, 1642422.1540607086, 0.3212326962296317}}) {
        const auto description =
            std::format("1 m, 1 m²/s, 1 s, {} Pa, source {} and wall {} J/kg", pressure, source, wall);
        MagmaCoolingInput input{1., 1., 1., source, wall, pressure};
        const auto stopped = coolMagma(input).value();
        // Slopes at entry exceed 1 J/kg/s. Allow 2e-9 J/kg from cancellation at the solidus.
        requireSimulationNear(failures, description.c_str(), stopped.travelSeconds, first, 2.e-9, "s");
        const double endEnergy = wall + (source - wall) * 0.27090328965297876;
        requireSimulationCondition(failures,
                                   stopped.meltMassFraction == 0. &&
                                       planet::silicateThermalState(endEnergy, 0.)->meltMassFraction > 0.,
                                   description.c_str());
        input.initialJoulesPerKilogram += 2.e-5;
        const auto passed = coolMagma(input).value();
        requireSimulationCondition(failures, passed.travelSeconds == 1. && passed.meltMassFraction > 0.,
                                   description.c_str());
    }
    // The energy at the surface rounds to the solidus within a binary64 spacing.
    // Secants close to that second root must not skip the preceding frozen interval.
    const auto secondRoot = coolMagma({1., 1., 1., 2453694.4549638466, 1.e6, 2.e9}).value();
    requireSimulationNear(failures, "Endpoint at the second root, 2 GPa to 0 Pa", secondRoot.travelSeconds,
                          0.5884409262670335, 5.e-14, "s");

    // A liquid gap of 0.1 J/kg at 2.7 GPa separates two frozen intervals.
    const auto twice = coolMagma({1., 1., 1., 2159899.1339921034, 1365797.5043951336, 4.e9}).value();
    requireSimulationNear(failures, "Two dips on either side of the solidus join", twice.travelSeconds,
                          0.3235485197314683, 2.e-12, "s");
}

void checkBoundaries(int& failures) {
    auto input = passage;
    input.initialJoulesPerKilogram = 1.5e6;
    const auto solid = coolMagma(input).value();
    requireSimulationCondition(failures,
                               solid.travelSeconds == 0. && solid.meltMassFraction == 0. &&
                                   solid.temperatureKelvin == 1500. && solid.finalJoulesPerKilogram == 1.5e6,
                               "Initially solid at 3.25 GPa cannot start even if molten at 0 Pa");
    input.initialJoulesPerKilogram = 2.e6;
    input.hostJoulesPerKilogram = 2.e6;
    input.durationSeconds = 0.;
    const auto immediate = coolMagma(input).value();
    requireSimulationCondition(
        failures,
        immediate.travelSeconds == 0. && immediate.finalJoulesPerKilogram == 2.e6 &&
            immediate.meltMassFraction ==
                planet::silicateThermalState(2.e6, input.initialPressurePascals)->meltMassFraction,
        "Zero duration retains initial energy and pressure");
    input.durationSeconds = 1000.;
    const auto equal = coolMagma(input).value();
    requireSimulationCondition(failures,
                               equal.travelSeconds == 1000. && equal.finalJoulesPerKilogram == 2.e6 &&
                                   equal.meltMassFraction > immediate.meltMassFraction,
                               "Equal energies give no heat exchange during decompression");

    const double threshold = 1000. * planet::silicateMeltingInterval(2.e9)->solidusKelvin;
    for (const double energy : {std::nextafter(threshold, 0.), threshold, std::nextafter(threshold, 2.e6)}) {
        const auto boundary = coolMagma({1., 1., 1., energy, energy, 2.e9}).value();
        const auto description = std::format("Source and host at {} J/kg decompressing from 2 GPa", energy);
        requireSimulationCondition(failures,
                                   energy > threshold ? boundary.travelSeconds == 1. && boundary.meltMassFraction > 0.
                                                      : boundary.travelSeconds == 0. && boundary.meltMassFraction == 0.,
                                   description.c_str());
    }

    constexpr double infinity = std::numeric_limits<double>::infinity();
    for (const double invalid : {-1., infinity, -infinity, std::numeric_limits<double>::quiet_NaN()}) {
        const auto description = std::format("Reject invalid cooling parameter {}", invalid);
        requireSimulationCondition(
            failures,
            !magmaHeatRetention(invalid, 1., 1.) && !magmaHeatRetention(1., invalid, 1.) &&
                !magmaHeatRetention(1., 1., invalid) && !coolMagma({1., 1., 1., invalid, 1., 0.}) &&
                !coolMagma({1., 1., 1., 2., invalid, 0.}) && !coolMagma({1., 1., 1., 2., 1., invalid}),
            description.c_str());
    }
    requireSimulationCondition(failures,
                               !coolMagma({0., 1., 1., 2., 1., 0.}) && !coolMagma({1., 0., 1., 2., 1., 0.}) &&
                                   !coolMagma({1., 1., 1., 1., 2., 0.}) && !coolMagma({1., 1., 1., 1., 0., 0.}) &&
                                   !coolMagma({1., 1., 1., 2., 1., std::nextafter(10.e9, infinity)}),
                               "Reject zero width, diffusivity or host energy, hotter host and pressure above 10 GPa");
}

} // namespace

int runMagmaCoolingTests() {
    int failures = 0;
    checkRetention(failures);
    checkPassage(failures);
    checkTransientFreezing(failures);
    checkBoundaries(failures);
    return failures;
}

} // namespace derivean::simulation::test
