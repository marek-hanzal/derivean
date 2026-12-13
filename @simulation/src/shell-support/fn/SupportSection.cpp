#include "shell-support/fn/SupportSection.hpp"

#include "hydrostatics/fn/Hydrostatics.hpp"
#include "mantle-rheology/fn/MantleRheology.hpp"
#include "silicate-strength/fn/SilicateStrength.hpp"
#include "silicate-thermal/fn/SilicateThermalState.hpp"
#include "world-volume/fn/Quadrature.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace derivean::simulation::planet {
namespace {

std::optional<SupportSample> sampleAt(const HydrostaticProfile& profile, double radiusMeters) {
    const auto sample = sampleHydrostaticProfile(profile, radiusMeters);
    if (!sample) {
        return {};
    }
    const auto interval = silicateMeltingInterval(sample->pressurePascals);
    if (!interval) {
        return {};
    }
    return SupportSample{radiusMeters, sample->pressurePascals, *interval};
}

std::optional<SilicateStrength> strength(const SupportSample& sample, double energyJoulesPerKilogram,
                                         double durationSeconds) {
    const auto thermal = silicateThermalState(energyJoulesPerKilogram, sample.interval);
    return thermal ? silicateStrength(*thermal, sample.pressurePascals, durationSeconds) : std::nullopt;
}

double retention(const SilicateStrength& response) {
    return response.retainedShearModulusPascals / response.shearModulusPascals;
}

bool prepareSection(const HydrostaticProfile& profile, SupportSection& section) {
    // NIST DLMF §3.5(v). Share the six pressure samples across the plane.
    const double outer = section.outer.radiusMeters;
    const double inner = section.inner.radiusMeters;
    std::size_t index{};
    world::integrateSegment(std::midpoint(outer, inner), (outer - inner) * 0.5, [&](double radius, double weight) {
        if (const auto sample = sampleAt(profile, radius)) {
            section.samples.at(index) = *sample;
            section.weightsMeters[index++] = weight;
        }
    });
    return index == section.samples.size();
}

std::optional<SupportSample> atPressure(const HydrostaticProfile& profile, SupportSample outer, SupportSample inner,
                                        double pressurePascals) {
    // Interpolate inside the pressure bracket. Fall back to bisection on
    // strongly curved profiles. Stop when no representable radius remains.
    for (unsigned iteration = 0;; ++iteration) {
        const double fraction =
            (pressurePascals - outer.pressurePascals) / (inner.pressurePascals - outer.pressurePascals);
        const double radius = iteration < 8 ? std::lerp(outer.radiusMeters, inner.radiusMeters, fraction)
                                            : std::midpoint(outer.radiusMeters, inner.radiusMeters);
        if (radius == outer.radiusMeters || radius == inner.radiusMeters) {
            return fraction < 0.5 ? outer : inner;
        }
        const auto sample = sampleAt(profile, radius);
        if (!sample || sample->pressurePascals == pressurePascals) {
            return sample;
        }
        (sample->pressurePascals > pressurePascals ? inner : outer) = *sample;
    }
}

bool prepareSections(const HydrostaticProfile& profile, std::size_t layer, std::vector<SupportSection>& sections) {
    auto outer = sampleAt(profile, profile.shells[layer].outerRadiusMeters);
    const auto inner = sampleAt(profile, profile.shells[layer - 1].outerRadiusMeters);
    if (!outer || !inner) {
        return false;
    }
    // Split the dry melting laws at every change of fit. Also subdivide the
    // broad logarithmic and deep intervals to control the quadrature error.
    for (double pressure : {2.7e9, 5.e9, 10.e9, 22.5e9, 36.e9, 61.e9, 95.e9}) {
        if (pressure <= outer->pressurePascals || pressure >= inner->pressurePascals) {
            continue;
        }
        const auto boundary = atPressure(profile, *outer, *inner, pressure);
        if (!boundary || !prepareSection(profile, sections.emplace_back(*outer, *boundary))) {
            return false;
        }
        outer = boundary;
    }
    return prepareSection(profile, sections.emplace_back(*outer, *inner));
}

bool integrateSection(const HydrostaticProfile& profile, const SupportSection& section, double energyJoulesPerKilogram,
                      double durationSeconds, double& integralMeters) {
    const auto thermal = silicateThermalState(energyJoulesPerKilogram, section.outer.interval);
    if (!thermal) {
        return false;
    }
    if (thermal->meltMassFraction == 0.) {
        // Every node of a solid stock has the same temperature and intact modulus.
        const double temperatureKelvin = thermal->temperatureKelvin;
        for (std::size_t index = 0; index < section.samples.size(); ++index) {
            const auto viscosity =
                silicateViscosityPascalSeconds(temperatureKelvin, 0., section.samples[index].interval.solidusKelvin);
            if (!viscosity) {
                return false;
            }
            integralMeters +=
                section.weightsMeters[index] * std::exp(-(intactShearModulusPascals / *viscosity) * durationSeconds);
        }
        return true;
    }
    const auto top = silicateStrength(*thermal, section.outer.pressurePascals, durationSeconds);
    const auto bottom = strength(section.inner, energyJoulesPerKilogram, durationSeconds);
    if (!top || !bottom || top->shearModulusPascals == 0. || bottom->shearModulusPascals == 0.) {
        return false;
    }
    // Both modulus and viscosity are nondecreasing. Their opposite
    // endpoints bound the exponent even near loss of crystal contact.
    const double leastDecay = (top->shearModulusPascals / bottom->dynamicViscosityPascalSeconds) * durationSeconds;
    const double mostDecay = (bottom->shearModulusPascals / top->dynamicViscosityPascalSeconds) * durationSeconds;
    const double width = section.outer.radiusMeters - section.inner.radiusMeters;
    const bool freezes =
        energyJoulesPerKilogram <= silicateHeatCapacityJoulesPerKilogramKelvin * section.inner.interval.solidusKelvin;
    // A trapezoid suffices if even its worst absolute error is below
    // machine epsilon times the section width. Keep both endpoint stresses.
    if (std::exp(-leastDecay) <= std::numeric_limits<double>::epsilon()) {
        integralMeters += width * 0.5 * (retention(*top) + retention(*bottom));
        return true;
    }
    // On each partial-melt panel span at most a factor two in viscosity
    // and one e-fold in relaxation. Bracket a solidus kink to a micrometre.
    if (width > 1.e-6 && (freezes || mostDecay - leastDecay > 1. ||
                          bottom->dynamicViscosityPascalSeconds > 2. * top->dynamicViscosityPascalSeconds)) {
        const auto middle = sampleAt(profile, std::midpoint(section.outer.radiusMeters, section.inner.radiusMeters));
        if (!middle || middle->radiusMeters == section.outer.radiusMeters ||
            middle->radiusMeters == section.inner.radiusMeters) {
            return false;
        }
        SupportSection upper{section.outer, *middle};
        SupportSection lower{*middle, section.inner};
        return prepareSection(profile, upper) && prepareSection(profile, lower) &&
               integrateSection(profile, upper, energyJoulesPerKilogram, durationSeconds, integralMeters) &&
               integrateSection(profile, lower, energyJoulesPerKilogram, durationSeconds, integralMeters);
    }
    for (std::size_t index = 0; index < section.samples.size(); ++index) {
        const auto response = strength(section.samples[index], energyJoulesPerKilogram, durationSeconds);
        if (!response || response->shearModulusPascals == 0.) {
            return false;
        }
        integralMeters += section.weightsMeters[index] * retention(*response);
    }
    return true;
}

} // namespace

bool integrateSupport(const HydrostaticProfile& profile, double outerMeters, double innerMeters,
                      double energyJoulesPerKilogram, double durationSeconds, SupportQuadrature& quadrature,
                      double& connectedFraction, double& thicknessMeters) {
    const auto surface = sampleAt(profile, outerMeters);
    if (!surface) {
        return false;
    }
    const auto top = strength(*surface, energyJoulesPerKilogram, durationSeconds);
    if (!top) {
        return false;
    }
    // At fixed stock energy both melting limits rise with depth. Only the
    // actual top of each stock can reduce the common crystal contact area.
    connectedFraction = std::min(connectedFraction, top->shearModulusPascals / intactShearModulusPascals);
    if (connectedFraction == 0.) {
        return true;
    }
    if (durationSeconds == 0.) {
        thicknessMeters += connectedFraction * (outerMeters - innerMeters);
        return true;
    }
    while (quadrature.nextLayer && profile.shells[quadrature.nextLayer].outerRadiusMeters > innerMeters) {
        if (!prepareSections(profile, quadrature.nextLayer, quadrature.sections)) {
            return false;
        }
        --quadrature.nextLayer;
    }
    // Fuchs et al. (B.2–4, docs/credits.md). Each stock contributes only over its
    // occupied interval. Pressure follows the reference radius across the moving
    // face, while energy and crystal contact follow the stock on each side.
    const double datum = profile.shells[profile.shells.size() - 2].outerRadiusMeters;
    double integralMeters = std::max(0., outerMeters - std::max(datum, innerMeters)) * retention(*top);
    for (const auto& section : quadrature.sections) {
        if (innerMeters >= section.outer.radiusMeters) {
            break;
        }
        if (outerMeters <= section.inner.radiusMeters) {
            continue;
        }
        const bool clipOuter = outerMeters < section.outer.radiusMeters;
        const bool clipInner = innerMeters > section.inner.radiusMeters;
        if (clipOuter || clipInner) {
            const auto bottom = clipInner ? sampleAt(profile, innerMeters) : std::optional{section.inner};
            if (!bottom) {
                return false;
            }
            SupportSection clipped{clipOuter ? *surface : section.outer, *bottom};
            if (!prepareSection(profile, clipped) ||
                !integrateSection(profile, clipped, energyJoulesPerKilogram, durationSeconds, integralMeters)) {
                return false;
            }
        } else if (!integrateSection(profile, section, energyJoulesPerKilogram, durationSeconds, integralMeters)) {
            return false;
        }
    }
    thicknessMeters += connectedFraction * integralMeters;
    return true;
}

} // namespace derivean::simulation::planet
