#include "post-impact-cooling/fn/EvaluatePostImpactCooling.hpp"

#include "mixture-radial-cooling/fn/SampleMixtureRadialTemperature.hpp"
#include "post-impact-convection/fn/PreparePostImpactConvection.hpp"
#include "post-impact-cooling/fn/MeasurePostImpactSolidDepth.hpp"
#include "post-impact-cooling/fn/SamplePostImpactRadialFrame.hpp"
#include "post-impact-initial-state/fn/SamplePostImpactState.hpp"
#include "post-impact-relief/fn/MeasurePostImpactLidVolumeChange.hpp"

#include <cmath>
#include <numbers>

namespace derivean::simulation::postImpact {

namespace {

[[nodiscard]] PostImpactCoolingState measureCooling(const PostImpactRadialFrame& frame, MantleConvection convection) {
    const auto& shells = frame.shells;
    const auto& boundary = frame.boundary;
    double bodyHeatLoss = 0.0;
    double mantleMass = 0.0;
    double coreMass = 0.0;
    for (const auto& shell : shells) {
        bodyHeatLoss -= shell.enthalpyChangeJoulesPerSquareMeter;
        mantleMass += shell.constituentsPerSquareMeter[0].massKilograms;
        coreMass += shell.constituentsPerSquareMeter[1].massKilograms;
    }
    // The central cell stores enthalpy at its midpoint. Add its temperature change to the original center value.
    const auto& centralShell = shells.back();
    const double initialCenter = samplePostImpactState(surfaceRadiusMeters)->temperatureKelvin;
    const double initialCentralShell = samplePostImpactState(centralShell.midpointDepthMeters)->temperatureKelvin;
    const double centerTemperature = initialCenter + (centralShell.equilibrium.temperatureKelvin - initialCentralShell);
    double peakMantleConvectivePower = 0.0;
    if (convection == MantleConvection::Enabled) {
        auto measuredShells = shells;
        preparePostImpactConvection(measuredShells, boundary.temperatureKelvin);
        peakMantleConvectivePower = measurePeakMantleConvectivePowerWatts(measuredShells);
    }
    constexpr double area = 4.0 * std::numbers::pi * surfaceRadiusMeters * surfaceRadiusMeters;
    const double solidDepth = measurePostImpactSolidDepthMeters(shells, boundary.temperatureKelvin);
    const auto volumeChange = measurePostImpactLidVolumeChange(shells, boundary.temperatureKelvin, solidDepth);
    return PostImpactCoolingState{
        boundary.temperatureKelvin,
        mixtureRadialCooling::sampleMixtureRadialTemperature(shells, boundary.temperatureKelvin, 1.0),
        mixtureRadialCooling::sampleMixtureRadialTemperature(shells, boundary.temperatureKelvin, 10.0),
        centerTemperature,
        solidDepth,
        bodyHeatLoss * area,
        boundary.emittedJoulesPerSquareMeter * area,
        boundary.radiativeFluxWattsPerSquareMeter * area,
        mantleMass * area,
        coreMass * area,
        peakMantleConvectivePower,
        volumeChange.totalCubicMetersPerSquareMeter,
    };
}

} // namespace

std::optional<PostImpactCoolingState> samplePostImpactCooling(PostImpactRadialSession& session, double elapsedSeconds,
                                                              std::stop_token stop) {
    return samplePostImpactRadialFrame(
        session, elapsedSeconds,
        [&](const auto& frame, double) {
            return measureCooling(frame, session.convection);
        },
        stop);
}

std::optional<PostImpactCoolingState> evaluatePostImpactCooling(double elapsedSeconds, std::uint32_t samplesPerDoubling,
                                                                double emissivity, MantleConvection convection,
                                                                PostImpactPhaseLaw phaseLaw) {
    if (!std::isfinite(elapsedSeconds) || elapsedSeconds < 0.0) {
        return std::nullopt;
    }
    auto session = buildPostImpactRadialSession(samplesPerDoubling, emissivity, convection, phaseLaw);
    return session ? samplePostImpactCooling(*session, elapsedSeconds) : std::nullopt;
}

} // namespace derivean::simulation::postImpact
