#include "post-impact-cooling/fn/SamplePostImpactRadialFrame.hpp"

#include "material/fn/BlackbodyRadiation.hpp"
#include "post-impact-convection/fn/PreparePostImpactConvection.hpp"
#include "post-impact-convective-step/fn/AdvancePostImpactColumnCooling.hpp"
#include "post-impact-cooling/fn/BuildPostImpactCoolingSetup.hpp"
#include "post-impact-cooling/fn/MeasurePostImpactSolidDepth.hpp"
#include "post-impact-lid-bond/fn/EvaluatePostImpactLidBond.hpp"
#include "post-impact-lid-bond/fn/SamplePostImpactLidBond.hpp"

namespace derivean::simulation::postImpact {

std::optional<PostImpactRadialSession> buildPostImpactRadialSession(std::uint32_t samplesPerDoubling,
    double emissivity, MantleConvection convection, std::optional<LidBondGeometry> bondGeometry, PostImpactPhaseLaw phaseLaw) {
    if (!(emissivity >= 0.0 && emissivity <= 1.0) || (bondGeometry && !validLidBondGeometry(*bondGeometry))) {
        return std::nullopt;
    }
    auto setup = buildPostImpactCoolingSetup(samplesPerDoubling, phaseLaw);
    if (!setup) return std::nullopt;
    if (convection == MantleConvection::Enabled) initializeMantleAdiabat(setup->shells);
    const auto firstStep = setup->firstStepSeconds;
    PostImpactRadialSession session{std::move(*setup), emissivity, convection, bondGeometry, {0.0, firstStep}, {}, {}, {}};
    session.confirmed = {std::move(session.setup.shells), {mantlePotentialTemperatureKelvin,
        material::computeRadiativeHeatFluxWattsPerSquareMeter(emissivity, mantlePotentialTemperatureKelvin, 0.0)}};
    session.trial = session.confirmed;
    session.scratch.resize(session.confirmed.shells.size());
    return session;
}

bool advancePostImpactRadialTrial(PostImpactRadialSession& session, const PostImpactRadialFrame& current,
    PostImpactRadialFrame& trial, double stepSeconds, double startAgeSeconds, double convectionDecisionStepSeconds) {
    trial = current;
    if (session.convection == MantleConvection::Enabled) preparePostImpactConvection(trial.shells, current.boundary.temperatureKelvin);
    const bool allowSplit = current.allowSplitConvection ||
        maySplitPostImpactConvection(session.setup, startAgeSeconds, convectionDecisionStepSeconds);
    const auto surface = advancePostImpactColumnCooling(session.setup, trial.shells, session.scratch, session.emissivity,
        stepSeconds, allowSplit, trial.allowSplitConvection);
    if (!surface) return false;
    trial.boundary.temperatureKelvin = *surface;
    trial.boundary.radiativeFluxWattsPerSquareMeter =
        material::computeRadiativeHeatFluxWattsPerSquareMeter(session.emissivity, *surface, 0.0);
    trial.boundary.emittedJoulesPerSquareMeter += stepSeconds * trial.boundary.radiativeFluxWattsPerSquareMeter;
    if (session.bondGeometry && !current.bond.fractureAgeSeconds) {
        const double depth = measurePostImpactSolidDepthMeters(trial.shells, *surface);
        const auto traction = measurePostImpactLidBondTraction(trial.shells, *surface, depth, *session.bondGeometry);
        trial.bond = traction ? evaluatePostImpactLidBond(current.bond, *session.bondGeometry, *traction, startAgeSeconds + stepSeconds) :
            LidBondReading{};
    }
    return true;
}

} // namespace derivean::simulation::postImpact
