#include "crustal-impacts/fn/CraterAftermathInternal.hpp"

#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "crustal-impacts/fn/EvaluateImpactCraterProfile.hpp"
#include "crustal-impacts/schema/InteriorCraterFloodConstraint.hpp"

#include <algorithm>

namespace derivean::simulation::crustalImpacts::detail {
namespace {

[[nodiscard]] double computeStageFloodOpticalMask(double releaseWeight, double filletMeters,
                                                  double heightAboveFloodMeters) noexcept {
    return 1.0 - releaseWeight *
                     (1.0 - evaluateQuinticSmoothstep(0.0, std::max(filletMeters, 1.0e-6), heightAboveFloodMeters));
}

} // namespace

// Physically consistent 2-stage compact smooth-max basin flooding over the complete rough crater morphology:
// Stage 1 fills interior depressions below floodedFloorElevation without dipping below the flood surface;
// Stage 2 submerges the rim and ejecta cleanly below excessSheetAboveDatum. Tiny [0, min(0.005*H, 0.25 m)]
// release ramps keep negative troughs/secondary pits C^2 continuous across burialFill = 0+ and
// burialFill = effectiveExcavation+ while locking exact flooding for all burialFill >= 0.25 m.
void applyTwoStageCraterBasinFlooding(const CraterAftermathState& state, double warpedRadius, double scaledEffectiveRim,
                                      double unburiedHeight, bool elevationOnly,
                                      CraterProfileEvaluation& profileInOut) noexcept {
    const double burialFill = state.burialFillMeters;
    const double effectiveExcavation = state.effectiveExcavationMeters;
    const double effectiveRim = state.effectiveRimMeters;

    double finalHeight = unburiedHeight;
    double combinedOpticalMask = 1.0;
    if (burialFill > 0.0) {
        const double baseFilletScale = 0.025 * state.totalReliefMeters;
        const double floodedFloorElevation = std::min(0.0, -effectiveExcavation + burialFill);
        const double excessSheetAboveDatum = std::max(0.0, burialFill - effectiveExcavation);

        double filledHeight = unburiedHeight;
        double stageOneOpticalMask = 1.0;
        double stageOneRelease = 0.0;
        double activeFloorFillet = 0.0;
        if (warpedRadius < 1.0) {
            activeFloorFillet =
                std::min({baseFilletScale, 0.35 * burialFill, std::max(0.25 * scaledEffectiveRim, 0.0)});
            double rawFilledHeight = unburiedHeight;
            double unusedDerivative = 1.0;
            evaluateCompactSmoothMaximum(unburiedHeight, 1.0, floodedFloorElevation, activeFloorFillet, rawFilledHeight,
                                         unusedDerivative);
            stageOneRelease = evaluateQuinticSmoothstep(
                0.0, std::max(std::min(0.005 * effectiveExcavation, 0.25), 1.0e-6), burialFill);
            filledHeight = unburiedHeight + stageOneRelease * (rawFilledHeight - unburiedHeight);
            stageOneOpticalMask = computeStageFloodOpticalMask(stageOneRelease, activeFloorFillet,
                                                               unburiedHeight - floodedFloorElevation);
        }

        double stageTwoOpticalMask = 1.0;
        double stageTwoRelease = 0.0;
        double activeSubmergenceFillet = activeFloorFillet;
        if (excessSheetAboveDatum > 0.0) {
            const double remainingProtrusion = std::max(0.0, effectiveRim - excessSheetAboveDatum);
            activeSubmergenceFillet =
                std::min({baseFilletScale, 0.35 * excessSheetAboveDatum, 0.45 * remainingProtrusion});
            double rawStageTwoHeight = 0.0;
            double unusedDerivative = 1.0;
            evaluateCompactSmoothMaximum(filledHeight - excessSheetAboveDatum, 1.0, 0.0, activeSubmergenceFillet,
                                         rawStageTwoHeight, unusedDerivative);
            stageTwoRelease = evaluateQuinticSmoothstep(0.0, std::max(std::min(0.005 * effectiveRim, 0.25), 1.0e-6),
                                                        excessSheetAboveDatum);
            const double continuousPreSubmergence =
                std::max(filledHeight - excessSheetAboveDatum, std::min(filledHeight, 0.0));
            finalHeight = continuousPreSubmergence + stageTwoRelease * (rawStageTwoHeight - continuousPreSubmergence);
            stageTwoOpticalMask = computeStageFloodOpticalMask(stageTwoRelease, activeSubmergenceFillet, finalHeight);
        } else {
            finalHeight = filledHeight;
        }

        if (warpedRadius < 1.0) {
            const double interiorContainment = evaluateQuinticTaper((warpedRadius - 0.94) / (0.998 - 0.94));
            const double floodSurfaceElevation = -effectiveExcavation + burialFill;
            const double activeShorelineFillet =
                activeFloorFillet + stageTwoRelease * (activeSubmergenceFillet - activeFloorFillet);
            profileInOut.interiorFlood = InteriorCraterFloodConstraint{
                .interiorFloodWeight = stageOneRelease * interiorContainment * state.topCapFadeFraction,
                .floodHeadAboveUnburiedMeters = floodSurfaceElevation - unburiedHeight,
                .shorelineFilletMeters = activeShorelineFillet,
                .craterBurialDepthMeters = burialFill,
            };
        }

        combinedOpticalMask = stageOneOpticalMask * stageTwoOpticalMask;
        if (!elevationOnly) {
            profileInOut.boulderCoverage *= combinedOpticalMask;
            profileInOut.brecciaDamageBoost *= combinedOpticalMask;
            profileInOut.wallTalusFraction *= combinedOpticalMask;
            profileInOut.ejectaRayIntensity *= combinedOpticalMask;
            profileInOut.ejectaThicknessMeters *= combinedOpticalMask;
        }
    }

    profileInOut.elevationDeltaMeters = finalHeight;
    profileInOut.excavationDepthMeters = std::max(0.0, -finalHeight);
    profileInOut.exposedOpticalExcavationDepthMeters = profileInOut.excavationDepthMeters * combinedOpticalMask;
}

} // namespace derivean::simulation::crustalImpacts::detail
